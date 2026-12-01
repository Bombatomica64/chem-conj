/* benzscan: exhaustive enumeration + exact graph screen of benzenoids (simply connected polyhexes).
 *
 * Enumeration: Redelmeier's algorithm on the hexagonal lattice (axial coordinates) generates every
 * fixed polyhex with <= HMAX cells exactly once (counts checked against OEIS A001207). A polyhex is kept
 * once per free class by requiring its sorted cell list to be lexicographically minimal over the 12 lattice
 * symmetries; holes are detected with Euler's formula (holes = 1 - h + a - t, a = adjacent cell pairs,
 * t = triples of mutually adjacent cells). Free hole-free counts are checked against OEIS A018190.
 *
 * Every benzenoid then goes through every filter, exactly:
 *   - sublattice imbalance N_A - N_B = t_A - t_B (the two triangle orientations), electron parity = t parity
 *   - nullity eta = n - 2*nu (nu = maximum matching; this identity holds for benzenoid graphs,
 *     Fajtlowicz-John-Sachs 2005), computed with augmenting paths
 *   - Kekule count K = |det B| (B = biadjacency matrix; exact for benzenoids since every face is a hexagon),
 *     integer Bareiss elimination with 128-bit intermediates
 *   - small-gap test for Kekule systems: HOMO-LUMO gap = 2*sigma_min(B) < 2*SIGMA, decided by attempting a
 *     Cholesky factorisation of B^T B - SIGMA^2 I
 *   - flatness: every empty cell next to the molecule must see its occupied neighbours as a single
 *     contiguous arc of length <= 3 (bay allowed; cove = 4, fjord = 5, or two arcs = H-H clash / pinch excluded)
 *
 * Output: per-h counts of every filter combination (stdout, JSON) and the survivors that are even-electron,
 * flat and open-shell (eta > 0, or Kekule with small gap) to files survivors_<h>.tsv.
 *
 * Build: gcc -O3 -march=native -fopenmp -o benzscan benzscan.c
 * Run:   OMP_NUM_THREADS=6 ./benzscan HMAX OUTDIR
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

#define MAXH 20
#define W 128            /* grid width (q direction) */
#define OFF 64           /* q offset */
#define ROWS (MAXH + 6)   /* rows -2 .. MAXH+2: the flatness test reads neighbours of neighbours */
#define GRID (ROWS * W)
#define SIGMA 0.1        /* gap threshold: gap < 2*SIGMA |t| = 0.2|t| */
#define SPLIT_DEPTH 7

static int HMAX;
static const int DQ[6] = {1, 0, -1, -1, 0, 1};   /* cyclic order of the 6 neighbours */
static const int DR[6] = {0, 1, 1, 0, -1, -1};
static int DIDX[6];

/* counters per h */
enum { C_FIXED, C_BENZ, C_ODD, C_EVEN, C_EVEN_OPEN, C_EVEN_OPEN_FLAT, C_EVEN_FLAT, C_FLAT_ALL,
       C_EVEN_NONKEK, C_EVEN_KEK_SMALLGAP, C_CONCEALED, C_CONCEALED_FLAT, C_S1, C_S1_FLAT, C_S2PLUS,
       C_KEKULE, C_SURV, NC };
static const char *CNAME[NC] = {"fixed_polyhexes", "benzenoids", "odd_electron", "even_electron",
    "even_open", "even_open_flat", "even_flat", "flat_all", "even_nonkekule", "even_kekule_smallgap",
    "concealed_nonkekule", "concealed_nonkekule_flat", "S1", "S1_flat", "S2plus", "kekule", "survivors"};

typedef struct {
    int tid, nthreads;
    long long node;                 /* node counter at SPLIT_DEPTH for work splitting */
    unsigned char occ[GRID];
    unsigned char mark[GRID];
    int cells[MAXH + 1];
    long long cnt[MAXH + 1][NC];
    FILE *out[MAXH + 1];
    /* scratch for graph building */
    int vid[200][80];
} Ctx;

static inline int idx_of(int q, int r) { return (r + 3) * W + (q + OFF); }
static inline int q_of(int i) { return i % W - OFF; }
static inline int r_of(int i) { return i / W - 3; }
static inline int allowed(int i) { int r = r_of(i), q = q_of(i); return r > 0 || (r == 0 && q >= 0); }

/* ---------------- canonical form under the 12 lattice symmetries ---------------- */
static inline void isort(int *a, int n) {
    for (int i = 1; i < n; i++) { int v = a[i], j = i - 1; while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; } a[j + 1] = v; }
}
/* returns symmetry order if canonical, 0 otherwise */
static int canonical(const int *cells, int h) {
    int self[MAXH], t[MAXH], tq[MAXH], tr[MAXH];
    for (int i = 0; i < h; i++) self[i] = r_of(cells[i]) * 256 + q_of(cells[i]) + 128;
    isort(self, h);
    int order = 0;
    for (int rot = 0; rot < 6; rot++) for (int refl = 0; refl < 2; refl++) {
        int minr = 1 << 30, minq = 1 << 30;
        for (int i = 0; i < h; i++) {
            int x = q_of(cells[i]), z = r_of(cells[i]), y = -x - z;
            if (refl) { int s = x; x = z; z = s; y = -x - z; }
            for (int k = 0; k < rot; k++) { int nx = -z, ny = -x, nz = -y; x = nx; y = ny; z = nz; }
            tq[i] = x; tr[i] = z;
            if (z < minr || (z == minr && x < minq)) { minr = z; minq = x; }
        }
        for (int i = 0; i < h; i++) t[i] = (tr[i] - minr) * 256 + (tq[i] - minq) + 128;
        isort(t, h);
        int c = 0;
        for (int i = 0; i < h; i++) if (t[i] != self[i]) { c = t[i] < self[i] ? -1 : 1; break; }
        if (c < 0) return 0;
        if (c == 0) order++;
    }
    return order;
}

/* ---------------- exact graph routines ---------------- */
typedef struct { int nA, nB, n; int adjA[64][3]; int degA[64]; } BiG;

static int kuhn_try(const BiG *g, int a, int *matchB, unsigned char *vis) {
    for (int k = 0; k < g->degA[a]; k++) {
        int b = g->adjA[a][k];
        if (vis[b]) continue;
        vis[b] = 1;
        if (matchB[b] < 0 || kuhn_try(g, matchB[b], matchB, vis)) { matchB[b] = a; return 1; }
    }
    return 0;
}
static int max_matching(const BiG *g) {
    int matchB[64]; unsigned char vis[64]; int nu = 0;
    for (int b = 0; b < g->nB; b++) matchB[b] = -1;
    for (int a = 0; a < g->nA; a++) { memset(vis, 0, g->nB); nu += kuhn_try(g, a, matchB, vis); }
    return nu;
}
/* |det B| by Bareiss fraction-free elimination; B square m x m with 0/1 entries */
static long long abs_det(const BiG *g) {
    int m = g->nA; long long M[64][64];
    for (int i = 0; i < m; i++) { for (int j = 0; j < m; j++) M[i][j] = 0; for (int k = 0; k < g->degA[i]; k++) M[i][g->adjA[i][k]] = 1; }
    long long prev = 1; int sign = 1;
    for (int k = 0; k < m - 1; k++) {
        if (M[k][k] == 0) {
            int p = -1; for (int i = k + 1; i < m; i++) if (M[i][k] != 0) { p = i; break; }
            if (p < 0) return 0;
            for (int j = 0; j < m; j++) { long long s = M[k][j]; M[k][j] = M[p][j]; M[p][j] = s; }
            sign = -sign;
        }
        for (int i = k + 1; i < m; i++) for (int j = k + 1; j < m; j++) {
            __int128 v = (__int128)M[i][j] * M[k][k] - (__int128)M[i][k] * M[k][j];
            M[i][j] = (long long)(v / prev);
        }
        prev = M[k][k];
    }
    long long d = M[m - 1][m - 1] * sign;
    return d < 0 ? -d : d;
}
/* 1 if sigma_min(B) < SIGMA (B^T B - SIGMA^2 I not positive definite) */
static int small_gap(const BiG *g) {
    int m = g->nA; double M[64][64];
    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) M[i][j] = 0;
    /* (B B^T)_{ij} = number of common B-neighbours of A-vertices i and j */
    for (int i = 0; i < m; i++) for (int j = i; j < m; j++) {
        int c = 0;
        for (int a = 0; a < g->degA[i]; a++) for (int b = 0; b < g->degA[j]; b++) c += g->adjA[i][a] == g->adjA[j][b];
        M[i][j] = M[j][i] = c;
    }
    for (int i = 0; i < m; i++) M[i][i] -= SIGMA * SIGMA;
    for (int j = 0; j < m; j++) {
        double s = M[j][j];
        for (int k = 0; k < j; k++) s -= M[j][k] * M[j][k];
        if (s <= 1e-12) return 1;
        double d = sqrt(s); M[j][j] = d;
        for (int i = j + 1; i < m; i++) { double t = M[i][j]; for (int k = 0; k < j; k++) t -= M[i][k] * M[j][k]; M[i][j] = t / d; }
    }
    return 0;
}

static const int CX[6] = {1, 0, -1, -1, 0, 1}, CY[6] = {1, 2, 1, -1, -2, -1};
static void build_graph(Ctx *cx, const int *cells, int h, BiG *g) {
    int idA = 0, idB = 0;
    int vx[6 * MAXH], vy[6 * MAXH], nv = 0;
    int vlist[6 * MAXH][6]; /* per hex: vertex ids (signed: A >= 0 -> id, B -> -(id+1)) */
    for (int c = 0; c < h; c++) {
        int q = q_of(cells[c]), r = r_of(cells[c]);
        int X = 2 * q + r + 100, Y = 3 * r + 4;
        for (int k = 0; k < 6; k++) {
            int x = X + CX[k], y = Y + CY[k];
            int *v = &cx->vid[x][y];
            if (*v == INT32_MIN) { *v = (k % 2 == 0) ? idA++ : -(++idB); vx[nv] = x; vy[nv] = y; nv++; }
            vlist[c][k] = *v;
        }
    }
    g->nA = idA; g->nB = idB; g->n = idA + idB;
    for (int a = 0; a < idA; a++) g->degA[a] = 0;
    for (int c = 0; c < h; c++) for (int k = 0; k < 6; k++) {
        int u = vlist[c][k], w = vlist[c][(k + 1) % 6];
        int a = u >= 0 ? u : w, b = u >= 0 ? -w - 1 : -u - 1;
        int dup = 0; for (int j = 0; j < g->degA[a]; j++) dup |= g->adjA[a][j] == b;
        if (!dup) g->adjA[a][g->degA[a]++] = b;
    }
    for (int i = 0; i < nv; i++) cx->vid[vx[i]][vy[i]] = INT32_MIN;
}

static int is_flat(Ctx *cx, const int *cells, int h) {
    int seen[6 * MAXH], ns = 0;
    for (int c = 0; c < h; c++) for (int d = 0; d < 6; d++) {
        int e = cells[c] + DIDX[d];
        if (cx->occ[e]) continue;
        int dup = 0; for (int s = 0; s < ns; s++) if (seen[s] == e) { dup = 1; break; }
        if (dup) continue;
        seen[ns++] = e;
        int o[6], cnt = 0, arcs = 0;
        for (int k = 0; k < 6; k++) { o[k] = cx->occ[e + DIDX[k]]; cnt += o[k]; }
        for (int k = 0; k < 6; k++) arcs += (o[k] && !o[(k + 5) % 6]);
        if (cnt > 3 || arcs > 1) return 0;
    }
    return 1;
}

static void process(Ctx *cx, int h) {
    long long *C = cx->cnt[h];
    C[C_FIXED]++;
    int sym = canonical(cx->cells, h);
    if (!sym) return;
    /* adjacency pairs and triangles (two orientations -> the two sublattices) */
    int a = 0, tA = 0, tB = 0;
    for (int i = 0; i < h; i++) {
        int c = cx->cells[i];
        a += cx->occ[c + DIDX[0]] + cx->occ[c + DIDX[1]] + cx->occ[c + DIDX[2]];
        tA += cx->occ[c + DIDX[0]] && cx->occ[c + DIDX[1]];   /* c, c+(1,0), c+(0,1) */
        tB += cx->occ[c + DIDX[0]] && cx->occ[c + DIDX[5]];   /* c, c+(1,0), c+(1,-1) */
    }
    if (a - tA - tB != h - 1) return;   /* has a hole */
    C[C_BENZ]++;
    int imb = tA - tB;
    int flat = is_flat(cx, cx->cells, h);
    C[C_FLAT_ALL] += flat;
    if ((tA + tB) & 1) { C[C_ODD]++; return; }
    C[C_EVEN]++;
    BiG g; build_graph(cx, cx->cells, h, &g);
    int nu = max_matching(&g);
    int eta = g.n - 2 * nu;
    long long K = 0; int sg = 0;
    if (eta == 0) { K = abs_det(&g); sg = small_gap(&g); C[C_KEKULE]++; }
    int open = eta > 0 || sg;
    C[C_EVEN_NONKEK] += eta > 0;
    C[C_EVEN_KEK_SMALLGAP] += (eta == 0 && sg);
    C[C_CONCEALED] += (eta > 0 && imb == 0);
    C[C_CONCEALED_FLAT] += (eta > 0 && imb == 0 && flat);
    int S2 = imb < 0 ? -imb : imb;   /* 2S = |imb| */
    C[C_S1] += S2 == 2; C[C_S1_FLAT] += (S2 == 2 && flat); C[C_S2PLUS] += S2 >= 4;
    C[C_EVEN_OPEN] += open;
    C[C_EVEN_FLAT] += flat;
    C[C_EVEN_OPEN_FLAT] += open && flat;
    if (open && flat) {
        C[C_SURV]++;
        FILE *f = cx->out[h];
        fprintf(f, "%d\t%d\t%d\t%d\t%d\t%lld\t", h, g.n, imb, eta, sym, K);
        for (int i = 0; i < h; i++) fprintf(f, "%s%d,%d", i ? ";" : "", q_of(cx->cells[i]), r_of(cx->cells[i]));
        fputc('\n', f);
    }
}

static void redel(Ctx *cx, const int *U, int nU, int size) {
    int U2[6 * MAXH + 8];
    int myU[6 * MAXH + 8];
    memcpy(myU, U, nU * sizeof(int));
    while (nU > 0) {
        int c = myU[--nU];
        cx->cells[size] = c; cx->occ[c] = 1;
        int h = size + 1;
        /* work split: nodes above SPLIT_DEPTH are walked by every thread but processed by thread 0;
           the subtree under the k-th node at SPLIT_DEPTH belongs to thread k mod T */
        int go = 1;
        if (h < SPLIT_DEPTH) { if (cx->tid == 0) process(cx, h); }
        else if (h == SPLIT_DEPTH) { go = (cx->node++ % cx->nthreads) == cx->tid; if (go) process(cx, h); }
        else process(cx, h);
        if (h < HMAX && go) {
            memcpy(U2, myU, nU * sizeof(int));
            int n2 = nU, added[6], na = 0;
            for (int d = 0; d < 6; d++) {
                int nb = c + DIDX[d];
                if (allowed(nb) && !cx->mark[nb]) { cx->mark[nb] = 1; U2[n2++] = nb; added[na++] = nb; }
            }
            redel(cx, U2, n2, h);
            for (int k = 0; k < na; k++) cx->mark[added[k]] = 0;
        }
        cx->occ[c] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s HMAX OUTDIR\n", argv[0]); return 1; }
    HMAX = atoi(argv[1]);
    if (HMAX > MAXH || HMAX < 1) { fprintf(stderr, "HMAX must be 1..%d\n", MAXH); return 1; }
    const char *outdir = argv[2];
    for (int d = 0; d < 6; d++) DIDX[d] = DR[d] * W + DQ[d];
    int T = omp_get_max_threads();
    Ctx **ctxs = calloc(T, sizeof(Ctx *));
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        Ctx *cx = calloc(1, sizeof(Ctx));
        ctxs[tid] = cx;
        cx->tid = tid; cx->nthreads = omp_get_num_threads();
        for (int x = 0; x < 200; x++) for (int y = 0; y < 80; y++) cx->vid[x][y] = INT32_MIN;
        char fn[512];
        for (int h = 1; h <= HMAX; h++) { snprintf(fn, sizeof fn, "%s/surv_h%02d_t%02d.tsv", outdir, h, tid); cx->out[h] = fopen(fn, "w"); }
        int origin = idx_of(0, 0);
        cx->mark[origin] = 1;
        int U[1] = {origin};
        redel(cx, U, 1, 0);
        for (int h = 1; h <= HMAX; h++) fclose(cx->out[h]);
    }
    printf("{\n");
    for (int h = 1; h <= HMAX; h++) {
        printf("  \"%d\": {", h);
        for (int k = 0; k < NC; k++) {
            long long s = 0; for (int t = 0; t < T; t++) if (ctxs[t]) s += ctxs[t]->cnt[h][k];
            printf("\"%s\": %lld%s", CNAME[k], s, k < NC - 1 ? ", " : "");
        }
        printf("}%s\n", h < HMAX ? "," : "");
    }
    printf("}\n");
    return 0;
}
