import LeanChem.Hex.Lattice
open LeanChem

/-!
Compare atom count, `|N_A − N_B|` and Kekulé count with an independent Python screen.

The screen is not compiled into the library. Pass its path, or run from `lean-chem/`
so the default relative path resolves:

```
lake env lean --run validation/CrossCheck.lean [screen.tsv] [hmax]
```

Default path: `../nanographene/screen.tsv` (the monorepo layout). Default `hmax` is 9.
-/

def parseCells (s : String) : List (Int × Int) :=
  (s.splitOn ";").map fun c => match c.splitOn "," with
    | [a, b] => (a.toInt!, b.toInt!)
    | _ => (0, 0)

def crossCheck (path : String) (hmax : Nat) : IO Unit := do
  let s ← IO.FS.readFile path
  let mut ok := 0
  let mut bad := 0
  for line in (s.splitOn "\n").drop 1 do
    let f := line.splitOn "\t"
    if f.length < 7 then continue
    let h := f[0]!.toNat!
    if h > hmax then break
    let B : Benzenoid := ⟨parseCells f[1]!⟩
    let n := f[2]!.toNat!; let i := f[4]!.toInt!.natAbs; let k := f[6]!.toNat!
    if B.atoms.length == n && B.imbalance == i &&
        kcount (fun a b => B.bondB a b) B.atoms.length B.atoms == k then ok := ok + 1
    else
      bad := bad + 1
      IO.println s!"mismatch {f[1]!}: lean n={B.atoms.length} imb={B.imbalance} K={kcount (fun a b => B.bondB a b) B.atoms.length B.atoms}; py n={n} imb={i} K={k}"
  IO.println s!"ok={ok} bad={bad}"

def main (args : List String) : IO UInt32 := do
  let path := args.head?.getD "../nanographene/screen.tsv"
  let hmax := match args with
    | _ :: h :: _ => h.toNat!
    | _ => 9
  if !(← System.FilePath.pathExists path) then
    IO.eprintln s!"CrossCheck: screen file not found: {path}"
    IO.eprintln "Usage (from lean-chem/): lake env lean --run validation/CrossCheck.lean [screen.tsv] [hmax]"
    IO.eprintln "Default path: ../nanographene/screen.tsv"
    return 1
  crossCheck path hmax
  return 0
