import sys
from ng import parse_cells
def show(s):
    cells = parse_cells(s)
    rs = [r for q, r in cells]
    xs = [2*q + r for q, r in cells]
    x0 = min(xs)
    lines = []
    for r in range(max(rs), min(rs)-1, -1):
        row = [' '] * (max(xs) - x0 + 2)
        for q, rr in cells:
            if rr == r: row[2*q + r - x0] = 'O'
        lines.append(''.join(row).rstrip())
    return '\n'.join(lines)
if __name__ == '__main__':
    for s in sys.argv[1:]:
        print(s); print(show(s)); print()
