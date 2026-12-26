"""Generate the accompanying table (times are deliberately excluded)."""
import csv
from pathlib import Path
from strip import operators, levels, dimension

GRID = {1: range(1,17), 2: range(1,8), 3: range(1,6), 4: range(1,5),
        5: range(1,5), 6: range(1,4), 8: range(1,4), 10: range(1,4),
        12: (1,2), 14: (1,2), 16: (1,2)}
X_VALUES = (.25,.5,1.,2.,4.)


def scan(grid=GRID, output="strip.csv"):
    with Path(__file__).with_name(output).open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(('plaquettes','jmax','x','states','aE0','aE1','aGap',
                      'residual0','residual1'))
        for cap, lengths in grid.items():
            for n in lengths:
                if n == 1 and cap > 10:
                    # For a single plaquette the character recurrence is exact.
                    from scipy.sparse import diags
                    import numpy as np
                    t = np.arange(cap+1)
                    c = t*(t+2)
                    b = diags([1.,1.], [-1,1],shape=(cap+1,cap+1))
                else:
                    c,b = operators(n, cap)
                gaps = []
                for x in X_VALUES:
                    block = n+1 if cap > 10 or (cap == 10 and n == 3) else 2
                    (e0,e1), (r0,r1) = levels(c,b,x,block=block)
                    out.writerow((n,cap/2,x,dimension(n,cap),e0,e1,e1-e0,r0,r1))
                    gaps.append(round(float(e1-e0),6))
                print(n, cap/2, len(c), gaps, flush=True)
                f.flush()


if __name__ == '__main__':
    scan()
