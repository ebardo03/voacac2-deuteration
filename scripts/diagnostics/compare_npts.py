"""Read-only: time grid 301 → 501 → 801 points on the 5x5 grid (10 paired trials). Reads the combined cache."""
import numpy as np, pandas as pd, vo_cce as vc
vc.L1_MIN = 0.01
m = vc.Model(cif='data/voacac2.cif', ch=1.09, B=3000.0, supercell=60, cache='cache/vo_cce_cache_combined.pkl', workers=1)
m.save = lambda *a, **k: None
grid, TR = [0, 0.9, 0.95, 0.98, 1.0], vc.trials(10)
rows = []
for fr in grid:
    for fm in grid:
        T = {}
        for n in (301, 501, 801):
            s = dict(order=2, r_bath=25, r_dipole=5, npts=n)
            if all(m.key(fm, fr, o, s, *p) in m.cache for o in (1, 2) for p in TR):
                T[n] = m.ensemble(fm, fr, s, TR, n_boot=0)['T2']
        if len(T) == 3:
            rows.append({'methyl': fm, 'ring': fr, 'Δ 301→501 %': vc.pct(T[501], T[301]), 'Δ 501→801 %': vc.pct(T[801], T[501])})
df = pd.DataFrame(rows)
for c in ('Δ 301→501 %', 'Δ 501→801 %'):
    print(f"{c}: worst |Δ| {df[c].abs().max():.2f}%  mean {df[c].abs().mean():.2f}%  ({len(df)} compositions)")
df.to_csv('results/conv_npts_301_501_801.csv', index=False)
