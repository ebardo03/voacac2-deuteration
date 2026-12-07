"""Read-only: generalized CCE (gCCE) order 2 vs 3, plus the matching plain-CCE numbers, from the combined cache.
Run `python cluster_run.py merge` first. Never computes, never writes the cache."""
import numpy as np, vo_cce as vc
vc.L1_MIN = 0.01
m = vc.Model(cif='data/voacac2.cif', ch=1.09, B=3000.0, supercell=60, cache='cache/vo_cce_cache_combined.pkl', workers=1)
m.save = lambda *a, **k: None
for name, c in [('98% methyl', (0.98, 0)), ('methyl D only', (1, 0)), ('all 1H', (0, 0)), ('all D', (1, 1))]:
    for rd in (5, 6.3):
        for method in ('gcce', 'cce'):
            s = dict(order=2, r_bath=25, r_dipole=rd, npts=301, method=method)
            TR = [p for p in vc.trials(5) if all(m.key(*c, o, s, *p) in m.cache for o in (1, 2, 3))]
            if not TR:
                print(f"{name:14s} {method:4s} r_dipole {rd:>3}: no finished trials"); continue
            r2 = m.ensemble(*c, s, TR, order_hi=2, n_boot=0); r3 = m.ensemble(*c, s, TR, order_hi=3, n_boot=0)
            print(f"{name:14s} {method:4s} r_dipole {rd:>3}: {len(TR)} trials  order 2 {r2['T2']*1e3:6.2f} µs  "
                  f"order 3 {r3['T2']*1e3:6.2f} µs  Δ {vc.pct(r3['T2'], r2['T2']):+6.2f}%  "
                  f"(order-3 points removed: {int(np.nansum(r3['per_rm']))})")
