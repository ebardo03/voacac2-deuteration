"""Read-only: CCE-3 vs CCE-2 compared point by point, only where CCE-3 is clean and inside the decay.
For L = exp[-(t/T2)^n]:  ln L3 / ln L2 = (T2_2 / T2_3)^n   →   T2_3 / T2_2 = (ln L3 / ln L2)^(-1/n).
Never computes, never writes the cache."""
import numpy as np, vo_cce as vc

vc.L1_MIN = 0.01
m = vc.Model(cif='data/voacac2.cif', ch=1.09, B=3000.0, supercell=60, cache='cache/vo_cce_cache_full.pkl', workers=1)
m.save = lambda *a, **k: None
cells = [('98% methyl', (0.98, 0)), ('methyl D only', (1, 0)), ('all 1H', (0, 0)), ('all D', (1, 1)),
         ('99% methyl', (0.99, 0)), ('90% methyl', (0.9, 0)), ('95% uniform', (0.95, 0.95))]

def compare(c, rd):
    s = dict(order=2, r_bath=25, r_dipole=rd, npts=301)
    TR = [p for p in vc.trials(5) if all(m.key(*c, o, s, *p) in m.cache for o in (1, 2, 3))]
    if not TR:
        return None
    ratios, npts = [], []
    for p in TR:
        L1, L2, L3 = (np.asarray(m.sim(*c, o, s, *p)) for o in (1, 2, 3))
        e2, e3 = np.abs(vc.envelope(np.abs(L2), np.abs(L1))), np.abs(vc.envelope(np.abs(L3), np.abs(L1)))
        bad = ~np.isfinite(e3) | (e3 > 1) | ~np.isfinite(e2) | (e2 > 1)
        bad = bad | np.roll(bad, 1) | np.roll(bad, -1) | np.roll(bad, 2) | np.roll(bad, -2)   # spike + 2 neighbours
        n = vc.fit_env(m.tgrid(301), e2)[1]
        win = ~bad & (e2 < 0.9) & (e2 > 0.1) & (e3 > 0.01) & (e3 < 0.999)
        npts.append(int(win.sum()))
        if win.sum() >= 5 and np.isfinite(n):
            ratios.append(np.median((np.log(e3[win]) / np.log(e2[win])) ** (-1 / n)))
        else:
            ratios.append(np.nan)
    r = np.array(ratios)
    return len(TR), r, npts

for name, c in cells:
    for rd in (5, 6.3):
        out = compare(c, rd)
        if out is None:
            print(f"{name:14s} r_dipole {rd}: no finished trials"); continue
        N, r, npts = out
        ok = np.isfinite(r)
        mean = 100 * (np.nanmean(r) - 1) if ok.any() else np.nan
        print(f"{name:14s} r_dipole {rd:>3}: {N} trials  T2(CCE-3)/T2(CCE-2) per trial {np.round(r, 3)}"
              f"  → mean Δ {mean:+.1f}%   clean decay points per trial {npts}")
