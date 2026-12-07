"""Read-only (uses every finished trial, up to 25): order 3 vs 2 point by point, with spike removal of different widths (±0, ±1, ±2 neighbours).
Stable answer across widths with enough points = trustworthy. Reads the combined cache."""
import numpy as np, vo_cce as vc
vc.L1_MIN = 0.01
m = vc.Model(cif='data/voacac2.cif', ch=1.09, B=3000.0, supercell=60, cache='cache/vo_cce_cache_combined.pkl', workers=1)
m.save = lambda *a, **k: None
cells = [('98% methyl', (0.98, 0)), ('methyl D only', (1, 0)), ('all 1H', (0, 0)), ('all D', (1, 1)), ('99% methyl', (0.99, 0))]

def ratio(c, rd, width):
    s = dict(order=2, r_bath=25, r_dipole=rd, npts=301)
    TR = [p for p in vc.trials(25) if all(m.key(*c, o, s, *p) in m.cache for o in (1, 2, 3))]
    out, pts = [], []
    for p in TR:
        L1, L2, L3 = (np.abs(np.asarray(m.sim(*c, o, s, *p))) for o in (1, 2, 3))
        e2, e3 = vc.envelope(L2, L1), vc.envelope(L3, L1)
        bad = ~np.isfinite(e3) | (e3 > 1) | ~np.isfinite(e2) | (e2 > 1)
        b = bad.copy()
        for k in range(1, width + 1):
            b |= np.roll(bad, k) | np.roll(bad, -k)
        n = vc.fit_env(m.tgrid(301), e2)[1]
        win = ~b & (e2 < 0.9) & (e2 > 0.1) & (e3 > 0.01) & (e3 < 0.999)
        pts.append(int(win.sum()))
        out.append(np.median((np.log(e3[win]) / np.log(e2[win])) ** (-1 / n)) if win.sum() >= 5 and np.isfinite(n) else np.nan)
    return len(TR), np.array(out), pts

for name, c in cells:
    for rd in (5, 6.3):
        lines = []
        for w in (0, 1, 2):
            N, r, pts = ratio(c, rd, w)
            if not N:
                break
            mean = 100 * (np.nanmean(r) - 1) if np.isfinite(r).any() else np.nan
            lines.append(f"±{w}: Δ {mean:+6.1f}%  pts {pts}")
        if lines:
            print(f"{name:14s} r_dipole {rd:>3} ({N} trials)   " + "   |   ".join(lines))
