"""Read-only: order-2 heat map at several r_dipole values on the same paired qubits.
Usage: python compare_rd.py 5 6.3 8 10   (default 5 6.3)
Reads cache/vo_cce_cache_combined.pkl (run `python cluster_run.py merge` first). Never computes, never writes the cache."""
import sys, numpy as np, pandas as pd, vo_cce as vc

vc.L1_MIN = 0.01
F = [0, 0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995, 1.0]
lab = lambda f: f"{f*100:g}%"
m = vc.Model(cif='data/voacac2.cif', ch=1.09, B=3000.0, supercell=60, cache='cache/vo_cce_cache_combined.pkl', workers=1)
m.save = lambda *a, **k: None
N = pd.read_csv('results/heatmap_trials.csv', index_col=0).values
RDS = [float(x) if '.' in x else int(x) for x in sys.argv[1:]] or [5, 6.3]
S = {rd: dict(order=2, r_bath=25, r_dipole=rd, npts=301) for rd in RDS}

rows = []
for i, fr in enumerate(F):
    for j, fm in enumerate(F):
        TR = vc.trials(int(N[i, j]))
        have = [rd for rd in RDS if all(m.key(fm, fr, o, S[rd], *p) in m.cache for o in (1, 2) for p in TR)]
        if len(have) < 2:
            continue
        T = {rd: m.ensemble(fm, fr, S[rd], TR, n_boot=0)['T2'] * 1e3 for rd in have}
        row = {'methyl D': lab(fm), 'ring D': lab(fr), 'trials': len(TR), **{f'T2 {rd} Å': T[rd] for rd in have}}
        for a_, b_ in zip(have[:-1], have[1:]):
            row[f'Δ {a_}→{b_} %'] = vc.pct(T[b_], T[a_])
        row[f'Δ total {have[0]}→{have[-1]} %'] = vc.pct(T[have[-1]], T[have[0]])
        rows.append(row)
df = pd.DataFrame(rows)
tag = '_'.join(str(r).replace('.', 'p') for r in RDS)
df.to_csv(f'results/conv_r_dipole_heatmap_{tag}.csv', index=False)
print(f"{len(df)} compositions with ≥ 2 of r_dipole {RDS} available")
for col in [c_ for c_ in df.columns if c_.startswith('Δ')]:
    a = df[col].abs().dropna()
    print(f"{col:22s} worst |Δ| {a.max():5.2f}%  mean {a.mean():5.2f}%  cells ≥ 5%: {(a >= 5).sum()}  (n = {len(a)})")
tot = [c_ for c_ in df.columns if c_.startswith('Δ total')][0]
print("\nlargest total changes:")
print(df.reindex(df[tot].abs().sort_values(ascending=False).index).head(10).round(2).to_string(index=False))
print(f"\nsaved: results/conv_r_dipole_heatmap_{tag}.csv")
