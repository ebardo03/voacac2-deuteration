"""
Cluster runner: one Slurm array task = one composition (for one model). Each task reads its model's cache
(to skip anything already done), computes what is missing on all its CPUs, and writes ONLY its new results to
cache/parts/<model>__<job>_<task>.pkl (saved every 10 min, so a killed task keeps what it finished).

  python cluster_run.py list <job>                       # show what a job would run (no computing)
  python cluster_run.py <job> --task N --workers C        # run one array task (called by the run_*.sh scripts)
  python cluster_run.py merge                            # per model: full cache + combined + parts → combined cache

Models (tag → cache): ''      → cache/vo_cce_cache_full.pkl        (3000 G, C–H 1.09 Å, 60 Å crystal)
                      '_sc74' → cache/vo_cce_cache_full_sc74.pkl   (74 Å crystal, for r_bath 32 Å)
                      '_xray' → cache/vo_cce_cache_full_xray.pkl   (X-ray H positions)
                      '_B1000', '_B12000'                          (other fields)
Merge writes cache/vo_cce_cache_combined<tag>.pkl and never modifies the full caches.
"""
import os, sys, glob, time, pickle, argparse
import numpy as np, pandas as pd
import vo_cce as vc

FRACS_DENSE = [0, 0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995, 1.0]
FRACS_GRID = [0, 0.9, 0.95, 0.98, 1.0]
S63 = dict(order=2, r_bath=25, r_dipole=6.3, npts=301)
S8 = dict(order=2, r_bath=25, r_dipole=8, npts=301)
CASES = [(0, 0), (0, 1), (1, 0), (1, 1)]
SPECS = {'': dict(ch=1.09, B=3000.0, supercell=60), '_sc74': dict(ch=1.09, B=3000.0, supercell=74),
         '_xray': dict(ch=None, B=3000.0, supercell=60),
         '_B1000': dict(ch=1.09, B=1000.0, supercell=60), '_B12000': dict(ch=1.09, B=12000.0, supercell=60)}


def heatmap_trials():
    """Trials per composition of the 5 Å heat map (rows = ring D, cols = methyl D)."""
    f = 'results/heatmap_trials_rd5.csv' if os.path.exists('results/heatmap_trials_rd5.csv') else 'results/heatmap_trials.csv'
    N = pd.read_csv(f, index_col=0).values
    return {(fm, fr): int(N[i, j]) for i, fr in enumerate(FRACS_DENSE) for j, fm in enumerate(FRACS_DENSE)}


def group(sims_by_key):
    """{(tag, composition): [sims]} → list of tasks (label, sims, tag), one per composition and model."""
    return [(f'{tag or "main"} {c}', sims, tag) for (tag, c), sims in sims_by_key.items()]


def jobs(name):
    """List of tasks: (label, [simulation, ...], model tag). simulation = (fm, fr, order, s, seed, rot)."""
    if name == 'heatmap63':
        return [(f'{c}', [(*c, o, S63, sd, rt) for o in (1, 2) for sd, rt in vc.trials(n)], '')
                for c, n in heatmap_trials().items()]
    if name == 'heatmap8':
        return [(f'{c}', [(*c, o, S8, sd, rt) for o in (1, 2) for sd, rt in vc.trials(n)], '')
                for c, n in heatmap_trials().items()]
    if name in ('corner10', 'corner125'):
        s = {**S63, 'r_dipole': 10 if name == 'corner10' else 12.5}
        return [(f'{c}', [(*c, o, s, sd, rt) for o in (1, 2) for sd, rt in vc.trials(n)], '')
                for c, n in heatmap_trials().items() if c[0] >= 0.95 and c[1] <= 0.5]
    if name == 'npts801':
        s801 = dict(order=2, r_bath=25, r_dipole=5, npts=801)
        return [(f'{(fm, fr)}', [(fm, fr, o, s801, sd, rt) for o in (1, 2) for sd, rt in vc.trials(10)], '')
                for fr in FRACS_GRID for fm in FRACS_GRID]
    if name == 'order3_98more':
        TR = vc.trials(16, start=6)
        return [(f'(0.98, 0) trials {TR[i][0]}-{TR[i + 7][0]}',
                 [(0.98, 0, o, S63, sd, rt) for o in (1, 2, 3) for sd, rt in TR[i:i + 8]], '') for i in (0, 8)]
    if name == 'gcce':
        out = []
        for c in [(0.98, 0), (1, 0), (0, 0), (1, 1)]:
            for rd in (5, 6.3):
                s = dict(order=2, r_bath=25, r_dipole=rd, npts=301, method='gcce')
                out.append((f'{c} rd {rd}', [(*c, o, s, sd, rt) for o in (1, 2, 3) for sd, rt in vc.trials(5)], ''))
        return out
    if name == 'v4':
        # everything the v4 notebook (final r_dipole = 8 Å) needs that is not cached yet
        J = {}
        add = lambda tag, c, s, pairs, orders=(1, 2): J.setdefault((tag, c), []).extend(
            (*c, o, s, sd, rt) for o in orders for sd, rt in pairs)
        P10, N = vc.trials(10), heatmap_trials()
        grid = [(fm, fr) for fr in FRACS_GRID for fm in FRACS_GRID]
        for c in grid:                                         # Step 2a: convergence at the new final settings
            for rd in (10, 12.5):
                add('', c, {**S8, 'r_dipole': rd}, P10)
            add('', c, {**S8, 'r_bath': 20}, P10)
            for n in (501, 801):
                add('', c, {**S8, 'npts': n}, P10)
            for rb in (25, 32):
                add('_sc74', c, {**S8, 'r_bath': rb}, P10)
        for c in [(0.99, 0), (0.995, 0), (1, 0), (0.98, 0)]:   # Step 2b: in-between compositions, r_bath 20
            add('', c, {**S8, 'r_bath': 20}, vc.trials(20))
            add('', c, {**S8, 'r_dipole': 10}, vc.trials(20))
        for c, n in N.items():                                 # Step 4: heat map, room for adaptive trials
            add('', c, S8, vc.trials(min(n + 10, 60)))
        for c in CASES:                                        # Step 3 + 6: key cases, X-ray, fields
            add('', c, S8, vc.trials(80))
            add('_xray', c, S8, P10)
            for tag in ('_B1000', '_B12000'):
                add(tag, c, S8, vc.trials(80))
        for tag in ('_B1000', '_B12000'):                      # Step 6b / 2d: cutoff check at other fields
            for c in [(0, 0), (1, 0), (1, 1)]:
                add(tag, c, {**S8, 'r_dipole': 10}, P10)
        for c in [(0.9, 0), (0.98, 0), (1, 1)]:                # Step 5: spread decomposition
            add('', c, S8, [(k, 0) for k in range(1, 21)] + [(1, k) for k in range(1, 21)])
        return group(J)
    raise SystemExit(f"unknown job {name}")


_MODELS = {}
def model(tag, workers=1, read_only=False):
    vc.L1_MIN = 0.01
    if (tag, workers) not in _MODELS:
        sp = SPECS[tag]
        cache = f'cache/vo_cce_cache_full{tag}.pkl'
        comb = f'cache/vo_cce_cache_combined{tag}.pkl'
        m = vc.Model(cif='data/voacac2.cif', ch=sp['ch'], B=sp['B'], supercell=sp['supercell'], cache=cache, workers=workers)
        if os.path.exists(comb):                               # results merged earlier also count as done
            m.cache.update(pickle.load(open(comb, 'rb')))
        for p in glob.glob(f'cache/parts/{tag or "_main"}__*.pkl') + (glob.glob('cache/parts/[!_]*.pkl') if tag == '' else []):
            m.cache.update(pickle.load(open(p, 'rb')))         # and finished parts
        _MODELS[(tag, workers)] = m
    return _MODELS[(tag, workers)]


def run(name, task, workers):
    label, sims, tag = jobs(name)[task]
    m = model(tag, workers)
    base = set(m.cache)
    part = f'cache/parts/{tag or "_main"}__{name}_{task:03d}.pkl'
    os.makedirs('cache/parts', exist_ok=True)
    def save_part(*a, **k):                         # write only the new results, atomically
        new = {k_: v for k_, v in m.cache.items() if k_ not in base}
        tmp = part + '.tmp'
        with open(tmp, 'wb') as f:
            pickle.dump(new, f)
        os.replace(tmp, part)
    m.save = save_part
    print(f"[{name} task {task}] {label}: {len(sims)} simulations requested, workers={workers}", flush=True)
    t0 = time.time()
    m.stream(sims, log=lambda s: print(s, flush=True))
    m.close()
    print(f"[{name} task {task}] done in {(time.time() - t0)/60:.1f} min", flush=True)


def merge():
    """Per model: full cache (read only) + existing combined + matching parts → combined cache.
    Old part files without a model prefix belong to the main model."""
    parts = sorted(glob.glob('cache/parts/*.pkl'))
    by_tag = {}
    for p in parts:
        b = os.path.basename(p)
        tag = b.split('__')[0] if '__' in b else '_main'
        by_tag.setdefault('' if tag == '_main' else tag, []).append(p)
    for tag in sorted(set(by_tag) | {''}):
        full, comb = f'cache/vo_cce_cache_full{tag}.pkl', f'cache/vo_cce_cache_combined{tag}.pkl'
        d = pickle.load(open(full, 'rb')) if os.path.exists(full) else {}
        n0 = len(d)
        if os.path.exists(comb):
            d.update(pickle.load(open(comb, 'rb')))
        for p in by_tag.get(tag, []):
            d.update(pickle.load(open(p, 'rb')))
        tmp = comb + '.tmp'
        with open(tmp, 'wb') as f:
            pickle.dump(d, f)
        os.replace(tmp, comb)
        print(f"{tag or 'main':8s}: {len(by_tag.get(tag, []))} part files; full {n0} → combined {len(d)} simulations  ({comb})")
    print("full caches untouched.")


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('job'); ap.add_argument('name', nargs='?')
    ap.add_argument('--task', type=int, default=0); ap.add_argument('--workers', type=int, default=1)
    a = ap.parse_args()
    if a.job == 'merge':
        merge()
    elif a.job == 'list':
        J = jobs(a.name)
        todo = []
        for i, (label, sims, tag) in enumerate(J):
            mm = model(tag)
            t = len({mm.key(*s) for s in sims if mm.key(*s) not in mm.cache})
            todo.append(t)
            print(f"task {i:3d}  {label:22s}  {len(sims):4d} sims, {t:4d} not yet cached")
        need = [i for i, t in enumerate(todo) if t]
        print(f"{len(J)} tasks, {len(need)} with work, {sum(todo)} simulations to run")
        if need:
            print(f"→ sbatch --array={','.join(map(str, need))} run_v4.sh {a.name}" if a.name == 'v4'
                  else f"→ sbatch --array={','.join(map(str, need))} run_array.sh {a.name}")
    else:
        run(a.job, a.task, a.workers)
