"""
vo_cce.py — VO(acac)2 Hahn-echo T2 under partial deuteration (PyCCE / CCE).

Fixed conventions for the whole project
---------------------------------------
* Geometry  : X-ray CIF (COD 2010366) with every C–H bond set to `ch` Å (default 1.09 Å;
              X-ray places H too close to C).
* Spins     : electron S = 1/2 on V (51V treated as static); only H/D nuclei carry spin
              (natural 13C was shown to change T2 by < 0.02%).
* Experiment: Hahn echo (one π pulse), field B along lab z.
* T2        : fitted to the ESEEM-free *envelope*  L_env = L(CCE order 2) / L(CCE order 1),
              after removing CCE divergences (+ their neighbours), up to where L_env < 0.01.
* Time grid : t = 0 plus log-spaced points from tmin to tmax.
* Trials    : one trial = one qubit = (seed, rot):
                seed → which methyl/ring sites are D (random, set by the D fractions)
                rot  → random orientation of the crystal relative to B (rot = 0: none)
              Production trials use seed = rot = k, so trial k is the SAME arrangement and
              orientation in every comparison (paired statistics).
* Supercell : ONE fixed size for every run, so a given seed gives the same D arrangement
              no matter what r_bath is (needed for paired convergence tests).
* Reported  : powder-averaged T2 (average curves over trials, then fit once — what an
              ensemble experiment measures) AND the per-qubit T2 distribution.
Units: time in ms inside the code; printed in µs.
"""
import warnings
import os, time, pickle
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pycce as pc
from ase.io import read
from scipy import stats
from scipy.optimize import curve_fit
from scipy.spatial.transform import Rotation


# ============================================================================ fitting / stats
def echo(t, T2, n):
    """Stretched exponential echo decay."""
    return np.exp(-(t / T2) ** n)


# A fit is only accepted if at least this many kept points lie inside the decay (fitted curve between
# 0.9 and 0.1). Otherwise the fit has nothing to constrain T2 (e.g. when masking removes the decay).
MIN_DECAY_PTS = 10
REJECTED = []          # (points in decay, would-be T2) of every rejected fit


def fit_env(t, L, floor=0.01):
    """Fit exp(-(t/T2)^n) to a decay envelope.
    1. remove CCE divergences (nan / inf / > 1) AND their immediate neighbours
    2. keep points up to the first one below `floor` after the curve passes 1/e
    Returns (T2, n, number of points removed inside the fit window)."""
    bad = ~np.isfinite(L) | (L > 1 + 1e-6)
    nb = bad.copy()
    nb[1:] |= bad[:-1]
    nb[:-1] |= bad[1:]
    tt, LL = t[~nb], L[~nb]
    if len(tt) < 5:
        return np.nan, np.nan, int(nb.sum())
    past = np.argmax(LL < np.exp(-1))
    below = np.where(LL[past:] < floor)[0]
    guess = tt[past] if past > 0 else tt[len(tt) // 2]      # starting guess, taken BEFORE the window is cut
    cut = past + below[0] if below.size else len(tt)
    tt, LL = tt[:cut], LL[:cut]
    removed = int((nb & (t <= tt[-1])).sum()) if len(tt) else int(nb.sum())
    if cut < 5:
        return np.nan, np.nan, removed
    try:
        T2, n = curve_fit(echo, tt, LL, p0=[guess, 2], bounds=([0, 0.5], [np.inf, 5]))[0]
    except (RuntimeError, ValueError):
        return np.nan, np.nan, removed
    f = echo(tt, T2, n)
    k = int(((f < 0.9) & (f > 0.1)).sum())                   # kept points inside the decay itself
    if k < MIN_DECAY_PTS:                                     # counted, not printed (ensemble reports the count)
        REJECTED.append((k, T2))
        return np.nan, np.nan, removed
    return T2, n, removed


# Envelope validity: L_env = L(order 2) / L(order 1) is only meaningful where the ESEEM-only signal
# L(order 1) is not ~0. Where L1 < L1_MIN the ratio is 0/0 (numerical noise), so those points are
# masked (set to nan) and ignored by the fit. Set vc.L1_MIN = 0 to reproduce the old behaviour.
L1_MIN = 0.01

# Set ALLOW_COMPUTE = False to forbid new simulations: any uncached run raises MissingSim instead of computing
# (for running the notebook locally from the cluster cache).
ALLOW_COMPUTE = True


class MissingSim(RuntimeError):
    pass


def envelope(L2, L1):
    """ESEEM-free decay envelope L2/L1, with points where L1 < L1_MIN masked as nan."""
    L1 = np.asarray(L1, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        e = np.asarray(L2, float) / L1
    return np.where(L1 >= L1_MIN, e, np.nan) if L1_MIN > 0 else e


def pct(new, old):
    return (new - old) / old * 100


def tost(d, margin=0.05):
    """Paired equivalence test on log-ratios d.  p < 0.05 → |ratio − 1| < margin."""
    lo = stats.ttest_1samp(d, np.log(1 - margin), alternative='greater').pvalue
    hi = stats.ttest_1samp(d, np.log(1 + margin), alternative='less').pvalue
    return max(lo, hi)


def lab(f):
    return f"{f*100:g}%"          # 0.995 → 99.5% (not rounded to 100%)


# ============================================================================ model
class Model:
    def __init__(self, cif='voacac2.cif', ch=1.09, B=3000.0, tmin_ms=5e-5, tmax_ms=0.3,
                 supercell=60.0, cache='vo_cce_cache.pkl', workers=1):
        self.ch, self.B, self.tmin, self.tmax, self.supercell = ch, B, tmin_ms, tmax_ms, supercell
        self.cif = cif
        self.cache_file = cache
        self.cache = pickle.load(open(cache, 'rb')) if (cache and os.path.exists(cache)) else {}
        self.workers, self._pool = workers, None
        self._unsaved = 0
        self.records = {}                     # per-trial results, for CSV export

        atoms = read(cif)
        sym = np.array(atoms.get_chemical_symbols())
        D = atoms.get_all_distances(mic=True)
        Hi, Ci = np.where(sym == 'H')[0], np.where(sym == 'C')[0]
        self.formula = atoms.get_chemical_formula()

        # Label each H: methyl ('Hm') if its carbon carries 3 H, otherwise ring CH ('Hr')
        bonded_C = {h: Ci[np.argmin(D[h, Ci])] for h in Hi}
        labels = {h: ('Hm' if (D[bonded_C[h], Hi] < 1.3).sum() == 3 else 'Hr') for h in Hi}
        self.n_methyl = sum(v == 'Hm' for v in labels.values())
        self.n_ring = sum(v == 'Hr' for v in labels.values())

        # Normalize C–H bond lengths (direction kept from X-ray)
        self.ch_xray = np.array([D[bonded_C[h], h] for h in Hi])
        if ch is not None:
            for h in Hi:
                c = bonded_C[h]
                vec = atoms.get_distance(c, h, mic=True, vector=True)
                atoms.positions[h] = atoms.positions[c] + vec / np.linalg.norm(vec) * ch
        frac = atoms.get_scaled_positions()

        # Bath cell: only H sites, split into methyl / ring so each gets its own isotope mix
        self.cell = pc.BathCell(cell=atoms.cell.array.T)
        for h in Hi:
            self.cell.add_atoms((labels[h], frac[h]), type='cell')
        self.v_pos = self.cell.to_cartesian(frac[sym == 'V'][0])
        dV = np.array([np.linalg.norm(atoms.get_distance(np.where(sym == 'V')[0][0], h, mic=True,
                                                         vector=True)) for h in Hi])
        self.nearest_H = np.sort(dV)[:6]

    # ------------------------------------------------------------ bookkeeping
    def save(self, force=False):
        if self.cache_file and (force or self._unsaved >= 25):
            tmp = self.cache_file + '.tmp'
            with open(tmp, 'wb') as f:
                pickle.dump(self.cache, f)
            os.replace(tmp, self.cache_file)      # atomic: the old file is never half-written
            self._unsaved = 0

    def info(self):
        print(f"formula {self.formula} | per cell: methyl H {self.n_methyl}, ring H {self.n_ring}")
        print(f"C–H in CIF (X-ray): {self.ch_xray.min():.2f}–{self.ch_xray.max():.2f} Å  →  set to {self.ch} Å")
        print(f"6 nearest H to V (Å): {np.round(self.nearest_H, 2)}")
        print(f"V at {np.round(self.v_pos, 3)} Å | B = {self.B} G | supercell {self.supercell} Å | "
              f"t = 0, {self.tmin*1e3:.2f}–{self.tmax*1e3:.0f} µs (log) | cache: {len(self.cache)} runs")

    def tgrid(self, npts):
        return np.concatenate([[0], np.geomspace(self.tmin, self.tmax, npts - 1)])

    # ------------------------------------------------------------ one simulation (cached)
    def key(self, fm, fr, order, s, seed=1, rot=0):
        k = (self.ch, self.B, self.tmin, self.tmax, self.supercell, fm, fr, order,
             seed, rot, s['r_bath'], s['r_dipole'], s['npts'])
        method = s.get('method', 'cce')
        return k if method == 'cce' else k + (method,)      # plain-CCE keys unchanged (old cache stays valid)

    def compute(self, fm, fr, order, s, seed=1, rot=0):
        """Run one CCE simulation (no cache). Used directly by parallel workers."""
        assert 2 * s['r_bath'] + 5 <= self.supercell, "supercell too small for this r_bath"
        c = self.cell
        c.isotopes['Hm'] = {'1H': 1 - fm, '2H': fm}
        c.isotopes['Hr'] = {'1H': 1 - fr, '2H': fr}
        bath = c.gen_supercell(self.supercell, seed=seed)           # fixed size → fixed arrangement
        if rot:
            R = Rotation.random(random_state=rot).as_matrix()
            bath['xyz'] = (bath['xyz'] - self.v_pos) @ R.T + self.v_pos
        calc = pc.Simulator(spin=0.5, position=self.v_pos, alpha=[0, 1], beta=[1, 0],
                            bath=bath, r_bath=s['r_bath'], r_dipole=s['r_dipole'],
                            order=order, magnetic_field=[0, 0, self.B], pulses=1)
        return np.abs(calc.compute(self.tgrid(s['npts']), method=s.get('method', 'cce')))   # 'cce' or 'gcce'

    def sim(self, fm, fr, order, s, seed=1, rot=0):
        """|L(t)| for methyl-D fraction fm, ring-D fraction fr, CCE order, settings s,
        D arrangement `seed`, crystal orientation `rot` (0 = unrotated). Cached."""
        k = self.key(fm, fr, order, s, seed, rot)
        if k not in self.cache:
            if not ALLOW_COMPUTE:
                raise MissingSim(f"not cached: cell ({fm}, {fr}) order {order} {s} trial ({seed}, {rot}) — run the notebook on the cluster (run_nb.sh)")
            self.cache[k] = self.compute(fm, fr, order, s, seed, rot)
            self._unsaved += 1
            self.save()
        return self.cache[k]

    # ------------------------------------------------------------ parallel execution
    def pool(self):
        if self._pool is None and self.workers > 1:
            for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                      'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
                os.environ[v] = '1'                      # one thread per worker (no oversubscription)
            self._pool = ProcessPoolExecutor(
                max_workers=self.workers, mp_context=mp.get_context('spawn'),   # same as macOS default
                initializer=_worker_init,
                initargs=(self.cif, self.ch, self.B, self.tmin, self.tmax, self.supercell))
        return self._pool

    def prefetch(self, jobs):
        """jobs = list of (fm, fr, order, s, seed, rot). Computes every uncached job, in parallel
        when workers > 1, and stores results in the cache. Results are identical to serial runs."""
        todo, seen = [], set()
        for j in jobs:
            k = self.key(*j)
            if k not in self.cache and k not in seen:
                seen.add(k); todo.append(j)
        if not todo:
            return
        if not ALLOW_COMPUTE:
            j = todo[0]
            raise MissingSim(f"{len(todo)} simulations not cached, e.g. cell ({j[0]}, {j[1]}) order {j[2]} {j[3]} "
                             f"trial ({j[4]}, {j[5]}) — run the notebook on the cluster (run_nb.sh)")
        if self.workers <= 1 or len(todo) == 1:
            for j in todo:
                self.sim(*j)
            return
        for j, L in zip(todo, self.pool().map(_worker_compute, todo)):
            self.cache[self.key(*j)] = L
            self._unsaved += 1
        self.save()

    def stream(self, jobs, log=print, save_every_s=600):
        """Like prefetch, but one shared queue: each job starts as soon as a worker is free (no waiting for
        a batch). Every finished job goes into the cache at once; the cache is written to disk every
        `save_every_s` seconds and on exit (including Interrupt)."""
        from concurrent.futures import as_completed
        todo, seen = [], set()
        for j in jobs:
            k = self.key(*j)
            if k not in self.cache and k not in seen:
                seen.add(k); todo.append(j)
        if not todo:
            log("   stream: everything already cached"); return
        if not ALLOW_COMPUTE:
            raise MissingSim(f"{len(todo)} simulations not cached — run the notebook on the cluster (run_nb.sh)")
        log(f"   stream: {len(todo)} simulations queued on {self.workers} workers")
        ex = self.pool()
        futs = {ex.submit(_worker_compute, j): j for j in todo}
        t0 = last = time.time(); done = 0
        try:
            for f in as_completed(futs):
                j = futs[f]
                self.cache[self.key(*j)] = f.result(); self._unsaved += 1; done += 1
                log(f"   {done}/{len(todo)} done: cell ({j[0]}, {j[1]}) {j[3].get('method', 'cce')} order {j[2]} r_dipole {j[3]['r_dipole']} "
                    f"trial {j[4]}  [{(time.time() - t0)/60:.0f} min]")
                if time.time() - last > save_every_s:
                    self.save(force=True); last = time.time()
        finally:
            for f in futs:
                f.cancel()
            self.save(force=True)

    def close(self):
        if self._pool is not None:
            self._pool.shutdown(); self._pool = None

    # ------------------------------------------------------------ an ensemble of trials
    def ensemble(self, fm, fr, s, pairs, order_hi=2, n_boot=200, record=None):
        """pairs = list of (seed, rot).  Returns per-trial and powder-averaged envelope T2.
        order_hi = CCE order of the numerator (2 normally, 3 for the order check)."""
        t = self.tgrid(s['npts'])
        self.prefetch([(fm, fr, o, s, sd, rt) for o in (order_hi, 1) for sd, rt in pairs])
        Lh = np.array([self.sim(fm, fr, order_hi, s, sd, rt) for sd, rt in pairs])
        L1 = np.array([self.sim(fm, fr, 1, s, sd, rt) for sd, rt in pairs])
        n0 = len(REJECTED)
        fits = [fit_env(t, envelope(a, b)) for a, b in zip(Lh, L1)]
        n_rej = len(REJECTED) - n0                           # per-trial fits rejected (too few decay points)
        per = np.array([f[0] for f in fits])
        per_n = np.array([f[1] for f in fits])
        per_rm = np.array([f[2] for f in fits])
        env = envelope(Lh.mean(0), L1.mean(0))
        T2, n, rm = fit_env(t, env)
        sem = np.nan
        if n_boot and len(pairs) > 2:
            rng = np.random.default_rng(0)
            boots = [fit_env(t, envelope(Lh[i].mean(0), L1[i].mean(0)))[0]
                     for i in (rng.integers(0, len(pairs), len(pairs)) for _ in range(n_boot))]
            sem = np.nanstd(boots) / T2 * 100
        if record is not None:
            for (sd, rt), a, b, c in zip(pairs, per, per_n, per_rm):
                self.records[(record, fm, fr, sd, rt, tuple(sorted(s.items())))] = dict(
                    label=record, methyl_D=fm, ring_D=fr, seed=sd, rot=rt, **s,
                    T2_us=a * 1e3, n=b, removed_pts=c)
        tail = env[np.isfinite(env)][-1] if np.isfinite(env).any() else np.nan
        masked = float(np.mean(L1.mean(0) < L1_MIN)) if L1_MIN > 0 else 0.0   # fraction of time points masked
        return dict(T2=T2, n=n, removed=rm, sem=sem, per=per, per_n=per_n, per_rm=per_rm,
                    t=t, env=env, raw=Lh.mean(0), N=len(pairs), decayed=bool(tail < 0.05),
                    masked=masked, rejected=n_rej)


# ---- parallel workers: each process builds its own Model once (no cache), then computes jobs
_WM = None


def _worker_init(cif, ch, B, tmin, tmax, supercell):
    global _WM
    import warnings; warnings.filterwarnings('ignore')
    _WM = Model(cif=cif, ch=ch, B=B, tmin_ms=tmin, tmax_ms=tmax, supercell=supercell, cache=None)


def _worker_compute(job):
    return _WM.compute(*job)


def trials(N, start=1):
    """Production trials: trial k = (seed k, rotation k)."""
    return [(k, k) for k in range(start, start + N)]


# ============================================================================ convergence
def converge_param(m, name, values, cells, base, pairs, tol=5.0, need=2):
    """Increase one setting along `values`. Converged at v when the next `need` increases
    change the powder-averaged T2 by < tol % in EVERY cell. Returns (value, table)."""
    print(f"\n--- {name}: {values}  (others {({k: v for k, v in base.items() if k != name})}, "
          f"{len(pairs)} trials, {len(cells)} cells) ---")
    rows, prev, streak, chosen = [], None, 0, None
    for v in values:
        s = {**base, name: v}
        m.prefetch([(fm, fr, o, s, sd, rt) for fm, fr in cells for o in (2, 1) for sd, rt in pairs])
        t0 = time.time()
        T2 = {c: m.ensemble(*c, s, pairs, n_boot=0)['T2'] for c in cells}
        if prev is None:
            worst = np.nan
            ok = False
        else:
            d = np.array([pct(T2[c], prev[c]) for c in cells])
            worst = np.nanmax(np.abs(d)) if np.all(np.isfinite(d)) else np.inf
            ok = worst < tol
            streak = streak + 1 if ok else 0
        wc = max(cells, key=lambda c: abs(pct(T2[c], prev[c]))) if prev else None
        rows.append({name: v, 'worst |ΔT2| %': worst,
                     'worst cell (methyl, ring)': f"({lab(wc[0])}, {lab(wc[1])})" if wc else '',
                     'ok': '**' if ok else '', 'time s': round(time.time() - t0)})
        print(f"   {name} = {v}: worst |ΔT2| = {worst:.2f}%  {'**' if ok else ''}  "
              f"({time.time() - t0:.0f} s)")
        prev = T2
        if streak >= need:
            chosen = rows[-need - 1][name]
            break
    m.save(force=True)
    if chosen is None:
        chosen = values[-1]
        print(f"   ⚠️ NOT converged within {values} → using {chosen}; EXTEND THE LIST")
    else:
        print(f"   → converged: {name} = {chosen}")
    return chosen, pd.DataFrame(rows).set_index(name)


def converge_all(m, cells, start, lists, pairs, tol=5.0, need=2, max_passes=4):
    """Sweep each setting in turn, then repeat all sweeps at the updated values until a full
    pass changes nothing (self-consistency). Values only ever increase."""
    S = dict(start)
    history = []
    for p in range(1, max_passes + 1):
        print(f"\n================ convergence pass {p}  (start {S}) ================")
        changed = False
        for name, values in lists.items():
            v, df = converge_param(m, name, values, cells, S, pairs, tol, need)
            history.append((p, name, df))
            if v > S[name]:
                S[name], changed = v, True
        if not changed:
            print(f"\n✅ self-consistent after pass {p}: {S}")
            return S, history
    print(f"\n⚠️ not self-consistent after {max_passes} passes: {S}")
    return S, history


def order_check(m, cells, s, pairs, tol=5.0):
    """CCE order 2 vs 3 (plain CCE, divergences + neighbours removed per trial before averaging)."""
    rows = []
    for c in cells:
        t0 = time.time()
        r2 = m.ensemble(*c, s, pairs, order_hi=2, n_boot=0)
        r3 = m.ensemble(*c, s, pairs, order_hi=3, n_boot=0)
        win = int((r3['t'] <= 2.5 * r2['T2']).sum()) * len(pairs)        # points in decay windows
        rows.append({'cell (methyl, ring)': f"({lab(c[0])}, {lab(c[1])})",
                     'order 2 T2 (µs)': r2['T2'] * 1e3, 'order 3 T2 (µs)': r3['T2'] * 1e3,
                     'Δ %': pct(r3['T2'], r2['T2']),
                     'removed pts (order 3, all trials)': int(r3['per_rm'].sum()),
                     'removed % of window': 100 * r3['per_rm'].sum() / max(win, 1),
                     'ok': '**' if abs(pct(r3['T2'], r2['T2'])) < tol else '⚠️'})
        m.save(force=True)
        print(f"   order check {rows[-1]['cell (methyl, ring)']}: Δ = {rows[-1]['Δ %']:+.2f}%  "
              f"({time.time() - t0:.0f} s)")
    return pd.DataFrame(rows).set_index('cell (methyl, ring)')


# ============================================================================ adaptive trials
def adaptive(m, cell, s, target_sem, p10_tol=5.0, batch=10, n_min=10, n_max=100, record=None):
    """Add trials in batches until the bootstrap SEM of the powder T2 < target_sem % AND the
    10th-percentile per-qubit T2 changes by < p10_tol % between the last two batches."""
    N, prev_p10 = n_min, None
    while True:
        r = m.ensemble(*cell, s, trials(N), record=record)
        p10 = np.nanpercentile(r['per'], 10)
        p10_ok = prev_p10 is not None and abs(pct(p10, prev_p10)) < p10_tol
        done = r['sem'] < target_sem and p10_ok
        if done or N >= n_max:
            r['trials_converged'] = done          # False → hit n_max before meeting the targets
            return r
        prev_p10, N = p10, N + batch


def summarize(r):
    per = r['per'][np.isfinite(r['per'])] * 1e3
    return {'powder T2 (µs)': r['T2'] * 1e3, 'SEM %': r['sem'], 'n': r['n'], 'trials': r['N'],
            'mean (µs)': per.mean(), 'SD (µs)': per.std(ddof=1), 'CV %': per.std(ddof=1) / per.mean() * 100,
            'median': np.median(per), 'p10 (worst 10%)': np.percentile(per, 10),
            'p90': np.percentile(per, 90), 'min': per.min(), 'max': per.max(),
            'skew': stats.skew(per), 'decayed in window': r['decayed'],
            'trial targets met': r.get('trials_converged', np.nan)}


# ============================================================================ production
CASES = {'all ¹H': (0, 0), 'ring D only': (0, 1), 'methyl D only': (1, 0), 'all D': (1, 1)}


def key_cases(m, s, target_sem=2.0, n_min=20, batch=10, n_max=150, comparisons=(('ring D only', 'all ¹H'),
              ('methyl D only', 'all D'), ('all D', 'all ¹H')), margin=0.05):
    R = {}
    for c, cell in CASES.items():
        t0 = time.time()
        R[c] = adaptive(m, cell, s, target_sem, batch=batch, n_min=n_min, n_max=n_max, record='key')
        m.save(force=True)
        nmax = '' if R[c]['trials_converged'] else '  ⚠️ hit n_max'
        rej = f"  ({R[c]['rejected']} single-qubit fits rejected: too few decay points)" if R[c]['rejected'] else ''
        print(f"   {c}: {R[c]['N']} trials, SEM {R[c]['sem']:.2f}%{nmax}{rej} ({time.time() - t0:.0f} s)")
    # paired statistics on a common set of trials
    Nc = min(R[c]['N'] for c in CASES)
    rows = []
    for a, b in comparisons:
        d = np.log(R[a]['per'][:Nc] / R[b]['per'][:Nc])
        d = d[np.isfinite(d)]
        ci = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=stats.sem(d))
        rows.append({'comparison': f'{a} / {b}', 'paired trials': len(d),
                     'mean ratio': np.exp(d.mean()),
                     '95% CI': f"{np.exp(ci[0]):.3f}–{np.exp(ci[1]):.3f}",
                     'paired t p': stats.ttest_1samp(d, 0).pvalue,
                     f'TOST p (±{margin:.0%})': tost(d, margin)})
    tab = pd.DataFrame({c: summarize(R[c]) for c in CASES}).T
    return R, tab, pd.DataFrame(rows).set_index('comparison')


def heatmap_data(m, fracs, s, target_sem=5.0, p10_tol=5.0, n_min=10, batch=10, n_max=80):
    n = len(fracs)
    out = {k: np.full((n, n), np.nan) for k in ['T2', 'sem', 'p10', 'cv', 'N', 'met']}
    R = {}
    t0 = time.time()
    for i, fr in enumerate(fracs):
        for j, fm in enumerate(fracs):
            r = adaptive(m, (fm, fr), s, target_sem, p10_tol, batch=batch, n_min=n_min, n_max=n_max,
                         record='heatmap')
            R[(fm, fr)] = r
            per = r['per'][np.isfinite(r['per'])]
            out['T2'][i, j], out['sem'][i, j], out['N'][i, j] = r['T2'], r['sem'], r['N']
            out['p10'][i, j] = np.percentile(per, 10)
            out['cv'][i, j] = per.std(ddof=1) / per.mean() * 100
            out['met'][i, j] = r['trials_converged']
        m.save(force=True)
        print(f"   heat map: ring {lab(fr)} row done ({time.time() - t0:.0f} s)")
    return out, R


def savefig(fig, path):
    """Save a figure as both PDF (vector, for the poster) and PNG (300 dpi). `path` has no extension."""
    if path:
        os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
        fig.savefig(path + '.pdf', bbox_inches='tight')
        fig.savefig(path + '.png', dpi=300, bbox_inches='tight')


def plot_heatmaps(fracs, H, title='', save=None):
    n = len(fracs)
    lo, hi = np.log(H['T2'][0, 0]), np.log(H['T2'][-1, -1])
    share = (np.log(H['T2']) - lo) / (hi - lo)
    share10 = (np.log(H['p10']) - lo) / (hi - lo)       # same color scale as panel A
    fig, axes = plt.subplots(1, 3, figsize=(19, 5.6))
    panels = [(share, 'coolwarm', 0, 1, 'A. powder-averaged T₂ (µs)', H['T2'] * 1e3, H['sem'], 'share of full gain'),
              (share10, 'coolwarm', 0, 1, 'B. worst-10% qubit T₂ (µs)', H['p10'] * 1e3, None, 'share of full gain'),
              (H['cv'], 'viridis', 0, np.nanmax(H['cv']), 'C. qubit-to-qubit spread (CV %)', H['cv'], None, 'CV %')]
    ticks = [lab(f) for f in fracs]
    for ax, (Z, cmap, vmin, vmax, ttl, txt, err, cbl) in zip(axes, panels):
        im = ax.pcolormesh(np.arange(n + 1), np.arange(n + 1), Z, cmap=cmap, vmin=vmin, vmax=vmax)
        for i in range(n):
            for j in range(n):
                s_ = f"{txt[i, j]:.0f}" + (f"\n±{err[i, j]:.0f}%" if err is not None else "")
                ax.text(j + .5, i + .5, s_, ha='center', va='center', fontsize=8)
        ax.set_xticks(np.arange(n) + .5); ax.set_xticklabels(ticks)
        ax.set_yticks(np.arange(n) + .5); ax.set_yticklabels(ticks)
        ax.set_xlabel('methyl H deuterated'); ax.set_ylabel('ring H deuterated'); ax.set_title(ttl)
        fig.colorbar(im, ax=ax, label=cbl)
    fig.suptitle(title); plt.tight_layout(); savefig(fig, save); plt.show()
    return share, share10


def plot_envelopes(R, cases=('all ¹H', 'all D'), save=None):
    fig, axes = plt.subplots(1, len(cases), figsize=(5.8 * len(cases), 4.2))
    for ax, c in zip(np.atleast_1d(axes), cases):
        r = R[c]
        tu = r['t'] * 1e3
        ax.plot(tu, r['raw'], color='0.75', lw=0.8, label='powder-avg echo (with ESEEM)')
        ax.plot(tu, r['env'], 'k', label='decay envelope')
        ax.plot(tu, echo(r['t'], r['T2'], r['n']), 'r--',
                label=f"fit: T₂ = {r['T2']*1e3:.1f} µs, n = {r['n']:.2f}")
        ax.axhline(np.exp(-1), color='gray', ls=':')
        ax.set_xlim(0, 3 * r['T2'] * 1e3); ax.set_ylim(0, 1.05)
        ax.set_title(c); ax.set_xlabel('2τ (µs)'); ax.set_ylabel('|L|'); ax.legend(fontsize=8)
    plt.tight_layout(); savefig(fig, save); plt.show()


def plot_violins(groups, title='Per-qubit T₂ distributions', save=None):
    names = list(groups)
    data = [groups[k][np.isfinite(groups[k])] * 1e3 for k in names]
    fig, ax = plt.subplots(figsize=(max(6, 1.4 * len(names)), 4.5))
    ax.violinplot(data, showmedians=True)
    for i, d in enumerate(data, 1):
        ax.scatter(np.full(len(d), i) + np.random.default_rng(i).uniform(-.08, .08, len(d)), d, s=6, color='k', alpha=.4)
        ax.scatter(i, np.percentile(d, 10), marker='_', s=300, color='r')
    ax.set_xticks(range(1, len(names) + 1)); ax.set_xticklabels(names, rotation=20)
    ax.set_yscale('log'); ax.set_ylabel('per-qubit T₂ (µs)  (red = worst 10%)'); ax.set_title(title)
    plt.tight_layout(); savefig(fig, save); plt.show()


def spread_decomposition(m, cells, s, N):
    """Separate qubit-to-qubit spread into D-arrangement vs orientation contributions."""
    rows = []
    for c in cells:
        both = m.ensemble(*c, s, trials(N), n_boot=0)['per']
        arr = m.ensemble(*c, s, [(k, 0) for k in range(1, N + 1)], n_boot=0)['per']   # orientation fixed
        ori = m.ensemble(*c, s, [(1, k) for k in range(1, N + 1)], n_boot=0)['per']   # arrangement fixed
        cv = lambda x: np.nanstd(x, ddof=1) / np.nanmean(x) * 100
        rows.append({'cell (methyl, ring)': f"({lab(c[0])}, {lab(c[1])})", 'CV both %': cv(both),
                     'CV arrangement only %': cv(arr), 'CV orientation only %': cv(ori)})
        m.save(force=True)
    return pd.DataFrame(rows).set_index('cell (methyl, ring)')


def export_records(m, path):
    df = pd.DataFrame(list(m.records.values()))
    df.to_csv(path, index=False)
    return df
