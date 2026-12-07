"""
vo_qec.py — Stage 6: what the simulated T2 values mean for surface-code error correction.

Chain:  per-qubit T2, n (from vo_cce)  →  error probability per QEC cycle  →  Stim surface-code circuit
        →  PyMatching decoding (via sinter)  →  logical error rate  →  code distance / qubit overhead.

Noise model (T2-limited, perfect gates): every QEC round, each data qubit suffers an idle error with
probability p (its own, from its T2), and each stabilizer measurement flips with the ancilla's p.
Two error types:  'z'     = pure dephasing (Z errors only)   — the physics of a T2 (Hahn echo) process
                  'depol' = depolarizing (X, Y, Z equally)  — the standard benchmark noise model
Memory experiment: rotated surface code, memory_x (the logical X observable is flipped by Z errors), d rounds.
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import stim
import sinter
from scipy.optimize import curve_fit

PLACE = 0.0123                     # placeholder probability, replaced per qubit after generation


# ============================================================================ T2 → error per cycle
def p_err(tau_us, T2_us, n=None, mapping='linear'):
    """Error probability per QEC cycle of length tau.
    linear:    p = tau / T2                              (first-order decay rate; conservative)
    stretched: p = ½ [1 − exp(−(tau/T2)^n)]               (Hahn-echo curve over one cycle; optimistic)"""
    x = np.asarray(tau_us, float) / np.asarray(T2_us, float)
    if mapping == 'linear':
        return x
    if mapping == 'stretched':
        return 0.5 * (1 - np.exp(-x ** np.asarray(n, float)))
    raise ValueError(mapping)


def T2_required(tau_us, p, n=2.6, mapping='linear'):
    """T2 that gives error p per cycle of length tau (inverse of p_err)."""
    if mapping == 'linear':
        return tau_us / p
    return tau_us / (-np.log(1 - 2 * p)) ** (1 / n)


# ============================================================================ circuits
def _rebuild(circ, p_of, idle_gate):
    out = stim.Circuit()
    for inst in circ:
        if isinstance(inst, stim.CircuitRepeatBlock):
            out.append(stim.CircuitRepeatBlock(inst.repeat_count, _rebuild(inst.body_copy(), p_of, idle_gate)))
            continue
        name, args = inst.name, inst.gate_args_copy()
        if name in ('DEPOLARIZE1', 'X_ERROR', 'Z_ERROR') and args and abs(args[0] - PLACE) < 1e-12:
            gate = idle_gate if name == 'DEPOLARIZE1' else name      # idle noise vs measurement flip
            groups = {}
            for t in inst.targets_copy():
                groups.setdefault(float(p_of[t.value]), []).append(t.value)
            for p, qs in groups.items():
                if p > 0:
                    out.append(gate, qs, min(p, 0.5 if gate != 'DEPOLARIZE1' else 0.75))
        else:
            out.append(inst)
    return out


def surface_circuit(d, p, noise='z', rounds=None):
    """Rotated surface-code memory_x circuit, distance d, `rounds` rounds (default d).
    p = one number (every qubit the same) or an array with one value per qubit (len ≥ number of qubits;
    use n_qubits(d)). Data qubits: idle error p_i each round; ancillas: measurement flip with p_i."""
    base = stim.Circuit.generated('surface_code:rotated_memory_x', distance=d, rounds=rounds or d,
                                  before_round_data_depolarization=PLACE, before_measure_flip_probability=PLACE)
    nq = base.num_qubits
    p_of = np.full(nq, float(p)) if np.ndim(p) == 0 else np.asarray(p, float)
    if len(p_of) < nq:
        raise ValueError(f"need {nq} per-qubit values (indices), got {len(p_of)}")
    return _rebuild(base, p_of, 'Z_ERROR' if noise == 'z' else 'DEPOLARIZE1')


def used_qubits(d):
    """Indices of the qubits a distance-d circuit actually uses (2d²−1 of them)."""
    c = stim.Circuit.generated('surface_code:rotated_memory_x', distance=d, rounds=1)
    return np.array(sorted(c.get_final_qubit_coordinates().keys()))


def n_qubits(d):
    return stim.Circuit.generated('surface_code:rotated_memory_x', distance=d, rounds=1).num_qubits


def overhead(d):
    return 2 * d * d - 1            # d² data + d² − 1 ancilla qubits (rotated surface code)


# ============================================================================ running (sinter, cached)
def run(tasks, workers=8, max_shots=1_000_000, max_errors=500, resume='cache/qec_stats.csv', progress=False):
    """tasks = list of (circuit, metadata dict). Returns a DataFrame with shots, errors, p_L (per d-round block)
    and p_L per round. Results are appended to `resume` and reused on reruns (no recomputation)."""
    if resume:
        os.makedirs(os.path.dirname(resume) or '.', exist_ok=True)
    print(f"   sinter: {len(tasks)} circuits (already-finished ones are read from {resume})", flush=True)
    st = sinter.collect(num_workers=workers, decoders=['pymatching'], max_shots=max_shots, max_errors=max_errors,
                        tasks=[sinter.Task(circuit=c, json_metadata=md) for c, md in tasks],
                        save_resume_filepath=resume, print_progress=progress)
    rows = []
    for s in st:
        P = s.errors / s.shots if s.shots else np.nan
        r = s.json_metadata.get('rounds', s.json_metadata['d'])
        rows.append({**s.json_metadata, 'shots': s.shots, 'errors': s.errors, 'P_block': P,
                     'p_L': 1 - (1 - P) ** (1 / r) if P < 1 else np.nan})
    return pd.DataFrame(rows)


def calibrate(noise, ds, ps, **kw):
    tasks = [(surface_circuit(d, p, noise), dict(kind='cal', noise=noise, d=d, p=float(p))) for d in ds for p in ps]
    df = run(tasks, **kw)
    return df[(df.kind == 'cal') & (df.noise == noise)].sort_values(['d', 'p']).reset_index(drop=True)


# ============================================================================ scaling fit and overhead
def _model(X, logA, logpth):
    p, d = X
    return logA + (d + 1) / 2 * (np.log(p) - logpth)


def fit_scaling(df, min_errors=20, max_P=0.15):
    """Fit P_block = A · (p / p_th)^((d+1)/2) to the sub-threshold calibration points
    (P_block = logical error of a d-round memory experiment; the standard threshold ansatz)."""
    ok = (df.errors >= min_errors) & (df.P_block < max_P) & (df.P_block > 0)
    X = (df.p[ok].values, df.d[ok].values.astype(float))
    (logA, logpth), cov = curve_fit(_model, X, np.log(df.P_block[ok].values), p0=[np.log(0.1), np.log(0.03)])
    resid = np.log(df.P_block[ok].values) - _model(X, logA, logpth)
    return dict(A=np.exp(logA), p_th=np.exp(logpth), p_th_err=np.exp(logpth) * np.sqrt(cov[1, 1]),
                n_points=int(ok.sum()), rms_log10_resid=float(np.sqrt(np.mean(resid ** 2)) / np.log(10)))


def crossing(df):
    """Threshold from where the largest-d block-error curve crosses the smallest-d curve (log interpolation)."""
    ds = sorted(df.d.unique()); a, b = df[df.d == ds[0]], df[df.d == ds[-1]]
    ps = np.intersect1d(a.p[a.errors > 0], b.p[b.errors > 0])
    r = np.log(b.set_index('p').P_block[ps].values) - np.log(a.set_index('p').P_block[ps].values)
    k = np.where(np.diff(np.sign(r)) > 0)[0]
    if not len(k):
        return np.nan
    k = k[0]
    return float(np.exp(np.interp(0, r[k:k + 2], np.log(ps[k:k + 2]))))


def pL_round(p, d, fit):
    """Logical error per round from the fitted block law: A (p/p_th)^((d+1)/2) / d."""
    return fit['A'] * (np.asarray(p, float) / fit['p_th']) ** ((d + 1) / 2) / d


def d_needed(p, fit, target=1e-6, d_max=101):
    """Smallest odd d whose logical error per round ≤ target. inf if p ≥ p_th or d > d_max."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.inf)
    for d in range(d_max, 2, -2):                     # largest → smallest: the last d that works wins
        ok = (p < fit['p_th']) & (pL_round(p, d, fit) <= target)
        out = np.where(ok, d, out)
    return out


def qubits_needed(p, fit, target=1e-6):
    d = d_needed(p, fit, target)
    return np.where(np.isfinite(d), 2 * d ** 2 - 1, np.inf)


# ============================================================================ data
def load_per_qubit(path, r_bath=25, r_dipole=8, npts=301, label='heatmap'):
    """Per-qubit T2 (µs) and stretch n for every composition of the heat map at the final settings."""
    df = pd.read_csv(path)
    df = df[(df.label == label) & (df.r_bath == r_bath) & (df.r_dipole == r_dipole) & (df.npts == npts)]
    bad = df.T2_us.isna() | df.n.isna()
    if bad.any():
        print(f"dropped {int(bad.sum())} qubits whose fit was rejected (nan)")
    return df[~bad].reset_index(drop=True)


def per_cell(df):
    return {(fm, fr): g for (fm, fr), g in df.groupby(['methyl_D', 'ring_D'])}


# ============================================================================ plots
def savefig(fig, path):
    if path:
        os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
        fig.savefig(path + '.pdf', bbox_inches='tight'); fig.savefig(path + '.png', dpi=300, bbox_inches='tight')


def lab(f):
    return f"{f*100:g}%"


def plot_calibration(cal, fits, save=None):
    fig, axes = plt.subplots(1, len(cal), figsize=(6 * len(cal), 4.2), squeeze=False)
    for ax, (noise, df) in zip(axes[0], cal.items()):
        f = fits[noise]
        for i, (d, g) in enumerate(df.groupby('d')):
            ok = g.errors > 0
            col = f'C{i}'
            ax.errorbar(g.p[ok], g.P_block[ok], yerr=g.P_block[ok] / np.sqrt(g.errors[ok]), fmt='o', ms=4, color=col, label=f'd = {d}')
            pp = np.geomspace(g.p.min(), f['p_th'], 50)
            ax.plot(pp, f['A'] * (pp / f['p_th']) ** ((d + 1) / 2), '--', color=col, lw=1)
        ax.axvline(f['p_th'], color='gray', ls=':', label=f"fit p_th = {f['p_th']*100:.2f} %")
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('physical error per cycle p (%)')
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x*100:g}'))
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.set_ylabel('logical error per d-round experiment'); ax.set_title(f"{'Z-only (dephasing)' if noise == 'z' else 'depolarizing'} noise")
        ax.legend(fontsize=8)
    fig.suptitle('Surface-code threshold (T2-limited noise, MWPM decoding)'); plt.tight_layout()
    savefig(fig, save); plt.show()


def plot_grid_maps(fracs, maps, titles, suptitle, cbar_label, save=None, log=True, fmt='{:.0f}', vmax=None):
    """maps: list of 2D arrays [ring, methyl]; inf → grey 'above threshold'."""
    n = len(maps)
    fig, axes = plt.subplots(1, n, figsize=(4.6 * n, 4.4), squeeze=False, gridspec_kw=dict(wspace=0.25))
    ticks = [lab(f) for f in fracs]
    fin = np.concatenate([Z[np.isfinite(Z)] for Z in maps]) if any(np.isfinite(Z).any() for Z in maps) else np.array([1.0])
    lo, hi = (max(fin.min(), 1e-9), vmax or fin.max()) if len(fin) else (1, 10)
    for ax, Z, t in zip(axes[0], maps, titles):
        show = np.where(np.isfinite(Z), Z, np.nan)
        cmap = plt.get_cmap('viridis_r').copy(); cmap.set_bad('0.75')
        norm = plt.matplotlib.colors.LogNorm(lo, hi) if log and lo > 0 else plt.Normalize(lo, hi)
        im = ax.imshow(show, origin='lower', cmap=cmap, norm=norm)
        for i in range(Z.shape[0]):
            for j in range(Z.shape[1]):
                ax.text(j, i, fmt.format(Z[i, j]) if np.isfinite(Z[i, j]) else '×', ha='center', va='center', fontsize=6,
                        color='k' if not np.isfinite(Z[i, j]) else 'w')
        ax.set_xticks(range(len(fracs)), ticks, rotation=90, fontsize=7); ax.set_yticks(range(len(fracs)), ticks, fontsize=7)
        ax.set_xlabel('methyl D'); ax.set_title(t, fontsize=9)
    axes[0, 0].set_ylabel('ring D')
    fig.colorbar(im, ax=axes[0].tolist(), shrink=0.8, label=cbar_label)
    fig.suptitle(suptitle)
    savefig(fig, save); plt.show()
