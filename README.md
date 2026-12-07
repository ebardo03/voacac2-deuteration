# VO(acac)₂ deuteration — coherence time T₂ and error correction (Chem 10 final project, Eric Bardon)

**Question.** Which hydrogens limit the Hahn-echo T₂ of the V⁴⁺ electron spin in VO(acac)₂ (methyl vs ring),
how much deuteration removes that limit, and what the gain means for quantum error correction?

**Method.** CCE-2 (PyCCE) for one S = ½ electron on V in a bath of ¹H/²H nuclei (crystal structure: Shuter et al.,
Acta Cryst. C 51, 12, 1995). Error correction (Stage 6): surface-code memory with Stim + PyMatching.

**Deliverables:** `poster/ERIC_BARDON_voacac2.pdf` (poster), `poster/slideshow_of_poster.pdf` (same content as slides).

## Key results (B = 3000 G, powder-averaged, r_dipole 8 Å)
| | T₂ (µs) | vs all ¹H | τ_max conservative / optimistic |
|---|---|---|---|
| all ¹H | 5.79 | 1× | 165 ns / 1.9 µs |
| ring D only | 6.16 | 1.05× | 174 ns / 2.0 µs |
| methyl D only | 51.3 | ~8.9× (0.71 × all D) | 1.46 µs / 17.7 µs |
| all D | 72.7 | **12.6× (95 % CI 12.4–12.7)** | 2.07 µs / 25.8 µs |

- Methyl H dominate (12 vs 2 H per molecule; CH₃ = tight proton cluster). Ring H matter only once methyls are ≳ 90 % D; gains plateau at ~98 % D.
- Uniform deuteration: T₂ ∝ [¹H]^−0.74 up to ~95 % D (Jahn 2022: −0.65); ²H starts to limit at [¹H] ≈ 2.7 M (Jahn: < 3 M).
- Surface-code threshold, Z + measurement errors: p_th = 2.85 ± 0.07 % (Wang 2003: 2.93 %); depolarizing: 4.12 %.
- τ_max = longest tolerable error-correction cycle: conservative p = τ/T₂ (linear); optimistic from the stretched echo fit.
  Full D clears a typical ~1 µs cycle; methyl-only is marginal.
- Checks: unchanged at 12 000 G, with ¹³C, and with X-ray C–H geometry (D/H ratio same). Per-qubit T₂ spread does not hurt
  error correction (mixed code ≈ average qubit).

## Final settings and convergence
CCE order 2 · r_bath 25 Å · r_dipole 8 Å · 301 log-spaced points · L1 threshold 0.01. Each cutoff raised until T₂ changed < 5 % twice,
plus: chosen cutoff within 5 % of the largest tested in every composition.

| Setting | 1st step (worst / mean) | 2nd step (worst / mean) |
|---|---|---|
| r_dipole | 8 → 10 Å: 2.7 / 0.5 % | 10 → 12.5 Å: 0.7 / 0.2 % (all 81 cells within 3.6 % of largest) |
| r_bath | 20 → 25 Å: 4.5 / 1.2 % | 25 → 32 Å: 1.4 / 0.4 % |
| time points | 301 → 501: 0.16 % | 501 → 801: 0.10 % |

**CCE order:** pure compositions CCE-3 vs 2 ≈ −5 % (cancels in ratios). Sparse ¹H (≥ 95 % methyl D): −15 % (5 Å) to ≈ −23–30 % (6.3 Å)
→ those CCE-2 T₂ are **upper bounds** (red box on the heat map). CCE-3 diverges beyond r_dipole 5–6.3 Å; CCE-4 out of reach.

## Conventions
- **Structure:** CIF with every C–H set to 1.09 Å (X-ray places H too close to C).
- **Spins:** only H/D carry nuclear spin; ⁵¹V hyperfine static (one EPR line), isotropic g, point-dipole hyperfine.
- **T₂:** fit L = exp[−(2τ/T₂)ⁿ] to the ESEEM-free envelope L(CCE-2)/L(CCE-1); divergent points removed; fits with
  < 10 points inside the decay are rejected (nan).
- **Trials:** one trial = one qubit = random D placement + random orientation; trial k identical across comparisons (paired).
  20–60 trials per heat-map cell (adaptive), up to 80 for key cases.

## Folder layout
```
voacac2_T2_pipeline_v4.ipynb   Stages 1–5 (CCE T₂)          → results/T2/{figures,tables}/
voacac2_QEC.ipynb              Stage 6 (error correction)    → results/QEC/{figures,tables}/
vo_cce.py, vo_qec.py           functions used by the notebooks (keep beside them)
data/voacac2.cif               crystal structure
cache/                         every simulation — the dataset; back up
  vo_cce_cache_combined*.pkl     merged local + cluster caches the notebook reads (main, _B1000, _B12000, _sc74, _xray)
  vo_cce_cache_full*.pkl         local caches before merge
  parts/                         raw cluster outputs (heatmap8, heatmap63, corner10/125, npts801, gcce, order3)
  qec_stats.csv                  every Stim run
poster/                        poster (.pptx/.pdf), slideshow PDF, drawn figures, reference papers
scripts/cluster/               FASRC jobs: cluster_run.py, run_v4.sh, run_array.sh, run_gcce.sh, run_nb.sh
scripts/diagnostics/           one-off checks (run from top folder: PYTHONPATH=. python scripts/diagnostics/…)
archive/                       notebooks v1–v3, results_v3 (r_dipole 5 Å), old backups, README_v3.md
```

## What's in `results/`
Figures saved as PDF (vector) + PNG (300 dpi); every printed table also as CSV.

**T2/tables** — `per_qubit_T2_full.csv` (one row per qubit; input to Stage 6) · `key_cases.csv`, `key_stats.csv`, `key_ratios_robustness.csv`
· `heatmap_*.csv` (9×9, rows = ring D, cols = methyl D: powder T₂, SEM, CV, worst-10 %, trials, share of gain) · `uniform_deuteration.csv`
· `conv_*.csv`, `convergence_summary.csv`, `threshold_scan.csv`, `order_check.csv` · `spread_decomposition.csv`, `sensitivity_xray.csv`,
`field_dependence.csv`, `field_cutoff_check.csv`

**QEC/tables** — `threshold.csv`, `calibration_points.csv` · `tau_max.csv` · `T2_at_threshold.csv` · `overhead_all.csv`,
`key_cases_qubits_main.csv` · `heterogeneity_cases.csv`, `heterogeneity_stim.csv`

**Poster figures**
| Poster | File |
|---|---|
| Fig. 1–4, 8a | `poster/figures/` (voacac2_structure, H_vs_D_struct, hamiltonian_labeled, hahn_echo_wide, cce_bath, qec_flow_vertical) |
| Fig. 5 | `results/T2/figures/poster_A_convergence` |
| Fig. 6 | `results/T2/figures/poster_C_heatmap` |
| Fig. 7 | `results/T2/figures/poster_uniform_deuteration` |
| Fig. 8b, 8c | `results/QEC/figures/poster_threshold`, `tau_max` |

Other figures (violins, envelopes, overhead, field dependence, order check) are supplementary.

## How to run
1. Open `voacac2_T2_pipeline_v4.ipynb` with the `chem10_env` kernel (Python 3.13; env not included) and run top to bottom —
   it reads `cache/vo_cce_cache_combined*.pkl` and runs no new simulations. Then `voacac2_QEC.ipynb`
   (reads the 8 Å per-qubit CSV; `vo_qec.load_per_qubit(r_dipole=8)`).
2. New simulations: run on FASRC (`scripts/cluster/run_v4.sh` → `cluster_run.py`), `rsync` `cache/parts/` back,
   then `python scripts/cluster/cluster_run.py merge`. Don't run heavy jobs on the login node.

## Limitations
- Sparse-¹H T₂ are upper bounds (CCE-3: 15–30 % lower; cf. Jahn 2022).
- No methyl rotation, no T₁ (low temperature only); point-dipole hyperfine; no ²H quadrupole; magnetically dilute crystal.
- Error correction: Z + measurement errors only (no gate errors, T₁, leakage → optimistic); standard code ignores Z bias (pessimistic).

**Future work:** bath-sampled CCE-3/4 for sparse ¹H; pulsed-EPR test of methyl-only deuteration; Z-bias-tailored (XZZX) codes.

## History
- v1 (`archive/notebooks`): first pipeline; preliminary — single orientation, X-ray H, raw fits, unconverged cutoffs.
  Wrongly found methyl-only ≈ all D.
- v3: r_dipole 5 Å, paired trials, envelope fits → methyl-only = 0.74 × all D.
- **v4 (final):** r_dipole 8 Å after sparse-¹H corner drifted (5 → 12.5 Å: up to −9 %, same sign); cluster runs; 
  methyl-only = 0.71 × all D.

## References
Gidney 2021 (Stim) · Higgott 2022 (PyMatching) · Jahn et al. 2022 (JPCL 13, 5474) · Onizhuk & Galli 2021 (PyCCE) ·
Shuter et al. 1995 (structure) · Tesi et al. 2016 · Wang et al. 2003 · Yang & Liu 2008 (CCE) · Zadrozny et al. 2015.
Full citations on the poster.
