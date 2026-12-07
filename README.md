# Deuterating a molecular qubit: simulating spin coherence in VO(acac)₂

Molecular spin qubits lose coherence because of the nuclear spins around them. This project simulates how replacing hydrogen with deuterium in the vanadyl complex VO(acac)₂ extends the electron-spin coherence time **T₂**, which hydrogen positions matter most, and what the longer T₂ means for the cost of **surface-code quantum error correction**.

**Headline result:** full deuteration raises T₂ from 5.8 µs to 72.7 µs, a **12.6× gain** (95% CI 12.4–12.7). Deuterating only the methyl groups gets ~86% of that gain on a log scale, and 98% deuteration of both sites gets ~95% of it.

![Hahn-echo decay, all ¹H vs all D](results/T2/figures/envelopes_H_vs_D.png)

![T₂ across partial deuteration of methyl vs ring H](results/T2/figures/heatmap_partial_deuteration.png)

📄 **[Poster (PDF)](poster/voacac2_poster.pdf)** · Final project for Chem 10, Harvard, Fall 2026

## What I did

1. **Built the spin bath** from the crystal structure (COD 2010366), with one V⁴⁺ electron spin in a bath of ¹H/²H nuclei.
2. **Simulated Hahn-echo decoherence** with the cluster-correlation expansion (CCE) in [PyCCE](https://github.com/StollLab/pycce), over random deuteration patterns and crystal orientations. That came to over 10,000 simulation runs, including runs on a computing cluster.
3. **Converged the simulation rigorously**: bath radius, dipole cutoff, time grid and CCE order were each checked against two successive increases (< 5% change). Sensitivity to H positions and magnetic field was also checked.
4. **Mapped 81 partial-deuteration compositions** (methyl × ring), reporting both the powder-averaged T₂ and the qubit-to-qubit spread.
5. **Translated T₂ into error-correction cost** by simulating surface codes with [Stim](https://github.com/quantumlib/Stim), PyMatching and sinter to estimate physical qubits per logical qubit.

**Tools:** Python · PyCCE · ASE · NumPy / SciPy / pandas · Matplotlib · Stim · PyMatching · sinter · SLURM

## Repository layout

```
vo_cce.py                       T₂ simulation pipeline (bath setup, CCE runs, envelope fitting, caching)
voacac2_T2_pipeline_v4.ipynb    Stages 1–5: convergence, T₂ results, figures
vo_qec.py                       Surface-code error-correction functions
voacac2_QEC.ipynb               Stage 6: QEC threshold and qubit overhead
data/voacac2.cif                Crystal structure (Shuter, Rettig & Orvig, Acta Cryst. C 1995)
results/T2, results/QEC         All figures (PDF + 300-dpi PNG) and tables (CSV)
scripts/cluster                 Cluster job scripts
scripts/diagnostics             Convergence and order checks
poster/                         Poster PDF and schematic figures
```

## Running it

```bash
pip install -r requirements.txt   # Python 3.13
jupyter lab voacac2_T2_pipeline_v4.ipynb
```

The raw simulation cache (~140 MB of pickled CCE runs) isn't included in this repo, so re-running the notebooks from scratch takes many CPU-hours. All final results are in `results/`.

---

# Technical details

## Conventions
- **Structure:** CIF with every C–H bond set to 1.09 Å (X-ray places H too close to C).
- **Spins:** electron S = ½ on V (⁵¹V static, one EPR line); only H/D carry nuclear spin
  (natural ¹³C changed T₂ by < 0.02 %).
- **Experiment:** Hahn echo; B = 3000 G unless stated (field dependence checked at 1000 and 12 000 G).
- **T₂:** stretched-exponential fit to the ESEEM-free envelope L(CCE-2)/L(CCE-1).
  CCE divergences (+ neighbours) are removed, and envelope points where the ESEEM-only signal
  L(CCE-1) < 0.01 are skipped (there the ratio is 0/0). T₂ is stable for thresholds 0.001–0.01; at 3000 G
  nothing changes at any threshold. Above ~0.03 the mask removes the decay itself at 1000 G, so a fit is
  **rejected (T₂ = nan, with a warning) if fewer than 10 kept points lie inside the decay** (fitted curve 0.9 → 0.1).
- **Trials:** one trial = one qubit = random D arrangement + random crystal orientation; trial *k* is identical
  in every comparison (paired statistics). Reported: powder-averaged T₂ **and** the per-qubit distribution.

## Final numerical settings and convergence
order 2 · r_bath 25 Å · r_dipole 8 Å (see v4 notes below) · 301 log-spaced points (0.05–300 µs).
Each setting passed two successive increases with < 5 % change in every reported composition:

| Setting | 1st step (worst / mean) | 2nd step (worst / mean) |
|---|---|---|
| r_bath | 20 → 25 Å: 3.8 % / 1.0 % | 25 → 32 Å: 1.2 % / 0.4 % |
| r_dipole | 5 → 6.3 Å: 2.4 % / 1.2 % | 6.3 → 8 Å: 3.2 % / 0.8 % |
| time points | 301 → 501: 0.2 % | — |
| L1 threshold | 0.001 → 0.01: stable (1000 G all-D ≤ 0.6 %; 3000 G 0 %) | — |

Intermediate compositions (99, 99.5 % methyl-D) and worst-10 % T₂ also passed.
**CCE order:** Step 2c compares CCE-3 (divergences + neighbours removed) with CCE-2 on the same trials for every CCE-3 run
in the cache (`results/order_check.csv`); an independent gCCE check gave Δ < 2 % (H −0.8 %, D +1.7 %). These are at smaller
cutoffs than the final ones; CCE-3 at r_dipole 5 Å was too costly and diverges at about half its points.

## Key results (B = 3000 G, powder-averaged)
- T₂(all ¹H) = 5.79 µs, T₂(all D) = 72.7 µs → **12.6× (95 % CI 12.4–12.7)**.
- Methyl-only deuteration = 0.71 × all-D (≈ 86 % of the gain on a log scale); ring-only = 1.05 × all-¹H.
- Ring H matter only once methyls are deuterated (non-additive); ≥ 98 % methyl + ≥ 90 % ring D gives ≥ 96 % of the gain.
  Uniform 98 % deuteration gives 98 % of the gain.
- T₂ ∝ [residual methyl ¹H]^−(0.7–0.76) between 50 % and 5 % ¹H, then saturates.
- Partial deuteration broadens the per-qubit T₂ distribution (CV up to ~25 % at 90–95 % methyl-D; worst-10 % up to ~30 % below average);
  the spread comes mainly from where the leftover ¹H sit.
- X-ray H positions lower T₂ by 12–27 % but leave the D/H ratio within ~3 %. T₂ is field-independent from 1000 to 12 000 G (≤ 1.5 %).

## Limitations
⁵¹V static; point-dipole couplings, no ²H quadrupole; magnetically dilute crystal; X-ray H directions with fixed C–H;
no methyl rotation or T₁; CCE order 2 confirmed below the final cutoffs only; 20–60 trials per composition.

## Methodological lessons

A first-generation pipeline was rebuilt after an audit found the convergence tests weren't rigorous enough. Convergence had been tested at a single orientation and only on the easiest cases, X-ray H positions were uncorrected, and raw fits were biased by ESEEM. Fixing these **changed a conclusion**: the old pipeline found methyl-only deuteration ≈ full deuteration. With converged cutoffs, ring-H flip-flop pairs on neighbouring molecules are captured, and methyl-only = 0.71 × all-D.

## Key references
- Onizhuk & Galli, PyCCE (Adv. Theory Simul. 2021) — https://arxiv.org/abs/2107.05843
- Jahn, Canarie & Stoll, J. Phys. Chem. Lett. 2022 — deuteration and CCE in glasses
- Chen et al., vanadyl molecular qubits with CCE — https://arxiv.org/abs/1912.08991
- Spin decoherence in molecular crystals (VO(TPP)) — https://arxiv.org/abs/2504.18254
- Tesi et al., Chem. Sci. 2016 — VO(dpm)₂ coherence

## v4 (final): r_dipole = 8 Å
Key results above use these final settings.
* **Why 8 Å:** in the sparse-¹H corner (methyl ≥ 95 % D) each r_dipole step was < 5 % but all in the same direction
  (5 → 12.5 Å: up to −9 %). Added criterion: the chosen cutoff must be within 5 % of the largest cutoff tested in every
  composition. 8 Å is the smallest value that passes (Step 2a, `results/conv_r_dipole_full_map.csv`).
* **CCE order:** pure compositions CCE-3 vs 2 ≈ −5 % (cancels in ratios). Sparse-¹H corner −15 % (5 Å) to ≈ −25 % (6.3 Å, rough)
  → those CCE-2 values are upper bounds. CCE-3 diverges beyond 6.3 Å; gCCE identical. See Step 2c.
* **Workflow:** simulations run on Harvard's FASRC cluster (`scripts/cluster/cluster_run.py`) and are merged into a local cache (not included here). The notebook reads that cache and runs top to bottom with no new simulations.
* Stage 6 (`voacac2_QEC.ipynb`) reads the 8 Å per-qubit CSV (`vo_qec.load_per_qubit` default `r_dipole=8`).

