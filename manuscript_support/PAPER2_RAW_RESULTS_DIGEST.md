# Paper 2 Raw Results Digest

Generated: 2026-05-06
Purpose: Neutral evidence digest for Claude/GPT evidence-mapping and claim-audit work.

All observations in this document are bounded to the tested parameter projections.
"Not observed in tested projection" is the correct phrasing wherever a morphology
class was absent from a specific scan; it does not imply absence in the full parameter space.

Forbidden wording (not used in this document): "framework validated", "universal", "proves",
"Model A absent", "Figure 5 ready", "PRX Life ready".

---

## A. What Was Tested

### Toy yield-transducer (4-state open quantum system)

A minimal 4-state Lindblad model with coherent internal dynamics (H = Δσ_z/2 + g(θ)σ_x,
g(θ) = g₀(1+ε·cos θ)) and irreversible product-channel readout. The response anisotropy
α(u) = max_θ Y_S − min_θ Y_S was scanned over u = log₁₀(k_S/k_T) ∈ [−4, 4] with a
Fibonacci-sphere orientation grid (N=100). Structural controls (g₀=0, ε=0), noise channels
(dephasing, flip-flop), and a structured parameter ensemble (lognormal perturbations,
σ ∈ {0.10, 0.15, 0.25}, N ∈ {64, 128, 256}) were tested. All preflight tests passed.

### 3D tensor and helix/ring models (Task #9 raw; Task #13 strict re-rank)

- **Model A**: 4-state tensor yield transducer (d=4). Grid: 162 parameter combos
  (Δ₀, gx₀, gy₀, dz, ax, ay). Haberkorn 2D linear solve.
- **Model B**: 5-state helix/ring yield transducer (d=5). Grid: 216 combos (t, η, φ, pitch,
  χ). Topologies: 54 chain + 162 ring. Haberkorn 3D linear solve.
- u-grid: 81 points ∈ [−4, 4] (coarse); 121 points ∈ [−6, 4] (extended).
- Orientation: Fibonacci sphere N=100.

### 2D ratio-space morphology atlas (Task #14)

10 representative candidates scanned in 2D (u, v) space where v = log₁₀(k₀/t).
Connected component analysis at relative thresholds (25%, 50%, 75% of peak).
5 candidates had matched controls (chi=0, chain-matched, eta=0, t→0).
5 candidates had 2D orientation maps at u*, u_low, u_high.

### Focused cleanup (Task #15)

3 top candidates (idx=155, 158, 208) re-examined with:
- chi=0 re-classification under corrected trace threshold.
- Refined 2D alpha(u,v) maps (161×121 grid, u ∈ [−4,4], v ∈ [−1, 2]).
- Handedness decomposition (+chi vs −chi vs 0) for amplitude, morphology, and orientation
  address separately.
- 5-site ring sanity check (idx=155 only).

### Polymorphic audit (Task #16)

Extended Model A scan: 729 combos (expanded ax range including values beyond 0.5).
Extended Model B: 9 arm/candidate combinations, ring topology only, chi ∈ {±chi, chi=0}.
1D toy-yield transducer as a reference model.
2D ratio-space maps for selected candidates.
Orientation-address diagnostics at 36 test points.
Ensemble morphology distributions (N ∈ {64, 128}, σ ∈ {0.10, 0.15}).
Matched mechanistic controls: equal-sinks (k₁=k₂=k₀) and one-sink-removed (k₂→0).

---

## B. What Outputs Exist

### Raw numerical data (NPZ)

- `exp1_baseline.npz` — 1D toy α(u) baseline
- `exp2_scaling.npz`, `exp3_controls.npz`, `exp4_noise.npz`, `exp6_old_toy_ensemble.npz`
  — toy yield structural experiments
- `model_A_tensor_scan.npz` — Task #9 Model A full scan
- `model_B_helix_scan.npz` — Task #9 Model B full scan
- `morphology_atlas.npz` — Task #14 full atlas
- `uv_phase_maps.npz` — Task #14 2D ratio-space maps (10 candidates)
- `strict_rerank_candidates.npz` — Task #13 top-20 strict re-ranked
- `focused_cleanup_metrics.npz` — Task #15 per-candidate chi variant data
- `focused_refined_uv_maps.npz` — Task #15 refined 161×121 2D maps (top 3)
- `polymorphic_morphology_table.npz` — Task #16 full 742-row table
- `polymorphic_uv_maps.npz` — Task #16 2D maps + toy 2D map
- `model_A_hidden_audit.npz` — Task #16 Model A extended scan
- `model_A_hidden_uv_maps.npz` — Task #16 Model A 2D maps

### Tabular data (CSV)

26 CSV files covering morphology classifications, strict rankings, orientation addresses,
connected component metrics, ensemble distributions, and matched controls. See
`PAPER2_FILE_INDEX.csv` for the complete list.

### Figures

25 PNG files covering all tracks. Priority figures for inspection:
`morphology_atlas_summary.png`, `topology_phase_summary.png`,
`alpha_uv_heatmaps_top_candidates.png`, `focused_chi0_controls.png`,
`focused_refined_uv_maps.png`, `focused_orientation_handedness.png`,
`polymorphic_phase_diagram.png`, `morphology_transition_maps.png`.

---

## C. Morphology Classes Observed

Across all tested projections, the following morphology classes were observed in at least
one model or scan:

| Class | Observed in |
|---|---|
| LOCALIZED INTERIOR PEAK / BASIN | Model B ring (chi≠0) across Tasks #9, #13, #14, #16; Model A extended scan (Task #16) |
| BROAD RESPONSE RIDGE / BROAD INTERIOR RIDGE | Model B chain (Task #13); Model A (some combos, Task #16); chain candidates (Task #14) |
| MULTI-PEAK STRUCTURE | Model B ring (all tasks); 1D toy (Task #16) |
| BOUNDARY SHELF | Task #9 raw (some combos); 1D toy yield (Task #5) |
| MONOTONIC SATURATION | Model A (Tasks #9, #13, #14); Model B chain; 1D toy (most combos) |
| NO RESPONSE | Model A (Task #16 extended scan) |
| BOUNDARY MANIFOLD (2D) | All 2D maps at 50% threshold (Tasks #14, #15, #16) |
| BROAD 2D RIDGE | Model A/B 2D maps at 25% threshold (Task #16) |
| ORIENTATION-ADDRESS DOMINANT | Model A tensor-only (Task #16); Model B ring (Tasks #14, #15, #16) |

Not observed in tested projections: CONNECTED 2D INTERIOR (above 25% threshold, consistently).

---

## D. Robustly Documented Results

1. **Model B ring localized interior peaks (1D, Tasks #9 and #13):** 34/216 combos classified
   as LOCALIZED INTERIOR BASIN under strict criteria. All are ring topology with nonzero chi.
   These 34 candidates are stable under extended u range (20/20 retain classification with
   u* shift < 0.3). This result is documented across three independent runs (Tasks #9, #13,
   #14) with consistent classifiers.

2. **Chi nonzero as necessary condition for localized peaks in Model B (1D):** chi=0 ring
   candidates produced 0 localized basins under strict criteria in Tasks #9/13/14. Chi=0
   reclassification in Task #15 showed MULTI-PEAK STRUCTURE, not localized peaks.
   Ring topology alone (chi=0) is insufficient in the tested parameter grid.

3. **Model B structured ensemble preserves localized morphology:** Top candidates (esp. idx=155
   Cand 3, Cand 5) showed fraction_localized → 1.00 at N=256, σ=0.10 in Task #13.
   Task #16 showed fraction_localized = 1.00 at N=128 for the best candidate.

4. **Toy yield-transducer preflight:** All 6 preflight tests passed. Yield closure and trace
   conservation hold to machine-precision level.

5. **Orientation-address behavior:** "Model A produced monotonic saturation in the tested 1D
   projection" (Tasks #9, #13, #14). "Model A showed ORIENTATION-ADDRESS DOMINANT behavior
   at u* in the extended tensor-only scan (Task #16), with alpha(u*) = 0.919."

---

## E. Ambiguous or Uncertain Results

1. **Model A localized interior peaks (Task #16):** The extended scan found LOCALIZED INTERIOR
   PEAK in 64/729 Model A combos. This directly contradicts the 0/162 result from Tasks #9
   and #13. The discrepancy likely reflects the expanded ax range (ax > 0.5) in Task #16 vs
   ax ∈ {0.1, 0.25, 0.5} in earlier tasks. These new localized cases require inspection:
   the specific parameter values and representative curves should be examined before any
   claim about Model A interior basins is made.

2. **2D boundary manifold vs interior basin:** All top candidates in all 2D scans (Tasks #14,
   #15, #16) show BOUNDARY MANIFOLD components at the 50% threshold. No CONNECTED 2D
   INTERIOR was observed consistently above this threshold. Whether the high-response region
   represents a genuine finite interior basin in a higher-dimensional projection or a
   boundary-connected ridge requires further analysis.

3. **Rate-scaling for Model B:** Rate-scaling RMS exceeds 0.467 for all top localized
   candidates (Task #13). The 1D toy collapse passed (RMS < 0.1). Model B ring basins
   do not pass the rate-scaling collapse criterion. What this means for the physics
   interpretation is open.

4. **Chi sign change effects:** Chi sign changes affect amplitude, morphology, and orientation
   address simultaneously (for candidates idx=155 and idx=158). Whether the handedness effect
   is a mechanistic feature or a parameter-space artifact is not yet resolved.

5. **5-site ring structure (Task #15):** One 5-site ring test showed peak alpha = 0.2220 vs
   the 3-site value of 0.1749. Structure persists but the 2D connectivity class was not
   inspected systematically. No conclusion about N-site scaling is warranted.

---

## F. Unsafe Claims

The following claims are not supported by the current evidence and must not appear in the
manuscript without additional computation:

| Claim | Why unsafe |
|---|---|
| "Model A shows no interior basin" | Task #16 found 64/729 localized interior peaks in extended scan |
| "Rate-scaling collapse supports Model B" | RMS > 0.467 for all top candidates; collapse criterion fails |
| "2D closed interior basins exist" | Only BOUNDARY MANIFOLD and BROAD 2D RIDGE observed at threshold |
| "Ring topology is necessary and sufficient" | chi=0 ring shows no localized basin; necessity not isolated from chi |
| "5-site ring generalizes the result" | Only one candidate tested; no systematic N-site study |
| "Ensemble fraction = 1.00 proves robustness" | Fraction depends on sigma and N; some candidates show 0.53–0.57 at sigma=0.15 |
| "Orientation-address uniquely identifies each candidate" | Not tested across all candidates; OAD varies by test point |

---

## G. Files to Inspect First

Priority order for evidence-map and claim-audit work:

1. `PAPER2_COMPUTE_STATUS.md` — task-by-task status (read this first)
2. `POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` — most comprehensive single report (Task #16)
3. `TOY_3D_GEOMETRY_STRICT_RERANK.md` — definitive 1D classification (Task #13)
4. `TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` — 2D refined maps and handedness (Task #15)
5. `TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md` — 2D atlas and orientation maps (Task #14)
6. `TOY_3D_GEOMETRY_RAW_REPORT.md` — original raw evidence (Task #9)
7. **Figures** (in this order):
   - `morphology_atlas_summary.png` — overview of morphology distribution
   - `topology_phase_summary.png` — chi/topology breakdown
   - `alpha_uv_heatmaps_top_candidates.png` — 2D ratio-space maps (Task #14)
   - `focused_chi0_controls.png` — chi effect on morphology
   - `focused_refined_uv_maps.png` — refined 2D maps (Task #15)
   - `focused_orientation_handedness.png` — handedness decomposition
   - `polymorphic_phase_diagram.png` — unified Model A/B phase diagram (Task #16)
   - `morphology_transition_maps.png` — topology/chirality transitions
8. `data_csv/polymorphic_morphology_table.csv` — 742-row master table; inspect Model A
   localized interior peak rows specifically
9. `data_csv/strict_top20_candidates.csv` — best localized candidates ranked
10. `data_npz/focused_refined_uv_maps.npz` — high-resolution 2D maps for top 3 candidates
