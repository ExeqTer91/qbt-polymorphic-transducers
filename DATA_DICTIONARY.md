# Data Dictionary

Paper 2: Polymorphic response manifolds in minimal open quantum transducers

---

## Parameter symbols

| Symbol | Definition | Range tested |
|---|---|---|
| `u` | `log₁₀(k_S/k_T)` — log-ratio of singlet-to-triplet decay rates | [−4, 4] (coarse); [−6, 4] (extended) |
| `v` | `log₁₀(k₀/t)` — log-ratio of product channel rate to hopping | [−1, 2] (2D scans) |
| `k_S` | Singlet product channel rate | dimensionless |
| `k_T` | Triplet product channel rate | dimensionless |
| `k₀` | Base rate parameter (Model B only) | dimensionless |
| `t` | Hopping amplitude (Model B) | dimensionless |
| `Δ` / `Δ₀` | Zeeman splitting / base Zeeman parameter | dimensionless |
| `g₀` | Base coupling strength (toy, 1D) | dimensionless |
| `ε` | Anisotropy parameter in g(θ) = g₀(1+ε·cosθ) | dimensionless |
| `gx₀`, `gy₀` | Tensor coupling components (Model A) | dimensionless |
| `dz` | Axial tensor component (Model A) | dimensionless |
| `ax`, `ay` | Tensor mixing parameters (Model A) | dimensionless; ax ≤ 0.5 (initial); ax > 0.5 (extended) |
| `η` | Ring coupling amplitude (Model B) | dimensionless |
| `φ` | Ring phase parameter (Model B) | dimensionless |
| `pitch` | Helix pitch parameter (Model B) | dimensionless |
| `χ` (chi) | Chirality parameter (Model B ring) | dimensionless; 0 = achiral |
| `α(u)` | Response anisotropy at u: `max_θ Y_S − min_θ Y_S` | [0, 1] |
| `α(u,v)` | Response anisotropy on 2D (u,v) grid | [0, 1] |
| `Y_S` | Singlet yield for orientation θ | [0, 1] |

All rates are dimensionless (ratio-parameterization). Absolute time scale is not fixed.

---

## Morphology classes

Morphology class labels defined in code (13 labels; some are 1D vs 2D variants of the same concept):

| Class label | Definition |
|---|---|
| `NO_RESPONSE` | `max α(u) < 0.01`; system does not transduce orientation information |
| `MONOTONIC_SATURATION` | α(u) rises monotonically and saturates near the upper u boundary; no interior peak |
| `BOUNDARY_SHELF` | Local plateau near boundary of scan grid; no confirmed interior maximum |
| `LOCALIZED_INTERIOR_PEAK` (1D) | Clear interior maximum at u* with α(u*) > threshold; peak not at grid boundary |
| `LOCALIZED_INTERIOR_BASIN` | Strict 1D version of above: peak position u* interior and α(u*) / max(α) > 0.5 |
| `BROAD_RESPONSE_RIDGE` | Extended region of elevated α without a sharp interior peak |
| `BROAD_INTERIOR_RIDGE` | Broad ridge with centroid interior to the grid |
| `MULTI_PEAK_STRUCTURE` | Two or more local maxima in α(u) |
| `ORIENTATION_ADDRESS_DOMINANT` | α(u*) is large and the optimal orientation address changes strongly with u |
| `BOUNDARY_MANIFOLD` (2D) | Connected high-α region in (u,v) plane that touches the grid boundary |
| `BROAD_2D_RIDGE` | Broad elevated region in (u,v) with no closed interior component |
| `CONNECTED_2D_INTERIOR` | Closed connected component in (u,v) above threshold, not touching boundary (not observed consistently above 25% threshold in tested scans) |
| `NUMERICAL_FAILURE` | Trace norm deviation > threshold; result discarded |

---

## NPZ files (`data/npz/`)

### Track 1 — Toy yield-transducer

| File | Source | Key arrays | Description |
|---|---|---|---|
| `preflight.npz` | Track 1 | `test_names`, `pass_flags`, `errors` | 6 preflight validation tests |
| `exp1_baseline.npz` | Track 1 | `u_grid`, `alpha_u`, `theta_grid`, `Y_S` | 1D baseline α(u) scan |
| `exp2_scaling.npz` | Track 1 | `u_grid`, `alpha_lambda`, `lambda_vals` | Absolute-rate scaling collapse |
| `exp3_controls.npz` | Track 1 | `u_grid`, `alpha_g0_0`, `alpha_eps_0`, `alpha_delta_0` | Structural controls (g₀=0, ε=0, Δ=0) |
| `exp4_noise.npz` | Track 1 | `u_grid`, `alpha_dephasing`, `alpha_flipflop` | Noise-channel experiments |
| `exp5_ensemble.npz` | Track 1 | `sigma_vals`, `N_vals`, `fraction_localized` | Lognormal parameter ensemble |
| `exp6_old_toy_ensemble.npz` | Track 1 | `u_grid`, `alpha_reversible` | Old reversible toy comparison |

### Track 2 — Initial 3D geometry scan

| File | Source | Key arrays | Description |
|---|---|---|---|
| `model_A_tensor_scan.npz` | Task #9 / #14 | `params`, `u_grid`, `alpha`, `morphology` | Model A full 1D scan (162 combos) |
| `model_B_helix_scan.npz` | Task #9 / #14 | `params`, `u_grid`, `alpha`, `morphology`, `topology`, `chi` | Model B full 1D scan (216 combos) |

### Task #13 — Strict re-analysis

| File | Source | Key arrays | Description |
|---|---|---|---|
| `strict_rerank_candidates.npz` | Task #13 | `candidate_idx`, `params`, `u_grid`, `alpha`, `morphology_strict`, `rank` | Top-20 strictly localized candidates |

### Task #14 — Morphology atlas

| File | Source | Key arrays | Description |
|---|---|---|---|
| `morphology_atlas.npz` | Task #14 | `candidate_idx`, `morphology`, `alpha_peak`, `u_star`, `component_class` | Full 2D morphology atlas (10 candidates) |
| `uv_phase_maps.npz` | Task #14 | `u_grid`, `v_grid`, `alpha_uv` (shape: n_candidates × n_u × n_v) | 2D (u,v) ratio-space maps |
| `chiral_topology_test.npz` | Task #14 | `chi_vals`, `alpha_peak`, `morphology`, `fraction_localized` | Chiral topology test data |

### Task #15 — Focused cleanup

| File | Source | Key arrays | Description |
|---|---|---|---|
| `focused_cleanup_metrics.npz` | Task #15 | `candidate_idx`, `chi_sign`, `alpha_peak`, `morphology` | Per-candidate chi-variant metrics |
| `focused_refined_uv_maps.npz` | Task #15 | `u_grid` (161 pts), `v_grid` (121 pts), `alpha_uv` (3 × 161 × 121) | High-resolution 2D maps for top-3 candidates |

### Task #16 — Polymorphic audit

| File | Source | Key arrays | Description |
|---|---|---|---|
| `polymorphic_morphology_table.npz` | Task #16 | `model`, `params`, `morphology`, `alpha_peak`, `u_star`, `topology` | Full 742-row polymorphic table |
| `polymorphic_uv_maps.npz` | Task #16 | `candidate_idx`, `u_grid`, `v_grid`, `alpha_uv` | 2D maps for polymorphic candidates |
| `model_A_hidden_audit.npz` | Task #16 | `params` (729 combos), `alpha`, `morphology`, `u_star` | Model A extended scan (ax range expanded) |
| `model_A_hidden_uv_maps.npz` | Task #16 | `u_grid`, `v_grid`, `alpha_uv` | Model A 2D maps for extended-scan candidates |

---

## CSV files (`data/csv/`)

| File | Rows (approx.) | Columns | Description |
|---|---|---|---|
| `morphology_all_curves.csv` | 378 | idx, model, topology, chi, morphology, alpha_peak, u_star | All 1D curve metrics (Task #14) |
| `topology_phase_counts.csv` | ~12 | topology, chi_class, morphology_class, count | Topology/chi phase distribution counts |
| `strict_all_candidates_metrics.csv` | 216 | idx, rank_strict, morphology_strict, alpha_peak, u_star, u_width | All candidates under strict classifier |
| `strict_top20_candidates.csv` | 20 | idx, topology, chi, params, morphology_strict, alpha_peak, u_star, fraction_localized | Top-20 localized candidates |
| `strict_ensemble_metrics.csv` | ~20 | idx, sigma, N_samples, fraction_localized | Ensemble fractions for top candidates |
| `strict_matched_controls.csv` | ~60 | idx, control_type, alpha_peak, morphology | Matched mechanistic controls |
| `strict_rate_scaling_metrics.csv` | ~60 | idx, lambda, alpha_rms_diff, pass | Rate-scaling collapse test results |
| `uv_component_metrics.csv` | ~30 | idx, threshold, n_components, area, component_class | Connected component metrics (Task #14) |
| `orientation_map_summary.csv` | ~30 | idx, u_val, theta_opt, alpha_at_u, orientation_class | Orientation map summaries |
| `ensemble_morphology_distribution.csv` | ~60 | idx, sigma, N_samples, fraction_localized, fraction_ridge, fraction_other | Ensemble morphology fractions (Task #14) |
| `matched_controls_metrics.csv` | ~30 | idx, control_type, alpha_peak, morphology, control_passes | Matched controls (Task #14) |
| `chiral_topology_all_arms.csv` | ~54 | arm_idx, chi, topology, alpha_peak, morphology | All arms from chiral topology test |
| `chiral_topology_ensemble.csv` | ~20 | chi_class, sigma, fraction_localized | Ensemble fractions by chi class |
| `chiral_topology_handedness.csv` | ~162 | idx, chi_sign, alpha_peak, morphology, orientation_address | Handedness decomposition |
| `chiral_topology_evidence_table.csv` | ~12 | claim, evidence_file, status | Evidence table for chi claims |
| `focused_cleanup_metrics.csv` | ~9 | idx, chi_sign, alpha_peak, morphology, u_star | Per-candidate chi-variant metrics (Task #15) |
| `focused_uv_component_metrics.csv` | ~9 | idx, threshold, component_class, n_components, area | Component analysis (Task #15) |
| `focused_orientation_handedness.csv` | ~9 | idx, chi_sign, theta_opt_u_low, theta_opt_u_star, theta_opt_u_high | Orientation address by chi sign |
| `polymorphic_morphology_table.csv` | 742 | model, topology, chi, params, morphology, alpha_peak, u_star | Master polymorphic table |
| `polymorphic_uv_component_metrics.csv` | ~30 | idx, threshold, component_class | Component analysis (Task #16) |
| `polymorphic_orientation_address.csv` | ~36 | idx, u_test, theta_opt, alpha_val | Orientation-address diagnostics |
| `polymorphic_matched_controls.csv` | ~20 | idx, control_type, alpha_peak, morphology | Matched controls (Task #16) |
| `polymorphic_ensemble_morphology_distribution.csv` | ~40 | idx, sigma, N_samples, fraction_localized | Ensemble fractions (Task #16) |
| `model_A_hidden_audit.csv` | 729 | idx, ax, params, morphology, alpha_peak, u_star | Model A extended scan results |
| `model_A_hidden_uv_component_metrics.csv` | ~20 | idx, threshold, component_class | Component metrics for Model A hidden maps |
| `model_A_stress_test.csv` | ~30 | idx, stress_type, alpha_peak, morphology | Model A stress test results |

Note: The task specification referenced 11 morphology classes. The code defines 13 labels
because LOCALIZED_INTERIOR_PEAK (1D) and LOCALIZED_INTERIOR_BASIN are kept as separate labels
for 1D vs strict 1D classification, and BROAD_RESPONSE_RIDGE and BROAD_INTERIOR_RIDGE are
kept as separate labels for boundary vs centroid-interior variants. The 11 conceptually
distinct classes are: NO_RESPONSE, MONOTONIC_SATURATION, BOUNDARY_SHELF, LOCALIZED_INTERIOR
(PEAK/BASIN), BROAD_RIDGE (RESPONSE/INTERIOR), MULTI_PEAK_STRUCTURE, ORIENTATION_ADDRESS_DOMINANT,
BOUNDARY_MANIFOLD (2D), BROAD_2D_RIDGE, CONNECTED_2D_INTERIOR, NUMERICAL_FAILURE.

---

## Notes on classification thresholds

- **Strict localized interior basin (Tasks #13, #14):** alpha_peak / alpha_max > 0.5 and
  u_star not at grid boundary and u_width > 0.5 log-units.
- **2D connected component thresholds:** 25% of peak = BROAD_2D_RIDGE usually;
  50% of peak = BOUNDARY_MANIFOLD for all tested top candidates.
- **Numerical failure threshold (Task #14 original):** trace norm deviation > 1e-12.
  Task #15 relaxed to 1e-9 for chi=0 reclassification.
