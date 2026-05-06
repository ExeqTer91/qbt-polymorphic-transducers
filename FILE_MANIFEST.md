# File Manifest

Paper 2: Polymorphic response manifolds in minimal open quantum transducers  
Version: v1.0.0  
Generated: 2026-05-06  
Total files: 118

---

## Root documentation

| File | Role | Size |
|---|---|---|
| `README.md` | Package overview, repository structure, citation | 7.4 KB |
| `REPRODUCIBILITY.md` | Exact commands to reproduce all outputs | 5.0 KB |
| `DATA_DICTIONARY.md` | Definitions for all NPZ/CSV files, symbols, morphology classes | 10.1 KB |
| `CLAIM_AUDIT.md` | Evidence-grounded claim audit (20 claims; Safe/Cautious/Unsafe) | 9.7 KB |
| `FILE_MANIFEST.md` | This file — complete listing of all package files | — |
| `SHA256SUMS.txt` | SHA-256 hashes for all package files | — |
| `CITATION.cff` | Machine-readable citation metadata (CFF 1.2.0) | 1.5 KB |
| `.zenodo.json` | Zenodo deposition metadata | 1.8 KB |
| `LICENSE` | MIT License (source code in `src/`) | 1.1 KB |
| `LICENSE-DATA` | CC-BY-4.0 License (data in `data/`, figures in `figures/`) | 1.2 KB |
| `requirements.txt` | pip-installable dependencies with pinned versions | 102 B |
| `environment.yml` | conda environment specification | 217 B |
| `pip_freeze.txt` | Full pip freeze from reference compute environment | 244 B |
| `python_version.txt` | Python version string from reference environment | 15 B |
| `system_info.txt` | OS and architecture from reference environment | 156 B |

---

## Source code (`src/`)

| File | Role | Source task |
|---|---|---|
| `src/toy_yield_transducer.py` | 4-state 1D toy yield-transducer model (Lindblad, Haberkorn) | Track 1 |
| `src/run_toy_yield_transducer.py` | Runner: all 6 toy yield experiments | Track 1 |
| `src/toy_3d_geometry.py` | Model A (tensor, d=4) and Model B (helix/ring, d=5) core physics | Tasks #9–#16 |
| `src/run_toy_3d_geometry.py` | Runner: initial 3D geometry scan | Task #9 |
| `src/run_strict_1d_reanalysis.py` | Runner: strict 6-category 1D classifier | Task #13 |
| `src/run_morphology_atlas.py` | Runner: 2D ratio-space morphology atlas | Task #14 |
| `src/run_chiral_topology_test.py` | Runner: chiral topology test (chi sweep) | Task #14 |
| `src/run_focused_cleanup.py` | Runner: chi=0 reclassification, refined 2D maps, handedness | Task #15 |
| `src/run_polymorphic_audit.py` | Runner: full polymorphic audit + Model A extended scan | Task #16 |
| `src/orientation_grid.py` | Fibonacci-sphere orientation grid (N=100, analytic, deterministic) | All tracks |
| `src/run_all_paper2.py` | Convenience wrapper: `--from-existing` or `--full` run | Packaging |

---

## Data — NPZ (`data/npz/`)

### Track 1: Toy yield-transducer

| File | Description | Size |
|---|---|---|
| `preflight.npz` | 6 preflight test results (all passed) | 18 KB |
| `exp1_baseline.npz` | Baseline α(u) response curve | 73 KB |
| `exp2_scaling.npz` | Rate-scaling collapse test (λ = 0.1, 10) | 6 KB |
| `exp3_controls.npz` | Structural controls (g₀=0, ε=0, Δ=0) | 7 KB |
| `exp4_noise.npz` | Noise channels (dephasing, flip-flop) | 60 KB |
| `exp5_ensemble.npz` | Lognormal parameter ensemble (σ-grid, N-grid) | 214 KB |
| `exp6_old_toy_ensemble.npz` | Old reversible toy comparison | 3 KB |

### Tasks #9 / #14: Initial 3D scan

| File | Description | Size |
|---|---|---|
| `model_A_tensor_scan.npz` | Model A full 1D scan (162 combos, ax ≤ 0.5) | 111 KB |
| `model_B_helix_scan.npz` | Model B full 1D scan (216 combos, 54 chain + 162 ring) | 182 KB |
| `morphology_atlas.npz` | 2D atlas — morphology per candidate (10 candidates) | 310 KB |
| `uv_phase_maps.npz` | 2D (u,v) ratio-space maps (10 candidates) | 603 KB |
| `chiral_topology_test.npz` | Chiral topology test (chi sweep) | 659 KB |

### Task #13: Strict re-analysis

| File | Description | Size |
|---|---|---|
| `strict_rerank_candidates.npz` | Top-20 strictly localized candidates (34/216 Model B) | 208 KB |

### Task #15: Focused cleanup

| File | Description | Size |
|---|---|---|
| `focused_cleanup_metrics.npz` | Per-candidate chi-variant metrics (idx=155, 158, 208) | 1.9 MB |
| `focused_refined_uv_maps.npz` | High-res 2D maps for top-3 (161×121 grid) | 945 KB |

### Task #16: Polymorphic audit

| File | Description | Size |
|---|---|---|
| `polymorphic_morphology_table.npz` | Full 742-row polymorphic table (Model A + B + toy) | 1.2 MB |
| `polymorphic_uv_maps.npz` | 2D maps for polymorphic candidates | 1.0 MB |
| `model_A_hidden_audit.npz` | Model A extended scan (729 combos, ax > 0.5) | 800 KB |
| `model_A_hidden_uv_maps.npz` | Model A 2D maps for extended-scan candidates | 400 KB |

---

## Data — CSV (`data/csv/`)

### Task #14: Atlas

| File | Description | Size |
|---|---|---|
| `morphology_all_curves.csv` | All 378 1D curve metrics | 110 KB |
| `topology_phase_counts.csv` | Topology/chi phase distribution | 3 KB |
| `uv_component_metrics.csv` | Connected component metrics (Task #14) | 10 KB |
| `orientation_map_summary.csv` | Orientation map summaries | 2 KB |
| `ensemble_morphology_distribution.csv` | Ensemble fractions by candidate | 3 KB |
| `matched_controls_metrics.csv` | Matched mechanistic controls | 4 KB |
| `chiral_topology_all_arms.csv` | All arms from chiral topology test | 14 KB |
| `chiral_topology_ensemble.csv` | Ensemble fractions by chi class | 2 KB |
| `chiral_topology_handedness.csv` | Handedness decomposition | 782 B |
| `chiral_topology_evidence_table.csv` | Evidence table for chi claims | 417 B |

### Task #13: Strict re-analysis

| File | Description | Size |
|---|---|---|
| `strict_all_candidates_metrics.csv` | All 216 candidates under strict classifier | 69 KB |
| `strict_top20_candidates.csv` | Top-20 localized candidates with full params | 7 KB |
| `strict_ensemble_metrics.csv` | Ensemble fractions (σ-grid, N-grid) | 3 KB |
| `strict_matched_controls.csv` | Matched controls for top candidates | 3 KB |
| `strict_rate_scaling_metrics.csv` | Rate-scaling collapse test results | 4 KB |

### Task #15: Focused cleanup

| File | Description | Size |
|---|---|---|
| `focused_cleanup_metrics.csv` | Per-candidate chi-variant metrics | 2 KB |
| `focused_uv_component_metrics.csv` | Component analysis of refined 2D maps | 3 KB |
| `focused_orientation_handedness.csv` | Orientation address by chi sign | 3 KB |

### Task #16: Polymorphic audit

| File | Description | Size |
|---|---|---|
| `polymorphic_morphology_table.csv` | Master 742-row polymorphic table | 118 KB |
| `polymorphic_uv_component_metrics.csv` | Component analysis (Task #16 maps) | 7 KB |
| `polymorphic_orientation_address.csv` | Orientation-address diagnostics | 10 KB |
| `polymorphic_matched_controls.csv` | Matched controls (Task #16) | 10 KB |
| `polymorphic_ensemble_morphology_distribution.csv` | Ensemble fractions (Task #16) | 1 KB |
| `model_A_hidden_audit.csv` | Model A extended scan tabular results (729 rows) | 192 KB |
| `model_A_hidden_uv_component_metrics.csv` | Component metrics for Model A hidden maps | 9 KB |
| `model_A_stress_test.csv` | Model A stress test results | 188 KB |

---

## Figures (`figures/`)

### Priority figures (manuscript candidates)

| File | Description | Task |
|---|---|---|
| `polymorphic_phase_diagram.png` | Unified Model A/B phase diagram | Task #16 |
| `morphology_atlas_summary.png` | Overview of morphology distribution | Task #14 |
| `topology_phase_summary.png` | Chi/topology breakdown | Task #16 |
| `alpha_uv_heatmaps_top_candidates.png` | 2D ratio-space maps (Task #14) | Task #14 |
| `focused_chi0_controls.png` | Chi effect on morphology | Task #15 |
| `focused_refined_uv_maps.png` | High-res 2D maps for top-3 | Task #15 |
| `focused_orientation_handedness.png` | Handedness decomposition | Task #15 |
| `morphology_transition_maps.png` | Chi/topology phase transitions | Task #16 |
| `figure_5_toy_yield_transducer.png` | Toy yield-transducer main figure | Track 1 |
| `figure_5_toy_yield_transducer.tif` | TIFF version (print quality) | Track 1 |

### Additional figures

| File | Description | Task |
|---|---|---|
| `strict_localized_candidates.png` | Top localized candidates (Task #13) | Task #13 |
| `strict_chain_vs_ring.png` | Chain vs ring morphology comparison | Task #13 |
| `strict_chi_handedness.png` | Chi handedness (Task #13) | Task #13 |
| `strict_rate_scaling_curves.png` | Rate-scaling collapse curves | Task #13 |
| `model_A_best_candidates.png` | Model A best candidates (Task #14) | Task #14 |
| `model_B_best_candidates.png` | Model B best candidates (Task #14) | Task #14 |
| `orientation_maps_top_candidates.png` | Orientation maps (Task #14) | Task #14 |
| `chiral_topology_test_summary.png` | Chiral topology test overview | Task #14 |
| `chiral_topology_2d_heatmaps.png` | Chi-resolved 2D heatmaps | Task #14 |
| `polymorphic_uv_heatmaps.png` | 2D heatmaps (Task #16) | Task #16 |
| `polymorphic_orientation_maps.png` | Orientation-address maps (Task #16) | Task #16 |
| `model_A_hidden_uv_maps.png` | Model A 2D maps (extended scan) | Task #16 |
| `toy_yield_preflight.png` | Toy yield preflight figure | Track 1 |
| `toy_yield_2d_ratiomap.png` | Toy yield 2D ratio map | Track 1 |
| `rate_scaling_summary.png` | Rate-scaling summary | Task #13 |

---

## Reports (`reports/`)

| File | Description | Task |
|---|---|---|
| `TOY_YIELD_TRANSDUCER_REPORT.md` | Full validation report for toy yield-transducer | Track 1 |
| `TOY_YIELD_PREFLIGHT.md` | Preflight summary (6 tests passed) | Track 1 |
| `TOY_3D_GEOMETRY_RAW_REPORT.md` | Original 3D geometry scan evidence | Task #9 |
| `TOY_3D_GEOMETRY_STRICT_RERANK.md` | Definitive 1D classification report (34 localized) | Task #13 |
| `TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md` | 2D atlas report (Task #14) | Task #14 |
| `TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` | Focused cleanup + refined 2D maps (Task #15) | Task #15 |
| `POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` | Most comprehensive report; covers Model A extended scan | Task #16 |

---

## Manuscript support (`manuscript_support/`)

| File | Role |
|---|---|
| `PAPER2_RAW_RESULTS_DIGEST.md` | Neutral evidence digest; Sections F (unsafe claims) and G (inspect-first) |
| `PAPER2_COMPUTE_STATUS.md` | Task-by-task compute status (completed / absent / needs inspection) |
| `PAPER2_FILE_INDEX.csv` | Machine-readable file index (103 rows) |
| `PAPER2_FILE_INDEX.md` | Human-readable file index with provenance |
| `CLAUDE_PAPER2_HANDOFF.md` | Handoff document for Claude/GPT evidence-map work |

---

## Raw archives (`raw_archives/`)

Per-task ZIP/tar archives of original output directories. These are the raw outputs
before organization into the canonical `data/` and `figures/` structure.

| File | Source task | Size |
|---|---|---|
| `toy_3d_geometry_results.zip` | Task #9 | 719 KB |
| `qbt-transduction-task14-data.zip` | Task #14 | 10.2 MB |
| `task15_focused_cleanup_results.zip` | Task #15 | 3.3 MB |
| `task16_polymorphic_audit_results.zip` | Task #16 | 7.5 MB |
| `qbt_v3_complete_artifacts.tar.gz` | All v3 artifacts | 4.9 MB |

---

## Excluded from release

The following are **not** included in this release package:
- Paper 1 files (`papers/paper1_rpm_pccp_final/`)
- Run logs from individual task executions (archived in `raw_archives/`)
- The `notes/` run log files from the original computation (archived in `raw_archives/`)
- Any credentials, tokens, or API keys
