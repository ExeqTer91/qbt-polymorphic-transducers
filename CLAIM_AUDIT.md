# Claim Audit

Paper 2: Polymorphic response manifolds in minimal open quantum transducers

---

## Purpose

This document audits every potential manuscript claim against the numerical evidence files
in this package. Each claim is rated **Safe**, **Cautious**, or **Unsafe** and provides
both the safe wording that may appear in the manuscript and, for unsafe claims, the exact
unsafe wording that must not appear.

---

## Claim audit table

| # | Claim | Evidence file | Status | Safe wording | Unsafe wording |
|---|---|---|---|---|---|
| 1 | Model B ring candidates with nonzero χ produce localized interior response basins in 1D parameter projections | `data/npz/strict_rerank_candidates.npz`, `data/csv/strict_top20_candidates.csv`, `reports/TOY_3D_GEOMETRY_STRICT_RERANK.md` | **SAFE** | "34/216 Model B ring candidates with χ≠0 were classified as localized interior basins under strict criteria (Tasks #9, #13, #14); this result is consistent across three independent computational runs." | N/A |
| 2 | χ≠0 appears necessary for localized interior basins in Model B ring topology within the tested grid | `data/csv/strict_top20_candidates.csv`, `data/csv/focused_cleanup_metrics.csv`, `reports/TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` | **CAUTIOUS** | "In the tested parameter grid, all 34 localized interior basin candidates required χ≠0; χ=0 ring candidates showed no localized interior basins under strict classification criteria." | "χ≠0 is necessary for localized basins" [necessity not proven beyond tested grid] |
| 3 | Ring topology correlates with localized interior basins in Model B | `data/csv/morphology_all_curves.csv`, `data/csv/topology_phase_counts.csv`, `reports/TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md` | **CAUTIOUS** | "In the tested Model B scans, localized interior basins were observed exclusively in ring topologies with χ≠0; chain topologies produced broad ridges or multi-peak structures." | "Ring topology causes localized basins" [causation not established] |
| 4 | Model A produces monotonic saturation and orientation-address morphologies in the 162-combo initial scan (ax ≤ 0.5) | `data/npz/model_A_tensor_scan.npz`, `data/csv/morphology_all_curves.csv`, `reports/TOY_3D_GEOMETRY_STRICT_RERANK.md` | **SAFE** | "Model A showed monotonic saturation or orientation-address dominant morphologies in the 162-combo initial scan (ax ≤ 0.5); no localized interior basins were found in this projection." | N/A |
| 5 | Model A shows no interior basin globally | `data/npz/model_A_hidden_audit.npz`, `data/csv/model_A_hidden_audit.csv`, `reports/POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` | **UNSAFE** | See claim #4 and #6 safe wording. | "Model A absent globally", "Model A has no interior basins", "Model A cannot produce localized basins" [Task #16 found 64/729 localized peaks in extended scan] |
| 6 | Model A shows localized interior peaks in an extended scan (ax > 0.5) covering 729 combinations | `data/npz/model_A_hidden_audit.npz`, `data/csv/model_A_hidden_audit.csv` | **CAUTIOUS** | "Model A showed localized interior peaks in 64/729 combinations in an extended scan covering ax > 0.5; these cases require parameter-level inspection before manuscript claims are finalized." | "Model A produces localized basins comparable to Model B" [not systematically characterized] |
| 7 | Model B structured ensemble preserves localized morphology for top candidates | `data/csv/strict_ensemble_metrics.csv`, `data/csv/polymorphic_ensemble_morphology_distribution.csv`, `reports/TOY_3D_GEOMETRY_STRICT_RERANK.md` | **CAUTIOUS** | "The best Model B candidates showed fraction_localized → 1.00 at N=256, σ=0.10; at σ=0.15, fractions ranged from 0.53 to 1.00 depending on the candidate." | "Ensemble robustness confirmed for all candidates" [fraction drops at σ=0.15] |
| 8 | Ensemble fraction = 1.00 proves robustness | `data/csv/strict_ensemble_metrics.csv` | **UNSAFE** | See claim #7 safe wording. | "proves robustness", "fraction = 1.00 confirms stability" [fraction degrades at σ=0.15 and larger N for some candidates] |
| 9 | Rate-scaling collapse supports a universal mechanistic picture for Model B ring basins | `data/csv/strict_rate_scaling_metrics.csv`, `reports/TOY_3D_GEOMETRY_STRICT_RERANK.md` | **UNSAFE** | "The 1D toy yield-transducer passed rate-scaling collapse (RMS < 0.1); Model B ring candidates did not (RMS > 0.467). The rate-scaling behavior of the localized basins requires further analysis." | "universal mechanistic picture", "rate-scaling collapse confirms mechanism", "Model B rate-scaling collapse" [RMS > 0.467 for all top candidates] |
| 10 | The 1D toy yield-transducer passes rate-scaling collapse | `data/npz/exp2_scaling.npz`, `reports/TOY_YIELD_TRANSDUCER_REPORT.md` | **CAUTIOUS** | "The 1D toy yield-transducer showed rate-scaling collapse with RMS < 0.1 for λ=10; at λ=0.1, RMS=0.066." | "rate-scaling collapse confirms the toy model universally" [λ=0.1 gives non-negligible RMS=0.066] |
| 11 | 2D closed interior basins exist in (u,v) ratio space for top candidates | `data/npz/focused_refined_uv_maps.npz`, `data/csv/focused_uv_component_metrics.csv`, `reports/TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` | **UNSAFE** | "In tested 2D (u,v) projections, high-response regions appeared boundary-connected at the 50% threshold level; no closed interior 2D basin was confirmed consistently above this threshold." | "closed 2D basin confirmed", "2D interior basin exists", "CONNECTED_2D_INTERIOR observed" [only BOUNDARY_MANIFOLD and BROAD_2D_RIDGE at ≥ 25% threshold] |
| 12 | 2D scans show boundary-connected high-response manifolds | `data/npz/uv_phase_maps.npz`, `data/npz/focused_refined_uv_maps.npz`, `data/csv/uv_component_metrics.csv`, `data/csv/focused_uv_component_metrics.csv` | **SAFE** | "In all 2D (u,v) ratio-space scans tested (Tasks #14, #15, #16), the high-response region was classified as BOUNDARY_MANIFOLD at the 50% threshold; no CONNECTED_2D_INTERIOR was observed." | N/A |
| 13 | χ sign change affects amplitude, morphology, and orientation address simultaneously | `data/csv/focused_orientation_handedness.csv`, `data/csv/focused_cleanup_metrics.csv`, `figures/focused_orientation_handedness.png` | **CAUTIOUS** | "For the two top candidates examined (idx=155, idx=158), switching χ sign affected both response amplitude and orientation address; whether this is mechanistically general or parameter-specific is not yet resolved." | "χ sign determines orientation address universally" [only two candidates tested] |
| 14 | Orientation-address uniquely identifies each candidate | `data/csv/polymorphic_orientation_address.csv` | **UNSAFE** | "Model B ring candidates produced distinct orientation-address signatures at tested (u,v) points; a full orientation-address map has not been constructed for all candidates." | "orientation-address uniquely identifies", "orientation address is a fingerprint" [OAD varies by test point; full map not constructed] |
| 15 | Ring topology alone (χ=0) is necessary and sufficient for localized basins | `data/csv/strict_top20_candidates.csv`, `data/csv/focused_cleanup_metrics.csv` | **UNSAFE** | See claim #2 safe wording. | "ring topology is sufficient for localized basins", "topology alone determines morphology" [χ=0 ring shows no localized basin in tested grid] |
| 16 | 5-site ring generalizes the 3-site localized basin result | `data/npz/focused_refined_uv_maps.npz` | **UNSAFE** | "A single 5-site ring sanity check showed localized structure (peak α=0.2220 vs 3-site α=0.1749); no systematic N-site study has been completed." | "5-site ring generalizes result", "generalization to larger rings confirmed" [only one candidate tested] |
| 17 | The polymorphic response manifold framework is validated | All evidence files | **UNSAFE** | See claim #18 safe wording for what is actually shown. | "framework validated", "framework confirmed", "proves the polymorphic response manifold" [no evidence file directly validates the framework; all claims are conditional] |
| 18 | Multiple morphology classes coexist in Model B depending on topology and chirality | `data/csv/polymorphic_morphology_table.csv`, `data/csv/morphology_all_curves.csv`, `figures/polymorphic_phase_diagram.png` | **SAFE** | "Model B produced qualitatively distinct response morphologies — including localized interior basins, broad ridges, multi-peak structures, and boundary manifolds — depending on ring/chain topology and χ value." | N/A |
| 19 | Model A and Model B produce qualitatively different morphologies in the initial 162-combo scan | `data/npz/model_A_tensor_scan.npz`, `data/npz/model_B_helix_scan.npz`, `data/csv/morphology_all_curves.csv` | **CAUTIOUS** | "In the initial 162-combo scan (ax ≤ 0.5), Model A predominantly showed monotonic saturation while Model B ring candidates showed localized interior basins; the boundary between model behaviors depends on the parameter ranges tested." | "Model A and Model B are fundamentally different" [extended scans reveal overlap] |
| 20 | All 6 toy yield-transducer preflight tests passed | `data/npz/preflight.npz`, `reports/TOY_YIELD_PREFLIGHT.md` | **SAFE** | "All six preflight validation tests for the 1D toy yield-transducer passed; yield closure and trace conservation hold to machine-precision level." | N/A |

---

## Summary counts

| Status | Count |
|---|---|
| SAFE | 5 |
| CAUTIOUS | 7 |
| UNSAFE | 8 |

---

## Unsafe claim register (do not use in manuscript)

Claims #5, #8, #9, #11, #14, #15, #16, #17 are rated UNSAFE:

| # | Unsafe wording (must not appear) |
|---|---|
| 5 | "Model A absent globally", "Model A has no interior basins" |
| 8 | "proves robustness", "fraction = 1.00 confirms stability" |
| 9 | "universal mechanistic picture", "rate-scaling collapse confirms mechanism for Model B" |
| 11 | "closed 2D basin confirmed", "CONNECTED_2D_INTERIOR observed" |
| 14 | "orientation-address uniquely identifies", "orientation address is a fingerprint" |
| 15 | "ring topology is sufficient for localized basins" |
| 16 | "5-site ring generalizes result", "generalization to larger rings confirmed" |
| 17 | "framework validated", "framework confirmed", "proves the polymorphic response manifold" |

Additionally, the following phrases must not appear anywhere in the manuscript:
"proves", "universal", "biological proof", "PRX Life ready".
