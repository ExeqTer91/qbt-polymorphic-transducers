# Polymorphic Response Manifold Audit

Generated: 2026-05-05 00:45:51 UTC
Elapsed: 35.0 min (34.6 min main audit + 2.3 min toy 2D patch)

## 0. Scope and Conventions

This document reports raw evidence from the polymorphic response manifold audit.
All observations are bounded to the tested parameter projections.
Where a morphology category does not appear in a scan, the record states
"not observed in tested projection" — no claims about the broader parameter space.

Morphology categories (11 unified):
  1D: NO RESPONSE, MONOTONIC SATURATION, BOUNDARY SHELF,
      BROAD RESPONSE RIDGE, LOCALIZED INTERIOR PEAK, MULTI-PEAK STRUCTURE, NUMERICAL FAILURE
  2D: BOUNDARY MANIFOLD, BROAD 2D RIDGE, CONNECTED 2D INTERIOR
  Orientation: ORIENTATION-ADDRESS DOMINANT

NUMERICAL FAILURE: yield_closure_err > 1e-10 only.

## 1-3. Model A/B/Toy 1D Morphology Overview

| Morphology | Model A | Model B | 1D toy-yield |
|-----------|---------|---------|--------------|
| NO RESPONSE | 27 | 0 | 1 |
| MONOTONIC SATURATION | 539 | 0 | 2 |
| BOUNDARY SHELF | 0 | 0 | 0 |
| BROAD RESPONSE RIDGE | 85 | 0 | 0 |
| LOCALIZED INTERIOR PEAK | 64 | 3 | 0 |
| MULTI-PEAK STRUCTURE | 14 | 6 | 1 |
| NUMERICAL FAILURE | 0 | 0 | 0 |

## 4. Polymorphic Morphology Table (excerpt)

| Model | Candidate | Morphology | Peak alpha | Closure err |
|-------|-----------|-----------|------------|-------------|
| Model A |  | NO RESPONSE | 0.0000 | 2.22e-16 |
| Model A |  | MONOTONIC SATURATION | 0.4698 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7620 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5870 | 3.33e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5772 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7624 | 5.55e-16 |
| Model A |  | MONOTONIC SATURATION | 0.8266 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7773 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7372 | 6.66e-16 |
| Model A |  | LOCALIZED INTERIOR PEAK | 0.0033 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.4698 | 7.77e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7621 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5870 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5772 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7624 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.8266 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7773 | 5.55e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7372 | 5.55e-16 |
| Model A |  | LOCALIZED INTERIOR PEAK | 0.0081 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.4698 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7621 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5870 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.5772 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7624 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.8266 | 4.44e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7773 | 7.77e-16 |
| Model A |  | MONOTONIC SATURATION | 0.7372 | 5.55e-16 |
| Model A |  | NO RESPONSE | 0.0000 | 5.55e-16 |
| Model A |  | MONOTONIC SATURATION | 0.6216 | 6.66e-16 |
| Model A |  | MONOTONIC SATURATION | 0.8097 | 6.66e-16 |
... total 742 rows (see polymorphic_morphology_table.csv)

## 5. 1D Toy-Yield Transducer Results

1D toy model rows in morphology table: 4
1D toy morphology distribution: {'MONOTONIC SATURATION': 2, 'MULTI-PEAK STRUCTURE': 1, 'NO RESPONSE': 1}

## 6. Topology/Chirality Phase Transitions (Model B)

Total arm/candidate combinations scanned: 18
Ring topology arms: 15 — ring morphology: {'MULTI-PEAK STRUCTURE': 10, 'LOCALIZED INTERIOR PEAK': 5}
See figures_v3/toy_3d_geometry/morphology_transition_maps.png

## 7. Polymorphic 2D Ratio-Space Maps

2D connected-component classes at threshold=0.25 (Model A/B maps):
  BROAD 2D RIDGE: 8 component(s).

1D toy-yield transducer 2D alpha(u,v) map (actual toy model, compute_alpha_scan):
  v-axis = log10(k0 / g0_default), v in [-2, 2] (61 points)
  u-axis = ratio parameter u in [-4, 4] (81 points)
  Global peak alpha = 0.2495 (below standard threshold=0.25).
  Components at threshold=0.10: {'BOUNDARY MANIFOLD': 1}.
  Stored as toy_yield_2d in polymorphic_uv_maps.npz.
  See figures_v3/toy_3d_geometry/toy_yield_2d_ratiomap.png

2D component summary (threshold=0.25, 8 rows shown):

| Map key | Class | Area (cells) | Centroid (u,v) | Max alpha |
|---------|-------|--------------|----------------|-----------|
| B_208_chain_chi0 | BROAD 2D RIDGE | 1322 | (2.41,-0.73) | 0.4991 |
| B_155_chain_chi0 | BROAD 2D RIDGE | 1727 | (1.91,-0.74) | 0.4995 |
| B_158_chain_chi0 | BROAD 2D RIDGE | 1695 | (1.95,-0.74) | 0.4869 |
| B_155_ring_chi0 | BROAD 2D RIDGE | 3513 | (0.03,-0.58) | 0.5166 |
| B_158_ring_chi0 | BROAD 2D RIDGE | 3503 | (0.03,-0.59) | 0.5125 |
| toy_representative_cha | BROAD 2D RIDGE | 1727 | (1.91,-0.74) | 0.4995 |
| B_208_chain_chi0_refin | BROAD 2D RIDGE | 8107 | (2.35,-1.25) | 0.4991 |
| B_155_chain_chi0_refin | BROAD 2D RIDGE | 10869 | (1.78,-1.25) | 0.4995 |

## 8. Orientation-Address Diagnostics

Tested orientation checkpoints: 36
ORIENTATION-ADDRESS DOMINANT (alpha_at_point > 0.05): 17 of 36.
  OAD counts by candidate: A_pi197:3, A_pi206:3, A_pi458:3, B_155:2, B_158:4, B_208:2.

| Model | Candidate | Chi | Test point | alpha | Class |
|-------|-----------|-----|-----------|-------|-------|
| B | B_155 | +chi | u_star | 0.1165 | ORIENTATION-ADDRESS DOMINANT |
| B | B_155 | +chi | low_u | 0.0213 | WEAK |
| B | B_155 | +chi | high_u | 0.0389 | WEAK |
| B | B_155 | +chi | best_2d_centroid | 0.0056 | WEAK |
| B | B_155 | -chi | u_star | 0.0742 | ORIENTATION-ADDRESS DOMINANT |
| B | B_155 | -chi | low_u | 0.0240 | WEAK |
| B | B_155 | -chi | high_u | 0.0344 | WEAK |
| B | B_155 | -chi | best_2d_centroid | 0.0036 | WEAK |
| B | B_158 | +chi | u_star | 0.1042 | ORIENTATION-ADDRESS DOMINANT |
| B | B_158 | +chi | low_u | 0.0216 | WEAK |
| B | B_158 | +chi | high_u | 0.0355 | WEAK |
| B | B_158 | +chi | best_2d_centroid | 0.0731 | ORIENTATION-ADDRESS DOMINANT |
| B | B_158 | -chi | u_star | 0.0682 | ORIENTATION-ADDRESS DOMINANT |
| B | B_158 | -chi | low_u | 0.0244 | WEAK |
| B | B_158 | -chi | high_u | 0.0314 | WEAK |
| B | B_158 | -chi | best_2d_centroid | 0.0607 | ORIENTATION-ADDRESS DOMINANT |
| B | B_208 | +chi | u_star | 0.0798 | ORIENTATION-ADDRESS DOMINANT |
| B | B_208 | +chi | low_u | 0.0114 | WEAK |
| B | B_208 | +chi | high_u | 0.0219 | WEAK |
| B | B_208 | +chi | best_2d_centroid | 0.0020 | WEAK |
| B | B_208 | -chi | u_star | 0.0501 | ORIENTATION-ADDRESS DOMINANT |
| B | B_208 | -chi | low_u | 0.0131 | WEAK |
| B | B_208 | -chi | high_u | 0.0190 | WEAK |
| B | B_208 | -chi | best_2d_centroid | 0.0005 | WEAK |
| A | A_pi206 | tensor-only | u_star | 0.9189 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi206 | tensor-only | low_u | 0.9187 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi206 | tensor-only | high_u | 0.0003 | WEAK |
| A | A_pi206 | tensor-only | best_2d_centroid | 0.9189 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi197 | tensor-only | u_star | 0.9189 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi197 | tensor-only | low_u | 0.9187 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi197 | tensor-only | high_u | 0.0003 | WEAK |
| A | A_pi197 | tensor-only | best_2d_centroid | 0.9189 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi458 | tensor-only | u_star | 0.9189 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi458 | tensor-only | low_u | 0.9187 | ORIENTATION-ADDRESS DOMINANT |
| A | A_pi458 | tensor-only | high_u | 0.0003 | WEAK |
| A | A_pi458 | tensor-only | best_2d_centroid | 0.9189 | ORIENTATION-ADDRESS DOMINANT |

## 9. Matched Mechanistic Controls

| Control type | Count | Morphologies observed |
|-------------|-------|----------------------|
| Equal-sinks (k1=k2=k0) | 8 | {'MONOTONIC SATURATION': 8} |
| One-sink-removed (k2→0) | 3 | {'MONOTONIC SATURATION': 3} |
| Nominal | 43 | {'LOCALIZED INTERIOR PEAK': 3, 'MULTI-PEAK STRUCTURE': 9, 'MONOTONIC SATURATION': 17, 'NO RESPONSE': 13, 'BROAD RESPONSE RIDGE': 1} |

## 10. Structured Ensemble Distribution

| Model | N | sigma | Morphology | Count | Fraction |
|-------|---|-------|-----------|-------|---------|
| Model B | 64 | 0.1 | LOCALIZED INTERIOR PEAK | 64 | 1.00 |
| Model B | 64 | 0.15 | LOCALIZED INTERIOR PEAK | 64 | 1.00 |
| Model B | 128 | 0.1 | LOCALIZED INTERIOR PEAK | 128 | 1.00 |
| Model B | 128 | 0.15 | LOCALIZED INTERIOR PEAK | 128 | 1.00 |
| Model A | 64 | 0.1 | MONOTONIC SATURATION | 64 | 1.00 |
| Model A | 64 | 0.15 | MONOTONIC SATURATION | 64 | 1.00 |
| Model A | 128 | 0.1 | MONOTONIC SATURATION | 128 | 1.00 |
| Model A | 128 | 0.15 | MONOTONIC SATURATION | 128 | 1.00 |

## 11. Numerical Diagnostics Summary

NUMERICAL FAILURE (yield_closure_err > 1e-10): 0 across all tested projections.
No NUMERICAL FAILURE assigned for trace drift alone.

## 12. Output File Manifest

See SHA256_POLYMORPHIC_AUDIT_MANIFEST.txt for checksums.

## 13. Final Questions A-K

Answers are bounded to the tested projections only.

**A. Which morphology classes were observed in the tested Model A 1D projection?**
  Observed: BROAD RESPONSE RIDGE, LOCALIZED INTERIOR PEAK, MONOTONIC SATURATION, MULTI-PEAK STRUCTURE, NO RESPONSE.
  Not observed in tested projection: BOUNDARY SHELF, NUMERICAL FAILURE.

**B. Which morphology classes were observed in Model B ring topology (all chi values)?**
  Scope: ring topology only (15 arm/candidate combinations).
  Observed: LOCALIZED INTERIOR PEAK, MULTI-PEAK STRUCTURE.
  LOCALIZED INTERIOR PEAK: 5 ring arm(s).
  MULTI-PEAK STRUCTURE: 10 ring arm(s).
  Not observed in tested ring projection: NO RESPONSE, MONOTONIC SATURATION, BOUNDARY SHELF, BROAD RESPONSE RIDGE, NUMERICAL FAILURE.

**C. How does removing ring topology (chain control) affect morphology?**
  Ring morphologies: {'MULTI-PEAK STRUCTURE': 10, 'LOCALIZED INTERIOR PEAK': 5}.
  Chain (ring-removed) morphologies: {'MONOTONIC SATURATION': 2, 'BROAD RESPONSE RIDGE': 1}.

**D. What 2D component classes appear in the ratio-space maps (threshold=0.25)?**
  At threshold=0.25 (Model A/B maps):
    BROAD 2D RIDGE: 8 component(s).
  Toy 2D (actual toy_yield_transducer): peak_alpha=0.2495 (below 0.25).
  Toy 2D at threshold=0.10: {'BOUNDARY MANIFOLD': 1}.
  All 2D classes observed (combined): BOUNDARY MANIFOLD, BROAD 2D RIDGE.

**E. Does orientation address (alpha > 0.05 at test points) appear?**
  Tested orientation checkpoints: 36.
  ORIENTATION-ADDRESS DOMINANT (alpha_at_point > 0.05): 17 of 36.
  OAD by candidate: A_pi197:3, A_pi206:3, A_pi458:3, B_155:2, B_158:4, B_208:2.

**F. What do equal-sinks controls show vs nominal controls?**
  Equal-sinks (k1=k2=k0) morphologies: {'MONOTONIC SATURATION': 8}.
  Nominal control morphologies: {'LOCALIZED INTERIOR PEAK': 3, 'MULTI-PEAK STRUCTURE': 9, 'MONOTONIC SATURATION': 17, 'NO RESPONSE': 13, 'BROAD RESPONSE RIDGE': 1}.

**G. What do one-sink-removed controls show?**
  One-sink-removed (k2→0) morphologies: {'MONOTONIC SATURATION': 3}.

**H. What is the ensemble morphology distribution (N=128) for the best Model B candidate?**
  sigma=0.1:
    LOCALIZED INTERIOR PEAK: 128/128 = 1.00
  sigma=0.15:
    LOCALIZED INTERIOR PEAK: 128/128 = 1.00
  Wilson 95% CI (frac_interior, sigma=0.1): [0.971, 1.000]

**I. What is the ensemble morphology distribution (N=128) for the best Model A candidate?**
  sigma=0.1:
    MONOTONIC SATURATION: 128/128 = 1.00
  sigma=0.15:
    MONOTONIC SATURATION: 128/128 = 1.00

**J. Were any NUMERICAL FAILURE cases observed across all tested projections?**
  Total NUMERICAL FAILURE (yield_closure_err > 1e-10): 0.
  No NUMERICAL FAILURE observed in any tested projection.

**K. What is the unified morphology distribution across all three models?**
  BROAD RESPONSE RIDGE: 85 (across Model A, Model B, and 1D toy combined).
  LOCALIZED INTERIOR PEAK: 67 (across Model A, Model B, and 1D toy combined).
  MONOTONIC SATURATION: 541 (across Model A, Model B, and 1D toy combined).
  MULTI-PEAK STRUCTURE: 21 (across Model A, Model B, and 1D toy combined).
  NO RESPONSE: 28 (across Model A, Model B, and 1D toy combined).

## Allowed Wording Notes

This report uses "not observed in tested projection" language throughout.
Broad ridges and boundary manifolds are first-class morphology outcomes.
Morphology labels are descriptive only. No scientific conclusions drawn.
