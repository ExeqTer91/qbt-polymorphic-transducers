# TOY 3D GEOMETRY FOCUSED CLEANUP

*Generated: 2026-05-04 20:57:45 UTC*
*Elapsed: 19.7 min*

**Raw data only. No manuscript conclusions drawn.**

---

## 1. Purpose

Focused cleanup of Task #14 morphology atlas results. Three diagnostic gaps addressed:
1. Ring chi=0 may have been falsely classified as NUMERICAL FAILURE due to strict trace threshold
2. 2D alpha(u,v) maps need adaptive refinement around high-response bands
3. Handedness effects under chi -> -chi need separation into amplitude/morphology/orientation changes

## 2. Inputs Used

- Task #14 morphology atlas results
- Top 3 ring candidates: idx=155, 158, 208
- Yield closure threshold: 1e-10
- Trace diagnostic threshold: 1e-09 (informational only)
- Old trace threshold: 1e-12 (was hard fail)
- Orientation grid: N=100 Fibonacci sphere

## 3. Thresholds and Classification Rules

| Parameter | Value | Role |
|-----------|-------|------|
| yield_closure_threshold | 1e-10 | Hard fail: NUMERICAL FAILURE if exceeded |
| trace_diagnostic_threshold | 1e-09 | Informational only; logged but not a failure gate |
| old trace threshold | 1e-12 | Was hard fail in Task #14; now relaxed |

NUMERICAL FAILURE classification requires yield_closure_err > 1e-10 or solver exception.
trace_diagnostic_err between 1e-12 and 1e-9 is reported separately as informational.

## 4. chi=0 Re-analysis

### Candidate idx=155 (chi=60deg)

| Variant | Morph Label | u* | FWHM | Peak alpha | Area | Sign changes | Closure err | Trace err | Fail (new) | Fail (old) | Trace info |
|---------|------------|-----|------|------------|------|-------------|------------|-----------|------------|------------|------------|
| +chi | LOCALIZED INTERIOR PEAK | +0.20 | 2.20 | 0.1142 | 0.3831 | 2 | 7.66e-15 | 1.01e-13 | False | False | False |
| -chi | MULTI-PEAK STRUCTURE | -0.40 | 2.10 | 0.0730 | 0.2871 | 2 | 6.88e-15 | 6.75e-14 | False | False | False |
| chi=0 | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.3506 | 2.3712 | 1 | 9.77e-15 | 3.41e-12 | False | True | True |

### Candidate idx=158 (chi=60deg)

| Variant | Morph Label | u* | FWHM | Peak alpha | Area | Sign changes | Closure err | Trace err | Fail (new) | Fail (old) | Trace info |
|---------|------------|-----|------|------------|------|-------------|------------|-----------|------------|------------|------------|
| +chi | LOCALIZED INTERIOR PEAK | +0.30 | 2.30 | 0.1023 | 0.3473 | 2 | 7.77e-15 | 1.03e-13 | False | False | False |
| -chi | MULTI-PEAK STRUCTURE | -0.40 | 2.20 | 0.0669 | 0.2677 | 2 | 6.99e-15 | 6.22e-14 | False | False | False |
| chi=0 | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.3357 | 2.2897 | 1 | 1.12e-14 | 3.55e-12 | False | True | True |

### Candidate idx=208 (chi=30deg)

| Variant | Morph Label | u* | FWHM | Peak alpha | Area | Sign changes | Closure err | Trace err | Fail (new) | Fail (old) | Trace info |
|---------|------------|-----|------|------------|------|-------------|------------|-----------|------------|------------|------------|
| +chi | LOCALIZED INTERIOR PEAK | +0.20 | 2.00 | 0.0781 | 0.2411 | 2 | 1.07e-14 | 7.90e-14 | False | False | False |
| -chi | MULTI-PEAK STRUCTURE | -0.30 | 1.90 | 0.0488 | 0.1722 | 2 | 8.66e-15 | 1.17e-13 | False | False | False |
| chi=0 | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.2880 | 1.8909 | 1 | 1.38e-14 | 6.09e-12 | False | True | True |

## 5. +chi vs -chi vs 0 Matched Curves

- idx=155: +chi produces LOCALIZED INTERIOR PEAK, -chi produces MULTI-PEAK STRUCTURE, chi=0 produces MULTI-PEAK STRUCTURE
  - chi=0 was NUMERICAL FAILURE under old trace rule (1e-12), reclassified to MULTI-PEAK STRUCTURE under relaxed rule (1e-9 informational)

- idx=158: +chi produces LOCALIZED INTERIOR PEAK, -chi produces MULTI-PEAK STRUCTURE, chi=0 produces MULTI-PEAK STRUCTURE
  - chi=0 was NUMERICAL FAILURE under old trace rule (1e-12), reclassified to MULTI-PEAK STRUCTURE under relaxed rule (1e-9 informational)

- idx=208: +chi produces LOCALIZED INTERIOR PEAK, -chi produces MULTI-PEAK STRUCTURE, chi=0 produces MULTI-PEAK STRUCTURE
  - chi=0 was NUMERICAL FAILURE under old trace rule (1e-12), reclassified to MULTI-PEAK STRUCTURE under relaxed rule (1e-9 informational)

## 6. Refined 2D alpha(u,v) Maps

### Candidate idx=155 (chi=60deg)
- Grid: u [-4.0,4.0] x v [-1.00,2.00] (161x121 = 19481 points)
- Peak alpha = 0.1749 at (u=1.05, v=0.50)
- Closure max = 1.69e-14, Trace max = 2.20e-13
- Failed points: 0

### Candidate idx=158 (chi=60deg)
- Grid: u [-4.0,4.0] x v [-1.00,2.00] (161x121 = 19481 points)
- Peak alpha = 0.1624 at (u=1.05, v=0.50)
- Closure max = 1.59e-14, Trace max = 2.33e-13
- Failed points: 0

### Candidate idx=208 (chi=30deg)
- Grid: u [-4.0,4.0] x v [-1.00,2.00] (161x121 = 19481 points)
- Peak alpha = 0.1564 at (u=1.45, v=0.48)
- Closure max = 2.04e-14, Trace max = 2.87e-13
- Failed points: 0

## 7. Connected Component Metrics

| Candidate | Threshold | Type | Components | Largest class | Largest area | Touches boundary |
|-----------|-----------|------|-----------|--------------|-------------|-----------------|
| 155 | 0.2500 | relative | 1 | BROAD_2D_RIDGE | 7381 | True |
| 155 | 0.5000 | relative | 2 | BOUNDARY_MANIFOLD | 2806 | True |
| 155 | 0.7500 | relative | 1 | BOUNDARY_MANIFOLD | 1369 | True |
| 155 | 0.0000 | absolute | 1 | BROAD_2D_RIDGE | 19481 | True |
| 158 | 0.2500 | relative | 1 | BROAD_2D_RIDGE | 7335 | True |
| 158 | 0.5000 | relative | 2 | BOUNDARY_MANIFOLD | 2682 | True |
| 158 | 0.7500 | relative | 1 | BOUNDARY_MANIFOLD | 1337 | True |
| 158 | 0.0000 | absolute | 1 | BROAD_2D_RIDGE | 19481 | True |
| 208 | 0.2500 | relative | 1 | BROAD_2D_RIDGE | 7851 | True |
| 208 | 0.5000 | relative | 2 | BOUNDARY_MANIFOLD | 2817 | True |
| 208 | 0.7500 | relative | 1 | BOUNDARY_MANIFOLD | 1454 | True |
| 208 | 0.0000 | absolute | 1 | BROAD_2D_RIDGE | 19481 | True |

## 8. 1D Slices from Refined 2D Maps

### Candidate idx=155

| Slice | Peak | Peak loc | FWHM | Morph class | Boundary flag |
|-------|------|----------|------|-------------|---------------|
| v=0.50 | 0.1747 | 1.05 | 8.00 | MULTI-PEAK STRUCTURE | False |
| v=0.00 | 0.1160 | 0.25 | 2.25 | LOCALIZED INTERIOR PEAK | False |
| u=1.05 | 0.1738 | 0.50 | 0.85 | LOCALIZED INTERIOR PEAK | False |

### Candidate idx=158

| Slice | Peak | Peak loc | FWHM | Morph class | Boundary flag |
|-------|------|----------|------|-------------|---------------|
| v=0.50 | 0.1622 | 1.05 | 8.00 | MULTI-PEAK STRUCTURE | False |
| v=0.00 | 0.1038 | 0.25 | 2.20 | LOCALIZED INTERIOR PEAK | False |
| u=1.05 | 0.1613 | 0.50 | 0.85 | LOCALIZED INTERIOR PEAK | False |

### Candidate idx=208

| Slice | Peak | Peak loc | FWHM | Morph class | Boundary flag |
|-------|------|----------|------|-------------|---------------|
| v=0.50 | 0.1557 | 1.55 | 8.00 | MULTI-PEAK STRUCTURE | False |
| v=0.00 | 0.0998 | 0.50 | 4.45 | MULTI-PEAK STRUCTURE | False |
| u=1.45 | 0.1555 | 0.48 | 0.88 | LOCALIZED INTERIOR PEAK | False |

## 9. Handedness Orientation-Address Analysis

### Candidate idx=155 (chi=60deg)
- Handedness summary: **amplitude + morphology + orientation_address**
- Amplitude change fraction: 0.477
- Morphology changed: True
- Orientation address changed: True

| Test point | alpha(+chi) | alpha(-chi) | Diff | Ang max (deg) | Ang min (deg) |
|-----------|-------------|-------------|------|--------------|--------------|
| u_star_v_peak | 0.1749 | 0.0914 | 0.0834 | 0.0 | 40.3 |
| u_low_v_peak | 0.0984 | 0.1054 | 0.0071 | 0.0 | 0.0 |
| u_high_v_peak | 0.1539 | 0.1436 | 0.0103 | 0.0 | 0.0 |
| u_star_v_zero | 0.0813 | 0.0194 | 0.0619 | 19.5 | 0.0 |

### Candidate idx=158 (chi=60deg)
- Handedness summary: **amplitude + morphology + orientation_address**
- Amplitude change fraction: 0.481
- Morphology changed: True
- Orientation address changed: True

| Test point | alpha(+chi) | alpha(-chi) | Diff | Ang max (deg) | Ang min (deg) |
|-----------|-------------|-------------|------|--------------|--------------|
| u_star_v_peak | 0.1624 | 0.0843 | 0.0781 | 0.0 | 43.4 |
| u_low_v_peak | 0.0995 | 0.1067 | 0.0071 | 0.0 | 0.0 |
| u_high_v_peak | 0.1427 | 0.1332 | 0.0096 | 0.0 | 0.0 |
| u_star_v_zero | 0.0736 | 0.0168 | 0.0569 | 0.0 | 0.0 |

### Candidate idx=208 (chi=30deg)
- Handedness summary: **amplitude + morphology**
- Amplitude change fraction: 0.226
- Morphology changed: True
- Orientation address changed: False

| Test point | alpha(+chi) | alpha(-chi) | Diff | Ang max (deg) | Ang min (deg) |
|-----------|-------------|-------------|------|--------------|--------------|
| u_star_v_peak | 0.1564 | 0.1210 | 0.0354 | 0.0 | 0.0 |
| u_low_v_peak | 0.1064 | 0.1110 | 0.0046 | 0.0 | 0.0 |
| u_high_v_peak | 0.1501 | 0.1439 | 0.0062 | 0.0 | 0.0 |
| u_star_v_zero | 0.0805 | 0.0391 | 0.0413 | 0.0 | 0.0 |

## 10. Fold-Symmetry Test

No candidates with phi ~ 2pi/3 tested for fold symmetry.
(All candidates use phi = pi/2, which does not have 3-fold symmetry.)

## 11. Optional 5-Site Ring Sanity Check

- 5-site ring variant of top candidate (idx=155)
- Peak alpha: 0.2220 at (u=4.00, v=1.10)
- 3-site peak for comparison: 0.1749
- Closure max: 4.53e-14
- Trace max: 3.44e-12
- Components @50%: ['BOUNDARY_MANIFOLD', 'BOUNDARY_MANIFOLD']
- Structure persists in 5-site ring
- Runtime: 1.8 min

## 12. Raw Evidence Summary

A. idx=155: chi=0 reclassified from NUMERICAL FAILURE to MULTI-PEAK STRUCTURE under corrected thresholds
A. idx=158: chi=0 reclassified from NUMERICAL FAILURE to MULTI-PEAK STRUCTURE under corrected thresholds
A. idx=208: chi=0 reclassified from NUMERICAL FAILURE to MULTI-PEAK STRUCTURE under corrected thresholds

B. idx=155: +chi and -chi differ in: amplitude + morphology + orientation_address
B. idx=158: +chi and -chi differ in: amplitude + morphology + orientation_address
B. idx=208: +chi and -chi differ in: amplitude + morphology

C. idx=155: refined 2D map @50% shows: BOUNDARY_MANIFOLD, BOUNDARY_MANIFOLD
C. idx=158: refined 2D map @50% shows: BOUNDARY_MANIFOLD, BOUNDARY_MANIFOLD
C. idx=208: refined 2D map @50% shows: BOUNDARY_MANIFOLD, BOUNDARY_MANIFOLD

D. Top 3 candidates after cleanup: idx=155, idx=158, idx=208

E. idx=155: slice at v_peak=MULTI-PEAK STRUCTURE (peak=0.1747), slice at v=0=LOCALIZED INTERIOR PEAK (peak=0.1160) DIFFERENT morphology
E. idx=158: slice at v_peak=MULTI-PEAK STRUCTURE (peak=0.1622), slice at v=0=LOCALIZED INTERIOR PEAK (peak=0.1038) DIFFERENT morphology
E. idx=208: slice at v_peak=MULTI-PEAK STRUCTURE (peak=0.1557), slice at v=0=MULTI-PEAK STRUCTURE (peak=0.0998) SAME morphology

F. Fold-symmetry not applicable (phi=pi/2 candidates)

G. 5-site ring: structure persists (peak=0.2220 vs 3-site=0.1749)

H. Generated files:
  - focused_chi0_controls.png
  - focused_refined_uv_maps.png
  - focused_orientation_handedness.png
  - focused_cleanup_metrics.csv
  - focused_cleanup_metrics.npz
  - focused_refined_uv_maps.npz
  - focused_uv_component_metrics.csv
  - focused_orientation_handedness.csv

## 13. Open Questions

1. Does the chi=0 reclassification change the overall morphology count?
2. Are the BOUNDARY_MANIFOLD components in refined 2D maps genuine structure or grid-edge artifacts?
3. Does the handedness orientation change persist across v values?
4. Would higher N_orient (300+) change the fold-symmetry scores?
5. Does the 5-site ring effect scale with ring size?

---

*Raw data only. No manuscript conclusions drawn.*
