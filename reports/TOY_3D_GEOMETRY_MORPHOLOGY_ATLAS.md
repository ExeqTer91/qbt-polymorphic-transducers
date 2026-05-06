# TOY 3D GEOMETRY MORPHOLOGY ATLAS

*Generated: 2026-05-04 18:32:03 UTC*
*Elapsed: 31.0 min*

**This is a morphology atlas only. It does not claim the 3D intuition is validated or invalidated yet. It reports raw morphology differences and open questions.**

---

## 1. Why This Morphology Atlas Is Needed

The Task #13 strict 1D re-analysis classified 34/216 Model B candidates as
LOCALIZED INTERIOR BASIN, but worked only in the 1D u = log10(k1/k2) space.
The real response basin might live in the 2D ratio-space (u, v) where
v = log10(k0/t). This atlas extends the analysis to 2D, adds matched
mechanistic controls, orientation maps, and ensemble distributions, giving
a raw picture of what the 3D geometry produces without bias.

## 2. Existing 1D Run Summary (from Task #13)

- Model A: 162 combos, all MONOTONIC SATURATION
- Model B: 216 combos
  - LOCALIZED INTERIOR PEAK: 34 (chain: 0, ring: 34)
  - BROAD RESPONSE RIDGE: 16 (chain: 16, ring: 0)
  - MULTI-PEAK STRUCTURE: 68
  - BOUNDARY SHELF: 5
  - MONOTONIC SATURATION: 30
  - NUMERICAL FAILURE: 63
- 1D toy: **MONOTONIC SATURATION** (u*=-0.50, FWHM=0.71, peak=0.1388)
- 1D toy 2D scan: peak alpha(u,v) = 0.2495 at (u=-4.00, v=0.27)

## 3. Curve Morphology Counts

### Classification Scheme

| Category | Criteria |
|----------|----------|
| LOCALIZED INTERIOR PEAK | Interior u*, peak>1e-6, sign changes>=1, both half-max crossings, FWHM < 50% range |
| BROAD RESPONSE RIDGE | Interior u*, sign changes>=1, peak>1e-6, but FWHM >= 50% or missing crossing |
| MULTI-PEAK STRUCTURE | >1 local maximum above 25% of global peak |
| BOUNDARY SHELF | u* in boundary 5% margin |
| MONOTONIC SATURATION | No derivative sign change (after tolerance) |
| NO RESPONSE | Peak alpha < 1e-6 |
| NUMERICAL FAILURE | Closure error > 1e-10 or trace error > 1e-12 |

### Model A

- MONOTONIC SATURATION: 162/162

### Model B

- LOCALIZED INTERIOR PEAK: 34/216
- BROAD RESPONSE RIDGE: 16/216
- MULTI-PEAK STRUCTURE: 68/216
- BOUNDARY SHELF: 5/216
- MONOTONIC SATURATION: 30/216
- NUMERICAL FAILURE: 63/216

## 4. Topology/Phase Dependence

| Topology | chi(deg) | Total | Localized | Broad | Multi-peak | Boundary | Monotonic |
|----------|----------|-------|-----------|-------|------------|----------|-----------|
| chain | 0 | 54 | 0 | 16 | 0 | 5 | 30 |
| ring | 0 | 54 | 0 | 0 | 0 | 0 | 0 |
| ring | 30 | 54 | 11 | 0 | 37 | 0 | 0 |
| ring | 60 | 54 | 23 | 0 | 31 | 0 | 0 |

Chain localized: 0. Ring localized: 34 (chi=0: 0, chi!=0: 34).


## 5. 2D Ratio-Space Maps

10 candidates scanned in 2D (u,v) space.

| # | Bucket | Morph label | Topology | chi(deg) | 2D peak | peak (u,v) | Components @50% |
|---|--------|------------|----------|----------|---------|-----------|-----------------|
| 0 | top_localized | LOCALIZED INTERIOR P | ring | 60 | 0.1749 | (1.00, 0.50) | BOUNDARY MANIFOLD(area=70); BOUNDARY MANIFOLD(area=360) |
| 1 | top_localized | LOCALIZED INTERIOR P | ring | 60 | 0.1623 | (1.00, 0.50) | BOUNDARY MANIFOLD(area=93); BOUNDARY MANIFOLD(area=345) |
| 2 | top_localized | LOCALIZED INTERIOR P | ring | 30 | 0.1557 | (1.50, 0.50) | BOUNDARY MANIFOLD(area=134); BOUNDARY MANIFOLD(area=348) |
| 3 | top_broad | BROAD RESPONSE RIDGE | chain | 0 | 0.4929 | (3.60, -1.20) | BOUNDARY MANIFOLD(area=456) |
| 4 | top_broad | BROAD RESPONSE RIDGE | chain | 0 | 0.4911 | (3.50, -1.10) | BOUNDARY MANIFOLD(area=428) |
| 5 | top_broad | BROAD RESPONSE RIDGE | chain | 0 | 0.4868 | (3.20, -1.10) | BOUNDARY MANIFOLD(area=465); CONNECTED 2D BASIN(area=1) |
| 6 | phase_dep | LOCALIZED INTERIOR P | ring | 30 | 0.1388 | (1.50, 0.50) | BOUNDARY MANIFOLD(area=215); BOUNDARY MANIFOLD(area=412) |
| 7 | phase_dep | LOCALIZED INTERIOR P | ring | 30 | 0.1468 | (1.50, 0.50) | BOUNDARY MANIFOLD(area=149); BOUNDARY MANIFOLD(area=340) |
| 8 | contrast | BROAD RESPONSE RIDGE | chain | 0 | 0.4863 | (2.50, -1.00) | BOUNDARY MANIFOLD(area=550); CONNECTED 2D BASIN(area=1); CONNECTED 2D BASIN(area=1) |
| 9 | extra_localized | LOCALIZED INTERIOR P | ring | 30 | 0.1309 | (1.60, 0.50) | BOUNDARY MANIFOLD(area=226); BOUNDARY MANIFOLD(area=337) |

### Grid-Refinement Stability

| idx | Coarse peak | Fine peak | du shift | dv shift | Coarse interior | Fine interior |
|-----|------------|-----------|----------|----------|----------------|---------------|
| 53 | 0.4929 | 0.4930 | 0.100 | 0.050 | False | True |
| 48 | 0.4911 | 0.4913 | 0.100 | 0.050 | False | True |
| 52 | 0.4868 | 0.4870 | 0.050 | 0.100 | True | True |

## 6. Matched Controls

### Candidate 1: LOCALIZED INTERIOR PEAK ring chi=60deg amp=0.1142

| Control | Label | u* | FWHM | Peak alpha |
|---------|-------|-----|------|------------|
| chi_positive | LOCALIZED INTERIOR PEAK | +0.20 | 2.20 | 0.1142 |
| chi_negative | MULTI-PEAK STRUCTURE | -0.40 | 2.10 | 0.0730 |
| chi_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.3506 |
| chain_match | MONOTONIC SATURATION | +4.00 | 3.50 | 0.4440 |
| eta_zero | NO RESPONSE | -4.00 | 0.00 | 0.0000 |
| t_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.7927 |

### Candidate 2: LOCALIZED INTERIOR PEAK ring chi=60deg amp=0.1023

| Control | Label | u* | FWHM | Peak alpha |
|---------|-------|-----|------|------------|
| chi_positive | LOCALIZED INTERIOR PEAK | +0.30 | 2.30 | 0.1023 |
| chi_negative | MULTI-PEAK STRUCTURE | -0.40 | 2.20 | 0.0669 |
| chi_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.3357 |
| chain_match | BROAD RESPONSE RIDGE | +2.60 | 3.40 | 0.4323 |
| eta_zero | NO RESPONSE | -4.00 | 0.00 | 0.0000 |
| t_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.7688 |

### Candidate 3: LOCALIZED INTERIOR PEAK ring chi=30deg amp=0.0781

| Control | Label | u* | FWHM | Peak alpha |
|---------|-------|-----|------|------------|
| chi_positive | LOCALIZED INTERIOR PEAK | +0.20 | 2.00 | 0.0781 |
| chi_negative | MULTI-PEAK STRUCTURE | -0.30 | 1.90 | 0.0488 |
| chi_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.2880 |
| chain_match | MONOTONIC SATURATION | +4.00 | 2.80 | 0.4838 |
| eta_zero | NO RESPONSE | -4.00 | 0.00 | 0.0000 |
| t_zero | NUMERICAL FAILURE | +4.00 | 8.00 | 0.7928 |

### Candidate 4: BROAD RESPONSE RIDGE chain chi=0deg amp=0.4779

| Control | Label | u* | FWHM | Peak alpha |
|---------|-------|-----|------|------------|
| chain_match | BROAD RESPONSE RIDGE | +3.50 | 2.60 | 0.4779 |
| eta_zero | NO RESPONSE | -4.00 | 0.00 | 0.0000 |
| t_zero | NUMERICAL FAILURE | +1.70 | 4.30 | 0.0000 |

### Candidate 5: BROAD RESPONSE RIDGE chain chi=0deg amp=0.4763

| Control | Label | u* | FWHM | Peak alpha |
|---------|-------|-----|------|------------|
| chain_match | BROAD RESPONSE RIDGE | +3.40 | 2.70 | 0.4763 |
| eta_zero | NO RESPONSE | -4.00 | 0.00 | 0.0000 |
| t_zero | NUMERICAL FAILURE | +1.60 | 4.10 | 0.0000 |


## 7. Orientation Maps

### Candidate 1: LOCALIZED INTERIOR PEAK ring chi=60deg

| u_label | u_val | Y1 range | Max orient idx | Min orient idx |
|---------|-------|----------|----------------|----------------|
| u_star | +0.20 | 0.1165 | 68 | 53 |
| u_low | -3.50 | 0.0213 | 77 | 58 |
| u_high | +3.50 | 0.0389 | 55 | 83 |
| chi_neg_ustar | +0.20 | 0.0532 | 60 | 45 |

Chi handedness at u*: +chi range=0.1165, -chi range=0.0532

### Candidate 2: LOCALIZED INTERIOR PEAK ring chi=60deg

| u_label | u_val | Y1 range | Max orient idx | Min orient idx |
|---------|-------|----------|----------------|----------------|
| u_star | +0.30 | 0.1042 | 68 | 53 |
| u_low | -3.50 | 0.0216 | 65 | 71 |
| u_high | +3.50 | 0.0355 | 68 | 36 |
| chi_neg_ustar | +0.30 | 0.0422 | 73 | 66 |

Chi handedness at u*: +chi range=0.1042, -chi range=0.0422

### Candidate 3: LOCALIZED INTERIOR PEAK ring chi=30deg

| u_label | u_val | Y1 range | Max orient idx | Min orient idx |
|---------|-------|----------|----------------|----------------|
| u_star | +0.20 | 0.0798 | 68 | 53 |
| u_low | -3.50 | 0.0114 | 77 | 58 |
| u_high | +3.50 | 0.0219 | 55 | 83 |
| chi_neg_ustar | +0.20 | 0.0360 | 60 | 53 |

Chi handedness at u*: +chi range=0.0798, -chi range=0.0360

### Candidate 4: BROAD RESPONSE RIDGE chain chi=0deg

| u_label | u_val | Y1 range | Max orient idx | Min orient idx |
|---------|-------|----------|----------------|----------------|
| u_star | +3.50 | 0.4783 | 76 | 88 |
| u_low | -3.50 | 0.0000 | 76 | 88 |
| u_high | +3.50 | 0.4783 | 76 | 88 |

### Candidate 5: BROAD RESPONSE RIDGE chain chi=0deg

| u_label | u_val | Y1 range | Max orient idx | Min orient idx |
|---------|-------|----------|----------------|----------------|
| u_star | +3.40 | 0.4767 | 60 | 75 |
| u_low | -3.50 | 0.0001 | 60 | 75 |
| u_high | +3.50 | 0.4766 | 60 | 75 |


## 8. Ensemble Morphology Distribution

| Cand | Base Label | sigma | N | Localized | CI 95% | Broad | Multi-peak | mean u* | mean FWHM |
|------|-----------|-------|---|-----------|--------|-------|------------|---------|-----------|
| 1 | BROAD RESPONSE RIDGE | 0.1 | 64 | 0.000 | 0.000-0.057 | 0.703 | 0.000 | 3.37 | 2.70 |
| 1 | BROAD RESPONSE RIDGE | 0.1 | 128 | 0.000 | 0.000-0.029 | 0.672 | 0.000 | 3.40 | 2.71 |
| 1 | BROAD RESPONSE RIDGE | 0.1 | 256 | 0.000 | 0.000-0.015 | 0.668 | 0.000 | 3.38 | 2.72 |
| 1 | BROAD RESPONSE RIDGE | 0.15 | 64 | 0.000 | 0.000-0.057 | 0.688 | 0.000 | 3.41 | 2.71 |
| 1 | BROAD RESPONSE RIDGE | 0.15 | 128 | 0.000 | 0.000-0.029 | 0.633 | 0.000 | 3.44 | 2.72 |
| 1 | BROAD RESPONSE RIDGE | 0.15 | 256 | 0.000 | 0.000-0.015 | 0.641 | 0.000 | 3.42 | 2.73 |
| 2 | BROAD RESPONSE RIDGE | 0.1 | 64 | 0.047 | 0.016-0.129 | 0.875 | 0.000 | 2.79 | 3.42 |
| 2 | BROAD RESPONSE RIDGE | 0.1 | 128 | 0.039 | 0.017-0.088 | 0.891 | 0.000 | 2.81 | 3.43 |
| 2 | BROAD RESPONSE RIDGE | 0.1 | 256 | 0.047 | 0.027-0.080 | 0.883 | 0.000 | 2.79 | 3.44 |
| 2 | BROAD RESPONSE RIDGE | 0.15 | 64 | 0.031 | 0.009-0.107 | 0.859 | 0.000 | 2.87 | 3.42 |
| 2 | BROAD RESPONSE RIDGE | 0.15 | 128 | 0.031 | 0.012-0.078 | 0.883 | 0.000 | 2.87 | 3.43 |
| 2 | BROAD RESPONSE RIDGE | 0.15 | 256 | 0.047 | 0.027-0.080 | 0.867 | 0.000 | 2.85 | 3.45 |
| 3 | LOCALIZED INTERIOR P | 0.1 | 64 | 0.969 | 0.893-0.991 | 0.000 | 0.031 | 0.25 | 2.32 |
| 3 | LOCALIZED INTERIOR P | 0.1 | 128 | 0.977 | 0.933-0.992 | 0.000 | 0.023 | 0.25 | 2.30 |
| 3 | LOCALIZED INTERIOR P | 0.1 | 256 | 0.977 | 0.950-0.989 | 0.000 | 0.023 | 0.25 | 2.30 |
| 3 | LOCALIZED INTERIOR P | 0.15 | 64 | 0.859 | 0.754-0.924 | 0.000 | 0.141 | 0.26 | 2.37 |
| 3 | LOCALIZED INTERIOR P | 0.15 | 128 | 0.859 | 0.789-0.909 | 0.000 | 0.141 | 0.26 | 2.36 |
| 3 | LOCALIZED INTERIOR P | 0.15 | 256 | 0.883 | 0.838-0.917 | 0.000 | 0.117 | 0.26 | 2.35 |
| 4 | LOCALIZED INTERIOR P | 0.1 | 64 | 0.766 | 0.649-0.853 | 0.000 | 0.234 | 0.28 | 2.31 |
| 4 | LOCALIZED INTERIOR P | 0.1 | 128 | 0.781 | 0.702-0.844 | 0.000 | 0.219 | 0.28 | 2.30 |
| 4 | LOCALIZED INTERIOR P | 0.1 | 256 | 0.809 | 0.756-0.852 | 0.000 | 0.191 | 0.28 | 2.29 |
| 4 | LOCALIZED INTERIOR P | 0.15 | 64 | 0.672 | 0.550-0.774 | 0.000 | 0.328 | 0.29 | 2.39 |
| 4 | LOCALIZED INTERIOR P | 0.15 | 128 | 0.688 | 0.603-0.761 | 0.000 | 0.312 | 0.28 | 2.38 |
| 4 | LOCALIZED INTERIOR P | 0.15 | 256 | 0.703 | 0.644-0.756 | 0.000 | 0.297 | 0.28 | 2.37 |
| 5 | LOCALIZED INTERIOR P | 0.1 | 64 | 1.000 | 0.943-1.000 | 0.000 | 0.000 | 0.20 | 2.06 |
| 5 | LOCALIZED INTERIOR P | 0.1 | 128 | 1.000 | 0.971-1.000 | 0.000 | 0.000 | 0.20 | 2.06 |
| 5 | LOCALIZED INTERIOR P | 0.1 | 256 | 1.000 | 0.985-1.000 | 0.000 | 0.000 | 0.20 | 2.06 |
| 5 | LOCALIZED INTERIOR P | 0.15 | 64 | 1.000 | 0.943-1.000 | 0.000 | 0.000 | 0.20 | 2.12 |
| 5 | LOCALIZED INTERIOR P | 0.15 | 128 | 0.992 | 0.957-0.999 | 0.000 | 0.008 | 0.20 | 2.11 |
| 5 | LOCALIZED INTERIOR P | 0.15 | 256 | 0.984 | 0.961-0.994 | 0.000 | 0.016 | 0.20 | 2.12 |

## 9. Raw Evidence Table

A. **How many Model A candidates show interior structure?** 0/162
B. **How many Model B candidates show localized interior peaks?** 34/216 (all ring topology: 34/34)
C. **How many show broad response ridges?** 16/216
D. **Does nonzero chi matter?** Ring chi!=0 localized: 34; Ring chi=0 localized: 0; Chain localized: 0
E. **Does the 1D toy show similar structure?** 1D toy is MONOTONIC SATURATION.
F. **2D ratio-space: any connected interior basins?** 3 at 50% threshold across 10 scans
G. **Matched controls: how many kill the response?** 5 eta=0 or t->0 controls lose interior structure
H. **Orientation maps:** 5 candidates mapped.

## 10. Open Questions

1. Is the ring + nonzero chi ingredient truly necessary, or just correlated?
2. Do the 2D basin structures survive at different t values?
3. Is the localized peak width (FWHM) parameter-dependent or generic?
4. How does the ensemble distribution change with different sigma values?
5. Do the orientation patterns suggest a specific physical mechanism?
6. Is the multi-peak structure a generic feature of the ring topology?
7. Does 4D trace-conservation hold across the full 2D grid?
8. What happens at even larger |u| or |v| ranges?

---

This is a morphology atlas only. It does not claim the 3D intuition is validated or invalidated yet. It reports raw morphology differences and open questions.

*Raw data only. No manuscript conclusions drawn.*
