# TOY 3D GEOMETRY STRICT RE-RANK REPORT

*Generated: 2026-05-04 11:38:00 UTC*
*Elapsed: 8.9 min*

**This is a 1D strict re-analysis only. It does not claim the full 3D intuition is validated or invalidated. A separate 2D ratio-space morphology atlas (Task #14) is required.**

---

## 1. Why This Re-Rank Was Needed

The initial Task #9 run classified 127/216 Model B combos as "INTERIOR BASIN,"
but the top-ranked candidates all had FWHM = 8.0 (the full u-range [-4,4]).
That is too broad to call a clean finite basin. This strict re-analysis applies
a 6-category classifier that distinguishes localized basins from broad ridges.

## 2. Old Flaw in Task #9 Classifier

The original classifier only required:
- u* not in boundary 5%
- peak amplitude > 1e-6
- FWHM > 0.3 decades
- At least one derivative sign change

This was too permissive: a broad ridge spanning the entire scan range (FWHM=8.0)
passes all four criteria. The strict classifier adds:
- Both half-max crossings must be present (alpha falls below half-peak on BOTH sides)
- FWHM must be < 50% of the scan range
- Multi-peak structures get their own category
- Derivative sign-change tolerance: ignore changes where amplitude < max(1e-8, 1e-4 * peak)

## 3. New Strict Categories

| Category | Criteria |
|----------|----------|
| LOCALIZED INTERIOR BASIN | interior u*, peak>1e-6, sign changes>=1, both half-max crossings, FWHM < 50% range |
| BROAD INTERIOR RIDGE | interior u*, sign changes>=1, peak>1e-6, but FWHM >= 50% or missing crossing |
| MULTI-PEAK STRUCTURE | >1 local maximum above 25% of global peak |
| BOUNDARY SHELF | u* in boundary 5% margin |
| MONOTONIC SATURATION | no derivative sign change (after tolerance) |
| NO RESPONSE | peak alpha < 1e-6 |
| NUMERICAL FAILURE | closure error > 1e-10 |

## 4. Model A Summary

- MONOTONIC SATURATION: 162/162

Model A produced 0 localized interior basins under strict criteria.

## 5. Model B Strict Summary

- LOCALIZED INTERIOR BASIN: 34/216 (chain: 0, ring: 34)
- BROAD INTERIOR RIDGE: 19/216 (chain: 19, ring: 0)
- MULTI-PEAK STRUCTURE: 128/216
- BOUNDARY SHELF: 5/216
- MONOTONIC SATURATION: 30/216

### 1D Toy Comparison

- 1D toy baseline (Task #5): **MONOTONIC SATURATION**
  - u*=-0.50  FWHM=0.71  peak=0.1388
  - sign changes=0  local maxima=1

## 6. Top-20 Strict-Ranked Model B Candidates

| Rank | Strict Label | Topology | chi(deg) | u* | FWHM | peak alpha | RMS_max | old label | t | eta | phi(deg) | pitch |
|------|-------------|----------|----------|-----|------|------------|---------|----------|---|-----|---------|-------|
| 1 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.30 | 2.60 | 0.0096 | 0.467 | INTERIOR BASIN | 1.0 | 0.1 | 90 | 0.2 |
| 2 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.30 | 2.40 | 0.0381 | 0.488 | INTERIOR BASIN | 1.0 | 0.25 | 90 | 0.2 |
| 3 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.20 | 2.20 | 0.1142 | 0.488 | INTERIOR BASIN | 1.0 | 0.5 | 90 | 0.2 |
| 4 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.30 | 2.30 | 0.1023 | 0.503 | INTERIOR BASIN | 1.0 | 0.5 | 90 | 0.5 |
| 5 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.30 | 2.40 | 0.0341 | 0.503 | INTERIOR BASIN | 1.0 | 0.25 | 90 | 0.5 |
| 6 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.30 | 2.20 | 0.0062 | 0.506 | INTERIOR BASIN | 2.0 | 0.1 | 90 | 0.2 |
| 7 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.30 | 2.20 | 0.0056 | 0.522 | INTERIOR BASIN | 2.0 | 0.1 | 90 | 0.5 |
| 8 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.20 | 2.20 | 0.0251 | 0.527 | INTERIOR BASIN | 2.0 | 0.25 | 90 | 0.2 |
| 9 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.30 | 2.30 | 0.0173 | 0.537 | INTERIOR BASIN | 2.0 | 0.25 | 90 | 1.0 |
| 10 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.20 | 2.20 | 0.0222 | 0.542 | INTERIOR BASIN | 2.0 | 0.25 | 90 | 0.5 |
| 11 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.20 | 2.00 | 0.0781 | 0.545 | INTERIOR BASIN | 2.0 | 0.5 | 90 | 0.2 |
| 12 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.30 | 2.20 | 0.0534 | 0.551 | INTERIOR BASIN | 2.0 | 0.5 | 90 | 1.0 |
| 13 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.20 | 2.00 | 0.0692 | 0.558 | INTERIOR BASIN | 2.0 | 0.5 | 90 | 0.5 |
| 14 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.10 | 1.70 | 0.0016 | 0.599 | INTERIOR BASIN | 2.0 | 0.1 | 90 | 0.2 |
| 15 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.10 | 1.80 | 0.0077 | 0.607 | INTERIOR BASIN | 2.0 | 0.25 | 90 | 0.2 |
| 16 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.10 | 1.80 | 0.0271 | 0.612 | INTERIOR BASIN | 2.0 | 0.5 | 90 | 0.2 |
| 17 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.10 | 1.70 | 0.0014 | 0.614 | INTERIOR BASIN | 2.0 | 0.1 | 90 | 0.5 |
| 18 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.20 | 1.80 | 0.0011 | 0.618 | INTERIOR BASIN | 2.0 | 0.1 | 90 | 1.0 |
| 19 | LOCALIZED INTERIOR BASIN | ring | 30 | +0.20 | 2.10 | 0.0232 | 0.620 | INTERIOR BASIN | 2.0 | 0.25 | 120 | 0.2 |
| 20 | LOCALIZED INTERIOR BASIN | ring | 60 | +0.10 | 1.70 | 0.0067 | 0.623 | INTERIOR BASIN | 2.0 | 0.25 | 90 | 0.5 |

## 7. Rate-Scaling Analysis (Top-10)

| Rank | Strict Label | Topology | chi(deg) | RMS_max | lam=0.1 du* | lam=10 du* | lam=0.1 amp_ratio | lam=10 amp_ratio |
|------|-------------|----------|----------|---------|------------|------------|-------------------|-------------------|
| 1 | LOCALIZED INTERIOR BASIN | ring | 60 | 0.467 | 0.300 | 1.900 | 0.364 | 1.308 |
| 2 | LOCALIZED INTERIOR BASIN | ring | 60 | 0.488 | 0.300 | 1.900 | 0.561 | 0.816 |
| 3 | LOCALIZED INTERIOR BASIN | ring | 60 | 0.488 | 0.300 | 1.900 | 0.695 | 0.591 |
| 4 | LOCALIZED INTERIOR BASIN | ring | 60 | 0.503 | 0.400 | 1.800 | 0.650 | 0.606 |
| 5 | LOCALIZED INTERIOR BASIN | ring | 60 | 0.503 | 0.300 | 1.900 | 0.531 | 0.852 |
| 6 | LOCALIZED INTERIOR BASIN | ring | 30 | 0.506 | 0.300 | 1.700 | 0.422 | 4.236 |
| 7 | LOCALIZED INTERIOR BASIN | ring | 30 | 0.522 | 0.300 | 1.700 | 0.398 | 4.372 |
| 8 | LOCALIZED INTERIOR BASIN | ring | 30 | 0.527 | 0.300 | 1.800 | 0.636 | 2.591 |
| 9 | LOCALIZED INTERIOR BASIN | ring | 30 | 0.537 | 0.300 | 1.700 | 0.560 | 3.228 |
| 10 | LOCALIZED INTERIOR BASIN | ring | 30 | 0.542 | 0.200 | 1.800 | 0.610 | 2.729 |

## 8. Extended-Range Stability

Positional stability: 20/20 candidates remain interior with shift<0.3 on u in [-6, 4].
Morphology preservation: 20/20 also retain their strict category on the denser grid.

| Rank | Coarse label | Dense label | u* shift | Still interior | Shift<0.3 | Dense FWHM |
|------|-------------|-------------|----------|---------------|-----------|------------|
| 1 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 2.58 |
| 2 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 2.42 |
| 3 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.25 |
| 4 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.25 |
| 5 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 2.42 |
| 6 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.25 |
| 7 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.17 |
| 8 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.17 |
| 9 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 2.25 |
| 10 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.17 |
| 11 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 2.08 |
| 12 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.25 |
| 13 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.00 |
| 14 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.067 | Y | Y | 1.75 |
| 15 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.017 | Y | Y | 1.75 |
| 16 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.017 | Y | Y | 1.75 |
| 17 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.067 | Y | Y | 1.83 |
| 18 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.033 | Y | Y | 1.83 |
| 19 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.050 | Y | Y | 2.00 |
| 20 | LOCALIZED INTERIOR BASIN | LOCALIZED INTERIOR BASIN | 0.067 | Y | Y | 1.75 |

## 9. Chi/Handedness Test

### Candidate 1 (|chi|=60deg)

| chi | Strict Label | u* | FWHM | peak alpha |
|-----|-------------|-----|------|------------|
| +60deg | LOCALIZED INTERIOR BASIN | +0.30 | 2.60 | 0.0096 |
| -60deg | MULTI-PEAK STRUCTURE | -0.40 | 6.20 | 0.0061 |
| 0deg | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.0899 |

### Candidate 2 (|chi|=60deg)

| chi | Strict Label | u* | FWHM | peak alpha |
|-----|-------------|-----|------|------------|
| +60deg | LOCALIZED INTERIOR BASIN | +0.30 | 2.40 | 0.0381 |
| -60deg | MULTI-PEAK STRUCTURE | -0.40 | 5.80 | 0.0238 |
| 0deg | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.2052 |

### Candidate 3 (|chi|=60deg)

| chi | Strict Label | u* | FWHM | peak alpha |
|-----|-------------|-----|------|------------|
| +60deg | LOCALIZED INTERIOR BASIN | +0.20 | 2.20 | 0.1142 |
| -60deg | MULTI-PEAK STRUCTURE | -0.40 | 2.10 | 0.0730 |
| 0deg | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.3506 |

### Candidate 4 (|chi|=60deg)

| chi | Strict Label | u* | FWHM | peak alpha |
|-----|-------------|-----|------|------------|
| +60deg | LOCALIZED INTERIOR BASIN | +0.30 | 2.30 | 0.1023 |
| -60deg | MULTI-PEAK STRUCTURE | -0.40 | 2.20 | 0.0669 |
| 0deg | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.3357 |

### Candidate 5 (|chi|=60deg)

| chi | Strict Label | u* | FWHM | peak alpha |
|-----|-------------|-----|------|------------|
| +60deg | LOCALIZED INTERIOR BASIN | +0.30 | 2.40 | 0.0341 |
| -60deg | MULTI-PEAK STRUCTURE | -0.40 | 6.00 | 0.0221 |
| 0deg | MULTI-PEAK STRUCTURE | +4.00 | 8.00 | 0.1929 |


## 10. Chain vs Ring Matched Controls

| # | Ring label | Ring u* | Ring amp | Chain label | Chain u* | Chain amp |
|---|-----------|--------|---------|------------|---------|----------|
| 1 | LOCALIZED INTERIOR BASIN | +0.30 | 0.0096 | MONOTONIC SATURATION | +4.00 | 0.4388 |
| 2 | LOCALIZED INTERIOR BASIN | +0.30 | 0.0381 | MONOTONIC SATURATION | +4.00 | 0.4435 |
| 3 | LOCALIZED INTERIOR BASIN | +0.20 | 0.1142 | MONOTONIC SATURATION | +4.00 | 0.4440 |
| 4 | LOCALIZED INTERIOR BASIN | +0.30 | 0.1023 | BROAD INTERIOR RIDGE | +2.60 | 0.4323 |
| 5 | LOCALIZED INTERIOR BASIN | +0.30 | 0.0341 | BROAD INTERIOR RIDGE | +3.20 | 0.4325 |

## 11. Structured Ensemble

| Cand | Base Label | sigma | N | Localized | CI 95% | Broad | Boundary | mean u* | mean FWHM |
|------|-----------|-------|---|-----------|--------|-------|----------|---------|-----------|
| 1 | LOCALIZED INTERIOR BASIN | 0.1 | 64 | 0.516 | 0.396-0.634 | 0.000 | 0.000 | 0.36 | 2.69 |
| 1 | LOCALIZED INTERIOR BASIN | 0.1 | 128 | 0.570 | 0.484-0.653 | 0.000 | 0.000 | 0.35 | 2.68 |
| 1 | LOCALIZED INTERIOR BASIN | 0.1 | 256 | 0.566 | 0.505-0.626 | 0.000 | 0.000 | 0.35 | 2.67 |
| 1 | LOCALIZED INTERIOR BASIN | 0.15 | 64 | 0.516 | 0.396-0.634 | 0.000 | 0.000 | 0.36 | 2.85 |
| 1 | LOCALIZED INTERIOR BASIN | 0.15 | 128 | 0.562 | 0.476-0.645 | 0.000 | 0.000 | 0.36 | 2.81 |
| 1 | LOCALIZED INTERIOR BASIN | 0.15 | 256 | 0.535 | 0.474-0.595 | 0.000 | 0.000 | 0.36 | 2.79 |
| 2 | LOCALIZED INTERIOR BASIN | 0.1 | 64 | 0.922 | 0.830-0.966 | 0.000 | 0.000 | 0.32 | 2.49 |
| 2 | LOCALIZED INTERIOR BASIN | 0.1 | 128 | 0.930 | 0.872-0.963 | 0.000 | 0.000 | 0.32 | 2.47 |
| 2 | LOCALIZED INTERIOR BASIN | 0.1 | 256 | 0.930 | 0.892-0.955 | 0.000 | 0.000 | 0.32 | 2.47 |
| 2 | LOCALIZED INTERIOR BASIN | 0.15 | 64 | 0.781 | 0.666-0.865 | 0.000 | 0.000 | 0.33 | 2.59 |
| 2 | LOCALIZED INTERIOR BASIN | 0.15 | 128 | 0.789 | 0.710-0.851 | 0.000 | 0.000 | 0.32 | 2.56 |
| 2 | LOCALIZED INTERIOR BASIN | 0.15 | 256 | 0.805 | 0.752-0.849 | 0.000 | 0.000 | 0.32 | 2.55 |
| 3 | LOCALIZED INTERIOR BASIN | 0.1 | 64 | 0.969 | 0.893-0.991 | 0.000 | 0.000 | 0.25 | 2.32 |
| 3 | LOCALIZED INTERIOR BASIN | 0.1 | 128 | 0.977 | 0.933-0.992 | 0.000 | 0.000 | 0.25 | 2.30 |
| 3 | LOCALIZED INTERIOR BASIN | 0.1 | 256 | 0.977 | 0.950-0.989 | 0.000 | 0.000 | 0.25 | 2.30 |
| 3 | LOCALIZED INTERIOR BASIN | 0.15 | 64 | 0.859 | 0.754-0.924 | 0.000 | 0.000 | 0.26 | 2.37 |
| 3 | LOCALIZED INTERIOR BASIN | 0.15 | 128 | 0.859 | 0.789-0.909 | 0.000 | 0.000 | 0.26 | 2.36 |
| 3 | LOCALIZED INTERIOR BASIN | 0.15 | 256 | 0.883 | 0.838-0.917 | 0.000 | 0.000 | 0.26 | 2.35 |

## 12. Raw Conclusion Categories

A. **Model A localized interior basins?** 0/162
B. **Model B localized interior basins?** 34/216
C. **Model B broad interior ridges?** 19/216
D. **Best localized candidate:** ring chi=60deg u*=+0.30 FWHM=2.60 amp=0.0096
E. **Rate-scaling RMS range:** 0.467 - 0.542
F. **Extended-range positional stability:** 20/20; **morphology preserved:** 20/20
G. **Chi/handedness tests:** 5 candidates tested.
H. **1D toy comparison:** 1D=MONOTONIC SATURATION, Model B best = LOCALIZED

---

This is a 1D strict re-analysis only. It does not claim the full 3D intuition is validated or invalidated. A separate 2D ratio-space morphology atlas (Task #14) is required.

*Raw data only. No manuscript conclusions drawn.*
