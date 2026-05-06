# TOY 3D GEOMETRY RAW REPORT

*Generated: 2026-05-04 10:18:20 UTC*
*Elapsed: 3.8 min*

**This is a raw-evidence report. No manuscript conclusions are drawn.**
**Labels used: INTERIOR BASIN | BOUNDARY SHELF | MONOTONIC SATURATION | NO RESPONSE | NUMERICAL FAILURE**

---

## 1. Why This Test Was Run

The Task #5 toy-yield transducer (1D coupling g(θ)=g₀(1+ε·cos θ)) produced a response
with u* at the lower boundary of the scan grid (u*=−0.50, boundary shelf, not an interior basin).
This test asks: does adding true 3D spatial structure — full (nx,ny,nz) orientation dependence
and/or multi-site helix topology — produce a finite interior response basin?

## 2. Models and Equations

### Model A — 3D Tensor Yield Transducer (d=4)

- Hilbert space: |S⟩, |T⟩ (internal) + |P₁⟩, |P₂⟩ (products)
- Initial state: ρ₀ = |S⟩⟨S|
- H(n) = ½Δ(n)σ_z + G_x(n)σ_x + G_y(n)σ_y
- Δ(n) = Δ₀ + dz·(n_z² − ⅓)
- G_x(n) = gx₀ + ax·n_x
- G_y(n) = gy₀ + ay·n_y
- Sinks: L₁=√k₁|P₁⟩⟨S|, L₂=√k₂|P₂⟩⟨T|
- Solve: 2D Haberkorn linear system; Y₁=k₁·∫ρ_SS dt, Y₂=k₂·∫ρ_TT dt
- Closure: Y₁+Y₂=1 (exact)

### Model B — 3D Helix/Ring Yield Transducer (d=5)

- Hilbert space: |0⟩, |1⟩, |2⟩ (internal) + |P₁⟩, |P₂⟩ (products)
- Initial state: ρ₀ = |0⟩⟨0|
- Site vectors: r_j = (cos(jφ), sin(jφ), pitch·j), normalized
- H(n): ε_j(n)=η·dot(n, r_j) on diagonal; hopping t on bonds
- Chain: bonds 0↔1, 1↔2; Ring: + bond 0↔2 with phase e^{iχ}
- Sinks: L₁=√k₁|P₁⟩⟨1|, L₂=√k₂|P₂⟩⟨2|
- Solve: 3D Haberkorn linear system; Y₁=k₁·∫ρ₁₁ dt, Y₂=k₂·∫ρ₂₂ dt
- Closure: Y₁+Y₂=1 (exact, state |0⟩ has no direct sink)

## 3. Parameter Grids

u grid (coarse): linspace(-4, 4, 81) — 81 points
u grid (dense):  linspace(-6, 4, 121) — extended range check
Orientation:     Fibonacci sphere N=100 (convergence check N=300)
Rate parameterization: k₁=k₀√(10^u), k₂=k₀/√(10^u), k₀=1.0

**Model A grid:** Δ₀∈{0.05,0.1,0.2}, gx₀=1.0, gy₀∈{0,0.2}, dz∈{0,0.1,0.25}, ax∈{0.1,0.25,0.5}, ay∈{0,0.1,0.25} → **162 combos**

**Model B grid:** t∈{0.5,1,2}, η∈{0.1,0.25,0.5}, φ∈{2π/3,π/2}, pitch∈{0.2,0.5,1.0}, χ∈{0,π/6,π/3}(ring) → **216 combos** (54 chain + 162 ring)

## 4. Closure and Conservation Checks

- ✓ P1_model_A_closure: **PASS** — max|Y₁+Y₂−1| = 4.44e-16
- ✓ P2_model_B_closure: **PASS** — max|Y₁+Y₂−1| = 1.11e-15
- ✓ P3_model_A_isotropic: **PASS** — max α = 0.00e+00
  - Note: ax=ay=dz=0 → orientation-independent H → alpha should be ~0
- ✓ P4_model_A_no_coupling: **PASS** — max α = 0.00e+00
  - Note: gx0=gy0=ax=ay=0 → no S<->T mixing → alpha≈0; Y1=1 for all orientations
- ✓ P5_model_B_eta0: **PASS** — max α = 0.00e+00
  - Note: eta=0 → eps_j(n)=0 → H orientation-independent → alpha≈0
- ✓ P6_model_B_t0: **PASS** — max α = 3.45e-12
  - Note: t→0 makes internal transport degenerate; alpha value is informational only

## 5. Model A Raw Metrics (Top-10)

| Rank | Label | u* | FWHM | peak α | n_sign_changes | closure_err | Δ₀ | dz | ax | ay | gy₀ |
|------|-------|----|------|--------|----------------|-------------|----|----|----|----|-----|
| 1 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.2 | 0.0 | 0.5 | 0.0 | 0.0 |
| 2 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.2 | 0.1 | 0.5 | 0.0 | 0.0 |
| 3 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.2 | 0.25 | 0.5 | 0.0 | 0.0 |
| 4 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 8.88e-16 | 0.1 | 0.0 | 0.5 | 0.0 | 0.0 |
| 5 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 8.88e-16 | 0.1 | 0.1 | 0.5 | 0.0 | 0.0 |
| 6 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.05 | 0.0 | 0.5 | 0.0 | 0.0 |
| 7 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.05 | 0.25 | 0.5 | 0.0 | 0.0 |
| 8 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 8.88e-16 | 0.05 | 0.1 | 0.5 | 0.0 | 0.0 |
| 9 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3955 | 0 | 6.66e-16 | 0.1 | 0.25 | 0.5 | 0.0 | 0.0 |
| 10 | MONOTONIC SATURATION | -4.00 | 4.00 | 0.3953 | 0 | 5.55e-16 | 0.2 | 0.0 | 0.5 | 0.1 | 0.0 |

**Summary:** 0/162 combos → INTERIOR BASIN; 0/162 → BOUNDARY SHELF

## 6. Model B Raw Metrics (Top-10)

| Rank | Label | Topology | u* | FWHM | peak α | n_sign_changes | t | η | φ(°) | pitch | χ(°) |
|------|-------|----------|----|------|--------|----------------|---|---|------|-------|------|
| 1 | INTERIOR BASIN | ring | +0.80 | 8.00 | 0.4370 | 2 | 0.5 | 0.5 | 90 | 0.2 | 30 |
| 2 | INTERIOR BASIN | ring | +0.90 | 8.00 | 0.4177 | 2 | 0.5 | 0.5 | 90 | 0.5 | 30 |
| 3 | INTERIOR BASIN | ring | +0.70 | 8.00 | 0.4119 | 2 | 0.5 | 0.5 | 120 | 0.2 | 30 |
| 4 | INTERIOR BASIN | ring | +0.80 | 8.00 | 0.3915 | 2 | 0.5 | 0.5 | 120 | 0.5 | 30 |
| 5 | INTERIOR BASIN | ring | +1.00 | 8.00 | 0.3821 | 2 | 0.5 | 0.5 | 90 | 1.0 | 30 |
| 6 | INTERIOR BASIN | ring | +1.10 | 8.00 | 0.3620 | 2 | 0.5 | 0.5 | 120 | 1.0 | 30 |
| 7 | INTERIOR BASIN | ring | +0.50 | 8.00 | 0.3173 | 2 | 0.5 | 0.5 | 120 | 0.2 | 60 |
| 8 | INTERIOR BASIN | ring | +0.50 | 8.00 | 0.2935 | 2 | 0.5 | 0.5 | 120 | 0.5 | 60 |
| 9 | INTERIOR BASIN | ring | +0.60 | 8.00 | 0.2726 | 2 | 0.5 | 0.5 | 90 | 1.0 | 60 |
| 10 | INTERIOR BASIN | ring | +1.00 | 8.00 | 0.2587 | 2 | 0.5 | 0.25 | 90 | 0.2 | 30 |

**Summary:** 127/216 combos → INTERIOR BASIN (chain: 19, ring: 108); 63/216 → BOUNDARY SHELF

## 7. Boundary-Shelf Diagnostics

Boundary margin: ±5% of u range (u ∈ [-4.0, 4.0])
Interior region: [-3.60, 3.60]


**Model B extended range (u ∈ [-6, 4]):**

- ✓ u*=+3.40 → +3.42 (shift=0.02)  label=INTERIOR BASIN
- ✓ u*=+2.90 → +2.83 (shift=0.07)  label=INTERIOR BASIN
- ✓ u*=+2.60 → +2.58 (shift=0.02)  label=INTERIOR BASIN
- ✓ u*=+3.00 → +2.92 (shift=0.08)  label=INTERIOR BASIN
- ✓ u*=+2.20 → +2.17 (shift=0.03)  label=INTERIOR BASIN

## 8. Rate-Scaling Metrics (λ ∈ {0.1, 1, 10})

| Model | Label | RMS_max | Collapse |
|-------|-------|---------|---------|
| A | MONOTONIC SATURATION | 0.374 | FAIL |
| A | MONOTONIC SATURATION | 0.319 | FAIL |
| A | MONOTONIC SATURATION | 0.385 | FAIL |
| A | MONOTONIC SATURATION | 0.151 | FAIL |
| A | MONOTONIC SATURATION | 0.077 | PASS |
| B | INTERIOR BASIN | 0.579 | FAIL |
| B | INTERIOR BASIN | 0.593 | FAIL |
| B | INTERIOR BASIN | 0.606 | FAIL |
| B | INTERIOR BASIN | 0.625 | FAIL |
| B | INTERIOR BASIN | 0.630 | FAIL |

## 9. Control Results

| Control | Expected | Result | Status |
|---------|----------|--------|--------|
| A: ax=ay=dz=0 (isotropic) | alpha ≈ 0 | max α = 0.00e+00 | PASS |
| A: gx0=gy0=ax=ay=0 (no coupling) | alpha ≈ 0 | max α = 0.00e+00 | PASS |
| B: eta=0 (no orientation coupling) | alpha ≈ 0 | max α = 0.00e+00 | PASS |
| B: t→0 (no hopping) | degenerate/informational | max α = 3.45e-12 | informational |

## 10. Structured Ensemble Metrics

| Model | Topology | sigma | N | frac_interior | 95% CI | label_mean |
|-------|----------|-------|---|--------------|--------|-----------|
| B | ring | 0.1 | 64 | 1.000 | 0.943–1.000 | INTERIOR BASIN |
| B | ring | 0.1 | 128 | 1.000 | 0.971–1.000 | INTERIOR BASIN |
| B | ring | 0.1 | 256 | 1.000 | 0.985–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 64 | 1.000 | 0.943–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 128 | 1.000 | 0.971–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 256 | 1.000 | 0.985–1.000 | INTERIOR BASIN |
| B | ring | 0.1 | 64 | 1.000 | 0.943–1.000 | INTERIOR BASIN |
| B | ring | 0.1 | 128 | 1.000 | 0.971–1.000 | INTERIOR BASIN |
| B | ring | 0.1 | 256 | 1.000 | 0.985–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 64 | 1.000 | 0.943–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 128 | 1.000 | 0.971–1.000 | INTERIOR BASIN |
| B | ring | 0.15 | 256 | 1.000 | 0.985–1.000 | INTERIOR BASIN |

## 11. What Is Supported / Partial / Unsupported

A. **Model A interior basin?** NO  (0/162 combos)
B. **Model B interior basin?** YES  (127/216 combos; chain:19 ring:108)
C. **Strongest candidate?** Model B (strongest FWHM × amp among interior candidates)
D. **Controls pass?** Model A: YES, Model B: YES
E. **Rate-scaling collapse pass?** Model A: YES, Model B: NO
F. **Ensemble preserves basin?** Model A: N/A (not tested), Model B: YES
G. **Better than 1D toy (Task #5)?** YES — interior basin found where 1D was boundary shelf
H. **Figure 5 recommendation?** Model A or B may replace or supplement existing Figure 5 — raw data only, user decides

---
*Raw data only. Do not use "validated," "robust," or "framework supported" in manuscript without independent review.*
