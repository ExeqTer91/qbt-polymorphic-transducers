"""
toy_3d_geometry.py  —  3D Geometry Hypothesis Test

Core question:
  Does adding true 3D spatial structure convert the 1D toy-yield boundary shelf
  into an interior finite response basin?

MODEL A — 3D Tensor Yield Transducer (d=4)
  Hilbert space: |S>=0, |T>=1 (internal) + |P1>=2, |P2>=3 (products)
  Initial state: rho0 = |S><S|
  H(n) = 0.5*Delta(n)*sigma_z + Gx(n)*sigma_x + Gy(n)*sigma_y
  Delta(n) = Delta0 + dz*(nz^2 - 1/3)
  Gx(n)   = gx0 + ax*nx
  Gy(n)   = gy0 + ay*ny
  Product sinks: L1=sqrt(k1)*|P1><S|, L2=sqrt(k2)*|P2><T|
  Solve via 2D internal Haberkorn linear system: Y1=k1*∫rho_SS dt, Y2=k2*∫rho_TT dt
  Closure: Y1 + Y2 = 1 (Haberkorn trace balance, exact)

MODEL B — 3D Helix/Ring Yield Transducer (d=5)
  Hilbert space: |0>=0, |1>=1, |2>=2 (internal) + |P1>=3, |P2>=4 (products)
  Initial state: rho0 = |0><0|
  Site vectors: r_j = (cos(j*phi), sin(j*phi), pitch*j), j=0,1,2 (helix geometry)
  H(n): eps_j(n) = eta*dot(n, r_j) (diagonal), plus hopping t
    Chain:  0<->1<->2 (t real)
    Ring:   0<->1<->2<->0 with optional chiral phase chi on bond 2->0
  Product sinks: L1=sqrt(k1)*|P1><1|, L2=sqrt(k2)*|P2><2|
  Solve via 3D internal Haberkorn linear system:
    Y1 = k1*∫rho_11 dt, Y2 = k2*∫rho_22 dt
  Closure: Y1 + Y2 = 1 (exact, since state |0> has no direct sink)

Rate parameterization:
  u = log10(k1/k2), k1 = k0*sqrt(10^u), k2 = k0/sqrt(10^u), k0=1.0

Orientation grid:
  Full 3D Fibonacci sphere, n=(nx,ny,nz) unit vectors.

Diagnostics:
  - boundary_classifier: INTERIOR BASIN / BOUNDARY SHELF / MONOTONIC SATURATION / NO RESPONSE
  - monotonicity_score: number of derivative sign changes
  - extended_range_stable: u_star interior on wider grid
  - N=100 vs N=300 Fibonacci convergence check
"""

import numpy as np
from numpy import kron
from scipy.linalg import solve as _dense_solve
from joblib import Parallel, delayed

# ─────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────

DEFAULT_K0   = 1.0
RANDOM_SEED  = 42

# Boundary margin: 5% of u-range width
BOUNDARY_MARGIN_FRAC = 0.05

# ─────────────────────────────────────────────────────────
# Superoperators  (reused from toy_yield_transducer pattern)
# ─────────────────────────────────────────────────────────

def _commutator_super(H: np.ndarray) -> np.ndarray:
    """Superoperator for -i[H, ·], column-major vectorization."""
    d = H.shape[0]
    I = np.eye(d, dtype=complex)
    return -1j * (kron(H, I) - kron(I, H.T))


def _lindblad_super(L: np.ndarray) -> np.ndarray:
    """Superoperator for D[L] = L rho L† - ½{L†L, rho}."""
    d = L.shape[0]
    I = np.eye(d, dtype=complex)
    LdL = L.conj().T @ L
    return kron(L, L.conj()) - 0.5 * kron(LdL, I) - 0.5 * kron(I, LdL.T)


def _anticommutator_super(A: np.ndarray) -> np.ndarray:
    """Superoperator for -{A, rho}/2 (Haberkorn sink term)."""
    d = A.shape[0]
    I = np.eye(d, dtype=complex)
    return -0.5 * (kron(A, I) + kron(I, A.T))


# ─────────────────────────────────────────────────────────
# Rate parameterization
# ─────────────────────────────────────────────────────────

def u_to_rates(u: float, k0: float = DEFAULT_K0, lam: float = 1.0):
    """u = log10(k1/k2) → (k1, k2) with k1*k2 = (lam*k0)^2."""
    r = 10.0 ** float(u)
    return float(lam * k0 * np.sqrt(r)), float(lam * k0 / np.sqrt(r))


# ─────────────────────────────────────────────────────────
# Orientation grid — full 3D Fibonacci sphere
# ─────────────────────────────────────────────────────────

def fibonacci_sphere_pts(n: int) -> np.ndarray:
    """
    Return (n, 3) array of unit vectors on the sphere (deterministic).
    Columns = (nx, ny, nz).
    """
    from .orientation_grid import fibonacci_sphere
    return fibonacci_sphere(n)


# ─────────────────────────────────────────────────────────
# Shared diagnostics
# ─────────────────────────────────────────────────────────

def count_deriv_sign_changes(alpha: np.ndarray) -> int:
    """
    Count sign changes in d(alpha)/du, ignoring near-zero segments.
    Returns 0 for a fully monotonic response.
    """
    a = alpha.astype(float)
    deriv = np.diff(a)
    scale = max(np.max(np.abs(a)), 1e-20)
    mask = np.abs(deriv) > 1e-10 * scale
    signs = np.sign(deriv[mask])
    if len(signs) < 2:
        return 0
    return int(np.sum(np.abs(np.diff(signs)) > 0))


def monotonicity_score(alpha: np.ndarray) -> float:
    """
    Fraction of derivative sign changes out of possible (0=monotonic, 1=maximally oscillating).
    """
    n_changes = count_deriv_sign_changes(alpha)
    max_possible = max(len(alpha) - 2, 1)
    return float(n_changes) / max_possible


def classify_response(
    u_grid: np.ndarray,
    alpha: np.ndarray,
    basin: dict,
) -> str:
    """
    Classify response into one of:
      INTERIOR BASIN, BOUNDARY SHELF, MONOTONIC SATURATION, NO RESPONSE.

    Interior basin criteria (all must pass):
      1. u_star not in first or last BOUNDARY_MARGIN_FRAC of the u range.
      2. peak_amplitude > 1e-6.
      3. FWHM > 0.3 decades.
      4. At least one derivative sign change (not purely monotonic).
    """
    peak_amp = basin.get('peak_amplitude', 0.0)
    fwhm     = basin.get('fwhm', 0.0)
    u_star   = basin.get('u_star', float('nan'))

    if peak_amp < 1e-6:
        return 'NO RESPONSE'

    n_changes = count_deriv_sign_changes(alpha)
    if n_changes == 0:
        return 'MONOTONIC SATURATION'

    u_min = float(u_grid[0])
    u_max = float(u_grid[-1])
    margin = BOUNDARY_MARGIN_FRAC * (u_max - u_min)

    if np.isnan(u_star):
        return 'NO RESPONSE'

    in_interior = (u_star > u_min + margin) and (u_star < u_max - margin)

    if in_interior and fwhm > 0.3:
        return 'INTERIOR BASIN'
    else:
        return 'BOUNDARY SHELF'


def extended_range_stable(
    scan_fn,
    u_coarse: np.ndarray,
    u_dense: np.ndarray,
    baseline_u_star: float,
) -> dict:
    """
    Check if u_star remains interior when u range is extended from coarse to dense.
    scan_fn(u_grid) must return (alpha, basin, label).
    """
    alpha_dense, basin_dense, label_dense = scan_fn(u_dense)
    u_dense_star = basin_dense.get('u_star', float('nan'))

    u_min_c = float(u_coarse[0])
    u_max_c = float(u_coarse[-1])
    u_min_d = float(u_dense[0])
    u_max_d = float(u_dense[-1])
    margin_d = BOUNDARY_MARGIN_FRAC * (u_max_d - u_min_d)

    still_interior = (
        not np.isnan(u_dense_star) and
        u_dense_star > u_min_d + margin_d and
        u_dense_star < u_max_d - margin_d
    )
    shift = float(abs(u_dense_star - baseline_u_star)) if not np.isnan(u_dense_star) else float('nan')

    return {
        'u_star_dense': u_dense_star,
        'label_dense': label_dense,
        'still_interior': still_interior,
        'u_star_shift': shift,
        'alpha_dense': alpha_dense,
        'basin_dense': basin_dense,
    }


def detect_basin_3d(u_grid: np.ndarray, alpha: np.ndarray) -> dict:
    """
    Detect response basin in alpha(u). Returns metrics dict.
    Same logic as toy_yield_transducer.detect_basin.
    """
    from scipy.ndimage import gaussian_filter1d

    if len(alpha) < 3:
        return {
            'basin_present': False, 'u_star': float('nan'),
            'fwhm': 0.0, 'peak_amplitude': 0.0, 'area': 0.0,
        }

    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star   = float(u_grid[peak_idx])

    half = peak_amp / 2.0
    above = sm >= half
    if np.any(above) and peak_amp > 1e-10:
        idx_on = np.where(above)[0]
        fwhm = float(u_grid[idx_on[-1]] - u_grid[idx_on[0]])
    else:
        fwhm = 0.0

    du   = np.diff(u_grid)
    area = float(np.sum(0.5 * (alpha[:-1] + alpha[1:]) * du))

    basin_present = (peak_amp > 1e-6) and (fwhm > 0.3)

    return {
        'basin_present': bool(basin_present),
        'u_star': u_star,
        'fwhm': fwhm,
        'peak_amplitude': float(peak_amp),
        'area': area,
    }


def wilson_ci_95(p: float, n: int):
    """Wilson score 95% CI for a proportion."""
    z = 1.96
    if n == 0:
        return 0.0, 1.0
    denom  = 1.0 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    half   = z * np.sqrt(max(p * (1 - p) / n + z**2 / (4 * n**2), 0.0)) / denom
    return float(np.clip(center - half, 0.0, 1.0)), float(np.clip(center + half, 0.0, 1.0))


# ─────────────────────────────────────────────────────────
# MODEL A — 3D Tensor Yield Transducer
# ─────────────────────────────────────────────────────────

def build_model_A_H_int(
    n_vec: np.ndarray,
    Delta0: float, gx0: float, gy0: float,
    dz: float, ax: float, ay: float,
) -> np.ndarray:
    """
    2x2 internal Hamiltonian for Model A.

    H(n) = 0.5*Delta(n)*sigma_z + Gx(n)*sigma_x + Gy(n)*sigma_y
    Delta(n) = Delta0 + dz*(nz^2 - 1/3)   (axial anisotropy, traceless)
    Gx(n)   = gx0 + ax*nx
    Gy(n)   = gy0 + ay*ny

    Basis: {|S>=0, |T>=1}
    """
    nx, ny, nz = float(n_vec[0]), float(n_vec[1]), float(n_vec[2])

    Delta = Delta0 + dz * (nz**2 - 1.0 / 3.0)
    Gx    = gx0 + ax * nx
    Gy    = gy0 + ay * ny

    H = np.array([
        [0.5 * Delta,          Gx - 1j * Gy],
        [Gx + 1j * Gy,        -0.5 * Delta ],
    ], dtype=complex)
    return H


def build_model_A_internal_liouvillian(
    n_vec: np.ndarray,
    Delta0: float, gx0: float, gy0: float,
    dz: float, ax: float, ay: float,
    k1: float, k2: float,
) -> np.ndarray:
    """
    4x4 Haberkorn Liouvillian for the 2D internal {|S>,|T>} sector of Model A.

    L_int = -i[H, ·] - (k1/2){|S><S|, ·} - (k2/2){|T><T|, ·}
    Trace-decreasing: d/dt Tr(rho_int) = -k1*rho_SS - k2*rho_TT
    """
    H = build_model_A_H_int(n_vec, Delta0, gx0, gy0, dz, ax, ay)

    PS = np.array([[1, 0], [0, 0]], dtype=complex)  # |S><S|
    PT = np.array([[0, 0], [0, 1]], dtype=complex)  # |T><T|

    L = _commutator_super(H)
    L += _anticommutator_super(k1 * PS + k2 * PT)
    return L


def solve_model_A_yields(
    n_vec: np.ndarray,
    Delta0: float, gx0: float, gy0: float,
    dz: float, ax: float, ay: float,
    k1: float, k2: float,
    closure_tol: float = 1e-10,
    halt_on_violation: bool = True,
) -> tuple:
    """
    Compute (Y1, Y2, closure_error, trace_error) for Model A via Haberkorn linear solve.

    Y1 = k1 * integral_0^inf rho_SS(t) dt
    Y2 = k2 * integral_0^inf rho_TT(t) dt
    Y1 + Y2 = 1 (Haberkorn trace balance, exact)

    Returns: (Y1, Y2, closure_err, trace_err)
    """
    L = build_model_A_internal_liouvillian(
        n_vec, Delta0, gx0, gy0, dz, ax, ay, k1, k2)

    rho0 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    rho_int = _dense_solve(-L, rho0)

    Y1 = k1 * float(np.real(rho_int[0]))
    Y2 = k2 * float(np.real(rho_int[3]))

    closure_err = abs(Y1 + Y2 - 1.0)
    trace_err = max(abs(float(np.imag(rho_int[0]))),
                    abs(float(np.imag(rho_int[3]))))
    if halt_on_violation and closure_err > closure_tol:
        raise RuntimeError(
            f"MODEL A CLOSURE VIOLATION: Y1+Y2={Y1+Y2:.12f} err={closure_err:.3e} "
            f"n={n_vec} k1={k1:.4f} k2={k2:.4f}"
        )
    return float(Y1), float(Y2), closure_err, trace_err


def scan_model_A(
    params: dict,
    u_grid: np.ndarray,
    n_orientations: int = 100,
    k0: float = DEFAULT_K0,
    closure_tol: float = 1e-10,
) -> dict:
    """
    Compute alpha(u) for one Model A parameter set.

    params keys: Delta0, gx0, gy0, dz, ax, ay

    Returns dict with alpha, basin, label, closure_max_err, metrics.
    """
    pts = fibonacci_sphere_pts(n_orientations)
    n_u = len(u_grid)
    n_o = len(pts)

    Y1_mat   = np.zeros((n_u, n_o))
    cerr_mat = np.zeros((n_u, n_o))
    terr_mat = np.zeros((n_u, n_o))

    Delta0 = params['Delta0']
    gx0    = params['gx0']
    gy0    = params['gy0']
    dz     = params['dz']
    ax     = params['ax']
    ay     = params['ay']

    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u), k0)
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_A_yields(
                nvec, Delta0, gx0, gy0, dz, ax, ay, k1, k2,
                closure_tol=closure_tol, halt_on_violation=True,
            )
            Y1_mat[ui, oi]   = Y1
            cerr_mat[ui, oi] = cerr
            terr_mat[ui, oi] = terr

    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    basin = detect_basin_3d(u_grid, alpha)
    label = classify_response(u_grid, alpha, basin)
    n_sign = count_deriv_sign_changes(alpha)

    return {
        'alpha': alpha,
        'Y1_matrix': Y1_mat,
        'basin': basin,
        'label': label,
        'n_deriv_sign_changes': n_sign,
        'monotonicity_score': monotonicity_score(alpha),
        'closure_max_err': float(cerr_mat.max()),
        'trace_max_err': float(terr_mat.max()),
        'params': params,
        'n_orientations': n_orientations,
        'u_grid': u_grid,
    }


# ─────────────────────────────────────────────────────────
# MODEL B — 3D Helix/Ring Yield Transducer
# ─────────────────────────────────────────────────────────

def helix_site_vectors(phi: float, pitch: float) -> np.ndarray:
    """
    Return (3, 3) array of normalized site vectors for the 3-site helix.

    r_j = (cos(j*phi), sin(j*phi), pitch*j) for j=0,1,2, then normalized.
    Returns shape (3, 3): rows are r_0, r_1, r_2.
    """
    vecs = np.array([
        [np.cos(j * phi), np.sin(j * phi), pitch * j]
        for j in range(3)
    ], dtype=float)

    norms = np.linalg.norm(vecs, axis=1, keepdims=True)
    # For j=0: r_0 = (1, 0, 0), norm=1. For j>=1, norm>0.
    # Avoid zero-norm: if j=0 pitch=0 → r_0=(1,0,0) fine.
    norms = np.where(norms < 1e-12, 1.0, norms)
    return vecs / norms


def build_model_B_H_int(
    n_vec: np.ndarray,
    t: float, eta: float,
    phi: float, pitch: float,
    chi: float = 0.0,
    topology: str = 'chain',
) -> np.ndarray:
    """
    3x3 internal Hamiltonian for Model B.

    Diagonal: eps_j(n) = eta * dot(n, r_j)   (orientation-dependent site energies)
    Off-diagonal hoppings:
      chain: t*(|0><1|+|1><0|) + t*(|1><2|+|2><1|)
      ring:  chain + t*exp(i*chi)*|0><2| + t*exp(-i*chi)*|2><0|

    topology: 'chain' or 'ring'
    chi: chiral phase on the 0<->2 bond (ring only)

    Basis: {|0>=0, |1>=1, |2>=2}
    """
    r_vecs = helix_site_vectors(phi, pitch)  # (3, 3)

    nx, ny, nz = float(n_vec[0]), float(n_vec[1]), float(n_vec[2])
    n_arr = np.array([nx, ny, nz])

    eps = eta * (r_vecs @ n_arr)   # shape (3,)

    H = np.diag(eps.astype(complex))

    # Nearest-neighbor hopping (real t)
    H[0, 1] += t
    H[1, 0] += t
    H[1, 2] += t
    H[2, 1] += t

    # Ring closure with chiral phase
    if topology == 'ring':
        phase = np.exp(1j * chi)
        H[0, 2] += t * phase
        H[2, 0] += t * np.conj(phase)

    return H


def build_model_B_internal_liouvillian(
    n_vec: np.ndarray,
    t: float, eta: float,
    phi: float, pitch: float,
    chi: float = 0.0,
    topology: str = 'chain',
    k1: float = 1.0,
    k2: float = 1.0,
) -> np.ndarray:
    """
    9x9 Haberkorn Liouvillian for the 3D internal {|0>,|1>,|2>} sector of Model B.

    L_int = -i[H_int, ·] - (k1/2){|1><1|, ·} - (k2/2){|2><2|, ·}

    Trace-decreasing: d/dt Tr(rho_int) = -k1*rho_11 - k2*rho_22
    Product sinks draw from sites 1 and 2 (source site 0 has no direct sink).
    """
    H = build_model_B_H_int(n_vec, t, eta, phi, pitch, chi, topology)

    P1 = np.zeros((3, 3), dtype=complex); P1[1, 1] = 1.0  # |1><1|
    P2 = np.zeros((3, 3), dtype=complex); P2[2, 2] = 1.0  # |2><2|

    L = _commutator_super(H)
    L += _anticommutator_super(k1 * P1 + k2 * P2)
    return L


def solve_model_B_yields(
    n_vec: np.ndarray,
    t: float, eta: float,
    phi: float, pitch: float,
    chi: float = 0.0,
    topology: str = 'chain',
    k1: float = 1.0,
    k2: float = 1.0,
    closure_tol: float = 1e-10,
    halt_on_violation: bool = True,
) -> tuple:
    """
    Compute (Y1, Y2, closure_error, trace_error) for Model B via Haberkorn linear solve.

    Y1 = k1 * integral_0^inf rho_11(t) dt
    Y2 = k2 * integral_0^inf rho_22(t) dt
    Y1 + Y2 = 1 (exact: all initial population |0><0| exits via sites 1 or 2)

    Returns: (Y1, Y2, closure_err, trace_err)
    """
    L = build_model_B_internal_liouvillian(
        n_vec, t, eta, phi, pitch, chi, topology, k1, k2)

    rho0 = np.zeros(9, dtype=complex)
    rho0[0] = 1.0

    rho_int = _dense_solve(-L, rho0)

    Y1 = k1 * float(np.real(rho_int[4]))
    Y2 = k2 * float(np.real(rho_int[8]))

    closure_err = abs(Y1 + Y2 - 1.0)
    trace_err = max(abs(float(np.imag(rho_int[0]))),
                    abs(float(np.imag(rho_int[4]))),
                    abs(float(np.imag(rho_int[8]))))
    if halt_on_violation and closure_err > closure_tol:
        raise RuntimeError(
            f"MODEL B CLOSURE VIOLATION: Y1+Y2={Y1+Y2:.12f} err={closure_err:.3e} "
            f"topology={topology} n={n_vec} k1={k1:.4f} k2={k2:.4f}"
        )
    return float(Y1), float(Y2), closure_err, trace_err


def scan_model_B(
    params: dict,
    u_grid: np.ndarray,
    n_orientations: int = 100,
    k0: float = DEFAULT_K0,
    closure_tol: float = 1e-10,
) -> dict:
    """
    Compute alpha(u) for one Model B parameter set.

    params keys: t, eta, phi, pitch, chi, topology

    Returns dict with alpha, basin, label, closure_max_err, metrics.
    """
    pts = fibonacci_sphere_pts(n_orientations)
    n_u = len(u_grid)
    n_o = len(pts)

    t        = params['t']
    eta      = params['eta']
    phi      = params['phi']
    pitch    = params['pitch']
    chi      = params.get('chi', 0.0)
    topology = params.get('topology', 'chain')

    Y1_mat   = np.zeros((n_u, n_o))
    cerr_mat = np.zeros((n_u, n_o))
    terr_mat = np.zeros((n_u, n_o))

    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u), k0)
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_B_yields(
                nvec, t, eta, phi, pitch, chi, topology, k1, k2,
                closure_tol=closure_tol, halt_on_violation=True,
            )
            Y1_mat[ui, oi]   = Y1
            cerr_mat[ui, oi] = cerr
            terr_mat[ui, oi] = terr

    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    basin = detect_basin_3d(u_grid, alpha)
    label = classify_response(u_grid, alpha, basin)
    n_sign = count_deriv_sign_changes(alpha)

    return {
        'alpha': alpha,
        'Y1_matrix': Y1_mat,
        'basin': basin,
        'label': label,
        'n_deriv_sign_changes': n_sign,
        'monotonicity_score': monotonicity_score(alpha),
        'closure_max_err': float(cerr_mat.max()),
        'trace_max_err': float(terr_mat.max()),
        'params': params,
        'n_orientations': n_orientations,
        'u_grid': u_grid,
    }


# ─────────────────────────────────────────────────────────
# Rate-scaling test
# ─────────────────────────────────────────────────────────

def rate_scaling_test(
    scan_fn,
    params: dict,
    u_grid: np.ndarray,
    lambdas: list = (0.1, 1.0, 10.0),
    n_orientations: int = 100,
    k0: float = DEFAULT_K0,
) -> dict:
    """
    Run rate-scaling test for one candidate.

    scan_fn(params, u_grid, n_orientations, k0=k0_scaled) → scan_result

    For each lambda, k0 -> lambda*k0. Computes:
      - raw alpha(u)
      - normalized alpha (alpha / max_alpha)
      - RMS normalized deviation vs lambda=1
      - peak shift delta_u_star
      - FWHM shift
      - amplitude ratio vs lambda=1
    """
    results = {}
    ref = None
    for lam in lambdas:
        # Pass lambda via a modified params copy for model-specific function
        res = scan_fn(params, u_grid, n_orientations, k0 * lam)
        alpha = res['alpha']
        basin = res['basin']
        peak_amp = basin.get('peak_amplitude', 0.0)
        alpha_norm = alpha / max(peak_amp, 1e-20)
        results[lam] = {
            'alpha': alpha,
            'alpha_norm': alpha_norm,
            'basin': basin,
            'label': res['label'],
        }
        if abs(lam - 1.0) < 1e-9:
            ref = results[lam]

    if ref is None:
        return {'error': 'lambda=1 not found', 'results': results}

    ref_norm = ref['alpha_norm']
    ref_u_star = ref['basin'].get('u_star', float('nan'))
    ref_fwhm   = ref['basin'].get('fwhm', 0.0)
    ref_amp    = ref['basin'].get('peak_amplitude', 1.0)

    scaling_metrics = {}
    for lam in lambdas:
        lres    = results[lam]
        lnorm   = lres['alpha_norm']
        rms_dev = float(np.sqrt(np.mean((lnorm - ref_norm)**2)))
        l_u_star = lres['basin'].get('u_star', float('nan'))
        l_fwhm   = lres['basin'].get('fwhm', 0.0)
        l_amp    = lres['basin'].get('peak_amplitude', 0.0)
        scaling_metrics[lam] = {
            'rms_norm_deviation': rms_dev,
            'delta_u_star': float(abs(l_u_star - ref_u_star)) if not np.isnan(l_u_star) else float('nan'),
            'delta_fwhm': float(abs(l_fwhm - ref_fwhm)),
            'amplitude_ratio': float(l_amp / max(ref_amp, 1e-20)),
            'label': lres['label'],
        }

    rms_all = [scaling_metrics[lam]['rms_norm_deviation'] for lam in lambdas if abs(lam - 1.0) > 1e-9]
    collapse_pass = all(r < 0.1 for r in rms_all)

    return {
        'scaling_metrics': scaling_metrics,
        'collapse_pass': collapse_pass,
        'rms_max': float(max(rms_all)) if rms_all else 0.0,
        'results': results,
    }


# ─────────────────────────────────────────────────────────
# Model A ensemble
# ─────────────────────────────────────────────────────────

def _one_realization_A(
    rng: np.random.Generator,
    u_grid: np.ndarray,
    pts: np.ndarray,
    params_mean: dict,
    sigma: float,
    k0: float,
    closure_tol: float = 1e-10,
) -> tuple:
    """One realization of structured ensemble for Model A."""
    def lognorm(mean_val):
        return float(mean_val * np.exp(rng.normal(0.0, sigma)))

    Delta0 = float(params_mean['Delta0'] + rng.normal(0.0, sigma * abs(params_mean['Delta0'] + 1e-6)))
    gx0    = lognorm(params_mean['gx0'])
    gy0    = float(params_mean['gy0'] + rng.normal(0.0, sigma * max(abs(params_mean['gy0']), 0.1)))
    dz     = float(params_mean['dz']  + rng.normal(0.0, sigma * max(abs(params_mean['dz']),  0.05)))
    ax     = lognorm(max(params_mean['ax'], 0.01))
    ay     = float(params_mean['ay'] + rng.normal(0.0, sigma * max(abs(params_mean['ay']), 0.05)))

    n_u = len(u_grid)
    n_o = len(pts)
    Y1_mat = np.zeros((n_u, n_o))

    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u), k0)
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_A_yields(
                nvec, Delta0, gx0, gy0, dz, ax, ay, k1, k2,
                closure_tol=closure_tol, halt_on_violation=True,
            )
            if cerr > closure_tol:
                raise RuntimeError(f"Model A ensemble closure violation: {cerr:.3e}")
            if terr > 1e-12:
                raise RuntimeError(f"Model A ensemble trace violation: {terr:.3e}")
            Y1_mat[ui, oi] = Y1

    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    basin = detect_basin_3d(u_grid, alpha)
    label = classify_response(u_grid, alpha, basin)
    return alpha, basin, label


def run_ensemble_A(
    params_mean: dict,
    u_grid: np.ndarray,
    n_orientations: int = 100,
    N: int = 64,
    sigma: float = 0.10,
    k0: float = DEFAULT_K0,
    seed: int = RANDOM_SEED,
    n_jobs: int = 1,
) -> dict:
    """Run N-realization structured ensemble for Model A candidate."""
    pts = fibonacci_sphere_pts(n_orientations)
    rng_root = np.random.default_rng(seed)
    seeds_r  = rng_root.integers(0, 2**31, size=N)

    def _one(s):
        rng = np.random.default_rng(int(s))
        return _one_realization_A(rng, u_grid, pts, params_mean, sigma, k0)

    results = Parallel(n_jobs=n_jobs)(delayed(_one)(s) for s in seeds_r)

    alpha_all = np.array([r[0] for r in results])
    basins    = [r[1] for r in results]
    labels    = [r[2] for r in results]

    alpha_mean = np.nanmean(alpha_all, axis=0)
    basin_mean = detect_basin_3d(u_grid, alpha_mean)
    label_mean = classify_response(u_grid, alpha_mean, basin_mean)

    frac_interior = float(np.mean([l == 'INTERIOR BASIN' for l in labels]))
    frac_peak_gt  = float(np.mean([b['peak_amplitude'] > 1e-6 for b in basins]))
    frac_fwhm_gt  = float(np.mean([b['fwhm'] > 0.3 for b in basins]))

    ci_int_lo,  ci_int_hi  = wilson_ci_95(frac_interior, N)
    ci_peak_lo, ci_peak_hi = wilson_ci_95(frac_peak_gt, N)
    ci_fwhm_lo, ci_fwhm_hi = wilson_ci_95(frac_fwhm_gt, N)

    return {
        'alpha_mean': alpha_mean, 'alpha_all': alpha_all,
        'basin_mean': basin_mean, 'label_mean': label_mean,
        'frac_interior': frac_interior, 'ci_int_lo': ci_int_lo, 'ci_int_hi': ci_int_hi,
        'frac_peak_gt_1e-6': frac_peak_gt, 'ci_peak_lo': ci_peak_lo, 'ci_peak_hi': ci_peak_hi,
        'frac_fwhm_gt_0.3': frac_fwhm_gt, 'ci_fwhm_lo': ci_fwhm_lo, 'ci_fwhm_hi': ci_fwhm_hi,
        'N': N, 'sigma': sigma, 'seed': seed, 'basins': basins, 'labels': labels,
    }


# ─────────────────────────────────────────────────────────
# Model B ensemble
# ─────────────────────────────────────────────────────────

def _one_realization_B(
    rng: np.random.Generator,
    u_grid: np.ndarray,
    pts: np.ndarray,
    params_mean: dict,
    sigma: float,
    k0: float,
    closure_tol: float = 1e-10,
) -> tuple:
    """One realization of structured ensemble for Model B."""
    def lognorm(mean_val):
        return float(abs(mean_val) * np.exp(rng.normal(0.0, sigma)))

    t     = lognorm(params_mean['t'])
    eta   = lognorm(params_mean['eta'])
    phi   = float(params_mean['phi'] + rng.normal(0.0, sigma * 0.3))
    pitch = lognorm(params_mean['pitch'])
    chi   = float(params_mean.get('chi', 0.0) + rng.normal(0.0, sigma * 0.3))
    topology = params_mean.get('topology', 'chain')

    n_u = len(u_grid)
    n_o = len(pts)
    Y1_mat = np.zeros((n_u, n_o))

    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u), k0)
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_B_yields(
                nvec, t, eta, phi, pitch, chi, topology, k1, k2,
                closure_tol=closure_tol, halt_on_violation=True,
            )
            if cerr > closure_tol:
                raise RuntimeError(f"Model B ensemble closure violation: {cerr:.3e}")
            if terr > 1e-12:
                raise RuntimeError(f"Model B ensemble trace violation: {terr:.3e}")
            Y1_mat[ui, oi] = Y1

    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    basin = detect_basin_3d(u_grid, alpha)
    label = classify_response(u_grid, alpha, basin)
    return alpha, basin, label


def run_ensemble_B(
    params_mean: dict,
    u_grid: np.ndarray,
    n_orientations: int = 100,
    N: int = 64,
    sigma: float = 0.10,
    k0: float = DEFAULT_K0,
    seed: int = RANDOM_SEED + 20,
    n_jobs: int = 1,
) -> dict:
    """Run N-realization structured ensemble for Model B candidate."""
    pts = fibonacci_sphere_pts(n_orientations)
    rng_root = np.random.default_rng(seed)
    seeds_r  = rng_root.integers(0, 2**31, size=N)

    def _one(s):
        rng = np.random.default_rng(int(s))
        return _one_realization_B(rng, u_grid, pts, params_mean, sigma, k0)

    results = Parallel(n_jobs=n_jobs)(delayed(_one)(s) for s in seeds_r)

    alpha_all = np.array([r[0] for r in results])
    basins    = [r[1] for r in results]
    labels    = [r[2] for r in results]

    alpha_mean = np.nanmean(alpha_all, axis=0)
    basin_mean = detect_basin_3d(u_grid, alpha_mean)
    label_mean = classify_response(u_grid, alpha_mean, basin_mean)

    frac_interior = float(np.mean([l == 'INTERIOR BASIN' for l in labels]))
    frac_peak_gt  = float(np.mean([b['peak_amplitude'] > 1e-6 for b in basins]))
    frac_fwhm_gt  = float(np.mean([b['fwhm'] > 0.3 for b in basins]))

    ci_int_lo,  ci_int_hi  = wilson_ci_95(frac_interior, N)
    ci_peak_lo, ci_peak_hi = wilson_ci_95(frac_peak_gt, N)
    ci_fwhm_lo, ci_fwhm_hi = wilson_ci_95(frac_fwhm_gt, N)

    return {
        'alpha_mean': alpha_mean, 'alpha_all': alpha_all,
        'basin_mean': basin_mean, 'label_mean': label_mean,
        'frac_interior': frac_interior, 'ci_int_lo': ci_int_lo, 'ci_int_hi': ci_int_hi,
        'frac_peak_gt_1e-6': frac_peak_gt, 'ci_peak_lo': ci_peak_lo, 'ci_peak_hi': ci_peak_hi,
        'frac_fwhm_gt_0.3': frac_fwhm_gt, 'ci_fwhm_lo': ci_fwhm_lo, 'ci_fwhm_hi': ci_fwhm_hi,
        'N': N, 'sigma': sigma, 'seed': seed, 'basins': basins, 'labels': labels,
    }
