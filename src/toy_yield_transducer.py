"""
toy_yield_transducer.py — Proper minimal yield-transducer toy model.

Model:
  Hilbert space: |S>, |T> (internal) + |P_S>, |P_T> (product/readout), d=4
  Basis ordering: 0=|S>, 1=|T>, 2=|P_S>, 3=|P_T>

  Hamiltonian (internal subspace only):
    H(theta) = (Delta/2)*sigma_z + g(theta)*sigma_x
    g(theta) = g0 * (1 + epsilon*cos(theta))

  Product sinks (Lindblad jump operators):
    L_S = sqrt(kS) * |P_S><S|
    L_T = sqrt(kT) * |P_T><T|

  Initial state: rho0 = |S><S|

  Yields (irreversible readout):
    Y_S = population in |P_S> at t -> infinity = kS * integral_0^inf rho_SS(t) dt
    Y_T = population in |P_T> at t -> infinity = kT * integral_0^inf rho_TT(t) dt
    Y_S + Y_T + residual_internal = 1 (always)

Solver strategy:
  Primary: 2D internal-sector Haberkorn linear solve (fast, exact for yields)
    L_2D is Haberkorn trace-decreasing on {|S>,|T>} sector
    rho_int_vec = solve(-L_2D, rho0_2D_vec)
    Y_S = kS * rho_int_vec[0],  Y_T = kT * rho_int_vec[3]

  Validation: full 4D Lindblad propagation via solve_ivp
    The 4D Lindblad is trace-PRESERVING (total trace=1 always)
    Y_S = rho_{P_S,P_S}(inf),  Y_T = rho_{P_T,P_T}(inf)
    residual = rho_{SS}(inf) + rho_{TT}(inf)

Rate parameterization (matching v3 radical-pair pipeline):
  u = log10(kS/kT),  kS = k0*sqrt(10^u),  kT = k0/sqrt(10^u)
  kS*kT = k0^2 = const

Old reversible toy (for comparison):
  H = (omega/2)*sigma_z + g*sigma_x
  L1 = sqrt(Gamma1)*|g><e|  (decay)
  L2 = sqrt(Gamma2)*|e><g|  (pump)
  readout = time-averaged excited-state population (NOT a yield)
"""

import numpy as np
from numpy import kron
from scipy.linalg import solve as _dense_solve
from scipy.integrate import solve_ivp
from joblib import Parallel, delayed

RANDOM_SEED = 42

# ─────────────────────────────────────────────────────────
# Default model parameters
# ─────────────────────────────────────────────────────────
DEFAULT_G0      = 1.0
DEFAULT_EPSILON = 0.25
DEFAULT_K0      = 1.0
DEFAULT_DELTA   = 0.1    # chosen after Delta sensitivity scan

DELTA_SCAN_VALUES = [0.05, 0.1, 0.2, 0.5]  # Delta/g0 ratios to scan

# ─────────────────────────────────────────────────────────
# Superoperator utilities (self-contained 2D or general d)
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
    """Superoperator for -{A, rho}/2."""
    d = A.shape[0]
    I = np.eye(d, dtype=complex)
    return -0.5 * (kron(A, I) + kron(I, A.T))


def _expect_vec(O: np.ndarray) -> np.ndarray:
    """Row vector e_O such that e_O @ rho_vec = Tr(O @ rho)."""
    return O.T.reshape(-1, order='F')


# ─────────────────────────────────────────────────────────
# Orientation grid
# ─────────────────────────────────────────────────────────

def orientation_grid(n: int = 100) -> np.ndarray:
    """
    Theta grid: n points uniform in cos(theta) over [-1, 1].
    Returns theta in [0, pi] (arccos of uniform cos_theta).
    """
    cos_theta = np.linspace(-1.0, 1.0, n)
    return np.arccos(cos_theta)


def coupling(theta: float, g0: float, epsilon: float) -> float:
    """g(theta) = g0 * (1 + epsilon * cos(theta))."""
    return g0 * (1.0 + epsilon * np.cos(theta))


# ─────────────────────────────────────────────────────────
# Rate parameterization
# ─────────────────────────────────────────────────────────

def u_to_rates(u: float, k0: float = DEFAULT_K0, lam: float = 1.0):
    """
    Convert u = log10(kS/kT) to (kS, kT).
    kS = lam * k0 * sqrt(10^u),  kT = lam * k0 / sqrt(10^u)
    kS * kT = lam^2 * k0^2 = const.
    """
    r = 10.0 ** u
    return float(lam * k0 * np.sqrt(r)), float(lam * k0 / np.sqrt(r))


# ─────────────────────────────────────────────────────────
# 2D internal-sector Liouvillian builders
# ─────────────────────────────────────────────────────────

def build_H_2D(theta: float, g0: float, epsilon: float, Delta: float) -> np.ndarray:
    """
    2D internal Hamiltonian.
    H = (Delta/2)*sigma_z + g(theta)*sigma_x
    Basis: {|S>, |T>}
    """
    g = coupling(theta, g0, epsilon)
    return np.array([
        [Delta / 2,  g        ],
        [g,          -Delta / 2],
    ], dtype=complex)


def build_internal_liouvillian(
    theta: float, g0: float, epsilon: float, Delta: float,
    kS: float, kT: float,
    gamma_dephasing: float = 0.0,
    gamma_flip: float = 0.0,
) -> np.ndarray:
    """
    4×4 Haberkorn-style Liouvillian for the 2D internal {|S>, |T>} sector.

    d/dt rho_internal = L_2D @ rho_vec  (trace-decreasing)
    d/dt Tr(rho) = -kS*rho_SS - kT*rho_TT

    Optional noise channels (internal only, do not couple to product states):
      gamma_dephasing: D[sigma_z_internal]  (internal dephasing)
      gamma_flip:      D[|S><T|] + D[|T><S|]  (symmetric internal-state-flip relaxation)
    """
    I2 = np.eye(2, dtype=complex)
    PS_int = np.array([[1, 0], [0, 0]], dtype=complex)   # |S><S|
    PT_int = np.array([[0, 0], [0, 1]], dtype=complex)   # |T><T|
    sz_int = np.array([[1, 0], [0, -1]], dtype=complex)  # sigma_z_internal

    H = build_H_2D(theta, g0, epsilon, Delta)
    L = _commutator_super(H)

    # Haberkorn sink: -kS/2*{|S><S|, ·} - kT/2*{|T><T|, ·}
    L += _anticommutator_super(kS * PS_int + kT * PT_int)

    # Dephasing D[sigma_z_internal]
    if gamma_dephasing > 0.0:
        L += gamma_dephasing * _lindblad_super(sz_int)

    # Symmetric internal-state-flip relaxation: D[|S><T|] + D[|T><S|]
    if gamma_flip > 0.0:
        ST = np.array([[0, 1], [0, 0]], dtype=complex)   # |S><T|
        TS = np.array([[0, 0], [1, 0]], dtype=complex)   # |T><S|
        L += gamma_flip * (_lindblad_super(ST) + _lindblad_super(TS))

    return L


# ─────────────────────────────────────────────────────────
# 4D full Lindblad builder (for trace-conservation validation)
# ─────────────────────────────────────────────────────────

def build_full_4d_liouvillian(
    theta: float, g0: float, epsilon: float, Delta: float,
    kS: float, kT: float,
) -> np.ndarray:
    """
    16×16 Lindblad Liouvillian for the full 4D system.
    Basis: |S>=0, |T>=1, |P_S>=2, |P_T>=3

    This Liouvillian is trace-PRESERVING (total trace=1 always).
    Population flows from {|S>,|T>} to {|P_S>,|P_T>} irreversibly.

    H_4D acts only on internal subspace (zero on product states).
    Jump operators: L_S = sqrt(kS)*|P_S><S|, L_T = sqrt(kT)*|P_T><T|
    """
    g = coupling(theta, g0, epsilon)

    # 4D Hamiltonian (internal subspace only)
    H_4D = np.zeros((4, 4), dtype=complex)
    H_4D[0, 0] = Delta / 2
    H_4D[1, 1] = -Delta / 2
    H_4D[0, 1] = g
    H_4D[1, 0] = g

    # Jump operators
    L_S_op = np.zeros((4, 4), dtype=complex)
    L_S_op[2, 0] = np.sqrt(kS)   # |P_S><S|

    L_T_op = np.zeros((4, 4), dtype=complex)
    L_T_op[3, 1] = np.sqrt(kT)   # |P_T><T|

    L = _commutator_super(H_4D)
    L += _lindblad_super(L_S_op)
    L += _lindblad_super(L_T_op)

    return L


# ─────────────────────────────────────────────────────────
# Solvers
# ─────────────────────────────────────────────────────────

def solve_yields_linear(
    theta: float, g0: float, epsilon: float, Delta: float,
    kS: float, kT: float,
    gamma_dephasing: float = 0.0,
    gamma_flip: float = 0.0,
    closure_tol: float = 1e-10,
    halt_on_violation: bool = True,
):
    """
    Compute (Y_S, Y_T) via 2D internal-sector linear solve.

    Primary solver: Y_S = kS * integral rho_SS dt, Y_T = kT * integral rho_TT dt
    By Haberkorn trace balance: Y_S + Y_T = 1 exactly.

    Returns: (Y_S, Y_T, closure_error)
    """
    L = build_internal_liouvillian(theta, g0, epsilon, Delta, kS, kT,
                                   gamma_dephasing, gamma_flip)
    rho0_vec = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)   # |S><S| col-major

    rho_int = _dense_solve(-L, rho0_vec)
    Y_S = kS * float(np.real(rho_int[0]))   # kS * integral rho_SS dt
    Y_T = kT * float(np.real(rho_int[3]))   # kT * integral rho_TT dt

    closure_err = abs(Y_S + Y_T - 1.0)
    if halt_on_violation and closure_err > closure_tol:
        raise RuntimeError(
            f"YIELD CLOSURE VIOLATION: Y_S+Y_T = {Y_S+Y_T:.12f}, "
            f"err = {closure_err:.3e} > tol {closure_tol:.1e}. "
            f"theta={theta:.4f}, g0={g0}, eps={epsilon}, Delta={Delta}, "
            f"kS={kS:.4f}, kT={kT:.4f}"
        )

    return float(Y_S), float(Y_T), closure_err


def propagate_4d_yields(
    theta: float, g0: float, epsilon: float, Delta: float,
    kS: float, kT: float,
    tmax: float = 100.0,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    n_trace_checks: int = 50,
    trace_tol: float = 1e-12,
    halt_on_trace_violation: bool = True,
):
    """
    Full 4D Lindblad propagation via solve_ivp.

    The 4D Lindblad is trace-PRESERVING; total trace remains 1 within tol.
    At t -> infinity:
      Y_S = rho_{P_S,P_S}(inf)
      Y_T = rho_{P_T,P_T}(inf)
      residual = rho_{SS}(inf) + rho_{TT}(inf) (~0 at large tmax)

    Returns: (Y_S, Y_T, residual, max_trace_err)
    """
    L_4D = build_full_4d_liouvillian(theta, g0, epsilon, Delta, kS, kT)
    d2 = 16   # 4^2 Liouville space

    # Initial state rho0 = |S><S| in 4D
    rho0_4D = np.zeros((4, 4), dtype=complex)
    rho0_4D[0, 0] = 1.0
    rho0_vec = rho0_4D.reshape(-1, order='F')

    # Trace row vector: Tr(rho) = sum of diagonal elements
    # In col-major vec: diagonal indices are 0, 5, 10, 15 for 4x4
    diag_idx = np.array([0, 5, 10, 15])

    # Propagate real-imag split ODE
    def odefn(t, y):
        rho_c = (y[:d2] + 1j * y[d2:2 * d2])
        drho = L_4D @ rho_c
        return np.concatenate([drho.real, drho.imag])

    y0 = np.concatenate([rho0_vec.real, rho0_vec.imag])
    t_eval = np.linspace(0, tmax, n_trace_checks + 1)

    sol = solve_ivp(
        odefn, [0.0, tmax], y0,
        method='RK45', rtol=rtol, atol=atol,
        t_eval=t_eval, dense_output=False,
    )
    if not sol.success:
        raise RuntimeError(f"4D solve_ivp failed: {sol.message}")

    # Check trace conservation at all time points
    max_trace_err = 0.0
    for k in range(sol.y.shape[1]):
        rho_re = sol.y[:d2, k]
        tr = float(rho_re[diag_idx].sum())
        err = abs(tr - 1.0)
        max_trace_err = max(max_trace_err, err)

    if halt_on_trace_violation and max_trace_err > trace_tol:
        raise RuntimeError(
            f"4D TRACE VIOLATION: max|Tr(rho)-1| = {max_trace_err:.3e} > {trace_tol:.1e}"
        )

    # Read off final state
    rho_final_re = sol.y[:d2, -1]
    rho_final_im = sol.y[d2:, -1]
    rho_final_vec = rho_final_re + 1j * rho_final_im
    rho_final = rho_final_vec.reshape((4, 4), order='F')

    Y_S     = float(np.real(rho_final[2, 2]))   # |P_S><P_S| population
    Y_T     = float(np.real(rho_final[3, 3]))   # |P_T><P_T| population
    residual = float(np.real(rho_final[0, 0] + rho_final[1, 1]))  # internal

    return Y_S, Y_T, residual, max_trace_err


# ─────────────────────────────────────────────────────────
# Basin detection
# ─────────────────────────────────────────────────────────

def detect_basin(u_grid: np.ndarray, alpha: np.ndarray):
    """
    Detect a finite response basin in alpha(u).

    Returns dict with:
      u_star, fwhm, peak_amplitude, area, basin_present
    """
    from scipy.ndimage import gaussian_filter1d

    if len(alpha) < 3:
        return {'basin_present': False, 'u_star': float('nan'),
                'fwhm': 0.0, 'peak_amplitude': 0.0, 'area': 0.0}

    # Smooth slightly for peak detection
    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star = float(u_grid[peak_idx])

    # FWHM
    half = peak_amp / 2.0
    above = sm >= half
    if np.any(above) and peak_amp > 1e-10:
        idx_on = np.where(above)[0]
        fwhm = float(u_grid[idx_on[-1]] - u_grid[idx_on[0]])
    else:
        fwhm = 0.0

    # Area (trapezoidal)
    du = np.diff(u_grid)
    area = float(np.sum(0.5 * (alpha[:-1] + alpha[1:]) * du))

    basin_present = (peak_amp > 1e-6) and (fwhm > 0.3)

    return {
        'basin_present': bool(basin_present),
        'u_star': u_star,
        'fwhm': fwhm,
        'peak_amplitude': float(peak_amp),
        'area': area,
    }


# ─────────────────────────────────────────────────────────
# Alpha scan (primary sweep)
# ─────────────────────────────────────────────────────────

def compute_alpha_scan(
    u_grid: np.ndarray,
    n_orientations: int = 100,
    g0: float = DEFAULT_G0,
    epsilon: float = DEFAULT_EPSILON,
    Delta: float = DEFAULT_DELTA,
    k0: float = DEFAULT_K0,
    lam: float = 1.0,
    gamma_dephasing: float = 0.0,
    gamma_flip: float = 0.0,
    n_jobs: int = 1,
    closure_tol: float = 1e-10,
):
    """
    Compute alpha(u) = max_theta Y_S(theta,u) - min_theta Y_S(theta,u).

    Returns dict with u_grid, alpha, Y_S_matrix (n_u x n_theta),
    closure_max_err, and basin info.
    """
    theta_grid = orientation_grid(n_orientations)
    n_u = len(u_grid)
    n_th = len(theta_grid)

    def _one_point(ui, ti):
        kS, kT = u_to_rates(float(u_grid[ui]), k0, lam)
        th = float(theta_grid[ti])
        YS, YT, cerr = solve_yields_linear(
            th, g0, epsilon, Delta, kS, kT,
            gamma_dephasing, gamma_flip,
            closure_tol=closure_tol, halt_on_violation=True,
        )
        return ui, ti, YS, YT, cerr

    if n_jobs != 1:
        tasks = [(ui, ti) for ui in range(n_u) for ti in range(n_th)]
        results = Parallel(n_jobs=n_jobs, prefer='threads')(
            delayed(_one_point)(ui, ti) for ui, ti in tasks
        )
    else:
        results = [_one_point(ui, ti)
                   for ui in range(n_u) for ti in range(n_th)]

    Y_S_mat = np.zeros((n_u, n_th))
    Y_T_mat = np.zeros((n_u, n_th))
    cerr_mat = np.zeros((n_u, n_th))

    for ui, ti, YS, YT, cerr in results:
        Y_S_mat[ui, ti] = YS
        Y_T_mat[ui, ti] = YT
        cerr_mat[ui, ti] = cerr

    alpha = Y_S_mat.max(axis=1) - Y_S_mat.min(axis=1)
    theta_max_idx = Y_S_mat.argmax(axis=1)
    theta_min_idx = Y_S_mat.argmin(axis=1)

    basin = detect_basin(u_grid, alpha)

    return {
        'u_grid': u_grid,
        'alpha': alpha,
        'Y_S_matrix': Y_S_mat,
        'Y_T_matrix': Y_T_mat,
        'closure_max_err': float(cerr_mat.max()),
        'theta_grid': theta_grid,
        'theta_max': theta_grid[theta_max_idx],
        'theta_min': theta_grid[theta_min_idx],
        'basin': basin,
        'n_orientations': n_orientations,
        'params': {
            'g0': g0, 'epsilon': epsilon, 'Delta': Delta,
            'k0': k0, 'lam': lam,
            'gamma_dephasing': gamma_dephasing,
            'gamma_flip': gamma_flip,
        },
    }


# ─────────────────────────────────────────────────────────
# Single realization (for ensemble)
# ─────────────────────────────────────────────────────────

def _one_realization(
    rng: np.random.Generator,
    u_grid: np.ndarray,
    theta_grid: np.ndarray,
    g0_mean: float,
    k0_mean: float,
    Delta_mean: float,
    epsilon_mean: float,
    sigma_log: float,
    closure_tol: float = 1e-10,
):
    """
    One realization of the structured ensemble.

    Parameters sampled:
      g0    ~ lognormal(mean=g0_mean, sigma=sigma_log)
      k0    ~ lognormal(mean=k0_mean, sigma=sigma_log)
      Delta ~ normal(mean=Delta_mean, std=sigma_log*Delta_mean)
      epsilon ~ uniform(0.1, 0.4)

    Returns: alpha array, Y_S matrix, basin dict
    """
    g0_r = float(g0_mean * np.exp(rng.normal(0.0, sigma_log)))
    k0_r = float(k0_mean * np.exp(rng.normal(0.0, sigma_log)))
    Delta_r = float(Delta_mean + rng.normal(0.0, sigma_log * abs(Delta_mean + 1e-6)))
    epsilon_r = float(rng.uniform(0.1, 0.4))

    n_u = len(u_grid)
    n_th = len(theta_grid)
    Y_S_mat = np.zeros((n_u, n_th))

    for ui, u in enumerate(u_grid):
        kS, kT = u_to_rates(float(u), k0_r)
        for ti, th in enumerate(theta_grid):
            YS, YT, cerr = solve_yields_linear(
                float(th), g0_r, epsilon_r, Delta_r, kS, kT,
                closure_tol=closure_tol, halt_on_violation=True,
            )
            if cerr > closure_tol:
                raise RuntimeError(
                    f"Closure violation in ensemble realization: cerr={cerr:.3e} "
                    f"at u={u:.4f}, theta={th:.4f}"
                )
            Y_S_mat[ui, ti] = YS

    alpha = np.nanmax(Y_S_mat, axis=1) - np.nanmin(Y_S_mat, axis=1)
    basin = detect_basin(u_grid, alpha)

    return alpha, Y_S_mat, basin, {
        'g0': g0_r, 'k0': k0_r, 'Delta': Delta_r, 'epsilon': epsilon_r,
    }


def run_structured_ensemble(
    u_grid: np.ndarray,
    n_orientations: int = 100,
    N: int = 256,
    g0_mean: float = DEFAULT_G0,
    k0_mean: float = DEFAULT_K0,
    Delta_mean: float = DEFAULT_DELTA,
    epsilon_mean: float = DEFAULT_EPSILON,
    sigma_log: float = 0.15,
    n_jobs: int = 1,
    seed: int = RANDOM_SEED,
):
    """
    Run N realizations of the structured ensemble.

    Physical parameters are drawn as described in task spec.
    Returns dict with per-realization and ensemble statistics.
    """
    theta_grid = orientation_grid(n_orientations)
    rng_root = np.random.default_rng(seed)
    seeds_r = rng_root.integers(0, 2 ** 31, size=N)

    def _one(s):
        rng = np.random.default_rng(int(s))
        return _one_realization(
            rng, u_grid, theta_grid,
            g0_mean, k0_mean, Delta_mean, epsilon_mean, sigma_log,
        )

    results = Parallel(n_jobs=n_jobs)(
        delayed(_one)(s) for s in seeds_r
    )

    alpha_all = np.array([r[0] for r in results])      # (N, n_u)
    basins     = [r[2] for r in results]
    params_all = [r[3] for r in results]

    alpha_mean = np.nanmean(alpha_all, axis=0)
    alpha_std  = np.nanstd(alpha_all, axis=0)

    # Bootstrap CI on mean alpha(u)
    rng_bs = np.random.default_rng(seed + 1)
    bs = np.zeros((1000, len(u_grid)))
    for k in range(1000):
        idx = rng_bs.integers(0, N, size=N)
        bs[k] = np.nanmean(alpha_all[idx], axis=0)
    ci_lo = np.percentile(bs, 2.5, axis=0)
    ci_hi = np.percentile(bs, 97.5, axis=0)

    # Ensemble basin detection on mean alpha
    basin_mean = detect_basin(u_grid, alpha_mean)

    # Per-realization basin fractions
    frac_basin       = float(np.mean([b['basin_present'] for b in basins]))
    frac_peak_gt_thr = float(np.mean([b['peak_amplitude'] > 1e-6 for b in basins]))
    frac_fwhm_gt_thr = float(np.mean([b['fwhm'] > 0.3 for b in basins]))

    # Wilson score 95% CI for each fraction
    def _wilson95(p, n):
        z = 1.96
        if n == 0:
            return 0.0, 1.0
        denom = 1.0 + z**2 / n
        center = (p + z**2 / (2 * n)) / denom
        half = z * np.sqrt(max(p * (1 - p) / n + z**2 / (4 * n**2), 0.0)) / denom
        return float(np.clip(center - half, 0.0, 1.0)), float(np.clip(center + half, 0.0, 1.0))

    frac_basin_ci_lo,    frac_basin_ci_hi    = _wilson95(frac_basin,       N)
    frac_peak_ci_lo,     frac_peak_ci_hi     = _wilson95(frac_peak_gt_thr, N)
    frac_fwhm_ci_lo,     frac_fwhm_ci_hi     = _wilson95(frac_fwhm_gt_thr, N)

    # u_star values for realizations that have a basin
    u_stars = [b['u_star'] for b in basins if b['basin_present']]
    u_star_mean = float(np.mean(u_stars)) if u_stars else float('nan')
    u_star_std  = float(np.std(u_stars)) if u_stars else float('nan')

    return {
        'u_grid': u_grid,
        'alpha_mean': alpha_mean,
        'alpha_std': alpha_std,
        'ci_lo_95': ci_lo,
        'ci_hi_95': ci_hi,
        'basin_mean': basin_mean,
        'frac_basin': frac_basin,
        'frac_basin_ci_lo': frac_basin_ci_lo,
        'frac_basin_ci_hi': frac_basin_ci_hi,
        'frac_peak_gt_1e-6': frac_peak_gt_thr,
        'frac_peak_ci_lo': frac_peak_ci_lo,
        'frac_peak_ci_hi': frac_peak_ci_hi,
        'frac_fwhm_gt_0.3': frac_fwhm_gt_thr,
        'frac_fwhm_ci_lo': frac_fwhm_ci_lo,
        'frac_fwhm_ci_hi': frac_fwhm_ci_hi,
        'N': N,
        'n_orientations': n_orientations,
        'sigma_log': sigma_log,
        'seed': seed,
        'u_star_mean': u_star_mean,
        'u_star_std': u_star_std,
        'basins': basins,
        'alpha_all': alpha_all,
        'params_all': params_all,
    }


# ─────────────────────────────────────────────────────────
# Old reversible toy model (for comparison)
# ─────────────────────────────────────────────────────────

def build_old_toy_liouvillian(
    g: float = 1.0,
    omega: float = 0.1,
    Gamma1: float = 1.0,
    Gamma2: float = 0.5,
) -> np.ndarray:
    """
    Old reversible two-level toy Liouvillian.
    Basis: {|e>, |g>} (excited, ground)

    H = (omega/2)*sigma_z + g*sigma_x
    L1 = sqrt(Gamma1)*|g><e|  (decay)
    L2 = sqrt(Gamma2)*|e><g|  (pump)
    """
    H = np.array([
        [omega / 2,  g       ],
        [g,          -omega / 2],
    ], dtype=complex)

    # Basis: row/col ordered as {|e>, |g>}
    # [[0,0],[1,0]] = |g><e| (decay: e→g)  → Gamma1 is the decay rate
    # [[0,1],[0,0]] = |e><g| (pump:  g→e)  → Gamma2 is the pump rate
    L1 = np.sqrt(Gamma1) * np.array([[0, 0], [1, 0]], dtype=complex)  # decay |g><e|
    L2 = np.sqrt(Gamma2) * np.array([[0, 1], [0, 0]], dtype=complex)  # pump  |e><g|

    L = _commutator_super(H)
    L += _lindblad_super(L1)
    L += _lindblad_super(L2)

    return L


def solve_old_toy_steadystate(
    g: float, omega: float, Gamma1: float = 1.0, Gamma2: float = 0.5,
):
    """
    Steady-state excited-state population of old reversible toy.
    Uses solve_ivp to find steady state.
    """
    L = build_old_toy_liouvillian(g, omega, Gamma1, Gamma2)
    rho0_vec = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)  # start in |e>

    # Steady-state readout: integrate time-average over [0, T]
    d2 = 4
    T = 50.0
    Pe_obs = np.zeros((2, 2), dtype=complex)
    Pe_obs[0, 0] = 1.0  # |e><e|
    e_Pe = _expect_vec(Pe_obs)   # row vector for Tr(|e><e| rho)

    def odefn(t, y):
        rho_c = y[:d2] + 1j * y[d2:2 * d2]   # real (4) + i*imag (4); skip integral slot
        drho  = L @ rho_c
        pe    = float(np.real(e_Pe @ rho_c))
        return np.concatenate([drho.real, drho.imag, [pe]])

    y0 = np.concatenate([rho0_vec.real, rho0_vec.imag, [0.0]])
    sol = solve_ivp(odefn, [0.0, T], y0, method='RK45', rtol=1e-10, atol=1e-12)
    if not sol.success:
        return float('nan')

    Pe_avg = float(sol.y[8, -1]) / T   # time-averaged Pe
    return Pe_avg


def compute_old_toy_alpha_scan(
    u_grid: np.ndarray,
    n_orientations: int = 100,
    g0: float = DEFAULT_G0,
    epsilon: float = DEFAULT_EPSILON,
    omega: float = DEFAULT_DELTA,
    Gamma0: float = 1.0,
    n_jobs: int = 1,
):
    """
    Alpha scan for the old reversible toy model over u = log10(Gamma1/Gamma2).

    u parameterizes the decay/pump rate ratio, directly analogous to the new
    model's u = log10(kS/kT):
        r      = 10^u
        Gamma1 = Gamma0 * sqrt(r)   (decay, analogous to kS)
        Gamma2 = Gamma0 / sqrt(r)   (pump,  analogous to kT)

    Readout is the time-averaged excited-state population Pe_ss(theta, u), NOT
    an irreversible yield.  alpha(u) = max_theta Pe_ss - min_theta Pe_ss.

    The alpha shape may differ markedly from the yield-transducer model because
    the steady-state of a reversible pumped system is determined by the
    population balance, not by irreversible product accumulation.
    """
    theta_grid = orientation_grid(n_orientations)
    n_u  = len(u_grid)
    n_th = len(theta_grid)

    def _one(ui, ti):
        u  = float(u_grid[ui])
        r  = 10.0 ** u
        G1 = Gamma0 * np.sqrt(r)
        G2 = Gamma0 / np.sqrt(r)
        th = float(theta_grid[ti])
        g  = g0 * (1.0 + epsilon * np.cos(th))
        Pe = solve_old_toy_steadystate(g, omega, G1, G2)
        return ui, ti, Pe

    if n_jobs != 1:
        tasks = [(ui, ti) for ui in range(n_u) for ti in range(n_th)]
        results = Parallel(n_jobs=n_jobs, prefer='threads')(
            delayed(_one)(ui, ti) for ui, ti in tasks
        )
    else:
        results = [_one(ui, ti) for ui in range(n_u) for ti in range(n_th)]

    Pe_mat = np.zeros((n_u, n_th))
    for ui, ti, Pe in results:
        Pe_mat[ui, ti] = Pe if not np.isnan(Pe) else 0.0

    alpha_old = Pe_mat.max(axis=1) - Pe_mat.min(axis=1)
    return alpha_old, Pe_mat, theta_grid


def _one_old_realization(
    rng: np.random.Generator,
    u_grid: np.ndarray,
    theta_grid: np.ndarray,
    g0_mean: float,
    omega_mean: float,
    epsilon_mean: float,
    sigma_log: float,
    Gamma0: float = 1.0,
):
    """
    One realization of the old reversible toy ensemble.

    u = log10(Gamma1/Gamma2): Gamma1 = Gamma0*sqrt(10^u), Gamma2 = Gamma0/sqrt(10^u).
    This mirrors the new-model parameterization kS = k0*sqrt(10^u), kT = k0/sqrt(10^u)
    so the two models scan identical u coordinates for apples-to-apples comparison.
    """
    g0_r    = float(g0_mean * np.exp(rng.normal(0.0, sigma_log)))
    omega_r = float(max(0.0, omega_mean + rng.normal(0.0, sigma_log * abs(omega_mean))))
    eps_r   = float(rng.uniform(0.1, 0.4))

    n_u  = len(u_grid)
    n_th = len(theta_grid)
    Pe_mat = np.zeros((n_u, n_th))

    for ui in range(n_u):
        u  = float(u_grid[ui])
        r  = 10.0 ** u
        G1 = Gamma0 * np.sqrt(r)
        G2 = Gamma0 / np.sqrt(r)
        for ti, th in enumerate(theta_grid):
            g  = g0_r * (1.0 + eps_r * np.cos(float(th)))
            Pe = solve_old_toy_steadystate(g, omega_r, G1, G2)
            Pe_mat[ui, ti] = Pe if not np.isnan(Pe) else 0.0

    alpha = Pe_mat.max(axis=1) - Pe_mat.min(axis=1)
    basin = detect_basin(u_grid, alpha)
    return alpha, basin


def run_old_toy_ensemble(
    u_grid: np.ndarray,
    n_orientations: int = 100,
    N: int = 64,
    g0_mean: float = DEFAULT_G0,
    omega_mean: float = DEFAULT_DELTA,
    epsilon_mean: float = DEFAULT_EPSILON,
    sigma_log: float = 0.15,
    seed: int = RANDOM_SEED + 10,
    n_jobs: int = 1,
):
    """Run N realizations of the old reversible toy ensemble."""
    theta_grid = orientation_grid(n_orientations)
    rng_root = np.random.default_rng(seed)
    seeds_r = rng_root.integers(0, 2 ** 31, size=N)

    def _one(s):
        rng = np.random.default_rng(int(s))
        return _one_old_realization(
            rng, u_grid, theta_grid,
            g0_mean, omega_mean, epsilon_mean, sigma_log,
        )

    results = Parallel(n_jobs=n_jobs)(delayed(_one)(s) for s in seeds_r)

    alpha_all = np.array([r[0] for r in results])
    basins    = [r[1] for r in results]

    alpha_mean = np.nanmean(alpha_all, axis=0)
    frac_basin = float(np.mean([b['basin_present'] for b in basins]))
    basin_mean = detect_basin(u_grid, alpha_mean)

    # Wilson score 95% CI for frac_basin
    z = 1.96
    p = frac_basin
    denom = 1.0 + z**2 / N
    center = (p + z**2 / (2 * N)) / denom
    half = z * np.sqrt(max(p * (1 - p) / N + z**2 / (4 * N**2), 0.0)) / denom
    frac_basin_ci_lo = float(np.clip(center - half, 0.0, 1.0))
    frac_basin_ci_hi = float(np.clip(center + half, 0.0, 1.0))

    return {
        'u_grid': u_grid,
        'alpha_mean': alpha_mean,
        'frac_basin': frac_basin,
        'frac_basin_ci_lo': frac_basin_ci_lo,
        'frac_basin_ci_hi': frac_basin_ci_hi,
        'N': N,
        'sigma_log': sigma_log,
        'basin_mean': basin_mean,
        'basins': basins,
        'alpha_all': alpha_all,
    }
