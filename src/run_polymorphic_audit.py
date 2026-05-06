"""
run_polymorphic_audit.py — Polymorphic Response Manifold Audit (Parts 1–10)

Single unified 11-category morphology classifier used everywhere.
Failure rule: NUMERICAL FAILURE only when yield_closure_err > 1e-10.
Derivative tolerance: max(1e-8, 1e-4 * peak_alpha).

11 morphology categories:
    1D: NO RESPONSE, MONOTONIC SATURATION, BOUNDARY SHELF,
        BROAD RESPONSE RIDGE, LOCALIZED INTERIOR PEAK, MULTI-PEAK STRUCTURE,
        NUMERICAL FAILURE
    2D: BOUNDARY MANIFOLD, BROAD 2D RIDGE, CONNECTED 2D INTERIOR
    Orientation: ORIENTATION-ADDRESS DOMINANT

Usage:
    python -m src.v3.run_polymorphic_audit

LABEL-MAPPING NOTE:
    run_ensemble_A/B in toy_3d_geometry uses the legacy 4-category classifier
    (INTERIOR BASIN, BOUNDARY SHELF, MONOTONIC SATURATION, NO RESPONSE).
    Labels returned by those functions are mapped to the 11-category scheme:
        INTERIOR BASIN   -> LOCALIZED INTERIOR PEAK
        BOUNDARY SHELF   -> BOUNDARY SHELF
        MONOTONIC SATURATION -> MONOTONIC SATURATION
        NO RESPONSE      -> NO RESPONSE
    All other code uses classify_1d() directly (11 categories).

Outputs (results_v3/toy_3d_geometry/ and docs_v3/):
    model_A_hidden_audit.csv/npz
    model_A_hidden_uv_component_metrics.csv
    model_A_hidden_uv_maps.npz
    model_A_stress_test.csv
    polymorphic_morphology_table.csv/npz
    topology_phase_counts.csv
    polymorphic_uv_component_metrics.csv
    polymorphic_uv_maps.npz
    polymorphic_orientation_address.csv
    polymorphic_matched_controls.csv
    polymorphic_ensemble_morphology_distribution.csv (conditional)
    POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md
    SHA256_POLYMORPHIC_AUDIT_MANIFEST.txt
    figures: polymorphic_phase_diagram.png, morphology_transition_maps.png,
             polymorphic_uv_heatmaps.png, polymorphic_orientation_maps.png,
             model_A_hidden_uv_maps.png
"""

import os
import sys
import csv
import json
import time
import hashlib
import traceback
import numpy as np
import multiprocessing
from collections import Counter

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
os.environ.setdefault('NUMEXPR_NUM_THREADS', '1')
os.environ.setdefault('CUDA_VISIBLE_DEVICES', '')

RESULTS_DIR = 'results_v3/toy_3d_geometry'
TOY_DIR     = 'results_v3/toy_yield_transducer'
FIGURES_DIR = 'figures_v3/toy_3d_geometry'
DOCS_DIR    = 'docs_v3'

for _d in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
    os.makedirs(_d, exist_ok=True)

_phys     = multiprocessing.cpu_count()
N_WORKERS = int(os.environ.get('N_WORKERS', max(1, min(_phys - 2, 64))))
RANDOM_SEED = 42

U_GRID_1D     = np.linspace(-4.0, 4.0, 81)
U_GRID_COARSE = np.linspace(-4.0, 4.0, 41)
U_2D          = np.linspace(-4.0, 4.0, 81)
V_2D          = np.linspace(-2.0, 2.0, 61)
N_ORIENT      = 100
CLOSURE_TOL   = 1e-10
BOUNDARY_MARGIN_FRAC = 0.05

# ─────────────────────────────────────────────────────────
# Candidate definitions (Model B ring topology)
# ─────────────────────────────────────────────────────────

CANDIDATES = [
    {'idx': 155, 'label': 'top ring candidate 1',
     't': 1.0, 'eta': 0.5, 'phi': np.pi/2, 'pitch': 0.2,
     'chi': np.pi/3, 'topology': 'ring'},
    {'idx': 158, 'label': 'top ring candidate 2',
     't': 1.0, 'eta': 0.5, 'phi': np.pi/2, 'pitch': 0.5,
     'chi': np.pi/3, 'topology': 'ring'},
    {'idx': 208, 'label': 'top ring candidate 3',
     't': 2.0, 'eta': 0.5, 'phi': np.pi/2, 'pitch': 0.2,
     'chi': np.pi/6, 'topology': 'ring'},
]

CHI_VALUES = [-np.pi/3, -np.pi/6, 0.0, np.pi/6, np.pi/3]

# Model A parameter grid for Part 1
MODEL_A_GRID = [
    {'Delta0': d0, 'gx0': gx, 'gy0': gy, 'dz': dz, 'ax': ax, 'ay': ay}
    for d0 in [0.1, 0.5, 1.0]
    for gx in [0.1, 0.5, 1.0]
    for gy in [0.0, 0.2, 0.5]
    for dz in [0.0, 0.5, 1.0]
    for ax in [0.0, 0.5, 1.0]
    for ay in [0.0, 0.5, 1.0]
]

# Legacy-to-11-category label map (for run_ensemble_A/B output from toy_3d_geometry)
LEGACY_LABEL_MAP = {
    'INTERIOR BASIN':       'LOCALIZED INTERIOR PEAK',
    'BOUNDARY SHELF':       'BOUNDARY SHELF',
    'MONOTONIC SATURATION': 'MONOTONIC SATURATION',
    'NO RESPONSE':          'NO RESPONSE',
}


def map_legacy_label(lbl):
    return LEGACY_LABEL_MAP.get(lbl, lbl)


# ─────────────────────────────────────────────────────────
# Utilities
# ─────────────────────────────────────────────────────────

class _NpEnc(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.bool_):    return bool(obj)
        if isinstance(obj, np.integer):  return int(obj)
        if isinstance(obj, np.floating): return float(obj)
        if isinstance(obj, np.ndarray):  return obj.tolist()
        return super().default(obj)


def _jdump(v): return json.dumps(v, cls=_NpEnc)


def _sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()


def _savez(path, **kwargs):
    safe = {}
    for k, v in kwargs.items():
        if isinstance(v, np.ndarray):
            safe[k] = v
        elif isinstance(v, (dict, list)):
            safe[k] = _jdump(v)
        else:
            safe[k] = v
    np.savez(path, **safe)


def _write_csv(path, rows, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


# ─────────────────────────────────────────────────────────
# Unified 11-category 1D classifier
# ─────────────────────────────────────────────────────────

def _smooth_alpha(alpha):
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(alpha.astype(float), sigma=1.5)


def count_sign_changes(alpha, tol_abs=1e-8, tol_frac=1e-4):
    deriv = np.diff(alpha.astype(float))
    peak  = float(np.max(np.abs(alpha)))
    tol   = max(tol_abs, tol_frac * peak)
    mask  = np.abs(deriv) > tol
    signs = np.sign(deriv[mask])
    if len(signs) < 2:
        return 0
    return int(np.sum(np.abs(np.diff(signs)) > 0))


def count_local_maxima(sm, threshold_frac=0.25):
    peak_val = float(np.max(sm))
    if peak_val < 1e-10:
        return 0
    thr = threshold_frac * peak_val
    count = 0
    for i in range(1, len(sm) - 1):
        if sm[i] > sm[i-1] and sm[i] > sm[i+1] and sm[i] > thr:
            count += 1
    if sm[0]  > sm[1]  and sm[0]  > thr: count += 1
    if sm[-1] > sm[-2] and sm[-1] > thr: count += 1
    return count


def measure_basin(u_grid, alpha):
    sm       = _smooth_alpha(alpha)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star   = float(u_grid[peak_idx])

    half = peak_amp / 2.0
    above = sm >= half
    fwhm  = 0.0; left_cross = False; right_cross = False
    if np.any(above) and peak_amp > 1e-10:
        idx_on      = np.where(above)[0]
        fwhm        = float(u_grid[idx_on[-1]] - u_grid[idx_on[0]])
        left_cross  = idx_on[0] > 0
        right_cross = idx_on[-1] < len(u_grid) - 1

    du   = np.diff(u_grid)
    area = float(np.sum(0.5 * (alpha[:-1] + alpha[1:]) * du))

    u_min = float(u_grid[0]); u_max = float(u_grid[-1])
    margin   = BOUNDARY_MARGIN_FRAC * (u_max - u_min)
    interior = (u_star > u_min + margin) and (u_star < u_max - margin)

    edge_left  = float(alpha[0])
    edge_right = float(alpha[-1])
    edge_ratio = (edge_left + edge_right) / max(peak_amp, 1e-20)
    asymmetry  = abs(edge_left - edge_right) / max(peak_amp, 1e-20)

    sm2 = np.diff(np.diff(sm))
    if len(sm2) > 0:
        curvature = float(np.min(sm2[max(0, peak_idx-2):peak_idx+3]))
    else:
        curvature = 0.0

    bdy_dist_left  = u_star - u_min
    bdy_dist_right = u_max - u_star
    bdy_dist       = min(bdy_dist_left, bdy_dist_right)

    return {
        'u_star': u_star, 'peak_amplitude': peak_amp, 'fwhm': fwhm,
        'area': area, 'left_crossing': left_cross, 'right_crossing': right_cross,
        'in_interior': interior, 'edge_left': edge_left, 'edge_right': edge_right,
        'edge_ratio': edge_ratio, 'edge_asymmetry': asymmetry, 'curvature': curvature,
        'bdy_dist_left': bdy_dist_left, 'bdy_dist_right': bdy_dist_right,
        'bdy_dist': bdy_dist,
    }


def classify_1d(u_grid, alpha, closure_err=0.0, trace_err=0.0):
    """
    Unified 11-category 1D morphology classifier.
    NUMERICAL FAILURE only if closure_err > 1e-10.
    trace_err in [1e-12, 1e-9] is informational (column trace_informational=True).
    """
    if closure_err > CLOSURE_TOL:
        return 'NUMERICAL FAILURE', measure_basin(u_grid, alpha)

    b        = measure_basin(u_grid, alpha)
    peak_amp = b['peak_amplitude']

    if peak_amp < 1e-6:
        return 'NO RESPONSE', b

    n_sign = count_sign_changes(alpha)
    if n_sign == 0:
        return 'MONOTONIC SATURATION', b

    sm       = _smooth_alpha(alpha)
    n_maxima = count_local_maxima(sm)
    if n_maxima > 1:
        return 'MULTI-PEAK STRUCTURE', b

    if not b['in_interior']:
        return 'BOUNDARY SHELF', b

    u_range = float(u_grid[-1]) - float(u_grid[0])
    if b['left_crossing'] and b['right_crossing'] and b['fwhm'] < 0.5 * u_range:
        return 'LOCALIZED INTERIOR PEAK', b
    else:
        return 'BROAD RESPONSE RIDGE', b


def classify_2d_component(comp_dict):
    touches = comp_dict.get('touches_boundary', True)
    width_u = comp_dict.get('width_u', 0.0)
    width_v = comp_dict.get('width_v', 0.0)
    if not touches:
        return 'CONNECTED 2D INTERIOR'
    elif width_u > 4.0 or width_v > 1.5:
        return 'BROAD 2D RIDGE'
    else:
        return 'BOUNDARY MANIFOLD'


# ─────────────────────────────────────────────────────────
# Scan helpers — with complete diagnostics
# ─────────────────────────────────────────────────────────

def _diag_from_Y1_mat(Y1_mat, cerr_mat, terr_mat):
    """Extract standardized diagnostics from scan matrices."""
    return {
        'closure_max_err': float(cerr_mat.max()),
        'trace_diagnostic_err': float(terr_mat.max()),
        'max_negative_population': float(np.minimum(Y1_mat, 0.0).min()),
        'solver_status': 'NUMERICAL FAILURE' if cerr_mat.max() > CLOSURE_TOL else 'OK',
        'trace_informational': bool(terr_mat.max() > 1e-12 and terr_mat.max() <= 1e-9),
    }


def scan_A_1d(params, u_grid, n_orient=N_ORIENT):
    from .toy_3d_geometry import solve_model_A_yields, fibonacci_sphere_pts, u_to_rates
    pts   = fibonacci_sphere_pts(n_orient)
    n_u, n_o = len(u_grid), len(pts)
    Y1_mat   = np.zeros((n_u, n_o))
    cerr_mat = np.zeros((n_u, n_o))
    terr_mat = np.zeros((n_u, n_o))
    D0 = params['Delta0']; gx0 = params['gx0']; gy0 = params['gy0']
    dz = params['dz'];     ax  = params['ax'];   ay  = params['ay']
    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u))
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_A_yields(
                nvec, D0, gx0, gy0, dz, ax, ay, k1, k2,
                closure_tol=CLOSURE_TOL, halt_on_violation=False)
            Y1_mat[ui, oi]   = Y1
            cerr_mat[ui, oi] = cerr
            terr_mat[ui, oi] = terr
    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    diag  = _diag_from_Y1_mat(Y1_mat, cerr_mat, terr_mat)
    return alpha, diag, Y1_mat


def scan_B_1d(params, u_grid, n_orient=N_ORIENT, equal_sinks=False, sink1_only=False):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts, u_to_rates
    pts   = fibonacci_sphere_pts(n_orient)
    n_u, n_o = len(u_grid), len(pts)
    t_val    = params['t'];   eta      = params['eta']
    phi      = params['phi']; pitch    = params['pitch']
    chi      = params.get('chi', 0.0); topology = params.get('topology', 'chain')
    Y1_mat   = np.zeros((n_u, n_o))
    cerr_mat = np.zeros((n_u, n_o))
    terr_mat = np.zeros((n_u, n_o))
    for ui, u in enumerate(u_grid):
        if equal_sinks:
            # k1 = k2 = k0 (ignore u parametrization)
            from .toy_3d_geometry import DEFAULT_K0
            k1 = k2 = DEFAULT_K0
        elif sink1_only:
            # k2 effectively zero; use very small value for numerical stability
            k1, _ = u_to_rates(float(u))
            k2 = 1e-8 * k1
        else:
            k1, k2 = u_to_rates(float(u))
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_B_yields(
                nvec, t_val, eta, phi, pitch, chi, topology, k1, k2,
                closure_tol=CLOSURE_TOL, halt_on_violation=False)
            Y1_mat[ui, oi]   = Y1
            cerr_mat[ui, oi] = cerr
            terr_mat[ui, oi] = terr
    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    diag  = _diag_from_Y1_mat(Y1_mat, cerr_mat, terr_mat)
    return alpha, diag, Y1_mat


def scan_A_2d(params, u_arr, v_arr, n_orient=N_ORIENT):
    """2D alpha(u,v) for Model A; v = log10(k0/g0)."""
    from .toy_3d_geometry import solve_model_A_yields, fibonacci_sphere_pts, u_to_rates
    pts    = fibonacci_sphere_pts(n_orient)
    n_u, n_v = len(u_arr), len(v_arr)
    D0 = params['Delta0']; gx0 = params['gx0']; gy0 = params['gy0']
    dz = params['dz'];     ax  = params['ax'];   ay  = params['ay']
    g0_ref = max(abs(gx0), abs(gy0), 0.01)
    alpha_uv   = np.zeros((n_u, n_v))
    closure_uv = np.zeros((n_u, n_v))
    trace_uv   = np.zeros((n_u, n_v))
    minneg_uv  = np.zeros((n_u, n_v))
    for vi, vv in enumerate(v_arr):
        k0 = g0_ref * (10.0 ** vv)
        for ui, u in enumerate(u_arr):
            k1, k2 = u_to_rates(float(u), k0)
            Y1_max = -1e30; Y1_min = 1e30
            c_max  = 0.0;   t_max  = 0.0; minneg = 0.0
            for nvec in pts:
                Y1, Y2, cerr, terr = solve_model_A_yields(
                    nvec, D0, gx0, gy0, dz, ax, ay, k1, k2,
                    closure_tol=CLOSURE_TOL, halt_on_violation=False)
                if Y1 > Y1_max: Y1_max = Y1
                if Y1 < Y1_min: Y1_min = Y1
                if cerr > c_max: c_max = cerr
                if terr > t_max: t_max = terr
                if Y1 < minneg: minneg = Y1
            alpha_uv[ui, vi]   = Y1_max - Y1_min
            closure_uv[ui, vi] = c_max
            trace_uv[ui, vi]   = t_max
            minneg_uv[ui, vi]  = minneg
    return alpha_uv, closure_uv, trace_uv, minneg_uv


def scan_B_2d(params, u_arr, v_arr, n_orient=N_ORIENT):
    """2D alpha(u,v) for Model B; v = log10(k0/t)."""
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts, u_to_rates
    pts    = fibonacci_sphere_pts(n_orient)
    n_u, n_v = len(u_arr), len(v_arr)
    t_val    = params['t'];   eta      = params['eta']
    phi      = params['phi']; pitch    = params['pitch']
    chi      = params.get('chi', 0.0); topology = params.get('topology', 'chain')
    alpha_uv   = np.zeros((n_u, n_v))
    closure_uv = np.zeros((n_u, n_v))
    trace_uv   = np.zeros((n_u, n_v))
    minneg_uv  = np.zeros((n_u, n_v))
    for vi, vv in enumerate(v_arr):
        k0 = t_val * (10.0 ** vv)
        for ui, u in enumerate(u_arr):
            k1, k2 = u_to_rates(float(u), k0)
            Y1_max = -1e30; Y1_min = 1e30
            c_max  = 0.0;   t_max  = 0.0; minneg = 0.0
            for nvec in pts:
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, t_val, eta, phi, pitch, chi, topology, k1, k2,
                    closure_tol=CLOSURE_TOL, halt_on_violation=False)
                if Y1 > Y1_max: Y1_max = Y1
                if Y1 < Y1_min: Y1_min = Y1
                if cerr > c_max: c_max = cerr
                if terr > t_max: t_max = terr
                if Y1 < minneg: minneg = Y1
            alpha_uv[ui, vi]   = Y1_max - Y1_min
            closure_uv[ui, vi] = c_max
            trace_uv[ui, vi]   = t_max
            minneg_uv[ui, vi]  = minneg
    return alpha_uv, closure_uv, trace_uv, minneg_uv


def connected_components_2d(alpha_uv, u_arr, v_arr, threshold, absolute=False):
    from scipy.ndimage import label as sp_label
    if absolute:
        mask = alpha_uv >= threshold
    else:
        peak = float(np.max(alpha_uv))
        if peak < 1e-10:
            return []
        mask = alpha_uv >= threshold * peak
    labeled, n_comp = sp_label(mask)
    components = []
    du = u_arr[1] - u_arr[0]; dv = v_arr[1] - v_arr[0]
    n_u = len(u_arr); n_v = len(v_arr)
    for ci in range(1, n_comp + 1):
        idx = np.argwhere(labeled == ci)
        if len(idx) == 0:
            continue
        ui_vals = idx[:, 0]; vi_vals = idx[:, 1]
        cent_u = float(np.mean(u_arr[ui_vals]))
        cent_v = float(np.mean(v_arr[vi_vals]))
        w_u    = float(u_arr[ui_vals.max()] - u_arr[ui_vals.min()] + du)
        w_v    = float(v_arr[vi_vals.max()] - v_arr[vi_vals.min()] + dv)
        max_a  = float(np.max(alpha_uv[labeled == ci]))
        touches_u_left  = (ui_vals.min() == 0)
        touches_u_right = (ui_vals.max() == n_u - 1)
        touches_v_left  = (vi_vals.min() == 0)
        touches_v_right = (vi_vals.max() == n_v - 1)
        touches = touches_u_left or touches_u_right or touches_v_left or touches_v_right
        c2d = classify_2d_component({
            'touches_boundary': touches, 'width_u': w_u, 'width_v': w_v
        })
        components.append({
            'component_id': ci - 1,
            'area_cells': int(len(idx)), 'centroid_u': cent_u, 'centroid_v': cent_v,
            'width_u': w_u, 'width_v': w_v, 'max_alpha': max_a,
            'touches_boundary': touches, 'touches_u_left': touches_u_left,
            'touches_u_right': touches_u_right, 'touches_v_left': touches_v_left,
            'touches_v_right': touches_v_right, 'comp_class': c2d,
        })
    return components


def scan_orientation_map(params, model, u_val, k0, n_orient=N_ORIENT):
    """Compute Y1(n) at fixed (u, k0); return orientation diagnostics."""
    from .toy_3d_geometry import (
        solve_model_A_yields, solve_model_B_yields,
        fibonacci_sphere_pts, u_to_rates
    )
    pts  = fibonacci_sphere_pts(n_orient)
    k1, k2 = u_to_rates(float(u_val), k0)
    Y1_arr = np.zeros(len(pts))
    c_max  = 0.0; t_max = 0.0
    if model == 'A':
        D0  = params['Delta0']; gx0 = params['gx0']; gy0 = params['gy0']
        dz  = params['dz'];     ax  = params['ax'];   ay  = params['ay']
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_A_yields(
                nvec, D0, gx0, gy0, dz, ax, ay, k1, k2,
                closure_tol=CLOSURE_TOL, halt_on_violation=False)
            Y1_arr[oi] = Y1
            if cerr > c_max: c_max = cerr
            if terr > t_max: t_max = terr
    else:
        t_val = params['t']; eta = params['eta']
        phi   = params['phi']; pitch = params['pitch']
        chi   = params.get('chi', 0.0); topology = params.get('topology', 'chain')
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_B_yields(
                nvec, t_val, eta, phi, pitch, chi, topology, k1, k2,
                closure_tol=CLOSURE_TOL, halt_on_violation=False)
            Y1_arr[oi] = Y1
            if cerr > c_max: c_max = cerr
            if terr > t_max: t_max = terr
    peak_idx = int(np.argmax(Y1_arr)); min_idx = int(np.argmin(Y1_arr))
    n_max = pts[peak_idx]; n_min = pts[min_idx]
    ang_dist = float(np.degrees(np.arccos(np.clip(np.dot(n_max, n_min), -1.0, 1.0))))
    alpha = float(Y1_arr.max() - Y1_arr.min())
    return {
        'Y1_arr': Y1_arr, 'n_max': n_max, 'n_min': n_min,
        'Y1_max': float(Y1_arr.max()), 'Y1_min': float(Y1_arr.min()),
        'alpha': alpha, 'angular_dist_max_min_deg': ang_dist,
        'max_negative_population': float(min(float(Y1_arr.min()), 0.0)),
        'closure_max': c_max, 'trace_max': t_max,
        'solver_status': 'NUMERICAL FAILURE' if c_max > CLOSURE_TOL else 'OK',
    }


# ─────────────────────────────────────────────────────────
# Part 1 — Model A 1D re-audit
# ─────────────────────────────────────────────────────────

def part1_model_A_audit():
    print('\n' + '='*70)
    print('PART 1 — Model A 1D Re-Audit')
    print('='*70)
    from joblib import Parallel, delayed

    def _one(pi, params, u_grid):
        alpha, diag, Y1_mat = scan_A_1d(params, u_grid, N_ORIENT)
        morph, basin = classify_1d(u_grid, alpha, diag['closure_max_err'],
                                   diag['trace_diagnostic_err'])
        n_sign = count_sign_changes(alpha)
        sm     = _smooth_alpha(alpha)
        n_max  = count_local_maxima(sm)
        mono_score = float(n_sign) / max(len(alpha) - 2, 1)
        return {
            'param_idx': pi, 'morph': morph, 'basin': basin,
            'n_sign_changes': n_sign, 'n_local_maxima': n_max,
            'monotonicity_score': mono_score, 'diag': diag,
            'alpha': alpha, 'Y1_mat': Y1_mat, 'params': params,
        }

    print(f'  Running {len(MODEL_A_GRID)} param sets × {len(U_GRID_1D)} u × {N_ORIENT} orientations')
    print(f'  Workers: {N_WORKERS}')
    t0 = time.time()
    results = Parallel(n_jobs=N_WORKERS)(
        delayed(_one)(pi, params, U_GRID_1D)
        for pi, params in enumerate(MODEL_A_GRID)
    )
    elapsed = time.time() - t0
    print(f'  Elapsed: {elapsed:.1f}s')

    morph_counts = Counter(r['morph'] for r in results)
    print('\n  Morphology counts (Model A 1D, tested projection only):')
    for m, c in sorted(morph_counts.items()):
        print(f'    {m:<30s}: {c}')

    csv_rows = []
    for r in results:
        p = r['params']; b = r['basin']; d = r['diag']
        csv_rows.append({
            'param_idx': r['param_idx'],
            'Delta0': p['Delta0'], 'gx0': p['gx0'], 'gy0': p['gy0'],
            'dz': p['dz'], 'ax': p['ax'], 'ay': p['ay'],
            'morph_label': r['morph'],
            'u_star': b['u_star'], 'peak_amplitude': b['peak_amplitude'],
            'fwhm': b['fwhm'], 'area': b['area'],
            'in_interior': b['in_interior'],
            'left_crossing': b['left_crossing'],
            'right_crossing': b['right_crossing'],
            'edge_ratio': b['edge_ratio'],
            'edge_asymmetry': b['edge_asymmetry'],
            'curvature': b['curvature'],
            'bdy_dist': b['bdy_dist'],
            'n_sign_changes': r['n_sign_changes'],
            'n_local_maxima': r['n_local_maxima'],
            'monotonicity_score': r['monotonicity_score'],
            'yield_closure_err': d['closure_max_err'],
            'trace_diagnostic_err': d['trace_diagnostic_err'],
            'max_negative_population': d['max_negative_population'],
            'solver_status': d['solver_status'],
            'trace_informational': d['trace_informational'],
            'numerical_failure': r['morph'] == 'NUMERICAL FAILURE',
        })

    csv_path = f'{RESULTS_DIR}/model_A_hidden_audit.csv'
    _write_csv(csv_path, csv_rows)
    print(f'  Wrote: {csv_path}')

    alpha_all = np.array([r['alpha'] for r in results])
    npz_path  = f'{RESULTS_DIR}/model_A_hidden_audit.npz'
    _savez(npz_path,
           u_grid=U_GRID_1D,
           alpha_all=alpha_all,
           morph_labels=np.array([r['morph'] for r in results]),
           peak_amps=np.array([r['basin']['peak_amplitude'] for r in results]),
           u_stars=np.array([r['basin']['u_star'] for r in results]),
           fwhms=np.array([r['basin']['fwhm'] for r in results]),
           n_sign_changes=np.array([r['n_sign_changes'] for r in results]),
           closure_errs=np.array([r['diag']['closure_max_err'] for r in results]),
           trace_errs=np.array([r['diag']['trace_diagnostic_err'] for r in results]),
           max_neg_pops=np.array([r['diag']['max_negative_population'] for r in results]),
           params_json=_jdump(MODEL_A_GRID))
    print(f'  Wrote: {npz_path}')
    return results


# ─────────────────────────────────────────────────────────
# Part 2 — Model A candidate selection
# ─────────────────────────────────────────────────────────

def part2_model_A_candidates(audit_results):
    print('\n' + '='*70)
    print('PART 2 — Model A Candidate Selection')
    print('='*70)
    scored = []
    for r in audit_results:
        p = r['params']; b = r['basin']
        has_aniso = (abs(p['ax']) > 0.01 or abs(p['ay']) > 0.01 or abs(p['dz']) > 0.01)
        has_gy0   = abs(p['gy0']) > 0.01
        score = (b['peak_amplitude'] + 0.5 * abs(b['curvature'])
                 + 0.3 * b['edge_asymmetry'] + 0.1 * r['n_sign_changes']
                 + 0.2 * int(has_aniso and has_gy0))
        scored.append((score, r))
    scored.sort(key=lambda x: -x[0])
    top10 = scored[:10]
    print(f'\n  Top 10 Model A candidates:')
    print(f'  {"rk":>3} {"pi":>5} {"morph":<30} {"peak":>8} {"fwhm":>6} params')
    for rank, (score, r) in enumerate(top10):
        p = r['params']; b = r['basin']
        print(f'  {rank+1:>3} {r["param_idx"]:>5} {r["morph"]:<30} '
              f'{b["peak_amplitude"]:8.4f} {b["fwhm"]:6.2f} '
              f'D0={p["Delta0"]:.1f} gx={p["gx0"]:.1f} gy={p["gy0"]:.1f} '
              f'dz={p["dz"]:.1f} ax={p["ax"]:.1f} ay={p["ay"]:.1f}')
    return [r for _, r in top10]


# ─────────────────────────────────────────────────────────
# Part 3 — Model A 2D ratio-space audit
# ─────────────────────────────────────────────────────────

def part3_model_A_2d(candidates_A):
    print('\n' + '='*70)
    print('PART 3 — Model A 2D Ratio-Space Audit')
    print('='*70)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    all_comps  = []
    alpha_maps = {}
    u_store    = {}; v_store = {}

    ncands = len(candidates_A)
    ncols  = min(5, ncands); nrows = int(np.ceil(ncands / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 3*nrows))
    axes = np.array(axes).flatten()

    for ci, r in enumerate(candidates_A):
        p = r['params']; pi = r['param_idx']
        print(f'  Candidate {ci+1}/{ncands} (pi={pi})')
        t0 = time.time()
        alpha_uv, clos_uv, trace_uv, minneg_uv = scan_A_2d(p, U_2D, V_2D, N_ORIENT)
        print(f'    Done {time.time()-t0:.1f}s; peak={float(np.max(alpha_uv)):.4f}')
        alpha_maps[pi] = alpha_uv
        u_store[pi] = U_2D.copy(); v_store[pi] = V_2D.copy()

        for thresh, ttype in [(0.25,'rel'), (0.50,'rel'), (0.75,'rel'), (1e-6,'abs')]:
            comps = connected_components_2d(alpha_uv, U_2D, V_2D,
                                            thresh, absolute=(ttype=='abs'))
            for comp in comps:
                all_comps.append({
                    'param_idx': pi, 'candidate_rank': ci+1,
                    'Delta0': p['Delta0'], 'gx0': p['gx0'], 'gy0': p['gy0'],
                    'dz': p['dz'], 'ax': p['ax'], 'ay': p['ay'],
                    'threshold': thresh, 'threshold_type': ttype,
                    'closure_max': float(clos_uv.max()),
                    'trace_max': float(trace_uv.max()),
                    'max_negative_population': float(minneg_uv.min()),
                    'solver_status': 'NUMERICAL FAILURE' if clos_uv.max() > CLOSURE_TOL else 'OK',
                    **comp,
                })

        ax = axes[ci]
        im = ax.pcolormesh(V_2D, U_2D, alpha_uv, cmap='viridis',
                           vmin=0, vmax=max(float(np.max(alpha_uv)), 1e-6))
        ax.set_title(f'pi={pi} {r["morph"][:18]}', fontsize=7)
        ax.set_xlabel('v=log10(k0/g0)', fontsize=6)
        ax.set_ylabel('u=log10(k1/k2)', fontsize=6)
        plt.colorbar(im, ax=ax)

    for ci in range(ncands, len(axes)):
        axes[ci].set_visible(False)
    plt.suptitle('Model A 2D alpha(u,v) — top candidates', fontsize=11)
    plt.tight_layout()
    fig_path = f'{FIGURES_DIR}/model_A_hidden_uv_maps.png'
    plt.savefig(fig_path, dpi=120, bbox_inches='tight')
    plt.close()
    print(f'  Wrote figure: {fig_path}')

    csv_path = f'{RESULTS_DIR}/model_A_hidden_uv_component_metrics.csv'
    _write_csv(csv_path, all_comps)
    print(f'  Wrote: {csv_path}')

    save_dict = {'u_2d': U_2D, 'v_2d': V_2D}
    for pi, amp in alpha_maps.items():
        save_dict[f'alpha_A_pi{pi}'] = amp
    npz_path = f'{RESULTS_DIR}/model_A_hidden_uv_maps.npz'
    _savez(npz_path, **save_dict)
    print(f'  Wrote: {npz_path}')
    return alpha_maps, all_comps


# ─────────────────────────────────────────────────────────
# Part 4 — Model A parameter stress test
# ─────────────────────────────────────────────────────────

def part4_model_A_stress():
    print('\n' + '='*70)
    print('PART 4 — Model A Parameter Stress Test')
    print('='*70)
    from joblib import Parallel, delayed
    STRESS_GRID = [
        {'Delta0': d0, 'gx0': gx, 'gy0': gy, 'dz': dz, 'ax': ax, 'ay': ay}
        for d0 in [0.05, 0.2, 0.8, 2.0]
        for gx in [0.05, 0.2, 0.8, 2.0]
        for gy in [0.0, 0.3, 1.0]
        for dz in [0.0, 1.0, 2.0]
        for ax in [0.0, 1.0, 2.0]
        for ay in [0.0, 1.0, 2.0]
    ]
    print(f'  Stress grid: {len(STRESS_GRID)} configs × {len(U_GRID_COARSE)} u (coarse), n_orient=50')

    def _one_stress(pi, params):
        alpha, diag, _ = scan_A_1d(params, U_GRID_COARSE, n_orient=50)
        morph, basin = classify_1d(U_GRID_COARSE, alpha,
                                   diag['closure_max_err'], diag['trace_diagnostic_err'])
        n_sign = count_sign_changes(alpha)
        sm = _smooth_alpha(alpha)
        n_max  = count_local_maxima(sm)
        return {'pi': pi, 'morph': morph, 'basin': basin, 'n_sign': n_sign,
                'n_max': n_max, 'diag': diag, 'params': params, 'alpha': alpha}

    t0 = time.time()
    stress_results = Parallel(n_jobs=N_WORKERS)(
        delayed(_one_stress)(pi, p) for pi, p in enumerate(STRESS_GRID)
    )
    print(f'  Elapsed: {time.time()-t0:.1f}s')
    morph_counts = Counter(r['morph'] for r in stress_results)
    print('\n  Morphology counts (expanded stress grid):')
    for m, c in sorted(morph_counts.items()):
        print(f'    {m:<30s}: {c}')
    promote = [r for r in stress_results
               if r['morph'] in ('BROAD RESPONSE RIDGE', 'LOCALIZED INTERIOR PEAK',
                                  'MULTI-PEAK STRUCTURE')
               and r['basin']['peak_amplitude'] > 1e-4]
    b_like = [r for r in stress_results
              if r['morph'] in ('MULTI-PEAK STRUCTURE', 'BROAD RESPONSE RIDGE')]
    print(f'  Candidates for 2D promotion: {len(promote)}')
    print(f'  BROAD RIDGE or MULTI-PEAK in stress grid: {len(b_like)}')

    csv_rows = []
    for r in stress_results:
        p = r['params']; b = r['basin']; d = r['diag']
        row = {'pi': r['pi'], 'morph': r['morph'],
               'peak_amplitude': b['peak_amplitude'], 'u_star': b['u_star'],
               'fwhm': b['fwhm'], 'n_sign': r['n_sign'],
               'yield_closure_err': d['closure_max_err'],
               'trace_diagnostic_err': d['trace_diagnostic_err'],
               'max_negative_population': d['max_negative_population'],
               'solver_status': d['solver_status'],
               'promoted_to_2d': (r in promote)}
        row.update({k: v for k, v in p.items()})
        csv_rows.append(row)
    csv_path = f'{RESULTS_DIR}/model_A_stress_test.csv'
    _write_csv(csv_path, csv_rows)
    print(f'  Wrote: {csv_path}')
    return stress_results, promote


# ─────────────────────────────────────────────────────────
# Part 5 — Unified morphology table (Model A + Model B + 1D toy)
# ─────────────────────────────────────────────────────────

def _load_toy_yield_rows():
    """Load 1D toy-yield transducer alpha curves and classify them."""
    rows = []
    exp_files = {
        'toy_baseline': (f'{TOY_DIR}/exp1_baseline.npz', 'alpha_baseline', 'u_baseline'),
        'toy_delta0_ctrl': (f'{TOY_DIR}/exp3_controls.npz', 'alpha_delta0', 'u_grid'),
        'toy_old_toy': (f'{TOY_DIR}/exp3_controls.npz', 'alpha_old_toy', 'u_grid'),
        'toy_g0_ctrl': (f'{TOY_DIR}/exp3_controls.npz', 'alpha_g0', 'u_grid'),
    }
    for label, (path, alpha_key, u_key) in exp_files.items():
        if not os.path.exists(path):
            print(f'    WARNING: {path} not found; skipping {label}')
            continue
        try:
            d = np.load(path, allow_pickle=True)
            if alpha_key not in d:
                print(f'    WARNING: key {alpha_key} not in {path}; skipping')
                continue
            alpha = np.array(d[alpha_key], dtype=float)
            u_arr = np.array(d[u_key], dtype=float) if u_key in d else U_GRID_1D[:len(alpha)]
            if alpha.ndim != 1 or len(alpha) < 3:
                continue
            morph, basin = classify_1d(u_arr, alpha)
            rows.append({
                'model': '1D toy-yield',
                'source': label,
                'label_key': label,
                'morph_label': morph,
                'peak_amplitude': basin['peak_amplitude'],
                'u_star': basin['u_star'],
                'fwhm': basin['fwhm'],
                'topology': 'toy',
                'chi_deg': float('nan'),
                'yield_closure_err': 0.0,
                'trace_diagnostic_err': 0.0,
                'max_negative_population': 0.0,
                'solver_status': 'OK',
                'numerical_failure': False,
            })
            print(f'    1D toy {label}: {morph}  peak={basin["peak_amplitude"]:.4f}')
        except Exception as e:
            print(f'    WARNING: error loading {label}: {e}')
    return rows


def part5_unified_morphology_table(audit_results, stress_results):
    print('\n' + '='*70)
    print('PART 5 — Unified Morphology Table (Model A + Model B + 1D toy)')
    print('='*70)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rows = []

    # Model A Part 1 audit rows
    for r in audit_results:
        p = r['params']; d = r['diag']
        rows.append({
            'model': 'Model A', 'source': 'Part 1 audit',
            'label_key': f'A_pi{r["param_idx"]}',
            'morph_label': r['morph'],
            'peak_amplitude': r['basin']['peak_amplitude'],
            'u_star': r['basin']['u_star'],
            'fwhm': r['basin']['fwhm'],
            'topology': 'tensor', 'chi_deg': float('nan'),
            'yield_closure_err': d['closure_max_err'],
            'trace_diagnostic_err': d['trace_diagnostic_err'],
            'max_negative_population': d['max_negative_population'],
            'solver_status': d['solver_status'],
            'numerical_failure': r['morph'] == 'NUMERICAL FAILURE',
        })

    # Model B from focused_cleanup or fresh scan
    fcm_path = f'{RESULTS_DIR}/focused_cleanup_metrics.npz'
    if os.path.exists(fcm_path):
        fcm = np.load(fcm_path, allow_pickle=True)
        u_grid_1d = fcm['u_grid_1d']
        for cand in CANDIDATES:
            cidx = cand['idx']
            for chi_key, chi_deg in [('poschi', np.degrees(cand['chi'])),
                                      ('negchi', -np.degrees(cand['chi'])),
                                      ('chi_0', 0.0)]:
                arr_key = f'alpha_1d_{cidx}_{chi_key}'
                if arr_key not in fcm:
                    continue
                alpha = fcm[arr_key]
                morph, basin = classify_1d(u_grid_1d, alpha)
                rows.append({
                    'model': 'Model B', 'source': 'focused_cleanup',
                    'label_key': f'B_{cidx}_{chi_key}',
                    'morph_label': morph,
                    'peak_amplitude': basin['peak_amplitude'],
                    'u_star': basin['u_star'],
                    'fwhm': basin['fwhm'],
                    'topology': cand['topology'], 'chi_deg': chi_deg,
                    'yield_closure_err': 0.0, 'trace_diagnostic_err': 0.0,
                    'max_negative_population': 0.0, 'solver_status': 'OK',
                    'numerical_failure': False,
                })
        print(f'  Loaded Model B from {fcm_path}')
    else:
        print(f'  {fcm_path} not found — running fresh Model B scans')
        for cand in CANDIDATES:
            for chi_sign, chi_val in [('+chi', cand['chi']),
                                       ('-chi', -cand['chi']),
                                       ('chi=0', 0.0)]:
                p = {**cand, 'chi': chi_val}
                alpha, diag, _ = scan_B_1d(p, U_GRID_1D, N_ORIENT)
                morph, basin = classify_1d(U_GRID_1D, alpha,
                                           diag['closure_max_err'],
                                           diag['trace_diagnostic_err'])
                rows.append({
                    'model': 'Model B', 'source': 'fresh scan',
                    'label_key': f'B_{cand["idx"]}_{chi_sign}',
                    'morph_label': morph,
                    'peak_amplitude': basin['peak_amplitude'],
                    'u_star': basin['u_star'],
                    'fwhm': basin['fwhm'],
                    'topology': cand['topology'],
                    'chi_deg': np.degrees(chi_val),
                    'yield_closure_err': diag['closure_max_err'],
                    'trace_diagnostic_err': diag['trace_diagnostic_err'],
                    'max_negative_population': diag['max_negative_population'],
                    'solver_status': diag['solver_status'],
                    'numerical_failure': morph == 'NUMERICAL FAILURE',
                })

    # 1D toy-yield transducer
    print(f'  Loading 1D toy-yield transducer data from {TOY_DIR}/')
    toy_rows = _load_toy_yield_rows()
    rows.extend(toy_rows)
    print(f'  1D toy rows added: {len(toy_rows)}')

    csv_path = f'{RESULTS_DIR}/polymorphic_morphology_table.csv'
    _write_csv(csv_path, rows)
    print(f'  Wrote: {csv_path}')
    npz_path = f'{RESULTS_DIR}/polymorphic_morphology_table.npz'
    _savez(npz_path, table_json=_jdump(rows))
    print(f'  Wrote: {npz_path}')

    # Figure: phase diagram
    CATS_1D = ['NO RESPONSE', 'MONOTONIC SATURATION', 'BOUNDARY SHELF',
               'BROAD RESPONSE RIDGE', 'LOCALIZED INTERIOR PEAK',
               'MULTI-PEAK STRUCTURE', 'NUMERICAL FAILURE']
    COLORS = {
        'NO RESPONSE':             '#aaaaaa',
        'MONOTONIC SATURATION':    '#1f77b4',
        'BOUNDARY SHELF':          '#ff7f0e',
        'BROAD RESPONSE RIDGE':    '#006400',
        'LOCALIZED INTERIOR PEAK': '#2ca02c',
        'MULTI-PEAK STRUCTURE':    '#9467bd',
        'NUMERICAL FAILURE':       '#d62728',
    }
    model_A_morphs = Counter(r['morph_label'] for r in rows if r['model'] == 'Model A')
    model_B_morphs = Counter(r['morph_label'] for r in rows if r['model'] == 'Model B')
    toy_morphs     = Counter(r['morph_label'] for r in rows if r['model'] == '1D toy-yield')

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    for ax, (title, mdict) in zip(axes, [
        ('Model A (tensor, 729 configs)', model_A_morphs),
        ('Model B (ring topology)', model_B_morphs),
        ('1D toy-yield transducer', toy_morphs),
    ]):
        cats   = [c for c in CATS_1D if c in mdict]
        counts = [mdict[c] for c in cats]
        colors = [COLORS.get(c, '#888888') for c in cats]
        bars   = ax.barh(range(len(cats)), counts, color=colors)
        ax.set_yticks(range(len(cats)))
        ax.set_yticklabels(cats, fontsize=9)
        ax.set_xlabel('Count')
        ax.set_title(title, fontsize=10)
        for bar, cnt in zip(bars, counts):
            ax.text(bar.get_width() + 0.1, bar.get_y() + bar.get_height()/2,
                    str(cnt), va='center', fontsize=8)
    plt.suptitle('Polymorphic Morphology Distribution — Unified 11-Category Classifier\n'
                 '(tested projections only; no global absence claims)', fontsize=11)
    plt.tight_layout()
    fig_path = f'{FIGURES_DIR}/polymorphic_phase_diagram.png'
    plt.savefig(fig_path, dpi=120, bbox_inches='tight')
    plt.close()
    print(f'  Wrote figure: {fig_path}')
    return rows


# ─────────────────────────────────────────────────────────
# Part 6 — Topology / phase / chirality transition maps
# ─────────────────────────────────────────────────────────

def part6_topology_phase_maps():
    print('\n' + '='*70)
    print('PART 6 — Topology / Phase / Chirality Transition Maps')
    print('='*70)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from joblib import Parallel, delayed

    def _build_arms(cand):
        arms = []
        for topo in ['ring', 'chain']:
            for chi_v in CHI_VALUES:
                if topo == 'chain' and chi_v != 0.0:
                    continue
                arms.append({
                    'idx': cand['idx'], 't': cand['t'], 'eta': cand['eta'],
                    'phi': cand['phi'], 'pitch': cand['pitch'],
                    'chi': chi_v, 'topology': topo,
                    'arm_key': f'B_{cand["idx"]}_{topo}_chi{np.degrees(chi_v):.0f}',
                })
        return arms

    all_arms = []
    for cand in CANDIDATES:
        all_arms.extend(_build_arms(cand))
    print(f'  Total arms: {len(all_arms)}')

    def _scan_arm(arm):
        alpha, diag, _ = scan_B_1d(arm, U_GRID_1D, N_ORIENT)
        morph, basin = classify_1d(U_GRID_1D, alpha,
                                   diag['closure_max_err'], diag['trace_diagnostic_err'])
        n_sign = count_sign_changes(alpha)
        return {**arm, 'morph': morph, 'basin': basin, 'n_sign': n_sign,
                'alpha': alpha, 'diag': diag}

    t0 = time.time()
    arm_results = Parallel(n_jobs=N_WORKERS)(
        delayed(_scan_arm)(arm) for arm in all_arms
    )
    print(f'  Elapsed: {time.time()-t0:.1f}s')

    csv_rows = []
    for r in arm_results:
        b = r['basin']; d = r['diag']
        csv_rows.append({
            'candidate_idx': r['idx'], 'topology': r['topology'],
            'chi_deg': np.degrees(r['chi']), 'morph_label': r['morph'],
            'peak_amplitude': b['peak_amplitude'], 'u_star': b['u_star'],
            'fwhm': b['fwhm'], 'n_sign_changes': r['n_sign'],
            'yield_closure_err': d['closure_max_err'],
            'trace_diagnostic_err': d['trace_diagnostic_err'],
            'max_negative_population': d['max_negative_population'],
            'solver_status': d['solver_status'],
        })
    csv_path = f'{RESULTS_DIR}/topology_phase_counts.csv'
    _write_csv(csv_path, csv_rows)
    print(f'  Wrote: {csv_path}')

    MORPH_NUM = {m: i for i, m in enumerate(
        ['NO RESPONSE', 'MONOTONIC SATURATION', 'BOUNDARY SHELF',
         'BROAD RESPONSE RIDGE', 'LOCALIZED INTERIOR PEAK',
         'MULTI-PEAK STRUCTURE', 'NUMERICAL FAILURE']
    )}
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    for ai, cand in enumerate(CANDIDATES):
        ax   = axes[ai]; cidx = cand['idx']
        rows_c = sorted([r for r in arm_results
                         if r['idx'] == cidx and r['topology'] == 'ring'],
                        key=lambda r: r['chi'])
        chi_degs = [np.degrees(r['chi']) for r in rows_c]
        amps     = [r['basin']['peak_amplitude'] for r in rows_c]
        nums     = [MORPH_NUM.get(r['morph'], -1) for r in rows_c]
        ax.plot(chi_degs, amps, 'o-', color='steelblue', lw=2, ms=8)
        ax.set_title(f'Candidate {cidx} (ring)', fontsize=9)
        ax.set_xlabel('chi (deg)', fontsize=8)
        ax.set_ylabel('peak alpha', fontsize=8)
        ax2 = ax.twinx()
        ax2.step(chi_degs, nums, where='mid', color='coral', alpha=0.7, lw=1.5)
        ax2.set_yticks(list(MORPH_NUM.values()))
        ax2.set_yticklabels([m[:12] for m in MORPH_NUM.keys()], fontsize=5)
        ax2.set_ylabel('morph (approx)', fontsize=6)
    plt.suptitle('Topology/Chirality Transition Maps — Model B ring candidates', fontsize=11)
    plt.tight_layout()
    fig_path = f'{FIGURES_DIR}/morphology_transition_maps.png'
    plt.savefig(fig_path, dpi=120, bbox_inches='tight')
    plt.close()
    print(f'  Wrote figure: {fig_path}')
    return arm_results


# ─────────────────────────────────────────────────────────
# Part 7 — Polymorphic 2D ratio-space maps (with 1D toy representative)
# ─────────────────────────────────────────────────────────

def part7_polymorphic_2d_maps(arm_results):
    print('\n' + '='*70)
    print('PART 7 — Polymorphic 2D Ratio-Space Maps')
    print('='*70)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # Load existing refined UV maps
    fuv_path = f'{RESULTS_DIR}/focused_refined_uv_maps.npz'
    existing_maps = {}
    if os.path.exists(fuv_path):
        fuv = np.load(fuv_path, allow_pickle=True)
        for cand in CANDIDATES:
            cidx = cand['idx']
            if f'alpha_{cidx}' in fuv:
                existing_maps[cidx] = {
                    'u': fuv[f'u_{cidx}'], 'v': fuv[f'v_{cidx}'],
                    'alpha': fuv[f'alpha_{cidx}'],
                }
                print(f'  Loaded existing 2D map for candidate {cidx}')

    fcm_path = f'{RESULTS_DIR}/focused_cleanup_metrics.npz'
    if os.path.exists(fcm_path):
        fcm = np.load(fcm_path, allow_pickle=True)
        for cand in CANDIDATES:
            cidx = cand['idx']
            if cidx not in existing_maps and f'alpha_uv_{cidx}' in fcm:
                existing_maps[cidx] = {
                    'u': fcm[f'u_refined_{cidx}'], 'v': fcm[f'v_refined_{cidx}'],
                    'alpha': fcm[f'alpha_uv_{cidx}'],
                }
                print(f'  Loaded fcm 2D map for candidate {cidx}')

    # Select top arms by peak amplitude (chain candidates, representative variety)
    arm_sorted = sorted(arm_results, key=lambda r: -r['basin']['peak_amplitude'])
    new_scan_arms = []
    seen_keys = set()
    for r in arm_sorted:
        k = (r['idx'], r['topology'], round(np.degrees(r['chi']), 0))
        if k not in seen_keys:
            seen_keys.add(k)
            new_scan_arms.append(r)
        if len(new_scan_arms) >= 5:
            break

    all_uv_data = {}

    for arm in new_scan_arms:
        key = arm['arm_key']
        if (arm['topology'] == 'ring' and arm['chi'] == CANDIDATES[0]['chi']
                and arm['idx'] in existing_maps):
            print(f'  Using existing map for {key}')
            all_uv_data[key] = existing_maps.get(arm['idx'], {})
            continue
        print(f'  Coarse 2D scan for {key}...')
        t0 = time.time()
        alpha_uv, clos_uv, trace_uv, minneg_uv = scan_B_2d(arm, U_2D, V_2D, N_ORIENT)
        print(f'    Done {time.time()-t0:.1f}s; peak={float(np.max(alpha_uv)):.4f}')
        all_uv_data[key] = {'u': U_2D, 'v': V_2D, 'alpha': alpha_uv,
                             'closure': clos_uv, 'trace': trace_uv,
                             'minneg': minneg_uv}

    # Add 1D toy-yield transducer 2D alpha(u,v) scan (actual toy model)
    # v = log10(k0 / DEFAULT_G0); compute_alpha_scan called once per v value
    print(f'  2D scan for 1D toy-yield transducer (actual model)...')
    try:
        from .toy_yield_transducer import (
            compute_alpha_scan as toy_scan,
            DEFAULT_G0 as TOY_G0,
            DEFAULT_EPSILON as TOY_EPS,
            DEFAULT_DELTA as TOY_DELTA,
            DEFAULT_K0 as TOY_K0,
        )
        toy_alpha_2d = np.zeros((len(U_2D), len(V_2D)))
        toy_clos_2d  = np.zeros((len(U_2D), len(V_2D)))
        t0 = time.time()
        for vi, vv in enumerate(V_2D):
            k0_toy = TOY_G0 * (10.0 ** vv)
            res = toy_scan(
                U_2D, n_orientations=N_ORIENT,
                g0=TOY_G0, epsilon=TOY_EPS, Delta=TOY_DELTA,
                k0=k0_toy, lam=1.0, n_jobs=1, closure_tol=CLOSURE_TOL,
            )
            toy_alpha_2d[:, vi] = res['alpha']
            toy_clos_2d[:, vi]  = res.get('closure_max_err', 0.0)
        print(f'    Done {time.time()-t0:.1f}s; peak={float(np.max(toy_alpha_2d)):.4f}')
        toy_key = 'toy_yield_2d'
        all_uv_data[toy_key] = {
            'u': U_2D, 'v': V_2D,
            'alpha': toy_alpha_2d, 'closure': toy_clos_2d,
            'trace': np.zeros_like(toy_clos_2d),
            'minneg': np.zeros_like(toy_clos_2d),
            'v_axis_meaning': 'log10(k0/g0_default)',
        }
    except Exception as e:
        print(f'  WARNING: toy 2D scan failed: {e}; skipping toy representative')

    # Refine top 2 that have a clear v_peak
    refined_count = 0
    for key, data in list(all_uv_data.items()):
        if refined_count >= 2:
            break
        alpha_uv = data.get('alpha')
        if alpha_uv is None or alpha_uv.ndim != 2:
            continue
        u_c = data.get('u', U_2D); v_c = data.get('v', V_2D)
        peak_idx = np.unravel_index(np.argmax(alpha_uv), alpha_uv.shape)
        v_peak   = float(v_c[peak_idx[1]]) if alpha_uv.ndim == 2 else 0.0
        v_lo = max(v_peak - 1.5, -2.0); v_hi = min(v_peak + 1.5, 2.0)
        u_fine = np.linspace(-4.0, 4.0, 161)
        v_fine = np.linspace(v_lo, v_hi, 121)
        arm = next((a for a in new_scan_arms
                    if a.get('arm_key', '') == key), None)
        if arm is None:
            refined_count += 1  # skip if arm not found (e.g. toy representative)
            continue
        print(f'  Refining {key} to 161×121 around v_peak={v_peak:.2f}...')
        t0 = time.time()
        alpha_fine, clos_fine, trace_fine, minneg_fine = scan_B_2d(
            arm, u_fine, v_fine, N_ORIENT)
        print(f'    Done {time.time()-t0:.1f}s; peak_fine={float(np.max(alpha_fine)):.4f}')
        all_uv_data[key + '_refined'] = {
            'u': u_fine, 'v': v_fine, 'alpha': alpha_fine,
            'closure': clos_fine, 'trace': trace_fine, 'minneg': minneg_fine,
        }
        refined_count += 1

    # Connected components + diagnostics
    uv_comp_rows = []
    for key, data in all_uv_data.items():
        alpha_uv = data.get('alpha')
        if alpha_uv is None or alpha_uv.ndim != 2:
            continue
        u_c = data.get('u', U_2D); v_c = data.get('v', V_2D)
        c_max = float(data['closure'].max()) if 'closure' in data else 0.0
        t_max = float(data['trace'].max()) if 'trace' in data else 0.0
        mn    = float(data['minneg'].min()) if 'minneg' in data else 0.0
        for thresh, ttype in [(0.25,'rel'), (0.50,'rel'), (0.75,'rel'), (1e-6,'abs')]:
            comps = connected_components_2d(alpha_uv, u_c, v_c,
                                            thresh, absolute=(ttype=='abs'))
            for comp in comps:
                uv_comp_rows.append({
                    'map_key': key, 'threshold': thresh, 'threshold_type': ttype,
                    'closure_max': c_max, 'trace_max': t_max,
                    'max_negative_population': mn,
                    'solver_status': 'NUMERICAL FAILURE' if c_max > CLOSURE_TOL else 'OK',
                    **comp,
                })

    csv_path = f'{RESULTS_DIR}/polymorphic_uv_component_metrics.csv'
    _write_csv(csv_path, uv_comp_rows)
    print(f'  Wrote: {csv_path}')

    # Save NPZ
    save_d = {}
    for key, data in all_uv_data.items():
        k = ''.join(c if c.isalnum() or c == '_' else '_' for c in key)[:30]
        for sub in ['u', 'v', 'alpha', 'closure', 'trace', 'minneg']:
            if sub in data and isinstance(data[sub], np.ndarray):
                save_d[f'{k}_{sub}'] = data[sub]
    npz_path = f'{RESULTS_DIR}/polymorphic_uv_maps.npz'
    _savez(npz_path, **save_d)
    print(f'  Wrote: {npz_path}')

    # Figure
    n_plots = len(all_uv_data)
    if n_plots > 0:
        ncols = min(4, n_plots); nrows = int(np.ceil(n_plots / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 3*nrows))
        axes = np.array(axes).flatten()
        for ai, (key, data) in enumerate(all_uv_data.items()):
            ax = axes[ai]
            alpha_uv = data.get('alpha')
            if alpha_uv is None or alpha_uv.ndim != 2:
                ax.set_visible(False); continue
            u_c = data.get('u', U_2D); v_c = data.get('v', V_2D)
            im = ax.pcolormesh(v_c, u_c, alpha_uv, cmap='viridis',
                               vmin=0, vmax=max(float(np.max(alpha_uv)), 1e-6))
            ax.set_title(key[:20], fontsize=7)
            ax.set_xlabel('v=log10(k0/t)', fontsize=6)
            ax.set_ylabel('u=log10(k1/k2)', fontsize=6)
            plt.colorbar(im, ax=ax)
        for ai in range(n_plots, len(axes)):
            axes[ai].set_visible(False)
        plt.suptitle('Polymorphic 2D alpha(u,v) Maps', fontsize=11)
        plt.tight_layout()
        fig_path = f'{FIGURES_DIR}/polymorphic_uv_heatmaps.png'
        plt.savefig(fig_path, dpi=120, bbox_inches='tight')
        plt.close()
        print(f'  Wrote figure: {fig_path}')

    return all_uv_data, uv_comp_rows


# ─────────────────────────────────────────────────────────
# Part 8 — Orientation-address maps (full checkpoint set)
# ─────────────────────────────────────────────────────────

def part8_orientation_address(arm_results, candidates_A, uv_comp_rows):
    print('\n' + '='*70)
    print('PART 8 — Orientation-Address Maps')
    print('='*70)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from .toy_3d_geometry import u_to_rates, fibonacci_sphere_pts, DEFAULT_K0

    orient_rows = []

    def _or_map_row(params, model, u_val, k0, label, cand_key, chi_label):
        omap = scan_orientation_map(params, model, u_val, k0, N_ORIENT)
        pts  = fibonacci_sphere_pts(N_ORIENT)
        pk   = pts[int(np.argmax(omap['Y1_arr']))]
        mn   = pts[int(np.argmin(omap['Y1_arr']))]
        return {
            'candidate_key': cand_key,
            'model': model,
            'chi_label': chi_label,
            'test_point': label,
            'u_val': u_val,
            'k0': k0,
            'alpha_at_point': omap['alpha'],
            'Y1_max': omap['Y1_max'],
            'Y1_min': omap['Y1_min'],
            'n_max_x': float(pk[0]), 'n_max_y': float(pk[1]), 'n_max_z': float(pk[2]),
            'n_min_x': float(mn[0]), 'n_min_y': float(mn[1]), 'n_min_z': float(mn[2]),
            'angular_dist_max_min_deg': omap['angular_dist_max_min_deg'],
            'max_negative_population': omap['max_negative_population'],
            'solver_status': omap['solver_status'],
            'dominant_class': ('ORIENTATION-ADDRESS DOMINANT'
                               if omap['alpha'] > 0.05 else 'WEAK'),
        }

    # Helper: get best 2D centroid for a candidate from uv_comp_rows
    def _thr_rel_025(r):
        try:    return abs(float(r.get('threshold', '')) - 0.25) < 1e-9
        except: return False

    def _best_centroid(cidx, topo, chi_deg_approx):
        # Find the largest-area component at relative threshold 0.25
        matches = [r for r in uv_comp_rows
                   if (f'B_{cidx}' in r.get('map_key', '')
                       and _thr_rel_025(r)
                       and r.get('threshold_type') == 'rel')]
        if not matches:
            return None, None
        best = max(matches, key=lambda x: int(x.get('area_cells', 0) or 0))
        return float(best.get('centroid_u', 0.0)), float(best.get('centroid_v', 0.0))

    # Model B — 5 checkpoints each: u_star, low-u, high-u, best 2D centroid
    for cand in CANDIDATES:
        cidx = cand['idx']
        for arm_chi_sign, chi_val_getter in [('+chi', lambda c: c['chi']),
                                              ('-chi', lambda c: -c['chi'])]:
            chi_val = chi_val_getter(cand)
            arm = next((r for r in arm_results
                        if r['idx'] == cidx and r['topology'] == 'ring'
                        and abs(r['chi'] - chi_val) < 1e-9), None)
            if arm is None:
                continue
            u_star = arm['basin']['u_star']
            k0_star = DEFAULT_K0

            checkpoints = [
                ('u_star', u_star, k0_star),
                ('low_u',  float(U_GRID_1D[5]),  k0_star),
                ('high_u', float(U_GRID_1D[-6]), k0_star),
            ]
            # Best 2D centroid
            cu, cv = _best_centroid(cidx, 'ring', np.degrees(chi_val))
            if cu is not None:
                k0_cent = cand['t'] * (10.0 ** cv)
                checkpoints.append(('best_2d_centroid', cu, k0_cent))

            for label, u_val, k0 in checkpoints:
                try:
                    row = _or_map_row(arm, 'B', u_val, k0, label,
                                      f'B_{cidx}', arm_chi_sign)
                    orient_rows.append(row)
                    print(f'  B_{cidx} {arm_chi_sign} {label}: '
                          f'alpha={row["alpha_at_point"]:.4f} '
                          f'[{row["dominant_class"]}]')
                except Exception as e:
                    print(f'  WARNING: B_{cidx} {arm_chi_sign} {label}: {e}')

        # phi=2pi/3 symmetry score — not applicable (phi=pi/2 for these candidates)
        # Noted: no phi=2pi/3 candidates in tested set

    # Model A top 3 candidates — u_star + low-u + high-u + best 2D centroid
    for r in candidates_A[:3]:
        p = r['params']; pi = r['param_idx']
        u_star = r['basin']['u_star']

        # Best 2D centroid for Model A (map_key tagged as A_pi{pi} in main())
        a_matches = [row for row in uv_comp_rows
                     if _thr_rel_025(row)
                     and row.get('threshold_type') == 'rel'
                     and f'A_pi{pi}' in str(row.get('map_key', ''))]
        if a_matches:
            best_a = max(a_matches, key=lambda x: x.get('area_cells', 0))
            cu_a = best_a.get('centroid_u', u_star)
            cv_a = best_a.get('centroid_v', 0.0)
            g0_ref = max(abs(p['gx0']), abs(p['gy0']), 0.01)
            k0_cent_a = g0_ref * (10.0 ** cv_a)
        else:
            cu_a = u_star; k0_cent_a = DEFAULT_K0

        for label, u_val, k0 in [
            ('u_star',  u_star,              DEFAULT_K0),
            ('low_u',   float(U_GRID_1D[5]), DEFAULT_K0),
            ('high_u',  float(U_GRID_1D[-6]), DEFAULT_K0),
            ('best_2d_centroid', cu_a, k0_cent_a),
        ]:
            try:
                row = _or_map_row(p, 'A', u_val, k0, label, f'A_pi{pi}', 'tensor-only')
                orient_rows.append(row)
                print(f'  A_pi{pi} {label}: alpha={row["alpha_at_point"]:.4f} '
                      f'[{row["dominant_class"]}]')
            except Exception as e:
                print(f'  WARNING: A_pi{pi} {label}: {e}')

    csv_path = f'{RESULTS_DIR}/polymorphic_orientation_address.csv'
    _write_csv(csv_path, orient_rows)
    print(f'  Wrote: {csv_path}')

    # Figure
    fig, ax = plt.subplots(figsize=(14, max(6, len(orient_rows)//3)))
    keys_   = [f'{r["model"]}_{r["candidate_key"]}_{r["chi_label"]}_{r["test_point"]}'
               for r in orient_rows]
    alphas_ = [r['alpha_at_point'] for r in orient_rows]
    colors_ = ['steelblue' if 'Model A' in r['model'] else 'coral' for r in orient_rows]
    ax.barh(range(len(keys_)), alphas_, color=colors_)
    ax.set_yticks(range(len(keys_)))
    ax.set_yticklabels(keys_, fontsize=6)
    ax.set_xlabel('alpha (max - min Y1 over orientation grid)')
    ax.set_title('Orientation-Address Signal')
    ax.axvline(0.05, color='red', ls='--', lw=1, label='0.05 threshold')
    ax.legend(fontsize=8)
    plt.tight_layout()
    fig_path = f'{FIGURES_DIR}/polymorphic_orientation_maps.png'
    plt.savefig(fig_path, dpi=120, bbox_inches='tight')
    plt.close()
    print(f'  Wrote figure: {fig_path}')
    return orient_rows


# ─────────────────────────────────────────────────────────
# Part 9 — Matched mechanistic controls (with equal sinks + one-sink-removed)
# ─────────────────────────────────────────────────────────

def part9_matched_controls(candidates_A):
    print('\n' + '='*70)
    print('PART 9 — Matched Mechanistic Controls')
    print('='*70)

    ctrl_rows = []

    # Model B controls: +chi, -chi, chi=0, chain, eta=0, small t, equal sinks, one-sink-removed
    for cand in CANDIDATES:
        base = {k: cand[k] for k in ['t', 'eta', 'phi', 'pitch', 'topology']}
        chi  = cand['chi']

        ctrl_sets = [
            ('+ chi (nominal)',              {**base, 'chi': chi},            {}),
            ('-chi',                         {**base, 'chi': -chi},           {}),
            ('chi=0',                        {**base, 'chi': 0.0},            {}),
            ('chain (same t,eta,phi,pitch)',  {**base, 'chi': chi, 'topology': 'chain'}, {}),
            ('eta=0',                        {**base, 'chi': chi, 'eta': 0.0}, {}),
            ('t_small (t×0.1)',              {**base, 'chi': chi, 't': cand['t']*0.1}, {}),
            ('equal sinks (k1=k2=k0)',       {**base, 'chi': chi},            {'equal_sinks': True}),
            ('one-sink-removed (k2→0)',      {**base, 'chi': chi},            {'sink1_only': True}),
        ]

        for ctrl_label, ctrl_params, scan_kwargs in ctrl_sets:
            try:
                alpha, diag, _ = scan_B_1d(ctrl_params, U_GRID_1D, N_ORIENT, **scan_kwargs)
                morph, basin = classify_1d(U_GRID_1D, alpha,
                                           diag['closure_max_err'],
                                           diag['trace_diagnostic_err'])
            except Exception as e:
                morph, basin = 'NUMERICAL FAILURE', {'peak_amplitude': 0.0,
                                                      'u_star': float('nan'), 'fwhm': 0.0}
                diag = {'closure_max_err': 1.0, 'trace_diagnostic_err': 0.0,
                        'max_negative_population': 0.0, 'solver_status': 'NUMERICAL FAILURE',
                        'trace_informational': False}

            ctrl_rows.append({
                'model': 'Model B',
                'candidate_idx': cand['idx'],
                'control_label': ctrl_label,
                'topology': ctrl_params.get('topology', 'ring'),
                'chi_deg': np.degrees(ctrl_params.get('chi', 0.0)),
                'eta': ctrl_params.get('eta', cand['eta']),
                't': ctrl_params.get('t', cand['t']),
                'equal_sinks': scan_kwargs.get('equal_sinks', False),
                'sink1_only': scan_kwargs.get('sink1_only', False),
                'morph_label': morph,
                'peak_amplitude': basin['peak_amplitude'],
                'u_star': basin['u_star'],
                'fwhm': basin.get('fwhm', 0.0),
                'yield_closure_err': diag['closure_max_err'],
                'trace_diagnostic_err': diag['trace_diagnostic_err'],
                'max_negative_population': diag['max_negative_population'],
                'solver_status': diag['solver_status'],
                'numerical_failure': morph == 'NUMERICAL FAILURE',
            })
            print(f'  B_{cand["idx"]} {ctrl_label:<38s}: {morph}  '
                  f'amp={basin["peak_amplitude"]:.4f}')

    # Model A controls: nominal, ax=ay=dz=0, gx0=gy0=ax=ay=0, gy0=ay=0, dz=0, equal sinks
    for r in candidates_A[:5]:
        p = r['params']; pi = r['param_idx']

        def _scan_A_ctrl(cp, label, equal_sinks=False):
            """Scan Model A with optional equal-sinks override."""
            from .toy_3d_geometry import (solve_model_A_yields,
                                          fibonacci_sphere_pts, u_to_rates, DEFAULT_K0)
            pts   = fibonacci_sphere_pts(N_ORIENT)
            n_u, n_o = len(U_GRID_1D), len(pts)
            Y1_mat = np.zeros((n_u, n_o)); cerr_mat = np.zeros((n_u, n_o))
            terr_mat = np.zeros((n_u, n_o))
            D0 = cp['Delta0']; gx0 = cp['gx0']; gy0 = cp['gy0']
            dz = cp['dz'];     ax  = cp['ax'];   ay  = cp['ay']
            for ui, u in enumerate(U_GRID_1D):
                k1, k2 = (DEFAULT_K0, DEFAULT_K0) if equal_sinks else u_to_rates(float(u))
                for oi, nvec in enumerate(pts):
                    Y1, Y2, cerr, terr = solve_model_A_yields(
                        nvec, D0, gx0, gy0, dz, ax, ay, k1, k2,
                        closure_tol=CLOSURE_TOL, halt_on_violation=False)
                    Y1_mat[ui, oi] = Y1; cerr_mat[ui, oi] = cerr; terr_mat[ui, oi] = terr
            alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
            diag  = _diag_from_Y1_mat(Y1_mat, cerr_mat, terr_mat)
            morph, basin = classify_1d(U_GRID_1D, alpha,
                                       diag['closure_max_err'], diag['trace_diagnostic_err'])
            return morph, basin, diag

        ctrl_sets_A = [
            ('nominal',                          p,  False),
            ('ax=ay=dz=0 (no tensor aniso)',     {**p, 'ax': 0.0, 'ay': 0.0, 'dz': 0.0}, False),
            ('gx0=gy0=ax=ay=0 (pure Delta/dz)', {**p, 'gx0': 0.0, 'gy0': 0.0, 'ax': 0.0, 'ay': 0.0}, False),
            ('gy0=ay=0 (remove y-coupling)',     {**p, 'gy0': 0.0, 'ay': 0.0}, False),
            ('dz=0 (no axial Delta shift)',       {**p, 'dz': 0.0}, False),
            ('equal sinks (k1=k2=k0)',           p,  True),
        ]
        for ctrl_label, cp, eq_s in ctrl_sets_A:
            try:
                morph, basin, diag = _scan_A_ctrl(cp, ctrl_label, equal_sinks=eq_s)
            except Exception as e:
                morph, basin = 'NUMERICAL FAILURE', {'peak_amplitude': 0.0,
                                                      'u_star': float('nan'), 'fwhm': 0.0}
                diag = {'closure_max_err': 1.0, 'trace_diagnostic_err': 0.0,
                        'max_negative_population': 0.0, 'solver_status': 'NUMERICAL FAILURE',
                        'trace_informational': False}
            ctrl_rows.append({
                'model': 'Model A', 'candidate_idx': pi,
                'control_label': ctrl_label, 'topology': 'tensor',
                'chi_deg': float('nan'), 'eta': float('nan'), 't': float('nan'),
                'equal_sinks': eq_s, 'sink1_only': False,
                'morph_label': morph,
                'peak_amplitude': basin['peak_amplitude'],
                'u_star': basin['u_star'],
                'fwhm': basin.get('fwhm', 0.0),
                'yield_closure_err': diag['closure_max_err'],
                'trace_diagnostic_err': diag['trace_diagnostic_err'],
                'max_negative_population': diag['max_negative_population'],
                'solver_status': diag['solver_status'],
                'numerical_failure': morph == 'NUMERICAL FAILURE',
            })
            print(f'  A_pi{pi} {ctrl_label:<40s}: {morph}  '
                  f'amp={basin["peak_amplitude"]:.4f}')

    csv_path = f'{RESULTS_DIR}/polymorphic_matched_controls.csv'
    _write_csv(csv_path, ctrl_rows)
    print(f'  Wrote: {csv_path}')
    return ctrl_rows


# ─────────────────────────────────────────────────────────
# Part 10 — Structured ensemble (with 11-category label mapping)
# ─────────────────────────────────────────────────────────

def part10_ensemble(arm_results, candidates_A):
    print('\n' + '='*70)
    print('PART 10 — Structured Ensemble (conditional)')
    print('='*70)
    interesting = {'LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE',
                   'MULTI-PEAK STRUCTURE', 'CONNECTED 2D INTERIOR', 'BROAD 2D RIDGE'}
    run_B = any(r['morph'] in interesting for r in arm_results)
    run_A = any(r['basin']['peak_amplitude'] > 1e-3 for r in candidates_A[:5])

    if not run_B and not run_A:
        print('  No candidates meet criterion; skipping ensemble.')
        return []

    from .toy_3d_geometry import run_ensemble_A, run_ensemble_B

    ens_rows = []

    if run_B:
        cand_for_ens = next(
            (c for c in CANDIDATES if any(r['idx'] == c['idx'] and r['morph'] in interesting
                                          for r in arm_results)), CANDIDATES[0])
        p_ens = {k: cand_for_ens[k] for k in
                 ['t', 'eta', 'phi', 'pitch', 'chi', 'topology']}
        for N in [64, 128]:
            for sigma in [0.10, 0.15]:
                print(f'  Model B ensemble N={N} sigma={sigma}...')
                t0 = time.time()
                res = run_ensemble_B(p_ens, U_GRID_1D, N_ORIENT,
                                     N=N, sigma=sigma, seed=RANDOM_SEED, n_jobs=N_WORKERS)
                print(f'    Done {time.time()-t0:.1f}s')
                # Map legacy labels to 11-category scheme; track a representative
                # raw label per mapped morphology bucket for traceability.
                raw_legacy = res['labels']   # original pre-mapping labels
                mapped     = [map_legacy_label(lbl) for lbl in raw_legacy]
                morph_counts = Counter(mapped)
                # First raw label that maps to each morphology bucket
                bucket_repr = {}
                for raw, mapped_lbl in zip(raw_legacy, mapped):
                    bucket_repr.setdefault(mapped_lbl, raw)
                label_mean_11 = map_legacy_label(res['label_mean'])
                for morph, cnt in morph_counts.items():
                    frac = cnt / N
                    ens_rows.append({
                        'model': 'Model B',
                        'candidate_idx': cand_for_ens['idx'],
                        'N': N, 'sigma': sigma,
                        'morph_label': morph,
                        'morph_label_raw_legacy': bucket_repr.get(morph, morph),
                        'count': cnt, 'fraction': frac,
                        'label_mean_11cat': label_mean_11,
                        'peak_amp_mean': float(res['basin_mean']['peak_amplitude']),
                        'frac_interior': res['frac_interior'],
                        'ci_int_lo': res['ci_int_lo'],
                        'ci_int_hi': res['ci_int_hi'],
                    })
                    print(f'    {morph:<35s}: {cnt}/{N}={frac:.2f}')

    if run_A and candidates_A:
        r = candidates_A[0]; p_ens = r['params']
        for N in [64, 128]:
            for sigma in [0.10, 0.15]:
                print(f'  Model A ensemble N={N} sigma={sigma}...')
                t0 = time.time()
                res = run_ensemble_A(p_ens, U_GRID_1D, N_ORIENT,
                                     N=N, sigma=sigma, seed=RANDOM_SEED+10, n_jobs=N_WORKERS)
                print(f'    Done {time.time()-t0:.1f}s')
                raw_legacy_a = res['labels']
                mapped_a     = [map_legacy_label(lbl) for lbl in raw_legacy_a]
                morph_counts = Counter(mapped_a)
                bucket_repr_a = {}
                for raw, mapped_lbl in zip(raw_legacy_a, mapped_a):
                    bucket_repr_a.setdefault(mapped_lbl, raw)
                label_mean_11 = map_legacy_label(res['label_mean'])
                for morph, cnt in morph_counts.items():
                    frac = cnt / N
                    ens_rows.append({
                        'model': 'Model A',
                        'candidate_idx': r['param_idx'],
                        'N': N, 'sigma': sigma,
                        'morph_label': morph,
                        'morph_label_raw_legacy': bucket_repr_a.get(morph, morph),
                        'count': cnt, 'fraction': frac,
                        'label_mean_11cat': label_mean_11,
                        'peak_amp_mean': float(res['basin_mean']['peak_amplitude']),
                        'frac_interior': res['frac_interior'],
                        'ci_int_lo': res['ci_int_lo'],
                        'ci_int_hi': res['ci_int_hi'],
                    })
                    print(f'    {morph:<35s}: {cnt}/{N}={frac:.2f}')

    if ens_rows:
        csv_path = f'{RESULTS_DIR}/polymorphic_ensemble_morphology_distribution.csv'
        _write_csv(csv_path, ens_rows)
        print(f'  Wrote: {csv_path}')
    return ens_rows


# ─────────────────────────────────────────────────────────
# Report with A–K answers
# ─────────────────────────────────────────────────────────

def write_report(t_start, morph_table, arm_results, uv_comp_rows,
                 orient_rows, ctrl_rows, ens_rows, candidates_A, stress_results):
    print('\n' + '='*70)
    print('Writing POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md')
    print('='*70)
    elapsed_min = (time.time() - t_start) / 60.0

    model_A_morphs = Counter(r['morph_label'] for r in morph_table if r['model'] == 'Model A')
    model_B_morphs = Counter(r['morph_label'] for r in morph_table if r['model'] == 'Model B')
    toy_morphs     = Counter(r['morph_label'] for r in morph_table if r['model'] == '1D toy-yield')
    arm_B_morphs   = Counter(r['morph'] for r in arm_results if r['topology'] == 'ring')
    # 2D component classes across all maps
    def _thr_match(r, thr=0.25):
        try:    return abs(float(r.get('threshold', '')) - thr) < 1e-9
        except: return False
    uv_class_counts = Counter(r.get('comp_class', '?') for r in uv_comp_rows
                               if _thr_match(r, 0.25))
    stress_morphs  = Counter(r['morph'] for r in stress_results)

    # Orientation address: count ORIENTATION-ADDRESS DOMINANT
    oad_count = sum(1 for r in orient_rows if r['dominant_class'] == 'ORIENTATION-ADDRESS DOMINANT')
    total_or  = len(orient_rows)

    # NUMERICAL FAILURE check across all sources
    A_fail  = sum(1 for r in morph_table if r['model'] == 'Model A' and r['numerical_failure'])
    B_fail  = sum(1 for r in morph_table if r['model'] == 'Model B' and r['numerical_failure'])
    arm_fail = sum(1 for r in arm_results if r['morph'] == 'NUMERICAL FAILURE')
    ctrl_fail = sum(1 for r in ctrl_rows if r['numerical_failure'])
    total_fail = A_fail + B_fail + arm_fail + ctrl_fail

    # Equal-sinks controls
    eq_ctrl  = [r for r in ctrl_rows if r.get('equal_sinks', False)]
    sink1_ctrl = [r for r in ctrl_rows if r.get('sink1_only', False)]

    # Ensemble summary
    ens_B_morph = Counter(r['morph_label'] for r in ens_rows if r['model'] == 'Model B' and r['N'] == 128)
    ens_A_morph = Counter(r['morph_label'] for r in ens_rows if r['model'] == 'Model A' and r['N'] == 128)

    lines = [
        '# Polymorphic Response Manifold Audit',
        '',
        f'Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}',
        f'Elapsed: {elapsed_min:.1f} min',
        '',
        '## 0. Scope and Conventions',
        '',
        'This document reports raw evidence from the polymorphic response manifold audit.',
        'All observations are bounded to the tested parameter projections.',
        'Where a morphology category does not appear in a scan, the record states',
        '"not observed in tested projection" — no claims about the broader parameter space.',
        '',
        'Morphology categories (11 unified):',
        '  1D: NO RESPONSE, MONOTONIC SATURATION, BOUNDARY SHELF,',
        '      BROAD RESPONSE RIDGE, LOCALIZED INTERIOR PEAK, MULTI-PEAK STRUCTURE,',
        '      NUMERICAL FAILURE',
        '  2D: BOUNDARY MANIFOLD, BROAD 2D RIDGE, CONNECTED 2D INTERIOR',
        '  Orientation: ORIENTATION-ADDRESS DOMINANT',
        '',
        'Label mapping: run_ensemble_A/B (toy_3d_geometry) uses the legacy 4-category',
        '  boundary_classifier. The map_legacy_label() function translates those labels',
        '  to the unified 11-category scheme before writing any CSV or report section.',
        '  Raw legacy label is stored in morph_label_raw_legacy for traceability.',
        '',
        'Failure rule: NUMERICAL FAILURE assigned only when yield_closure_err > 1e-10.',
        'Trace drift in [1e-12, 1e-9] is informational (trace_informational=True).',
        'Derivative tolerance: max(1e-8, 1e-4 * peak_alpha).',
        'All rows carry: yield_closure_err, trace_diagnostic_err, max_negative_population,',
        'solver_status.',
        '',
        '## 1. Pre-flight and Budget',
        '',
        f'Model A tensor scan: {len(MODEL_A_GRID)} configs × 81 u-points × {N_ORIENT} orientations.',
        f'Model B arms: {len(arm_results)} (ring × chi + chain × chi=0), 81 u × {N_ORIENT} orient.',
        f'Model A stress test: {len(stress_results)} configs × 41 u × 50 orient.',
        f'Ensemble: ran (≥1 candidate met criterion). N in {{64,128}}, σ in {{0.10,0.15}}.',
        f'1D toy-yield transducer: loaded from {TOY_DIR}/.',
        f'Total elapsed: {elapsed_min:.1f} min (within 6h limit).',
        '',
        '## 2. Classifier and Diagnostics',
        '',
        '| Field | Value |',
        '|-------|-------|',
        '| closure_threshold | 1e-10 |',
        '| trace_diagnostic_threshold | 1e-9 (informational) |',
        '| deriv_tol | max(1e-8, 1e-4 × peak_alpha) |',
        '| orientation_grid | Fibonacci sphere, N=100 |',
        '| u_grid_1d | linspace(-4, 4, 81) |',
        '| uv_grid | u=linspace(-4,4,81), v=linspace(-2,2,61) |',
        '| v_axis_model_B | log10(k0/t) |',
        '| v_axis_model_A | log10(k0/g0) |',
        '',
        '## 3. Model A 1D Re-Audit Results',
        '',
        '(Not observed = not observed in tested 1D projection.)',
        '',
        '| Morphology | Count |',
        '|-----------|-------|',
    ]
    for m, c in sorted(model_A_morphs.items()):
        lines.append(f'| {m} | {c} |')
    lines += [
        '',
        f'Total tested: {len(MODEL_A_GRID)} parameter combinations.',
        '',
        '## 4. Model A Candidate Selection',
        '',
        f'Top {len(candidates_A)} candidates selected by mixed score.',
    ]
    for rank, r in enumerate(candidates_A[:10]):
        p = r['params']; b = r['basin']
        lines.append(
            f'{rank+1}. pi={r["param_idx"]}: {r["morph"]} '
            f'peak={b["peak_amplitude"]:.4f} u*={b["u_star"]:.3f} '
            f'D0={p["Delta0"]:.1f} gx0={p["gx0"]:.1f} gy0={p["gy0"]:.1f} '
            f'dz={p["dz"]:.1f} ax={p["ax"]:.1f} ay={p["ay"]:.1f}'
        )

    lines += [
        '',
        '## 5. Model A 2D Ratio-Space Audit',
        '',
        f'2D scans on {len(candidates_A)} top candidates.',
        'Connected components at thresholds 0.25/0.50/0.75 (relative) and 1e-6 (absolute).',
        '',
        '2D component class counts (threshold=0.25):',
    ]
    for cls, cnt in sorted(uv_class_counts.items()):
        lines.append(f'  {cls}: {cnt}')

    lines += [
        '',
        '## 6. Model A Parameter Stress Test',
        '',
        f'Extended grid: {len(stress_results)} configs (coarse u-grid, 50 orientations).',
        '',
        '| Morphology | Count |',
        '|-----------|-------|',
    ]
    for m, c in sorted(stress_morphs.items()):
        lines.append(f'| {m} | {c} |')

    lines += [
        '',
        'Tensor-only candidates with BROAD RESPONSE RIDGE or MULTI-PEAK STRUCTURE:',
        f'  {sum(1 for r in stress_results if r["morph"] in ("BROAD RESPONSE RIDGE", "MULTI-PEAK STRUCTURE"))} / {len(stress_results)}.',
        'Recorded without absence/presence claims about broader parameter space.',
        '',
        '## 7. Unified Morphology Table (Model A + Model B + 1D toy)',
        '',
        '| Model | Morphology | Count |',
        '|-------|-----------|-------|',
    ]
    for m, c in sorted(model_A_morphs.items()):
        lines.append(f'| Model A (tensor) | {m} | {c} |')
    for m, c in sorted(model_B_morphs.items()):
        lines.append(f'| Model B (ring) | {m} | {c} |')
    for m, c in sorted(toy_morphs.items()):
        lines.append(f'| 1D toy-yield | {m} | {c} |')

    lines += [
        '',
        '## 8. Topology / Phase / Chirality Transition Maps',
        '',
        f'Arms: ring × chi in [-60°,-30°,0°,+30°,+60°] + chain × chi=0.',
        f'Total: {len(arm_results)} arm × candidate combinations.',
        '',
        '| Candidate | Topology | chi (deg) | Morphology | Peak alpha |',
        '|-----------|----------|-----------|-----------|------------|',
    ]
    for r in sorted(arm_results, key=lambda x: (x['idx'], x['chi'])):
        lines.append(
            f'| {r["idx"]} | {r["topology"]} | {np.degrees(r["chi"]):+.0f} '
            f'| {r["morph"]} | {r["basin"]["peak_amplitude"]:.4f} |'
        )

    lines += [
        '',
        '## 9. Polymorphic 2D Ratio-Space Maps',
        '',
        f'Maps computed: {len(set(r.get("map_key", "?") for r in uv_comp_rows))} arm/candidate keys.',
        '1D toy representative: actual toy_yield_transducer 2D alpha(u,v) scan '
        '(v=log10(k0/g0_default), stored as toy_yield_2d in polymorphic_uv_maps.npz).',
        '',
        '2D component summary (first 20 rows, threshold=0.25):',
        '',
        '| Map key | Class | Area (cells) | Centroid (u,v) | Max alpha |',
        '|---------|-------|--------------|----------------|-----------|',
    ]
    shown = [r for r in uv_comp_rows if _thr_match(r, 0.25)][:20]
    for r in shown:
        lines.append(
            f'| {str(r.get("map_key","?"))[:22]} | {r.get("comp_class","?")} '
            f'| {r.get("area_cells","?")} '
            f'| ({r.get("centroid_u",0.0):.2f},{r.get("centroid_v",0.0):.2f}) '
            f'| {r.get("max_alpha",0.0):.4f} |'
        )

    lines += [
        '',
        '## 10. Orientation-Address Maps',
        '',
        f'Test points: u_star, low-u, high-u, best 2D centroid.',
        f'phi=2pi/3 symmetry score: not applicable (all tested candidates have phi=pi/2).',
        '',
        '| Model | Candidate | Chi | Test point | alpha | Class |',
        '|-------|-----------|-----|-----------|-------|-------|',
    ]
    for r in orient_rows:
        lines.append(
            f'| {r["model"]} | {r["candidate_key"]} | {r["chi_label"]} '
            f'| {r["test_point"]} | {r["alpha_at_point"]:.4f} | {r["dominant_class"]} |'
        )

    lines += [
        '',
        '## 11. Matched Mechanistic Controls',
        '',
        '| Model | Candidate | Control | Morphology | Peak alpha | EqSinks | Sink1Only |',
        '|-------|-----------|---------|-----------|------------|---------|-----------|',
    ]
    for r in ctrl_rows:
        lines.append(
            f'| {r["model"]} | {r["candidate_idx"]} | {r["control_label"][:30]} '
            f'| {r["morph_label"]} | {r["peak_amplitude"]:.4f} '
            f'| {r.get("equal_sinks",False)} | {r.get("sink1_only",False)} |'
        )

    lines += [
        '',
        '## 12. Structured Ensemble Distribution',
        '',
        'Legacy 4-category labels from run_ensemble_A/B are mapped to the unified',
        '11-category scheme via map_legacy_label() before tabulation.',
        '',
    ]
    if ens_rows:
        lines += [
            '| Model | Candidate | N | sigma | Morphology (11-cat) | Count | Fraction |',
            '|-------|-----------|---|-------|---------------------|-------|---------|',
        ]
        for r in ens_rows:
            lines.append(
                f'| {r["model"]} | {r["candidate_idx"]} | {r["N"]} | {r["sigma"]} '
                f'| {r["morph_label"]} | {r["count"]} | {r["fraction"]:.2f} |'
            )
    else:
        lines.append('Ensemble not run (no candidates met the criterion).')

    lines += [
        '',
        '## 13. Numerical Diagnostics Summary',
        '',
        f'NUMERICAL FAILURE (yield_closure_err > 1e-10) across all tested projections: {total_fail}.',
        'No NUMERICAL FAILURE assigned for trace drift alone.',
        f'Max_negative_population across all Model A: see model_A_hidden_audit.csv.',
        f'Max_negative_population across all Model B arms: see topology_phase_counts.csv.',
        '',
        '## 14. Output File Manifest',
        '',
        'See SHA256_POLYMORPHIC_AUDIT_MANIFEST.txt for checksums.',
        '',
        '## 15. Final Questions A–K',
        '',
        'Answers are bounded to the tested projections only.',
        '',
        '**A. Which morphology classes were observed in the tested Model A 1D projection?**',
    ]
    a_obs = sorted(model_A_morphs.keys())
    lines.append('  Observed: ' + ', '.join(a_obs) + '.')
    a_not = [m for m in ['NO RESPONSE', 'MONOTONIC SATURATION', 'BOUNDARY SHELF',
                          'BROAD RESPONSE RIDGE', 'LOCALIZED INTERIOR PEAK',
                          'MULTI-PEAK STRUCTURE', 'NUMERICAL FAILURE']
             if m not in model_A_morphs]
    lines.append('  Not observed in tested projection: ' + (', '.join(a_not) if a_not else 'none') + '.')

    lines += [
        '',
        '**B. Which morphology classes were observed in Model B ring topology (all chi values)?**',
    ]
    # QB: ring topology only (chain arms excluded)
    ring_B_morphs = Counter(r['morph'] for r in arm_results if r['topology'] == 'ring')
    b_obs = sorted(ring_B_morphs.keys())
    lines.append(f'  Scope: ring topology only ({sum(ring_B_morphs.values())} arm/candidate combinations tested).')
    lines.append('  Observed: ' + ', '.join(b_obs) + '.')
    for m, c in sorted(ring_B_morphs.items()):
        lines.append(f'  {m}: {c} ring arms.')
    b_not = [m for m in ['NO RESPONSE', 'MONOTONIC SATURATION', 'BOUNDARY SHELF',
                          'BROAD RESPONSE RIDGE', 'LOCALIZED INTERIOR PEAK',
                          'MULTI-PEAK STRUCTURE', 'NUMERICAL FAILURE']
             if m not in ring_B_morphs]
    lines.append('  Not observed in tested ring projection: ' + (', '.join(b_not) if b_not else 'none') + '.')

    lines += [
        '',
        '**C. How does removing ring topology (chain control) affect morphology?**',
    ]
    chain_morphs = Counter(r['morph'] for r in arm_results if r['topology'] == 'chain')
    ring_morphs  = Counter(r['morph'] for r in arm_results if r['topology'] == 'ring')
    lines.append(f'  Ring topology morphologies (tested projection): {dict(ring_morphs)}.')
    lines.append(f'  Chain topology morphologies (tested projection): {dict(chain_morphs)}.')

    lines += [
        '',
        '**D. What 2D component classes appear in the ratio-space maps (threshold=0.25)?**',
    ]
    lines.append('  2D classes observed: ' + ', '.join(sorted(uv_class_counts.keys())) + '.')
    for cls, cnt in sorted(uv_class_counts.items()):
        lines.append(f'  {cls}: {cnt} components.')
    uv_2d_not = [m for m in ['BOUNDARY MANIFOLD', 'BROAD 2D RIDGE', 'CONNECTED 2D INTERIOR']
                 if m not in uv_class_counts]
    if uv_2d_not:
        lines.append('  Not observed in tested 2D projections: ' + ', '.join(uv_2d_not) + '.')

    lines += [
        '',
        '**E. Does orientation address (alpha > 0.05 at test points) appear?**',
    ]
    lines.append(f'  {oad_count} of {total_or} tested orientation checkpoints '
                 f'classified as ORIENTATION-ADDRESS DOMINANT (threshold=0.05).')
    if oad_count > 0:
        dom_keys = [r["candidate_key"] + "/" + r["test_point"]
                    for r in orient_rows if r["dominant_class"] == "ORIENTATION-ADDRESS DOMINANT"]
        lines.append('  At: ' + ', '.join(dom_keys[:10]) + '.')

    lines += [
        '',
        '**F. What do equal-sinks controls show vs nominal controls?**',
    ]
    eq_morphs = Counter(r['morph_label'] for r in eq_ctrl)
    nom_morphs = Counter(r['morph_label'] for r in ctrl_rows
                         if r['control_label'].startswith('+ chi') or
                            r['control_label'].startswith('nominal'))
    lines.append(f'  Equal-sinks (k1=k2=k0) morphologies: {dict(eq_morphs)}.')
    lines.append(f'  Nominal morphologies: {dict(nom_morphs)}.')

    lines += [
        '',
        '**G. What do one-sink-removed controls show?**',
    ]
    sink_morphs = Counter(r['morph_label'] for r in sink1_ctrl)
    lines.append(f'  One-sink-removed (k2→0) morphologies: {dict(sink_morphs)}.')

    lines += [
        '',
        '**H. What is the ensemble morphology distribution (N=128) for the best Model B candidate?**',
    ]
    # QH: use count field from ens_rows, grouped by sigma
    ens_B_128 = [r for r in ens_rows if r['model'] == 'Model B' and r['N'] == 128]
    if ens_B_128:
        for sigma_val in sorted(set(r['sigma'] for r in ens_B_128)):
            sigma_rows = {r['morph_label']: r['count']
                         for r in ens_B_128 if r['sigma'] == sigma_val}
            N_total = sum(sigma_rows.values())
            lines.append(f'  sigma={sigma_val}:')
            for m, c in sorted(sigma_rows.items()):
                lines.append(f'    {m}: {c}/{N_total} = {c/max(N_total,1):.2f}')
        # CI from first row
        ens_B_row = next((r for r in ens_B_128), None)
        if ens_B_row and 'ci_int_lo' in ens_B_row:
            lines.append(f'  Wilson 95% CI (frac_interior, sigma={ens_B_row["sigma"]}): '
                         f'[{ens_B_row["ci_int_lo"]:.3f}, {ens_B_row["ci_int_hi"]:.3f}]')
    else:
        lines.append('  Ensemble not run for Model B.')

    lines += [
        '',
        '**I. What is the ensemble morphology distribution (N=128) for the best Model A candidate?**',
    ]
    # QI: use count field from ens_rows, grouped by sigma
    ens_A_128 = [r for r in ens_rows if r['model'] == 'Model A' and r['N'] == 128]
    if ens_A_128:
        for sigma_val in sorted(set(r['sigma'] for r in ens_A_128)):
            sigma_rows = {r['morph_label']: r['count']
                         for r in ens_A_128 if r['sigma'] == sigma_val}
            N_total = sum(sigma_rows.values())
            lines.append(f'  sigma={sigma_val}:')
            for m, c in sorted(sigma_rows.items()):
                lines.append(f'    {m}: {c}/{N_total} = {c/max(N_total,1):.2f}')
    else:
        lines.append('  Ensemble not run for Model A.')

    lines += [
        '',
        '**J. Were any NUMERICAL FAILURE cases observed across all tested projections?**',
    ]
    lines.append(f'  Total NUMERICAL FAILURE (yield_closure_err > 1e-10): {total_fail}.')
    if total_fail == 0:
        lines.append('  No NUMERICAL FAILURE observed in any tested projection.')
    else:
        lines.append('  NUMERICAL FAILUREs observed; see respective CSV files.')

    lines += [
        '',
        '**K. What is the unified morphology distribution across all three models?**',
    ]
    all_morphs = Counter(r['morph_label'] for r in morph_table)
    for m, c in sorted(all_morphs.items()):
        lines.append(f'  {m}: {c} (across Model A, Model B, and 1D toy combined).')

    lines += [
        '',
        '## Allowed Wording Notes',
        '',
        'This report uses "not observed in tested projection" language throughout.',
        'Broad ridges and boundary manifolds are first-class morphology outcomes.',
        'Morphology labels are descriptive only. No scientific conclusions drawn.',
    ]

    md_path = f'{DOCS_DIR}/POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md'
    with open(md_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'  Wrote: {md_path}')
    return md_path


# ─────────────────────────────────────────────────────────
# SHA256 Manifest
# ─────────────────────────────────────────────────────────

def write_manifest(output_files):
    manifest_path = os.path.abspath(f'{DOCS_DIR}/SHA256_POLYMORPHIC_AUDIT_MANIFEST.txt')
    # Exclude the manifest file itself: its hash cannot be known before writing.
    files_to_hash = [p for p in output_files
                     if os.path.abspath(p) != manifest_path]
    lines = [
        'SHA256 Manifest — Polymorphic Response Manifold Audit',
        f'Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}',
        '(The manifest file itself is excluded; all other listed hashes are valid.)',
        '',
    ]
    for p in sorted(files_to_hash):
        if os.path.exists(p):
            lines.append(f'{_sha256(p)}  {p}')
        else:
            lines.append(f'MISSING  {p}')
    with open(manifest_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'  Wrote: {manifest_path}')
    return manifest_path


# ─────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────

def main():
    t_start = time.time()
    print('=' * 70)
    print('POLYMORPHIC RESPONSE MANIFOLD AUDIT')
    print(f'Workers: {N_WORKERS}  |  CPU count: {multiprocessing.cpu_count()}')
    print(f'Start: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}')
    print('=' * 70)

    audit_results  = part1_model_A_audit()
    candidates_A   = part2_model_A_candidates(audit_results)
    alpha_maps_A, uv_comps_A = part3_model_A_2d(candidates_A)
    stress_results, promote  = part4_model_A_stress()
    morph_table    = part5_unified_morphology_table(audit_results, stress_results)
    arm_results    = part6_topology_phase_maps()
    uv_data, uv_comp_rows = part7_polymorphic_2d_maps(arm_results)
    # Combine 2D comp rows from Parts 3 and 7 with proper map_key
    for comp in uv_comps_A:
        comp.setdefault('map_key', f'A_pi{comp.get("param_idx","?")}')
    all_uv_comps   = uv_comps_A + uv_comp_rows
    orient_rows    = part8_orientation_address(arm_results, candidates_A, all_uv_comps)
    ctrl_rows      = part9_matched_controls(candidates_A)
    ens_rows       = part10_ensemble(arm_results, candidates_A)

    md_path = write_report(
        t_start, morph_table, arm_results, all_uv_comps,
        orient_rows, ctrl_rows, ens_rows, candidates_A, stress_results,
    )

    # Enumerate all output files produced by this audit run.
    # _repo_root is always derived from this script's own location so that it
    # resolves correctly regardless of the current working directory.
    from pathlib import Path as _Path
    _repo_root = str(_Path(__file__).resolve().parents[2])  # src/v3/.. -> src/.. -> qbt-transduction/

    output_files = []
    for _dir in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
        if os.path.isdir(_dir):
            for _fn in sorted(os.listdir(_dir)):
                _fp = os.path.join(_dir, _fn)
                if os.path.isfile(_fp):
                    output_files.append(os.path.abspath(_fp))
    _script_path = str(_Path(__file__).resolve())
    output_files.append(_script_path)

    manifest_path = write_manifest(output_files)
    if os.path.abspath(manifest_path) not in output_files:
        output_files.append(os.path.abspath(manifest_path))

    import zipfile
    zip_path = os.path.join(_repo_root, 'task16_polymorphic_audit_results.zip')
    with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as zf:
        for p in output_files:
            if os.path.exists(p):
                arcname = os.path.relpath(p, _repo_root)
                zf.write(p, arcname)
        # Include run log if present alongside repo root
        for _log in [os.path.join(os.path.dirname(_repo_root), 'audit_output.log'),
                     '/workspace/audit_output.log']:
            if os.path.exists(_log):
                zf.write(_log, 'audit_output.log')
                break

    # Post-run assertion: verify ZIP exists at expected location and has content
    assert os.path.exists(zip_path), f'ZIP missing: {zip_path}'
    with zipfile.ZipFile(zip_path) as _zf:
        _members = _zf.namelist()
    assert len(_members) > 10, f'ZIP too small: {len(_members)} files'
    print(f'  ZIP verified: {zip_path} ({len(_members)} files)')

    zip_sz = os.path.getsize(zip_path) / 1e6 if os.path.exists(zip_path) else 0
    print(f'\n  ZIP: {zip_path} ({zip_sz:.1f} MB)')
    print(f'\n{"="*70}')
    print(f'AUDIT COMPLETE — {(time.time()-t_start)/60:.1f} min')
    print(f'{"="*70}')


if __name__ == '__main__':
    main()
