"""
run_morphology_atlas.py — 3D Geometry Morphology Atlas with 2D Ratio-Space Maps (Task #14)

Usage:
    python -m src.v3.run_morphology_atlas

Loads existing NPZ scan results from Tasks #9 and #13, applies the strict
6-category classifier to every alpha(u) curve (378 total: 162 Model A + 216
Model B), generates 2D ratio-space heatmaps alpha(u,v), connected-component
analysis, grid-refinement stability, matched mechanistic controls, orientation
maps, and ensemble morphology distributions.

This is a morphology atlas only. It does not claim the 3D intuition is
validated or invalidated yet. It reports raw morphology differences and open
questions.

Steps:
    1. Curve morphology classification (all 378 candidates)
    2. 1D toy-yield comparator + 2D (u,v) scan for 1D toy
    3. Topology/phase summary figure
    4. 2D ratio-space maps for 10 candidates from 4 buckets
    5. Grid-refinement stability for top 2-3 2D candidates
    6. Matched mechanistic controls
    7. Orientation maps for top-5 candidates
    8. Ensemble morphology distribution
    9. Closure/conservation logging on all new runs
   10. Generate atlas figures
   11. Save outputs (NPZ, CSVs)
   12. Write report (TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md)
   13. (Manual) Run on RunPod pod

Outputs:
    results_v3/toy_3d_geometry/morphology_atlas.npz
    results_v3/toy_3d_geometry/uv_phase_maps.npz
    results_v3/toy_3d_geometry/morphology_all_curves.csv
    results_v3/toy_3d_geometry/topology_phase_counts.csv
    results_v3/toy_3d_geometry/uv_component_metrics.csv
    results_v3/toy_3d_geometry/matched_controls_metrics.csv
    results_v3/toy_3d_geometry/orientation_map_summary.csv
    results_v3/toy_3d_geometry/ensemble_morphology_distribution.csv
    figures_v3/toy_3d_geometry/morphology_atlas_summary.png
    figures_v3/toy_3d_geometry/topology_phase_summary.png
    figures_v3/toy_3d_geometry/alpha_uv_heatmaps_top_candidates.png
    figures_v3/toy_3d_geometry/orientation_maps_top_candidates.png
    docs_v3/TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md
    docs_v3/SHA256_MORPHOLOGY_ATLAS_MANIFEST.txt
"""

import os
import sys
import csv
import json
import time
import hashlib
import numpy as np
import multiprocessing
from collections import Counter

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
os.environ.setdefault('NUMEXPR_NUM_THREADS', '1')
os.environ.setdefault('CUDA_VISIBLE_DEVICES', '')

RESULTS_DIR = 'results_v3/toy_3d_geometry'
FIGURES_DIR = 'figures_v3/toy_3d_geometry'
DOCS_DIR = 'docs_v3'

for _d in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
    os.makedirs(_d, exist_ok=True)

_phys = multiprocessing.cpu_count()
N_WORKERS = int(os.environ.get('N_WORKERS', max(1, min(_phys - 2, 24))))
RANDOM_SEED = 42

U_COARSE = np.linspace(-4.0, 4.0, 81)
N_ORIENT = 100
BOUNDARY_MARGIN_FRAC = 0.05

U_2D = np.linspace(-4.0, 4.0, 81)
V_2D = np.linspace(-2.0, 2.0, 41)
U_2D_FINE = np.linspace(-4.0, 4.0, 161)
V_2D_FINE = np.linspace(-2.0, 2.0, 81)

STRICT_CATEGORIES = [
    'LOCALIZED INTERIOR PEAK',
    'BROAD RESPONSE RIDGE',
    'MULTI-PEAK STRUCTURE',
    'BOUNDARY SHELF',
    'MONOTONIC SATURATION',
    'NO RESPONSE',
    'NUMERICAL FAILURE',
]

LABEL_COLORS = {
    'LOCALIZED INTERIOR PEAK': '#2ca02c',
    'BROAD RESPONSE RIDGE': '#006400',
    'MULTI-PEAK STRUCTURE': '#9467bd',
    'BOUNDARY SHELF': '#ff7f0e',
    'MONOTONIC SATURATION': '#1f77b4',
    'NO RESPONSE': '#7f7f7f',
    'NUMERICAL FAILURE': '#d62728',
}


class _NpEnc(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.bool_): return bool(obj)
        if isinstance(obj, np.integer): return int(obj)
        if isinstance(obj, np.floating): return float(obj)
        if isinstance(obj, np.ndarray): return obj.tolist()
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


def wilson_ci_95(p, n):
    z = 1.96
    if n == 0:
        return 0.0, 1.0
    denom = 1.0 + z ** 2 / n
    center = (p + z ** 2 / (2 * n)) / denom
    half = z * np.sqrt(max(p * (1 - p) / n + z ** 2 / (4 * n ** 2), 0.0)) / denom
    return float(np.clip(center - half, 0.0, 1.0)), float(np.clip(center + half, 0.0, 1.0))


def count_deriv_sign_changes_strict(alpha, tol_frac=1e-4, tol_abs=1e-8):
    a = alpha.astype(float)
    deriv = np.diff(a)
    peak = float(np.max(np.abs(a)))
    tol = max(tol_abs, tol_frac * peak)
    mask = np.abs(deriv) > tol
    signs = np.sign(deriv[mask])
    if len(signs) < 2:
        return 0
    return int(np.sum(np.abs(np.diff(signs)) > 0))


def count_local_maxima(alpha, frac_threshold=0.25):
    from scipy.ndimage import gaussian_filter1d
    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_val = float(np.max(sm))
    if peak_val < 1e-10:
        return 0
    threshold = frac_threshold * peak_val
    count = 0
    for i in range(1, len(sm) - 1):
        if sm[i] > sm[i - 1] and sm[i] > sm[i + 1] and sm[i] > threshold:
            count += 1
    if sm[0] > sm[1] and sm[0] > threshold:
        count += 1
    if sm[-1] > sm[-2] and sm[-1] > threshold:
        count += 1
    return count


def detect_basin_strict(u_grid, alpha):
    from scipy.ndimage import gaussian_filter1d
    if len(alpha) < 3:
        return {
            'basin_present': False, 'u_star': float('nan'),
            'fwhm': 0.0, 'peak_amplitude': 0.0, 'area': 0.0,
            'left_crossing': False, 'right_crossing': False,
            'peak_idx': 0,
        }
    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star = float(u_grid[peak_idx])

    half = peak_amp / 2.0
    above = sm >= half

    left_crossing = False
    right_crossing = False
    fwhm = 0.0
    if np.any(above) and peak_amp > 1e-10:
        idx_on = np.where(above)[0]
        left_idx = idx_on[0]
        right_idx = idx_on[-1]
        fwhm = float(u_grid[right_idx] - u_grid[left_idx])
        if left_idx > 0:
            left_crossing = True
        if right_idx < len(u_grid) - 1:
            right_crossing = True

    du = np.diff(u_grid)
    area = float(np.sum(0.5 * (alpha[:-1] + alpha[1:]) * du))
    basin_present = (peak_amp > 1e-6) and (fwhm > 0.3)

    return {
        'basin_present': bool(basin_present),
        'u_star': u_star,
        'fwhm': fwhm,
        'peak_amplitude': float(peak_amp),
        'area': area,
        'left_crossing': left_crossing,
        'right_crossing': right_crossing,
        'peak_idx': peak_idx,
    }


def compute_full_metrics(u_grid, alpha, closure_err=0.0, trace_err=0.0):
    basin = detect_basin_strict(u_grid, alpha)
    n_sign = count_deriv_sign_changes_strict(alpha)
    n_maxima = count_local_maxima(alpha)
    peak_amp = basin['peak_amplitude']
    peak_idx = basin['peak_idx']
    u_star = basin['u_star']
    fwhm = basin['fwhm']
    u_range = float(u_grid[-1] - u_grid[0])

    boundary_dist_frac = 0.0
    if not np.isnan(u_star) and u_range > 0:
        dist_left = u_star - float(u_grid[0])
        dist_right = float(u_grid[-1]) - u_star
        boundary_dist_frac = min(dist_left, dist_right) / (u_range / 2.0)

    mono_score = float(n_sign) / max(len(alpha) - 2, 1)

    peak_to_left = peak_amp / max(float(alpha[0]), 1e-20) if float(alpha[0]) > 1e-20 else float('inf')
    peak_to_right = peak_amp / max(float(alpha[-1]), 1e-20) if float(alpha[-1]) > 1e-20 else float('inf')

    edge_asym = abs(float(alpha[0]) - float(alpha[-1])) / max(peak_amp, 1e-20)

    sm_arr = alpha.astype(float)
    if len(sm_arr) >= 3 and peak_idx > 0 and peak_idx < len(sm_arr) - 1:
        du = float(u_grid[1] - u_grid[0])
        curvature = float((sm_arr[peak_idx - 1] - 2 * sm_arr[peak_idx] + sm_arr[peak_idx + 1]) / du ** 2)
    else:
        curvature = 0.0

    return {
        'basin': basin,
        'n_sign_changes': n_sign,
        'n_local_maxima': n_maxima,
        'u_star': u_star,
        'peak_amplitude': peak_amp,
        'peak_idx': peak_idx,
        'boundary_dist_frac': boundary_dist_frac,
        'monotonicity_score': mono_score,
        'left_crossing': basin['left_crossing'],
        'right_crossing': basin['right_crossing'],
        'fwhm': fwhm,
        'peak_to_left_ratio': peak_to_left,
        'peak_to_right_ratio': peak_to_right,
        'area': basin['area'],
        'edge_asymmetry': edge_asym,
        'curvature_at_peak': curvature,
        'closure_err': closure_err,
        'trace_err': trace_err,
    }


def classify_morphology(u_grid, alpha, closure_err=0.0, trace_err=0.0):
    if closure_err > 1e-10 or trace_err > 1e-12:
        return 'NUMERICAL FAILURE', detect_basin_strict(u_grid, alpha)

    basin = detect_basin_strict(u_grid, alpha)
    peak_amp = basin['peak_amplitude']

    if peak_amp < 1e-6:
        return 'NO RESPONSE', basin

    n_sign = count_deriv_sign_changes_strict(alpha)
    if n_sign == 0:
        return 'MONOTONIC SATURATION', basin

    n_maxima = count_local_maxima(alpha)
    if n_maxima > 1:
        return 'MULTI-PEAK STRUCTURE', basin

    u_star = basin['u_star']
    u_min = float(u_grid[0])
    u_max = float(u_grid[-1])
    u_range = u_max - u_min
    margin = BOUNDARY_MARGIN_FRAC * u_range

    if np.isnan(u_star):
        return 'NO RESPONSE', basin

    in_interior = (u_star > u_min + margin) and (u_star < u_max - margin)
    if not in_interior:
        return 'BOUNDARY SHELF', basin

    fwhm = basin['fwhm']
    both_crossings = basin['left_crossing'] and basin['right_crossing']
    fwhm_localized = fwhm < 0.5 * u_range

    if both_crossings and fwhm_localized:
        return 'LOCALIZED INTERIOR PEAK', basin
    else:
        return 'BROAD RESPONSE RIDGE', basin


def load_npz_results():
    print('Loading existing NPZ scan results...')

    dB = np.load(f'{RESULTS_DIR}/model_B_helix_scan.npz', allow_pickle=True)
    dA = np.load(f'{RESULTS_DIR}/model_A_tensor_scan.npz', allow_pickle=True)

    u_grid = dB['u_grid']

    return {
        'u_grid': u_grid,
        'model_A': {
            'params': json.loads(str(dA['params_all'])),
            'labels': json.loads(str(dA['labels'])),
            'u_stars': dA['u_stars'],
            'fwhms': dA['fwhms'],
            'peak_amps': dA['peak_amps'],
            'n_sign_changes': dA['n_sign_changes'],
            'closure_errs': dA['closure_max_errs'],
        },
        'model_B': {
            'params': json.loads(str(dB['params_all'])),
            'labels': json.loads(str(dB['labels'])),
            'u_stars': dB['u_stars'],
            'fwhms': dB['fwhms'],
            'peak_amps': dB['peak_amps'],
            'n_sign_changes': dB['n_sign_changes'],
            'closure_errs': dB['closure_max_errs'],
        },
    }


def recompute_alpha_curves(data, model_key):
    from .toy_3d_geometry import scan_model_A, scan_model_B
    from joblib import Parallel, delayed

    params_list = data[model_key]['params']
    u_grid = data['u_grid']
    n = len(params_list)

    print(f'  Recomputing alpha curves for {model_key} ({n} combos, {N_WORKERS} workers)...')

    if model_key == 'model_A':
        def _run(i):
            res = scan_model_A(params_list[i], u_grid, N_ORIENT)
            return i, res['alpha'], res['closure_max_err'], res.get('trace_max_err', 0.0)
    else:
        def _run(i):
            res = scan_model_B(params_list[i], u_grid, N_ORIENT)
            return i, res['alpha'], res['closure_max_err'], res.get('trace_max_err', 0.0)

    results = Parallel(n_jobs=N_WORKERS)(delayed(_run)(i) for i in range(n))

    alphas = np.zeros((n, len(u_grid)))
    closures = np.zeros(n)
    traces = np.zeros(n)
    for i, alpha, cerr, terr in results:
        alphas[i] = alpha
        closures[i] = cerr
        traces[i] = terr

    print(f'    Done. Max closure error: {closures.max():.2e}  Max trace error: {traces.max():.2e}')
    return alphas, closures, traces


def step1_classify_all(data):
    print('\n' + '=' * 60)
    print('STEP 1: Curve morphology classification (all 378 candidates)')
    print('=' * 60)

    u_grid = data['u_grid']
    all_results = {}

    for model_key in ['model_A', 'model_B']:
        md = data[model_key]
        alphas, closures, traces = recompute_alpha_curves(data, model_key)
        n = len(md['params'])
        results = []

        for i in range(n):
            alpha = alphas[i]
            cerr = closures[i]
            terr = traces[i]
            morph_label, basin = classify_morphology(u_grid, alpha, cerr, terr)
            metrics = compute_full_metrics(u_grid, alpha, cerr, terr)

            results.append({
                'idx': i,
                'params': md['params'][i],
                'old_label': md['labels'][i],
                'morph_label': morph_label,
                'alpha': alpha,
                'basin': basin,
                'metrics': metrics,
            })

        all_results[model_key] = results
        cats = Counter(r['morph_label'] for r in results)
        model_name = 'Model A' if model_key == 'model_A' else 'Model B'
        print(f'\n  {model_name} morphology classification ({n} combos):')
        for cat in STRICT_CATEGORIES:
            if cat in cats:
                print(f'    {cat:30s}: {cats[cat]:3d}')

    return all_results


def step2_toy_1d_comparator(u_grid):
    print('\n' + '=' * 60)
    print('STEP 2: 1D toy-yield comparator + 2D (u,v) scan')
    print('=' * 60)

    d1d = np.load('results_v3/toy_yield_transducer/exp1_baseline.npz', allow_pickle=True)
    alpha_1d = d1d['alpha_baseline']
    u_1d = d1d['u_baseline']

    morph_label, basin_1d = classify_morphology(u_1d, alpha_1d)
    metrics_1d = compute_full_metrics(u_1d, alpha_1d)

    print(f'  1D toy baseline: {morph_label}')
    print(f'  u*={basin_1d["u_star"]:.2f}  FWHM={basin_1d["fwhm"]:.2f}  '
          f'peak={basin_1d["peak_amplitude"]:.4f}')

    print('\n  Computing 2D (u,v) scan for 1D toy...')
    from .toy_yield_transducer import solve_yields_linear, DEFAULT_G0, DEFAULT_EPSILON
    from .toy_yield_transducer import orientation_grid as toy_orient_grid

    best_Delta = float(d1d['best_Delta'])
    theta_grid = toy_orient_grid(N_ORIENT)

    u_2d = np.linspace(-4.0, 4.0, 61)
    v_2d = np.linspace(-2.0, 2.0, 31)

    alpha_uv = np.zeros((len(u_2d), len(v_2d)))
    closure_max = 0.0

    for vi, v in enumerate(v_2d):
        k0_v = 10.0 ** v
        for ui, u in enumerate(u_2d):
            r = 10.0 ** u
            kS = k0_v * np.sqrt(r)
            kT = k0_v / np.sqrt(r)
            ys_vals = []
            for th in theta_grid:
                YS, YT, cerr = solve_yields_linear(
                    float(th), DEFAULT_G0, DEFAULT_EPSILON, best_Delta,
                    kS, kT, closure_tol=1e-10, halt_on_violation=False,
                )
                closure_max = max(closure_max, cerr)
                ys_vals.append(YS)
            ys_arr = np.array(ys_vals)
            alpha_uv[ui, vi] = float(ys_arr.max() - ys_arr.min())

    print(f'    Done. alpha_uv shape={alpha_uv.shape}  max closure={closure_max:.2e}')
    peak_2d = float(alpha_uv.max())
    peak_loc = np.unravel_index(np.argmax(alpha_uv), alpha_uv.shape)
    print(f'    2D peak alpha={peak_2d:.4f} at u={u_2d[peak_loc[0]]:.2f}, v={v_2d[peak_loc[1]]:.2f}')

    return {
        'morph_label': morph_label,
        'basin': basin_1d,
        'metrics': metrics_1d,
        'alpha_1d': alpha_1d,
        'u_1d': u_1d,
        'alpha_uv': alpha_uv,
        'u_2d': u_2d,
        'v_2d': v_2d,
        'peak_2d': peak_2d,
        'peak_u': float(u_2d[peak_loc[0]]),
        'peak_v': float(v_2d[peak_loc[1]]),
        'closure_max_2d': closure_max,
    }


def step3_topology_phase_summary(all_results):
    print('\n' + '=' * 60)
    print('STEP 3: Topology/phase summary')
    print('=' * 60)

    results_B = all_results['model_B']

    groups = {}
    for r in results_B:
        p = r['params']
        topo = p.get('topology', '?')
        chi = p.get('chi', 0.0)
        chi_bin = f'{np.degrees(chi):.0f}'
        key = (topo, chi_bin)
        if key not in groups:
            groups[key] = []
        groups[key].append(r)

    print(f'  Found {len(groups)} topology/chi groups')

    group_counts = {}
    for key, members in sorted(groups.items()):
        cats = Counter(r['morph_label'] for r in members)
        group_counts[key] = cats
        topo, chi_bin = key
        print(f'    {topo:5s} chi={chi_bin:>4s}deg ({len(members):3d}): '
              f'LOC={cats.get("LOCALIZED INTERIOR PEAK", 0)}  '
              f'BROAD={cats.get("BROAD RESPONSE RIDGE", 0)}  '
              f'MULTI={cats.get("MULTI-PEAK STRUCTURE", 0)}  '
              f'BOUND={cats.get("BOUNDARY SHELF", 0)}  '
              f'MONO={cats.get("MONOTONIC SATURATION", 0)}')

    param_groups = {}
    for r in results_B:
        p = r['params']
        key = (p.get('topology', '?'),
               f'{np.degrees(p.get("chi", 0.0)):.0f}',
               f'{p.get("t", 0):.1f}',
               f'{p.get("eta", 0):.2f}',
               f'{np.degrees(p.get("phi", 0)):.0f}',
               f'{p.get("pitch", 0):.1f}')
        if key not in param_groups:
            param_groups[key] = []
        param_groups[key].append(r)

    return {
        'groups': groups,
        'group_counts': group_counts,
        'param_groups': param_groups,
    }


CLOSURE_STRICT = 1e-10
TRACE_STRICT = 1e-12


def _scan_model_B_2d(params, u_2d, v_2d, n_orient=100, base_t=None):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts, u_to_rates

    pts = fibonacci_sphere_pts(n_orient)
    t_val = params['t']
    if base_t is not None:
        t_val = base_t

    eta = params['eta']
    phi = params['phi']
    pitch = params['pitch']
    chi = params.get('chi', 0.0)
    topology = params.get('topology', 'chain')

    n_u = len(u_2d)
    n_v = len(v_2d)
    n_o = len(pts)
    alpha_uv = np.zeros((n_u, n_v))
    closure_uv = np.zeros((n_u, n_v))
    trace_uv = np.zeros((n_u, n_v))
    closure_max = 0.0
    trace_max = 0.0

    for vi in range(n_v):
        k0_v = t_val * (10.0 ** v_2d[vi])
        for ui in range(n_u):
            r = 10.0 ** u_2d[ui]
            k1 = k0_v * np.sqrt(r)
            k2 = k0_v / np.sqrt(r)

            y1_vals = np.zeros(n_o)
            pt_cerr = 0.0
            pt_terr = 0.0
            for oi, nvec in enumerate(pts):
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, t_val, eta, phi, pitch, chi, topology,
                    k1, k2, closure_tol=1e-10, halt_on_violation=False,
                )
                y1_vals[oi] = Y1
                pt_cerr = max(pt_cerr, cerr)
                pt_terr = max(pt_terr, terr)

            closure_uv[ui, vi] = pt_cerr
            trace_uv[ui, vi] = pt_terr
            closure_max = max(closure_max, pt_cerr)
            trace_max = max(trace_max, pt_terr)

            alpha_uv[ui, vi] = float(y1_vals.max() - y1_vals.min())

    fail_mask = (closure_uv > CLOSURE_STRICT) | (trace_uv > TRACE_STRICT)
    n_fail = int(fail_mask.sum())
    alpha_masked = alpha_uv.copy()
    alpha_masked[fail_mask] = np.nan

    return alpha_uv, closure_max, trace_max, alpha_masked, n_fail


def _connected_components_2d(mask):
    from scipy.ndimage import label as ndlabel
    labeled, n_comp = ndlabel(mask)
    components = []
    for c in range(1, n_comp + 1):
        idx = np.where(labeled == c)
        components.append(idx)
    return components, labeled, n_comp


def _analyze_components(alpha_uv, u_2d, v_2d, threshold, threshold_type='relative', fail_mask=None):
    valid = np.isfinite(alpha_uv)
    if fail_mask is not None:
        valid = valid & ~fail_mask
    alpha_safe = np.where(valid, alpha_uv, 0.0)

    if threshold_type == 'relative':
        safe_max = float(alpha_safe.max()) if valid.any() else 0.0
        mask = valid & (alpha_safe >= threshold * safe_max)
    else:
        mask = valid & (alpha_safe >= threshold)

    components, labeled, n_comp = _connected_components_2d(mask)

    comp_metrics = []
    for ci, (rows, cols) in enumerate(components):
        area = len(rows)
        u_vals = u_2d[rows]
        v_vals = v_2d[cols]
        centroid_u = float(np.mean(u_vals))
        centroid_v = float(np.mean(v_vals))
        max_alpha = float(alpha_uv[rows, cols].max())
        width_u = float(u_vals.max() - u_vals.min())
        width_v = float(v_vals.max() - v_vals.min())

        touches_u_left = int(rows.min()) == 0
        touches_u_right = int(rows.max()) == len(u_2d) - 1
        touches_v_left = int(cols.min()) == 0
        touches_v_right = int(cols.max()) == len(v_2d) - 1
        touches_boundary = touches_u_left or touches_u_right or touches_v_left or touches_v_right

        if not touches_boundary and area > 1:
            comp_class = 'CONNECTED 2D BASIN'
        elif touches_boundary and width_u > 0.8 * (u_2d[-1] - u_2d[0]):
            comp_class = 'BROAD 2D RIDGE'
        elif touches_boundary:
            comp_class = 'BOUNDARY MANIFOLD'
        else:
            comp_class = 'CONNECTED 2D BASIN'

        comp_metrics.append({
            'component_id': ci,
            'area_cells': area,
            'centroid_u': centroid_u,
            'centroid_v': centroid_v,
            'max_alpha': max_alpha,
            'width_u': width_u,
            'width_v': width_v,
            'touches_boundary': touches_boundary,
            'comp_class': comp_class,
            'threshold': threshold,
            'threshold_type': threshold_type,
        })

    return comp_metrics, labeled, n_comp


def step4_2d_ratio_space_maps(all_results, u_grid):
    from joblib import Parallel, delayed
    print('\n' + '=' * 60)
    print('STEP 4: 2D ratio-space maps for 10 candidates from 4 buckets')
    print('=' * 60)

    results_B = all_results['model_B']

    localized = sorted(
        [r for r in results_B if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )
    broad = sorted(
        [r for r in results_B if r['morph_label'] == 'BROAD RESPONSE RIDGE'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )

    ring_with_chi = [r for r in results_B
                     if r['params'].get('topology') == 'ring'
                     and abs(r['params'].get('chi', 0.0)) > 1e-6
                     and r['morph_label'] in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']]
    chain_matches = [r for r in results_B
                     if r['params'].get('topology') == 'chain'
                     and r['morph_label'] in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE',
                                              'MULTI-PEAK STRUCTURE']]

    ring_by_amp = sorted(ring_with_chi, key=lambda r: -r['metrics']['peak_amplitude'])
    phase_dep = ring_by_amp[:2] if len(ring_by_amp) >= 2 else ring_by_amp

    contrast_pairs = []
    for rr in sorted(ring_with_chi, key=lambda r: -r['metrics']['peak_amplitude']):
        rp = rr['params']
        for cc in chain_matches:
            cp = cc['params']
            if (abs(rp['t'] - cp['t']) < 0.01 and
                abs(rp['eta'] - cp['eta']) < 0.01 and
                abs(rp['phi'] - cp['phi']) < 0.01 and
                abs(rp['pitch'] - cp['pitch']) < 0.01):
                already = any(rr['idx'] == pr['idx'] or cc['idx'] == pc['idx']
                              for pr, pc in contrast_pairs)
                if not already:
                    contrast_pairs.append((rr, cc))
                break
        if len(contrast_pairs) >= 2:
            break

    bucket_a = localized[:3]
    bucket_b = broad[:3]

    seen_ab = set(r['idx'] for r in bucket_a + bucket_b)
    phase_dep_unique = [r for r in ring_by_amp if r['idx'] not in seen_ab]
    bucket_c = phase_dep_unique[:2] if len(phase_dep_unique) >= 2 else phase_dep[:2]

    bucket_d_flat = []
    for rr, cc in contrast_pairs[:2]:
        bucket_d_flat.append(rr)
        bucket_d_flat.append(cc)

    candidates_2d = []
    seen = set()
    for bucket_name, bucket in [('top_localized', bucket_a),
                                ('top_broad', bucket_b),
                                ('phase_dep', bucket_c),
                                ('contrast', bucket_d_flat)]:
        for r in bucket:
            key = r['idx']
            if key not in seen:
                seen.add(key)
                candidates_2d.append((bucket_name, r))

    while len(candidates_2d) < 10 and localized:
        for r in localized:
            if r['idx'] not in seen:
                seen.add(r['idx'])
                candidates_2d.append(('extra_localized', r))
                break
        else:
            break

    candidates_2d = candidates_2d[:10]

    print(f'  Selected {len(candidates_2d)} candidates for 2D scans:')
    for i, (bname, r) in enumerate(candidates_2d):
        p = r['params']
        print(f'    [{i}] {bname}: {r["morph_label"]}  '
              f'{p.get("topology","?")} chi={np.degrees(p.get("chi",0)):.0f}deg  '
              f'amp={r["metrics"]["peak_amplitude"]:.4f}')

    uv_results = []

    for ci, (bname, r) in enumerate(candidates_2d):
        p = r['params']
        print(f'\n  [{ci}] Computing 2D alpha(u,v) for {bname}...')
        t0 = time.time()

        alpha_uv, closure_max, trace_max, alpha_masked, n_fail = _scan_model_B_2d(p, U_2D, V_2D, N_ORIENT)
        fail_mask_uv = ~np.isfinite(alpha_masked)

        peak_2d = float(np.nanmax(alpha_masked)) if np.any(np.isfinite(alpha_masked)) else 0.0
        if np.any(np.isfinite(alpha_masked)):
            safe_for_peak = np.where(np.isfinite(alpha_masked), alpha_masked, -np.inf)
            peak_loc = np.unravel_index(np.argmax(safe_for_peak), alpha_masked.shape)
        else:
            peak_loc = (0, 0)
        peak_u = float(U_2D[peak_loc[0]])
        peak_v = float(V_2D[peak_loc[1]])

        thresholds = [
            (0.5, 'relative'),
            (0.25, 'relative'),
            (1e-6, 'absolute'),
        ]
        all_comp_metrics = []
        for thresh, ttype in thresholds:
            comp_metrics, _, _ = _analyze_components(alpha_masked, U_2D, V_2D, thresh, ttype, fail_mask_uv)
            all_comp_metrics.extend(comp_metrics)

        dt = time.time() - t0
        n_total = len(U_2D) * len(V_2D)
        print(f'    Done in {dt:.1f}s. peak_2d={peak_2d:.4f} at (u={peak_u:.2f}, v={peak_v:.2f})  '
              f'closure_max={closure_max:.2e}  trace_max={trace_max:.2e}  '
              f'num_fail={n_fail}/{n_total}')
        for cm in all_comp_metrics:
            print(f'      thresh={cm["threshold"]:.4f} ({cm["threshold_type"]}): '
                  f'{cm["comp_class"]}  area={cm["area_cells"]}  '
                  f'centroid=({cm["centroid_u"]:.2f},{cm["centroid_v"]:.2f})')

        uv_results.append({
            'idx': r['idx'],
            'bucket': bname,
            'params': p,
            'morph_label': r['morph_label'],
            'alpha_uv': alpha_uv,
            'alpha_masked': alpha_masked,
            'peak_2d': peak_2d,
            'peak_u': peak_u,
            'peak_v': peak_v,
            'closure_max': closure_max,
            'trace_max': trace_max,
            'n_fail_points': n_fail,
            'component_metrics': all_comp_metrics,
        })

    return uv_results, candidates_2d, contrast_pairs


def step5_grid_refinement(uv_results):
    print('\n' + '=' * 60)
    print('STEP 5: Grid-refinement stability for top 2-3 2D candidates')
    print('=' * 60)

    top_uv = sorted(uv_results, key=lambda r: -r['peak_2d'])[:3]

    refinement_results = []
    for ci, uvr in enumerate(top_uv):
        p = uvr['params']
        print(f'\n  [{ci}] Refining {uvr["morph_label"]} idx={uvr["idx"]}...')
        t0 = time.time()

        alpha_fine, closure_fine, trace_fine, alpha_fine_masked, n_fail_fine = _scan_model_B_2d(p, U_2D_FINE, V_2D_FINE, N_ORIENT)
        fine_fail_mask = ~np.isfinite(alpha_fine_masked)

        peak_fine = float(np.nanmax(alpha_fine_masked)) if np.any(np.isfinite(alpha_fine_masked)) else 0.0
        if np.any(np.isfinite(alpha_fine_masked)):
            safe_fine = np.where(np.isfinite(alpha_fine_masked), alpha_fine_masked, -np.inf)
            peak_loc = np.unravel_index(np.argmax(safe_fine), alpha_fine_masked.shape)
        else:
            peak_loc = (0, 0)
        peak_u_fine = float(U_2D_FINE[peak_loc[0]])
        peak_v_fine = float(V_2D_FINE[peak_loc[1]])

        centroid_shift_u = abs(peak_u_fine - uvr['peak_u'])
        centroid_shift_v = abs(peak_v_fine - uvr['peak_v'])

        coarse_masked = uvr.get('alpha_masked', uvr['alpha_uv'])
        coarse_fail = ~np.isfinite(coarse_masked) if uvr.get('alpha_masked') is not None else None
        coarse_comps, _, _ = _analyze_components(coarse_masked, U_2D, V_2D, 0.5, 'relative', coarse_fail)
        fine_comps, _, _ = _analyze_components(alpha_fine_masked, U_2D_FINE, V_2D_FINE, 0.5, 'relative', fine_fail_mask)

        coarse_interior = any(c['comp_class'] == 'CONNECTED 2D BASIN' for c in coarse_comps)
        fine_interior = any(c['comp_class'] == 'CONNECTED 2D BASIN' for c in fine_comps)

        coarse_area = sum(c['area_cells'] for c in coarse_comps)
        fine_area = sum(c['area_cells'] for c in fine_comps)
        coarse_valid = int(np.sum(np.isfinite(coarse_masked)))
        fine_valid = int(np.sum(np.isfinite(alpha_fine_masked)))
        coarse_frac = coarse_area / coarse_valid if coarse_valid > 0 else 0.0
        fine_frac = fine_area / fine_valid if fine_valid > 0 else 0.0
        area_frac_change = abs(fine_frac - coarse_frac)

        dt = time.time() - t0
        print(f'    Done in {dt:.1f}s. peak_fine={peak_fine:.4f} at (u={peak_u_fine:.2f}, v={peak_v_fine:.2f})')
        print(f'    Centroid shift: du={centroid_shift_u:.3f} dv={centroid_shift_v:.3f}')
        print(f'    Interior component: coarse={coarse_interior} fine={fine_interior}')
        print(f'    Area stability: coarse_frac={coarse_frac:.4f} fine_frac={fine_frac:.4f} '
              f'delta={area_frac_change:.4f}  fine_fail={n_fail_fine}')

        refinement_results.append({
            'idx': uvr['idx'],
            'params': p,
            'morph_label': uvr['morph_label'],
            'coarse_peak': uvr['peak_2d'],
            'fine_peak': peak_fine,
            'coarse_u': uvr['peak_u'],
            'coarse_v': uvr['peak_v'],
            'fine_u': peak_u_fine,
            'fine_v': peak_v_fine,
            'centroid_shift_u': centroid_shift_u,
            'centroid_shift_v': centroid_shift_v,
            'coarse_interior': coarse_interior,
            'fine_interior': fine_interior,
            'coarse_area_frac': coarse_frac,
            'fine_area_frac': fine_frac,
            'area_frac_change': area_frac_change,
            'n_fail_fine': n_fail_fine,
            'alpha_fine': alpha_fine,
            'closure_fine': closure_fine,
        })

    return refinement_results


def step6_matched_controls(all_results, u_grid, uv_results):
    from .toy_3d_geometry import scan_model_B
    print('\n' + '=' * 60)
    print('STEP 6: Matched mechanistic controls')
    print('=' * 60)

    results_B = all_results['model_B']
    localized = sorted(
        [r for r in results_B if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )
    broad = sorted(
        [r for r in results_B if r['morph_label'] == 'BROAD RESPONSE RIDGE'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )
    top_candidates = localized[:3] + broad[:2]
    if not top_candidates and not localized and not broad:
        all_interesting = sorted(
            [r for r in results_B
             if r['morph_label'] in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']],
            key=lambda r: -r['metrics']['peak_amplitude']
        )[:5]
        top_candidates = all_interesting

    if not top_candidates:
        print('  No qualifying candidates for controls.')
        return []

    print(f'  Selected {len(top_candidates)} candidates: '
          f'{sum(1 for c in top_candidates if c["morph_label"]=="LOCALIZED INTERIOR PEAK")} localized, '
          f'{sum(1 for c in top_candidates if c["morph_label"]=="BROAD RESPONSE RIDGE")} broad')

    control_results = []

    for ci, cand in enumerate(top_candidates):
        p = cand['params']
        chi_val = p.get('chi', 0.0)
        chi_deg = np.degrees(chi_val)
        print(f'\n  Candidate {ci+1}: {cand["morph_label"]}  '
              f'{p.get("topology","?")} chi={chi_deg:.0f}deg  '
              f'amp={cand["metrics"]["peak_amplitude"]:.4f}')

        controls = {}

        if abs(chi_val) > 1e-6 and p.get('topology') == 'ring':
            p_pos = dict(p); p_pos['chi'] = +abs(chi_val)
            res_pos = scan_model_B(p_pos, u_grid, N_ORIENT)
            label_pos, basin_pos = classify_morphology(
                u_grid, res_pos['alpha'], res_pos['closure_max_err'], res_pos.get('trace_max_err', 0.0))
            controls['chi_positive'] = {
                'params': p_pos, 'label': label_pos, 'basin': basin_pos,
                'alpha': res_pos['alpha'], 'closure': res_pos['closure_max_err'],
                'trace': res_pos.get('trace_max_err', 0.0),
            }

            p_neg = dict(p); p_neg['chi'] = -abs(chi_val)
            res_neg = scan_model_B(p_neg, u_grid, N_ORIENT)
            label_neg, basin_neg = classify_morphology(
                u_grid, res_neg['alpha'], res_neg['closure_max_err'], res_neg.get('trace_max_err', 0.0))
            controls['chi_negative'] = {
                'params': p_neg, 'label': label_neg, 'basin': basin_neg,
                'alpha': res_neg['alpha'], 'closure': res_neg['closure_max_err'],
                'trace': res_neg.get('trace_max_err', 0.0),
            }

            p_zero = dict(p); p_zero['chi'] = 0.0
            res_zero = scan_model_B(p_zero, u_grid, N_ORIENT)
            label_zero, basin_zero = classify_morphology(
                u_grid, res_zero['alpha'], res_zero['closure_max_err'], res_zero.get('trace_max_err', 0.0))
            controls['chi_zero'] = {
                'params': p_zero, 'label': label_zero, 'basin': basin_zero,
                'alpha': res_zero['alpha'], 'closure': res_zero['closure_max_err'],
                'trace': res_zero.get('trace_max_err', 0.0),
            }

        p_chain = dict(p); p_chain['topology'] = 'chain'; p_chain['chi'] = 0.0
        res_chain = scan_model_B(p_chain, u_grid, N_ORIENT)
        label_chain, basin_chain = classify_morphology(
            u_grid, res_chain['alpha'], res_chain['closure_max_err'], res_chain.get('trace_max_err', 0.0))
        controls['chain_match'] = {
            'params': p_chain, 'label': label_chain, 'basin': basin_chain,
            'alpha': res_chain['alpha'], 'closure': res_chain['closure_max_err'],
            'trace': res_chain.get('trace_max_err', 0.0),
        }

        p_eta0 = dict(p); p_eta0['eta'] = 0.0
        res_eta0 = scan_model_B(p_eta0, u_grid, N_ORIENT)
        label_eta0, basin_eta0 = classify_morphology(
            u_grid, res_eta0['alpha'], res_eta0['closure_max_err'], res_eta0.get('trace_max_err', 0.0))
        controls['eta_zero'] = {
            'params': p_eta0, 'label': label_eta0, 'basin': basin_eta0,
            'alpha': res_eta0['alpha'], 'closure': res_eta0['closure_max_err'],
            'trace': res_eta0.get('trace_max_err', 0.0),
        }

        p_t0 = dict(p); p_t0['t'] = 0.001
        res_t0 = scan_model_B(p_t0, u_grid, N_ORIENT)
        label_t0, basin_t0 = classify_morphology(
            u_grid, res_t0['alpha'], res_t0['closure_max_err'], res_t0.get('trace_max_err', 0.0))
        controls['t_zero'] = {
            'params': p_t0, 'label': label_t0, 'basin': basin_t0,
            'alpha': res_t0['alpha'], 'closure': res_t0['closure_max_err'],
            'trace': res_t0.get('trace_max_err', 0.0),
        }

        for ctrl_name, ctrl_data in controls.items():
            b = ctrl_data['basin']
            print(f'    {ctrl_name:16s}: {ctrl_data["label"]:28s}  '
                  f'u*={b["u_star"]:+.2f}  FWHM={b["fwhm"]:.2f}  '
                  f'amp={b["peak_amplitude"]:.4f}  closure={ctrl_data["closure"]:.2e}  '
                  f'trace={ctrl_data["trace"]:.2e}')

        uv_ctrl = None
        for uvr in uv_results:
            if uvr['idx'] == cand['idx']:
                uv_ctrl = uvr
                break

        cand_area_50 = 0
        if uv_ctrl and uv_ctrl.get('component_metrics'):
            rel50 = [cm for cm in uv_ctrl['component_metrics']
                     if cm.get('threshold_type') == 'relative' and abs(cm.get('threshold', 0) - 0.5) < 0.01]
            cand_area_50 = sum(cm['area_cells'] for cm in rel50)

        for ctrl_name, ctrl_data in controls.items():
            ctrl_p = ctrl_data['params']
            if ctrl_data['label'] != 'NO RESPONSE' and ctrl_data['label'] != 'NUMERICAL FAILURE':
                U_2D_CTRL = np.linspace(-4.0, 4.0, 41)
                V_2D_CTRL = np.linspace(-2.0, 2.0, 21)
                alpha_ctrl, cl_ctrl, tr_ctrl, alpha_ctrl_masked, n_fail_ctrl = _scan_model_B_2d(ctrl_p, U_2D_CTRL, V_2D_CTRL, N_ORIENT)
                ctrl_fail = ~np.isfinite(alpha_ctrl_masked)
                comps_ctrl, _, _ = _analyze_components(alpha_ctrl_masked, U_2D_CTRL, V_2D_CTRL, 0.5, 'relative', ctrl_fail)
                ctrl_area_50 = sum(cm['area_cells'] for cm in comps_ctrl)
                ctrl_data['n_fail_2d'] = n_fail_ctrl
                ctrl_data['area_2d_50pct'] = ctrl_area_50
                ctrl_data['area_delta_vs_cand'] = ctrl_area_50 - cand_area_50
            else:
                ctrl_data['area_2d_50pct'] = 0
                ctrl_data['area_delta_vs_cand'] = -cand_area_50
                ctrl_data['n_fail_2d'] = 0

        control_results.append({
            'candidate_idx': ci,
            'candidate_params': p,
            'candidate_label': cand['morph_label'],
            'candidate_amp': cand['metrics']['peak_amplitude'],
            'candidate_area_2d_50pct': cand_area_50,
            'controls': controls,
            'uv_data': uv_ctrl,
        })

    return control_results


def step7_orientation_maps(all_results, u_grid, uv_results=None):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts
    print('\n' + '=' * 60)
    print('STEP 7: Orientation maps for top-5 candidates')
    print('=' * 60)

    results_B = all_results['model_B']
    localized = sorted(
        [r for r in results_B if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )
    broad = sorted(
        [r for r in results_B if r['morph_label'] == 'BROAD RESPONSE RIDGE'],
        key=lambda r: -r['metrics']['peak_amplitude']
    )
    top5 = localized[:3] + broad[:2]
    if not top5:
        top5 = sorted(
            [r for r in results_B
             if r['morph_label'] in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']],
            key=lambda r: -r['metrics']['peak_amplitude']
        )[:5]

    if not top5:
        print('  No qualifying candidates for orientation maps.')
        return []

    uv_by_idx = {}
    if uv_results:
        for uvr in uv_results:
            uv_by_idx[uvr['idx']] = uvr

    pts = fibonacci_sphere_pts(N_ORIENT)

    orient_results = []
    for ci, cand in enumerate(top5):
        p = cand['params']
        u_star = cand['metrics']['u_star']
        chi_deg = np.degrees(p.get('chi', 0.0))

        u_test_points = {}
        u_test_points['u_star'] = u_star if not np.isnan(u_star) else 0.0
        u_test_points['u_low'] = float(u_grid[5])
        u_test_points['u_high'] = float(u_grid[-6])

        uvr_match = uv_by_idx.get(cand['idx'])
        if uvr_match and uvr_match.get('component_metrics'):
            interior_comps = [cm for cm in uvr_match['component_metrics']
                              if cm.get('comp_class') == 'CONNECTED 2D BASIN'
                              and cm.get('threshold_type') == 'relative'
                              and cm.get('threshold', 0) >= 0.25]
            if interior_comps:
                best = max(interior_comps, key=lambda c: c['max_alpha'])
                u_test_points['basin_centroid'] = best['centroid_u']

        print(f'\n  Candidate {ci+1}: {cand["morph_label"]}  '
              f'{p.get("topology","?")} chi={chi_deg:.0f}deg')

        orient_data = {}
        for u_label, u_val in u_test_points.items():
            r_ratio = 10.0 ** u_val
            k1 = np.sqrt(r_ratio)
            k2 = 1.0 / np.sqrt(r_ratio)

            y1_vals = np.zeros(N_ORIENT)
            closure_max_orient = 0.0
            trace_max_orient = 0.0
            for oi, nvec in enumerate(pts):
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, p['t'], p['eta'], p['phi'], p['pitch'],
                    p.get('chi', 0.0), p.get('topology', 'chain'),
                    k1, k2, closure_tol=1e-10, halt_on_violation=False,
                )
                y1_vals[oi] = Y1
                closure_max_orient = max(closure_max_orient, cerr)
                trace_max_orient = max(trace_max_orient, terr)

            orient_data[u_label] = {
                'u_val': u_val,
                'y1_vals': y1_vals,
                'y1_max': float(y1_vals.max()),
                'y1_min': float(y1_vals.min()),
                'y1_range': float(y1_vals.max() - y1_vals.min()),
                'max_orient_idx': int(np.argmax(y1_vals)),
                'min_orient_idx': int(np.argmin(y1_vals)),
                'closure_max': closure_max_orient,
                'trace_max': trace_max_orient,
            }

            max_n = pts[orient_data[u_label]['max_orient_idx']]
            min_n = pts[orient_data[u_label]['min_orient_idx']]
            print(f'    {u_label:8s} (u={u_val:+.2f}): '
                  f'Y1 range={orient_data[u_label]["y1_range"]:.4f}  '
                  f'max@n=({max_n[0]:.2f},{max_n[1]:.2f},{max_n[2]:.2f})  '
                  f'min@n=({min_n[0]:.2f},{min_n[1]:.2f},{min_n[2]:.2f})')

        if abs(p.get('chi', 0.0)) > 1e-6 and p.get('topology') == 'ring':
            p_neg = dict(p)
            p_neg['chi'] = -abs(p['chi'])
            u_val = u_test_points['u_star']
            r_ratio = 10.0 ** u_val
            k1 = np.sqrt(r_ratio)
            k2 = 1.0 / np.sqrt(r_ratio)

            y1_neg = np.zeros(N_ORIENT)
            closure_max_neg = 0.0
            trace_max_neg = 0.0
            for oi, nvec in enumerate(pts):
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, p['t'], p['eta'], p['phi'], p['pitch'],
                    p_neg['chi'], 'ring', k1, k2,
                    closure_tol=1e-10, halt_on_violation=False,
                )
                y1_neg[oi] = Y1
                closure_max_neg = max(closure_max_neg, cerr)
                trace_max_neg = max(trace_max_neg, terr)

            orient_data['chi_neg_ustar'] = {
                'u_val': u_val,
                'y1_vals': y1_neg,
                'y1_max': float(y1_neg.max()),
                'y1_min': float(y1_neg.min()),
                'y1_range': float(y1_neg.max() - y1_neg.min()),
                'max_orient_idx': int(np.argmax(y1_neg)),
                'min_orient_idx': int(np.argmin(y1_neg)),
                'closure_max': closure_max_neg,
                'trace_max': trace_max_neg,
            }
            print(f'    chi_neg  (u={u_val:+.2f}): '
                  f'Y1 range={orient_data["chi_neg_ustar"]["y1_range"]:.4f}  '
                  f'(handedness check)')

        orient_results.append({
            'candidate_idx': ci,
            'params': p,
            'morph_label': cand['morph_label'],
            'orient_data': orient_data,
        })

    return orient_results


def step8_ensemble(all_results, u_grid, uv_results=None):
    from .toy_3d_geometry import run_ensemble_B
    print('\n' + '=' * 60)
    print('STEP 8: Ensemble morphology distribution')
    print('=' * 60)

    results_B = all_results['model_B']

    uv_connected_idxs = set()
    if uv_results:
        for uvr in uv_results:
            if any(cm.get('comp_class') == 'CONNECTED 2D BASIN'
                   for cm in uvr.get('component_metrics', [])):
                uv_connected_idxs.add(uvr['idx'])

    topo_dep_idxs = set()
    ring_chi_labels = set()
    chain_labels = set()
    for r in results_B:
        if r['params'].get('topology') == 'ring' and abs(r['params'].get('chi', 0.0)) > 1e-6:
            ring_chi_labels.add(r['morph_label'])
        elif r['params'].get('topology') == 'chain':
            chain_labels.add(r['morph_label'])
    ring_exclusive = ring_chi_labels - chain_labels
    for r in results_B:
        if (r['params'].get('topology') == 'ring' and abs(r['params'].get('chi', 0.0)) > 1e-6
                and r['morph_label'] in ring_exclusive
                and r['morph_label'] == 'BROAD RESPONSE RIDGE'):
            topo_dep_idxs.add(r['idx'])

    qualifying = []
    seen_q = set()
    for r in results_B:
        if r['idx'] in seen_q:
            continue
        qualifies = False
        if r['morph_label'] == 'LOCALIZED INTERIOR PEAK':
            qualifies = True
        elif r['idx'] in uv_connected_idxs:
            qualifies = True
        elif r['morph_label'] == 'BROAD RESPONSE RIDGE' and r['idx'] in topo_dep_idxs:
            qualifies = True
        if qualifies:
            qualifying.append(r)
            seen_q.add(r['idx'])

    qualifying = sorted(qualifying, key=lambda r: -r['metrics']['peak_amplitude'])[:5]

    if not qualifying:
        qualifying = sorted(
            [r for r in results_B
             if r['morph_label'] in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']],
            key=lambda r: -r['metrics']['peak_amplitude']
        )[:3]

    if not qualifying:
        print('  No qualifying candidates for ensemble.')
        return []

    print(f'  Qualifying candidates: {len(qualifying)} '
          f'(localized={sum(1 for r in qualifying if r["morph_label"]=="LOCALIZED INTERIOR PEAK")}, '
          f'connected_2d={len(uv_connected_idxs)}, topo_dep_broad={len(topo_dep_idxs)})')

    N_VALS = [64, 128, 256]
    SIGMA_VALS = [0.10, 0.15]
    ensemble_data = []

    for ci, cand in enumerate(qualifying):
        p = cand['params']
        chi_deg = np.degrees(p.get('chi', 0.0))
        print(f'\n  Candidate {ci+1}: {cand["morph_label"]}  '
              f'{p.get("topology","?")} chi={chi_deg:.0f}deg')

        for sigma in SIGMA_VALS:
            for N in N_VALS:
                ens = run_ensemble_B(
                    p, u_grid, n_orientations=N_ORIENT,
                    N=N, sigma=sigma, n_jobs=N_WORKERS, seed=RANDOM_SEED + 20,
                )

                morph_labels_ens = []
                for j in range(N):
                    ens_closure = float(ens.get('closure_all', [0.0] * N)[j]) if 'closure_all' in ens else 0.0
                    ens_trace = float(ens.get('trace_all', [0.0] * N)[j]) if 'trace_all' in ens else 0.0
                    ml, _ = classify_morphology(u_grid, ens['alpha_all'][j], ens_closure, ens_trace)
                    morph_labels_ens.append(ml)

                fracs = {}
                for cat in STRICT_CATEGORIES:
                    cnt = sum(1 for ml in morph_labels_ens if ml == cat)
                    fracs[cat] = float(cnt) / N

                basins_ens = ens['basins']
                u_stars_ens = [b['u_star'] for b in basins_ens]
                fwhms_ens = [b['fwhm'] for b in basins_ens]
                amps_ens = [b['peak_amplitude'] for b in basins_ens]

                valid_u = [u for u in u_stars_ens if not np.isnan(u)]
                mean_u = float(np.mean(valid_u)) if valid_u else float('nan')
                mean_fwhm = float(np.mean(fwhms_ens))
                mean_amp = float(np.mean(amps_ens))

                frac_loc = fracs.get('LOCALIZED INTERIOR PEAK', 0.0)
                ci_lo, ci_hi = wilson_ci_95(frac_loc, N)

                print(f'    sigma={sigma}  N={N:3d}: '
                      f'localized={frac_loc:.3f} [{ci_lo:.3f}-{ci_hi:.3f}]  '
                      f'broad={fracs.get("BROAD RESPONSE RIDGE", 0.0):.3f}  '
                      f'multi={fracs.get("MULTI-PEAK STRUCTURE", 0.0):.3f}')

                ensemble_data.append({
                    'candidate_idx': ci,
                    'params': p,
                    'base_morph_label': cand['morph_label'],
                    'sigma': sigma, 'N': N,
                    'fracs': fracs,
                    'frac_localized': frac_loc,
                    'ci_lo': ci_lo, 'ci_hi': ci_hi,
                    'mean_u_star': mean_u,
                    'mean_fwhm': mean_fwhm,
                    'mean_peak_amp': mean_amp,
                })

    return ensemble_data


def step10_figures(all_results, topo_summary, uv_results, orient_results,
                   toy_1d_data, u_grid, refinement_results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    print('\n' + '=' * 60)
    print('STEP 10: Generate atlas figures')
    print('=' * 60)

    results_A = all_results['model_A']
    results_B = all_results['model_B']

    fig1, axes1 = plt.subplots(2, 3, figsize=(20, 12))

    ax = axes1[0, 0]
    cats_A = Counter(r['morph_label'] for r in results_A)
    cats_B = Counter(r['morph_label'] for r in results_B)
    cat_names = [c for c in STRICT_CATEGORIES if c in cats_A or c in cats_B]
    x = np.arange(len(cat_names))
    w = 0.35
    vals_A = [cats_A.get(c, 0) for c in cat_names]
    vals_B = [cats_B.get(c, 0) for c in cat_names]
    colors_A = [LABEL_COLORS.get(c, 'gray') for c in cat_names]
    colors_B = [LABEL_COLORS.get(c, 'gray') for c in cat_names]
    bars_A = ax.bar(x - w/2, vals_A, w, color=colors_A, alpha=0.6, label='Model A')
    bars_B = ax.bar(x + w/2, vals_B, w, color=colors_B, alpha=0.9, label='Model B')
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace(' ', '\n') for c in cat_names], fontsize=6, rotation=0)
    ax.set_ylabel('Count')
    ax.set_title('Morphology classification counts', fontsize=10)
    ax.legend(fontsize=8)

    ax = axes1[0, 1]
    amps_A = [r['metrics']['peak_amplitude'] for r in results_A]
    amps_B = [r['metrics']['peak_amplitude'] for r in results_B]
    fwhms_A = [r['metrics']['fwhm'] for r in results_A]
    fwhms_B = [r['metrics']['fwhm'] for r in results_B]
    colors_pts_B = [LABEL_COLORS.get(r['morph_label'], 'gray') for r in results_B]
    ax.scatter(fwhms_A, amps_A, s=12, alpha=0.4, c='gray', marker='x', label='Model A')
    ax.scatter(fwhms_B, amps_B, s=15, alpha=0.6, c=colors_pts_B, marker='o')
    ax.set_xlabel('FWHM (decades)', fontsize=8)
    ax.set_ylabel('Peak alpha', fontsize=8)
    ax.set_title('FWHM vs Peak amplitude', fontsize=10)
    handles = [Patch(color=LABEL_COLORS[c], label=c[:20]) for c in STRICT_CATEGORIES
               if c in cats_B and cats_B[c] > 0]
    ax.legend(handles=handles, fontsize=5, loc='upper right')

    ax = axes1[0, 2]
    u_stars_B = [r['metrics']['u_star'] for r in results_B]
    valid_mask_B = [not np.isnan(u) for u in u_stars_B]
    u_valid = [u for u, v in zip(u_stars_B, valid_mask_B) if v]
    amp_valid = [a for a, v in zip(amps_B, valid_mask_B) if v]
    color_valid = [c for c, v in zip(colors_pts_B, valid_mask_B) if v]
    ax.scatter(u_valid, amp_valid, s=15, alpha=0.6, c=color_valid, marker='o')
    ax.set_xlabel('u* (peak position)', fontsize=8)
    ax.set_ylabel('Peak alpha', fontsize=8)
    ax.set_title('u* vs Peak amplitude (Model B)', fontsize=10)
    margin = BOUNDARY_MARGIN_FRAC * (u_grid[-1] - u_grid[0])
    ax.axvspan(u_grid[0], u_grid[0] + margin, color='lightgray', alpha=0.3)
    ax.axvspan(u_grid[-1] - margin, u_grid[-1], color='lightgray', alpha=0.3)

    ax = axes1[1, 0]
    for cat in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']:
        subset = [r for r in results_B if r['morph_label'] == cat]
        if not subset:
            continue
        subset = sorted(subset, key=lambda r: -r['metrics']['peak_amplitude'])[:5]
        for r in subset:
            ax.plot(u_grid, r['alpha'], '-', color=LABEL_COLORS[cat],
                    lw=0.8, alpha=0.7)
    ax.set_xlabel('u = log10(k1/k2)', fontsize=8)
    ax.set_ylabel('alpha(u)', fontsize=8)
    ax.set_title('Top localized + broad curves', fontsize=10)
    ax.axvspan(u_grid[0], u_grid[0] + margin, color='lightgray', alpha=0.3)
    ax.axvspan(u_grid[-1] - margin, u_grid[-1], color='lightgray', alpha=0.3)

    ax = axes1[1, 1]
    if toy_1d_data:
        ax.plot(toy_1d_data['u_1d'], toy_1d_data['alpha_1d'], 'k-', lw=1.5, label='1D toy')
    best_B = sorted(results_B, key=lambda r: -r['metrics']['peak_amplitude'])
    if best_B:
        ax.plot(u_grid, best_B[0]['alpha'], '-', color=LABEL_COLORS.get(best_B[0]['morph_label'], 'green'),
                lw=1.5, label=f'Best Model B')
    ax.set_xlabel('u', fontsize=8)
    ax.set_ylabel('alpha(u)', fontsize=8)
    ax.set_title('1D toy vs best Model B', fontsize=10)
    ax.legend(fontsize=7)

    ax = axes1[1, 2]
    if toy_1d_data and toy_1d_data.get('alpha_uv') is not None:
        im = ax.imshow(toy_1d_data['alpha_uv'].T, origin='lower', aspect='auto',
                       extent=[toy_1d_data['u_2d'][0], toy_1d_data['u_2d'][-1],
                               toy_1d_data['v_2d'][0], toy_1d_data['v_2d'][-1]],
                       cmap='viridis')
        plt.colorbar(im, ax=ax, label='alpha', shrink=0.8)
        ax.set_xlabel('u = log10(kS/kT)', fontsize=8)
        ax.set_ylabel('v = log10(k0)', fontsize=8)
        ax.set_title('1D toy 2D scan alpha(u,v)', fontsize=10)
        ax.plot(toy_1d_data['peak_u'], toy_1d_data['peak_v'], 'r*', ms=10)
    else:
        ax.text(0.5, 0.5, 'No 2D toy data', transform=ax.transAxes, ha='center')

    plt.suptitle('Morphology Atlas Summary — 378 Candidates', fontsize=13, fontweight='bold')
    plt.tight_layout()
    p1 = f'{FIGURES_DIR}/morphology_atlas_summary.png'
    plt.savefig(p1, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p1}')

    fig2, axes2 = plt.subplots(1, 3, figsize=(20, 6))

    gc = topo_summary['group_counts']
    ax = axes2[0]
    group_keys = sorted(gc.keys())
    cat_subset = ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE',
                  'MULTI-PEAK STRUCTURE', 'BOUNDARY SHELF', 'MONOTONIC SATURATION']
    data_matrix = np.zeros((len(group_keys), len(cat_subset)))
    for gi, gk in enumerate(group_keys):
        for ci_cat, cat in enumerate(cat_subset):
            data_matrix[gi, ci_cat] = gc[gk].get(cat, 0)
    im = ax.imshow(data_matrix.T, aspect='auto', cmap='YlOrRd', origin='lower')
    ax.set_yticks(range(len(cat_subset)))
    ax.set_yticklabels([c[:15] for c in cat_subset], fontsize=7)
    ax.set_xticks(range(len(group_keys)))
    ax.set_xticklabels([f'{k[0][:3]}\nchi={k[1]}' for k in group_keys], fontsize=6, rotation=0)
    plt.colorbar(im, ax=ax, label='Count', shrink=0.8)
    ax.set_title('Morphology by topology/chi', fontsize=10)

    ax = axes2[1]
    ring_chi_groups = [(k, v) for k, v in gc.items() if k[0] == 'ring']
    chain_groups = [(k, v) for k, v in gc.items() if k[0] == 'chain']

    ring_loc_by_chi = {}
    for k, v in ring_chi_groups:
        chi_val = k[1]
        ring_loc_by_chi[chi_val] = v.get('LOCALIZED INTERIOR PEAK', 0)

    if ring_loc_by_chi:
        chi_labels = sorted(ring_loc_by_chi.keys(), key=lambda x: float(x))
        chi_vals_plot = [ring_loc_by_chi[c] for c in chi_labels]
        ax.bar(range(len(chi_labels)), chi_vals_plot,
               color=['gray' if c == '0' else '#2ca02c' for c in chi_labels])
        ax.set_xticks(range(len(chi_labels)))
        ax.set_xticklabels([f'chi={c}deg' for c in chi_labels], fontsize=7)
    ax.set_ylabel('Localized count')
    ax.set_title('Ring: localized peaks by chi', fontsize=10)

    chain_loc = sum(v.get('LOCALIZED INTERIOR PEAK', 0) for _, v in chain_groups)
    ring_loc = sum(v.get('LOCALIZED INTERIOR PEAK', 0) for _, v in ring_chi_groups)
    ax = axes2[2]
    ax.bar(['Chain', 'Ring'], [chain_loc, ring_loc],
           color=['steelblue', '#2ca02c'])
    ax.set_ylabel('Localized count')
    ax.set_title('Chain vs Ring: localized peaks', fontsize=10)

    plt.suptitle('Topology/Phase Summary — Model B', fontsize=13, fontweight='bold')
    plt.tight_layout()
    p2 = f'{FIGURES_DIR}/topology_phase_summary.png'
    plt.savefig(p2, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p2}')

    n_uv = min(len(uv_results), 10)
    if n_uv > 0:
        n_cols = min(n_uv, 5)
        n_rows = (n_uv + n_cols - 1) // n_cols
        fig3, axes3 = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 4.5 * n_rows))
        if n_rows == 1 and n_cols == 1:
            axes3 = np.array([[axes3]])
        elif n_rows == 1:
            axes3 = axes3.reshape(1, -1)
        elif n_cols == 1:
            axes3 = axes3.reshape(-1, 1)

        for ci_uv, uvr in enumerate(uv_results[:n_uv]):
            row = ci_uv // n_cols
            col = ci_uv % n_cols
            ax = axes3[row, col]
            plot_alpha = uvr.get('alpha_masked', uvr['alpha_uv'])
            im = ax.imshow(plot_alpha.T, origin='lower', aspect='auto',
                           extent=[U_2D[0], U_2D[-1], V_2D[0], V_2D[-1]],
                           cmap='inferno')
            ax.plot(uvr['peak_u'], uvr['peak_v'], 'c*', ms=8)

            comp_50 = [cm for cm in uvr['component_metrics']
                       if cm['threshold'] == 0.5 and cm['threshold_type'] == 'relative']
            for cm in comp_50:
                ax.plot(cm['centroid_u'], cm['centroid_v'], 'wo', ms=5, mew=1)

            p = uvr['params']
            chi_d = np.degrees(p.get('chi', 0.0))
            ax.set_title(f'[{ci_uv}] {uvr["bucket"]}\n'
                         f'{uvr["morph_label"][:15]} '
                         f'{p.get("topology","?")[:3]} chi={chi_d:.0f}\n'
                         f'peak={uvr["peak_2d"]:.4f}',
                         fontsize=7)
            ax.set_xlabel('u', fontsize=7)
            ax.set_ylabel('v=log10(k0/t)', fontsize=7)
            ax.tick_params(labelsize=6)

        for ci_uv in range(n_uv, n_rows * n_cols):
            row = ci_uv // n_cols
            col = ci_uv % n_cols
            axes3[row, col].set_visible(False)

        plt.suptitle('2D Ratio-Space Heatmaps: alpha(u,v)', fontsize=12, fontweight='bold')
        plt.tight_layout()
        p3 = f'{FIGURES_DIR}/alpha_uv_heatmaps_top_candidates.png'
        plt.savefig(p3, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'  Saved: {p3}')

    n_orient_fig = min(len(orient_results), 5)
    if n_orient_fig > 0:
        from .orientation_grid import fibonacci_angles
        theta_grid, phi_grid = fibonacci_angles(N_ORIENT)

        fig4, axes4 = plt.subplots(n_orient_fig, 3, figsize=(18, 4 * n_orient_fig))
        if n_orient_fig == 1:
            axes4 = axes4.reshape(1, -1)

        for ci_or, ort in enumerate(orient_results[:n_orient_fig]):
            u_labels_to_plot = ['u_star', 'u_low', 'u_high']
            for col, u_label in enumerate(u_labels_to_plot):
                ax = axes4[ci_or, col]
                if u_label not in ort['orient_data']:
                    ax.text(0.5, 0.5, 'N/A', transform=ax.transAxes, ha='center')
                    continue
                od = ort['orient_data'][u_label]
                y1_vals = od['y1_vals']

                sc = ax.scatter(
                    np.degrees(phi_grid), np.degrees(theta_grid),
                    c=y1_vals, s=15, cmap='coolwarm', alpha=0.8,
                    vmin=y1_vals.min(), vmax=y1_vals.max(),
                )
                plt.colorbar(sc, ax=ax, label='Y1', shrink=0.7)
                ax.set_xlabel('phi (deg)', fontsize=7)
                ax.set_ylabel('theta (deg)', fontsize=7)
                p = ort['params']
                chi_d = np.degrees(p.get('chi', 0.0))
                ax.set_title(f'Cand {ci_or+1} {u_label} (u={od["u_val"]:+.2f})\n'
                             f'{p.get("topology","?")[:3]} chi={chi_d:.0f}  '
                             f'range={od["y1_range"]:.4f}',
                             fontsize=7)
                ax.tick_params(labelsize=6)

        plt.suptitle('Orientation Maps: Y1 by (theta, phi)', fontsize=12, fontweight='bold')
        plt.tight_layout()
        p4 = f'{FIGURES_DIR}/orientation_maps_top_candidates.png'
        plt.savefig(p4, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'  Saved: {p4}')


def step11_save_outputs(all_results, toy_1d_data, topo_summary, uv_results,
                        refinement_results, control_results, orient_results,
                        ensemble_data, u_grid):
    print('\n' + '=' * 60)
    print('STEP 11: Save outputs (NPZ + CSVs)')
    print('=' * 60)

    results_A = all_results['model_A']
    results_B = all_results['model_B']

    rows_all = []
    for model_key, results in [('A', results_A), ('B', results_B)]:
        for r in results:
            p = r['params']
            m = r['metrics']
            row = {
                'model': model_key,
                'idx': r['idx'],
                'old_label': r['old_label'],
                'morph_label': r['morph_label'],
                'u_star': m['u_star'],
                'fwhm': m['fwhm'],
                'peak_amplitude': m['peak_amplitude'],
                'area': m['area'],
                'left_crossing': m['left_crossing'],
                'right_crossing': m['right_crossing'],
                'n_sign_changes': m['n_sign_changes'],
                'n_local_maxima': m['n_local_maxima'],
                'boundary_dist_frac': m['boundary_dist_frac'],
                'monotonicity_score': m['monotonicity_score'],
                'peak_to_left_ratio': m['peak_to_left_ratio'],
                'peak_to_right_ratio': m['peak_to_right_ratio'],
                'edge_asymmetry': m['edge_asymmetry'],
                'curvature_at_peak': m['curvature_at_peak'],
                'closure_err': m['closure_err'],
                'trace_err': m.get('trace_err', 0.0),
            }
            if model_key == 'B':
                row['topology'] = p.get('topology', '')
                row['t'] = p.get('t', '')
                row['eta'] = p.get('eta', '')
                row['phi_rad'] = p.get('phi', '')
                row['pitch'] = p.get('pitch', '')
                row['chi_rad'] = p.get('chi', '')
            else:
                row['Delta0'] = p.get('Delta0', '')
                row['gx0'] = p.get('gx0', '')
                row['gy0'] = p.get('gy0', '')
                row['dz'] = p.get('dz', '')
                row['ax'] = p.get('ax', '')
                row['ay'] = p.get('ay', '')
            rows_all.append(row)

    path1 = f'{RESULTS_DIR}/morphology_all_curves.csv'
    if rows_all:
        all_keys = sorted(set().union(*(r.keys() for r in rows_all)))
        with open(path1, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=all_keys)
            w.writeheader()
            w.writerows(rows_all)
        print(f'  Saved: {path1} ({len(rows_all)} rows)')

    rows_topo = []
    gc = topo_summary['group_counts']
    for key in sorted(gc.keys()):
        topo, chi_bin = key
        cats = gc[key]
        total = sum(cats.values())
        row = {'topology': topo, 'chi_deg': chi_bin, 'total': total}
        for cat in STRICT_CATEGORIES:
            row[cat.lower().replace(' ', '_')] = cats.get(cat, 0)
        rows_topo.append(row)

    pg = topo_summary.get('param_groups', {})
    for key in sorted(pg.keys()):
        topo, chi_bin, t_str, eta_str, phi_str, pitch_str = key
        members = pg[key]
        cats = Counter(r['morph_label'] for r in members)
        total = sum(cats.values())
        row = {'topology': topo, 'chi_deg': chi_bin,
               't': t_str, 'eta': eta_str, 'phi_deg': phi_str, 'pitch': pitch_str,
               'total': total}
        for cat in STRICT_CATEGORIES:
            row[cat.lower().replace(' ', '_')] = cats.get(cat, 0)
        rows_topo.append(row)

    path2 = f'{RESULTS_DIR}/topology_phase_counts.csv'
    if rows_topo:
        all_keys = sorted(set().union(*(r.keys() for r in rows_topo)))
        with open(path2, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=all_keys, restval='')
            w.writeheader()
            w.writerows(rows_topo)
        print(f'  Saved: {path2}')

    rows_uv = []
    for uvr in uv_results:
        for cm in uvr['component_metrics']:
            p = uvr['params']
            rows_uv.append({
                'candidate_idx': uvr['idx'],
                'bucket': uvr['bucket'],
                'morph_label': uvr['morph_label'],
                'topology': p.get('topology', ''),
                'chi_deg': np.degrees(p.get('chi', 0.0)),
                'peak_2d': uvr['peak_2d'],
                'peak_u': uvr['peak_u'],
                'peak_v': uvr['peak_v'],
                'threshold': cm['threshold'],
                'threshold_type': cm['threshold_type'],
                'comp_class': cm['comp_class'],
                'area_cells': cm['area_cells'],
                'centroid_u': cm['centroid_u'],
                'centroid_v': cm['centroid_v'],
                'max_alpha': cm['max_alpha'],
                'width_u': cm['width_u'],
                'width_v': cm['width_v'],
                'touches_boundary': cm['touches_boundary'],
                'closure_max': uvr['closure_max'],
                'trace_max': uvr.get('trace_max', 0.0),
                'n_fail_points': uvr.get('n_fail_points', 0),
            })
    path3 = f'{RESULTS_DIR}/uv_component_metrics.csv'
    if rows_uv:
        with open(path3, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_uv[0].keys()))
            w.writeheader()
            w.writerows(rows_uv)
        print(f'  Saved: {path3}')

    rows_ctrl = []
    for cr in control_results:
        for ctrl_name, ctrl_data in cr['controls'].items():
            b = ctrl_data['basin']
            rows_ctrl.append({
                'candidate_idx': cr['candidate_idx'] + 1,
                'candidate_label': cr['candidate_label'],
                'candidate_area_2d_50pct': cr.get('candidate_area_2d_50pct', 0),
                'control': ctrl_name,
                'control_label': ctrl_data['label'],
                'u_star': b['u_star'],
                'fwhm': b['fwhm'],
                'peak_amplitude': b['peak_amplitude'],
                'area_2d_50pct': ctrl_data.get('area_2d_50pct', 0),
                'area_delta_vs_cand': ctrl_data.get('area_delta_vs_cand', 0),
                'closure_err': ctrl_data['closure'],
                'trace_err': ctrl_data.get('trace', 0.0),
                'n_fail_2d': ctrl_data.get('n_fail_2d', 0),
            })
    path4 = f'{RESULTS_DIR}/matched_controls_metrics.csv'
    if rows_ctrl:
        with open(path4, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_ctrl[0].keys()))
            w.writeheader()
            w.writerows(rows_ctrl)
        print(f'  Saved: {path4}')

    rows_orient = []
    for ort in orient_results:
        for u_label, od in ort['orient_data'].items():
            p = ort['params']
            rows_orient.append({
                'candidate_idx': ort['candidate_idx'] + 1,
                'morph_label': ort['morph_label'],
                'topology': p.get('topology', ''),
                'chi_deg': np.degrees(p.get('chi', 0.0)),
                'u_label': u_label,
                'u_val': od['u_val'],
                'y1_max': od['y1_max'],
                'y1_min': od['y1_min'],
                'y1_range': od['y1_range'],
                'max_orient_idx': od['max_orient_idx'],
                'min_orient_idx': od['min_orient_idx'],
            })
    path5 = f'{RESULTS_DIR}/orientation_map_summary.csv'
    if rows_orient:
        with open(path5, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_orient[0].keys()))
            w.writeheader()
            w.writerows(rows_orient)
        print(f'  Saved: {path5}')

    rows_ens = []
    for ed in ensemble_data:
        row = {
            'candidate_idx': ed['candidate_idx'] + 1,
            'base_morph_label': ed['base_morph_label'],
            'sigma': ed['sigma'],
            'N': ed['N'],
            'frac_localized': ed['frac_localized'],
            'ci_lo': ed['ci_lo'],
            'ci_hi': ed['ci_hi'],
            'mean_u_star': ed['mean_u_star'],
            'mean_fwhm': ed['mean_fwhm'],
            'mean_peak_amp': ed['mean_peak_amp'],
        }
        for cat in STRICT_CATEGORIES:
            row[f'frac_{cat.lower().replace(" ", "_")}'] = ed['fracs'].get(cat, 0.0)
        rows_ens.append(row)
    path6 = f'{RESULTS_DIR}/ensemble_morphology_distribution.csv'
    if rows_ens:
        with open(path6, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_ens[0].keys()))
            w.writeheader()
            w.writerows(rows_ens)
        print(f'  Saved: {path6}')

    morph_labels_A = [r['morph_label'] for r in results_A]
    morph_labels_B = [r['morph_label'] for r in results_B]
    peak_amps_A = np.array([r['metrics']['peak_amplitude'] for r in results_A])
    peak_amps_B = np.array([r['metrics']['peak_amplitude'] for r in results_B])
    u_stars_A = np.array([r['metrics']['u_star'] for r in results_A])
    u_stars_B = np.array([r['metrics']['u_star'] for r in results_B])
    fwhms_A = np.array([r['metrics']['fwhm'] for r in results_A])
    fwhms_B = np.array([r['metrics']['fwhm'] for r in results_B])
    closures_A = np.array([r['metrics']['closure_err'] for r in results_A])
    closures_B = np.array([r['metrics']['closure_err'] for r in results_B])
    traces_A = np.array([r['metrics'].get('trace_err', 0.0) for r in results_A])
    traces_B = np.array([r['metrics'].get('trace_err', 0.0) for r in results_B])

    _savez(
        f'{RESULTS_DIR}/morphology_atlas.npz',
        u_grid=u_grid,
        morph_labels_A=_jdump(morph_labels_A),
        morph_labels_B=_jdump(morph_labels_B),
        peak_amps_A=peak_amps_A,
        peak_amps_B=peak_amps_B,
        u_stars_A=u_stars_A,
        u_stars_B=u_stars_B,
        fwhms_A=fwhms_A,
        fwhms_B=fwhms_B,
        closures_A=closures_A,
        closures_B=closures_B,
        traces_A=traces_A,
        traces_B=traces_B,
        params_A=_jdump([r['params'] for r in results_A]),
        params_B=_jdump([r['params'] for r in results_B]),
        topo_group_counts=_jdump({str(k): dict(v) for k, v in topo_summary['group_counts'].items()}),
        toy_1d=_jdump({
            'morph_label': toy_1d_data['morph_label'],
            'u_star': toy_1d_data['basin']['u_star'],
            'fwhm': toy_1d_data['basin']['fwhm'],
            'peak_amplitude': toy_1d_data['basin']['peak_amplitude'],
            'peak_2d': toy_1d_data.get('peak_2d', 0.0),
            'peak_u': toy_1d_data.get('peak_u', 0.0),
            'peak_v': toy_1d_data.get('peak_v', 0.0),
        }),
        uv_summary=_jdump([{
            'idx': uvr['idx'], 'bucket': uvr['bucket'],
            'morph_label': uvr['morph_label'],
            'peak_2d': uvr['peak_2d'], 'peak_u': uvr['peak_u'], 'peak_v': uvr['peak_v'],
            'closure_max': uvr['closure_max'],
            'component_metrics': uvr['component_metrics'],
        } for uvr in uv_results]),
        refinement_summary=_jdump([{
            'idx': rr['idx'], 'coarse_peak': rr['coarse_peak'], 'fine_peak': rr['fine_peak'],
            'centroid_shift_u': rr['centroid_shift_u'], 'centroid_shift_v': rr['centroid_shift_v'],
            'coarse_interior': rr['coarse_interior'], 'fine_interior': rr['fine_interior'],
        } for rr in refinement_results]),
        control_summary=_jdump([{
            'candidate_idx': cr['candidate_idx'],
            'candidate_label': cr['candidate_label'],
            'controls': {name: {
                'label': cd['label'],
                'u_star': cd['basin']['u_star'],
                'fwhm': cd['basin']['fwhm'],
                'peak_amplitude': cd['basin']['peak_amplitude'],
            } for name, cd in cr['controls'].items()},
        } for cr in control_results]),
        ensemble_summary=_jdump(ensemble_data),
    )
    print(f'  Saved: {RESULTS_DIR}/morphology_atlas.npz')

    uv_alphas = {str(uvr['idx']): uvr['alpha_uv'] for uvr in uv_results}
    uv_save = {'u_2d': U_2D, 'v_2d': V_2D}
    for k, v in uv_alphas.items():
        uv_save[f'alpha_uv_{k}'] = v
    if toy_1d_data and toy_1d_data.get('alpha_uv') is not None:
        uv_save['toy_1d_alpha_uv'] = toy_1d_data['alpha_uv']
        uv_save['toy_1d_u_2d'] = toy_1d_data['u_2d']
        uv_save['toy_1d_v_2d'] = toy_1d_data['v_2d']
    for rr in refinement_results:
        uv_save[f'alpha_fine_{rr["idx"]}'] = rr['alpha_fine']
    uv_save['u_2d_fine'] = U_2D_FINE
    uv_save['v_2d_fine'] = V_2D_FINE
    _savez(f'{RESULTS_DIR}/uv_phase_maps.npz', **uv_save)
    print(f'  Saved: {RESULTS_DIR}/uv_phase_maps.npz')


def step12_write_report(all_results, toy_1d_data, topo_summary, uv_results,
                        refinement_results, control_results, orient_results,
                        ensemble_data, u_grid, elapsed):
    print('\n' + '=' * 60)
    print('STEP 12: Write report')
    print('=' * 60)

    results_A = all_results['model_A']
    results_B = all_results['model_B']
    cats_A = Counter(r['morph_label'] for r in results_A)
    cats_B = Counter(r['morph_label'] for r in results_B)

    lines = [
        '# TOY 3D GEOMETRY MORPHOLOGY ATLAS',
        '',
        f'*Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}*',
        f'*Elapsed: {elapsed / 60:.1f} min*',
        '',
        '**This is a morphology atlas only. It does not claim the 3D intuition is '
        'validated or invalidated yet. It reports raw morphology differences and '
        'open questions.**',
        '',
        '---',
        '',
        '## 1. Why This Morphology Atlas Is Needed',
        '',
        'The Task #13 strict 1D re-analysis classified 34/216 Model B candidates as',
        'LOCALIZED INTERIOR BASIN, but worked only in the 1D u = log10(k1/k2) space.',
        'The real response basin might live in the 2D ratio-space (u, v) where',
        'v = log10(k0/t). This atlas extends the analysis to 2D, adds matched',
        'mechanistic controls, orientation maps, and ensemble distributions, giving',
        'a raw picture of what the 3D geometry produces without bias.',
        '',
        '## 2. Existing 1D Run Summary (from Task #13)',
        '',
        f'- Model A: {len(results_A)} combos, all {cats_A.most_common(1)[0][0]}',
        f'- Model B: {len(results_B)} combos',
    ]

    for cat in STRICT_CATEGORIES:
        n = cats_B.get(cat, 0)
        if n > 0:
            topo_detail = ''
            if cat in ['LOCALIZED INTERIOR PEAK', 'BROAD RESPONSE RIDGE']:
                n_chain = sum(1 for r in results_B
                              if r['morph_label'] == cat and r['params'].get('topology') == 'chain')
                n_ring = sum(1 for r in results_B
                             if r['morph_label'] == cat and r['params'].get('topology') == 'ring')
                topo_detail = f' (chain: {n_chain}, ring: {n_ring})'
            lines.append(f'  - {cat}: {n}{topo_detail}')

    lines.append(f'- 1D toy: **{toy_1d_data["morph_label"]}** '
                 f'(u*={toy_1d_data["basin"]["u_star"]:.2f}, '
                 f'FWHM={toy_1d_data["basin"]["fwhm"]:.2f}, '
                 f'peak={toy_1d_data["basin"]["peak_amplitude"]:.4f})')
    if toy_1d_data.get('alpha_uv') is not None:
        lines.append(f'- 1D toy 2D scan: peak alpha(u,v) = {toy_1d_data["peak_2d"]:.4f} '
                     f'at (u={toy_1d_data["peak_u"]:.2f}, v={toy_1d_data["peak_v"]:.2f})')

    lines += [
        '',
        '## 3. Curve Morphology Counts',
        '',
        '### Classification Scheme',
        '',
        '| Category | Criteria |',
        '|----------|----------|',
        '| LOCALIZED INTERIOR PEAK | Interior u*, peak>1e-6, sign changes>=1, both half-max crossings, FWHM < 50% range |',
        '| BROAD RESPONSE RIDGE | Interior u*, sign changes>=1, peak>1e-6, but FWHM >= 50% or missing crossing |',
        '| MULTI-PEAK STRUCTURE | >1 local maximum above 25% of global peak |',
        '| BOUNDARY SHELF | u* in boundary 5% margin |',
        '| MONOTONIC SATURATION | No derivative sign change (after tolerance) |',
        '| NO RESPONSE | Peak alpha < 1e-6 |',
        '| NUMERICAL FAILURE | Closure error > 1e-10 or trace error > 1e-12 |',
        '',
        '### Model A',
        '',
    ]
    for cat in STRICT_CATEGORIES:
        n = cats_A.get(cat, 0)
        if n > 0:
            lines.append(f'- {cat}: {n}/{len(results_A)}')

    lines += ['', '### Model B', '']
    for cat in STRICT_CATEGORIES:
        n = cats_B.get(cat, 0)
        if n > 0:
            lines.append(f'- {cat}: {n}/{len(results_B)}')

    lines += ['', '## 4. Topology/Phase Dependence', '']
    gc = topo_summary['group_counts']
    lines.append('| Topology | chi(deg) | Total | Localized | Broad | Multi-peak | Boundary | Monotonic |')
    lines.append('|----------|----------|-------|-----------|-------|------------|----------|-----------|')
    for key in sorted(gc.keys()):
        topo, chi_bin = key
        cats = gc[key]
        total = sum(cats.values())
        lines.append(
            f'| {topo} | {chi_bin} | {total} | '
            f'{cats.get("LOCALIZED INTERIOR PEAK", 0)} | '
            f'{cats.get("BROAD RESPONSE RIDGE", 0)} | '
            f'{cats.get("MULTI-PEAK STRUCTURE", 0)} | '
            f'{cats.get("BOUNDARY SHELF", 0)} | '
            f'{cats.get("MONOTONIC SATURATION", 0)} |'
        )

    n_loc_chain = sum(1 for r in results_B
                      if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'
                      and r['params'].get('topology') == 'chain')
    n_loc_ring = sum(1 for r in results_B
                     if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'
                     and r['params'].get('topology') == 'ring')
    n_loc_ring_chi0 = sum(1 for r in results_B
                          if r['morph_label'] == 'LOCALIZED INTERIOR PEAK'
                          and r['params'].get('topology') == 'ring'
                          and abs(r['params'].get('chi', 0.0)) < 1e-6)
    n_loc_ring_chi_nz = n_loc_ring - n_loc_ring_chi0

    lines += [
        '',
        f'Chain localized: {n_loc_chain}. Ring localized: {n_loc_ring} '
        f'(chi=0: {n_loc_ring_chi0}, chi!=0: {n_loc_ring_chi_nz}).',
        '',
    ]

    lines += ['', '## 5. 2D Ratio-Space Maps', '']
    if not uv_results:
        lines.append('No 2D scans performed.')
    else:
        lines.append(f'{len(uv_results)} candidates scanned in 2D (u,v) space.')
        lines.append('')
        lines.append('| # | Bucket | Morph label | Topology | chi(deg) | '
                     '2D peak | peak (u,v) | Components @50% |')
        lines.append('|---|--------|------------|----------|----------|'
                     '---------|-----------|-----------------|')
        for ci_uv, uvr in enumerate(uv_results):
            p = uvr['params']
            chi_d = np.degrees(p.get('chi', 0.0))
            comp_50 = [cm for cm in uvr['component_metrics']
                       if cm['threshold'] == 0.5 and cm['threshold_type'] == 'relative']
            comp_str = '; '.join(f'{cm["comp_class"]}(area={cm["area_cells"]})' for cm in comp_50)
            if not comp_str:
                comp_str = 'none above threshold'
            lines.append(
                f'| {ci_uv} | {uvr["bucket"]} | {uvr["morph_label"][:20]} | '
                f'{p.get("topology","")} | {chi_d:.0f} | '
                f'{uvr["peak_2d"]:.4f} | ({uvr["peak_u"]:.2f}, {uvr["peak_v"]:.2f}) | '
                f'{comp_str} |'
            )

    if refinement_results:
        lines += ['', '### Grid-Refinement Stability', '']
        lines.append('| idx | Coarse peak | Fine peak | du shift | dv shift | '
                     'Coarse interior | Fine interior |')
        lines.append('|-----|------------|-----------|----------|----------|'
                     '----------------|---------------|')
        for rr in refinement_results:
            lines.append(
                f'| {rr["idx"]} | {rr["coarse_peak"]:.4f} | {rr["fine_peak"]:.4f} | '
                f'{rr["centroid_shift_u"]:.3f} | {rr["centroid_shift_v"]:.3f} | '
                f'{rr["coarse_interior"]} | {rr["fine_interior"]} |'
            )

    lines += ['', '## 6. Matched Controls', '']
    if not control_results:
        lines.append('No candidates tested with matched controls.')
    else:
        for cr in control_results:
            p = cr['candidate_params']
            chi_d = np.degrees(p.get('chi', 0.0))
            lines.append(f'### Candidate {cr["candidate_idx"]+1}: '
                         f'{cr["candidate_label"]} '
                         f'{p.get("topology","?")} chi={chi_d:.0f}deg '
                         f'amp={cr["candidate_amp"]:.4f}')
            lines.append('')
            lines.append('| Control | Label | u* | FWHM | Peak alpha |')
            lines.append('|---------|-------|-----|------|------------|')
            for ctrl_name, ctrl_data in cr['controls'].items():
                b = ctrl_data['basin']
                u_s = f'{b["u_star"]:+.2f}' if not np.isnan(b['u_star']) else 'nan'
                lines.append(
                    f'| {ctrl_name} | {ctrl_data["label"]} | {u_s} | '
                    f'{b["fwhm"]:.2f} | {b["peak_amplitude"]:.4f} |'
                )
            lines.append('')

    lines += ['', '## 7. Orientation Maps', '']
    if not orient_results:
        lines.append('No candidates tested for orientation dependence.')
    else:
        for ort in orient_results:
            p = ort['params']
            chi_d = np.degrees(p.get('chi', 0.0))
            lines.append(f'### Candidate {ort["candidate_idx"]+1}: '
                         f'{ort["morph_label"]} '
                         f'{p.get("topology","?")} chi={chi_d:.0f}deg')
            lines.append('')
            lines.append('| u_label | u_val | Y1 range | Max orient idx | Min orient idx |')
            lines.append('|---------|-------|----------|----------------|----------------|')
            for u_label, od in ort['orient_data'].items():
                lines.append(
                    f'| {u_label} | {od["u_val"]:+.2f} | {od["y1_range"]:.4f} | '
                    f'{od["max_orient_idx"]} | {od["min_orient_idx"]} |'
                )
            lines.append('')
            if 'chi_neg_ustar' in ort['orient_data'] and 'u_star' in ort['orient_data']:
                od_pos = ort['orient_data']['u_star']
                od_neg = ort['orient_data']['chi_neg_ustar']
                lines.append(f'Chi handedness at u*: +chi range={od_pos["y1_range"]:.4f}, '
                             f'-chi range={od_neg["y1_range"]:.4f}')
                lines.append('')

    lines += ['', '## 8. Ensemble Morphology Distribution', '']
    if not ensemble_data:
        lines.append('No candidates tested in ensemble.')
    else:
        lines.append('| Cand | Base Label | sigma | N | Localized | CI 95% | '
                     'Broad | Multi-peak | mean u* | mean FWHM |')
        lines.append('|------|-----------|-------|---|-----------|--------|'
                     '-------|------------|---------|-----------|')
        for ed in ensemble_data:
            f_loc = ed['frac_localized']
            f_brd = ed['fracs'].get('BROAD RESPONSE RIDGE', 0.0)
            f_mp = ed['fracs'].get('MULTI-PEAK STRUCTURE', 0.0)
            lines.append(
                f'| {ed["candidate_idx"]+1} | {ed["base_morph_label"][:20]} | '
                f'{ed["sigma"]} | {ed["N"]} | {f_loc:.3f} | '
                f'{ed["ci_lo"]:.3f}-{ed["ci_hi"]:.3f} | '
                f'{f_brd:.3f} | {f_mp:.3f} | '
                f'{ed["mean_u_star"]:.2f} | {ed["mean_fwhm"]:.2f} |'
            )

    lines += [
        '',
        '## 9. Raw Evidence Table',
        '',
    ]

    n_loc = cats_B.get('LOCALIZED INTERIOR PEAK', 0)
    n_broad = cats_B.get('BROAD RESPONSE RIDGE', 0)
    n_multi = cats_B.get('MULTI-PEAK STRUCTURE', 0)

    lines.append(f'A. **How many Model A candidates show interior structure?** '
                 f'{cats_A.get("LOCALIZED INTERIOR PEAK", 0)}/{len(results_A)}')
    lines.append(f'B. **How many Model B candidates show localized interior peaks?** '
                 f'{n_loc}/{len(results_B)} (all ring topology: {n_loc_ring}/{n_loc})')
    lines.append(f'C. **How many show broad response ridges?** '
                 f'{n_broad}/{len(results_B)}')
    lines.append(f'D. **Does nonzero chi matter?** '
                 f'Ring chi!=0 localized: {n_loc_ring_chi_nz}; '
                 f'Ring chi=0 localized: {n_loc_ring_chi0}; '
                 f'Chain localized: {n_loc_chain}')
    lines.append(f'E. **Does the 1D toy show similar structure?** '
                 f'1D toy is {toy_1d_data["morph_label"]}.')

    if uv_results:
        interior_2d = sum(1 for uvr in uv_results
                          for cm in uvr['component_metrics']
                          if cm['threshold'] == 0.5 and cm['threshold_type'] == 'relative'
                          and cm['comp_class'] == 'CONNECTED 2D BASIN')
        lines.append(f'F. **2D ratio-space: any connected interior basins?** '
                     f'{interior_2d} at 50% threshold across {len(uv_results)} scans')
    else:
        lines.append('F. **2D ratio-space:** Not scanned.')

    if control_results:
        n_ctrl_killed = sum(1 for cr in control_results
                            for name, cd in cr['controls'].items()
                            if cd['label'] in ['NO RESPONSE', 'MONOTONIC SATURATION']
                            and name in ['eta_zero', 't_zero'])
        lines.append(f'G. **Matched controls: how many kill the response?** '
                     f'{n_ctrl_killed} eta=0 or t->0 controls lose interior structure')

    if orient_results:
        lines.append(f'H. **Orientation maps:** {len(orient_results)} candidates mapped.')
    else:
        lines.append('H. **Orientation maps:** None generated.')

    lines += [
        '',
        '## 10. Open Questions',
        '',
        '1. Is the ring + nonzero chi ingredient truly necessary, or just correlated?',
        '2. Do the 2D basin structures survive at different t values?',
        '3. Is the localized peak width (FWHM) parameter-dependent or generic?',
        '4. How does the ensemble distribution change with different sigma values?',
        '5. Do the orientation patterns suggest a specific physical mechanism?',
        '6. Is the multi-peak structure a generic feature of the ring topology?',
        '7. Does 4D trace-conservation hold across the full 2D grid?',
        '8. What happens at even larger |u| or |v| ranges?',
        '',
        '---',
        '',
        'This is a morphology atlas only. It does not claim the 3D intuition is '
        'validated or invalidated yet. It reports raw morphology differences and '
        'open questions.',
        '',
        '*Raw data only. No manuscript conclusions drawn.*',
    ]

    path = f'{DOCS_DIR}/TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md'
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'  Saved: {path}')


def main():
    t0 = time.time()
    print('=' * 60)
    print('3D GEOMETRY MORPHOLOGY ATLAS (Task #14)')
    print(f'N_WORKERS = {N_WORKERS}')
    print('=' * 60)

    data = load_npz_results()
    u_grid = data['u_grid']

    all_results = step1_classify_all(data)

    toy_1d_data = step2_toy_1d_comparator(u_grid)

    topo_summary = step3_topology_phase_summary(all_results)

    uv_results, candidates_2d, contrast_pairs = step4_2d_ratio_space_maps(all_results, u_grid)

    refinement_results = step5_grid_refinement(uv_results)

    control_results = step6_matched_controls(all_results, u_grid, uv_results)

    orient_results = step7_orientation_maps(all_results, u_grid, uv_results)

    ensemble_data = step8_ensemble(all_results, u_grid, uv_results)

    print('\n' + '=' * 60)
    print('STEP 9: Closure/trace conservation validation')
    print('=' * 60)
    results_B = all_results['model_B']
    results_A = all_results['model_A']
    max_closure_A = max(r['metrics']['closure_err'] for r in results_A)
    max_closure_B = max(r['metrics']['closure_err'] for r in results_B)
    max_trace_A = max(r['metrics'].get('trace_err', 0.0) for r in results_A)
    max_trace_B = max(r['metrics'].get('trace_err', 0.0) for r in results_B)
    n_fail_closure_A = sum(1 for r in results_A if r['metrics']['closure_err'] > 1e-10)
    n_fail_closure_B = sum(1 for r in results_B if r['metrics']['closure_err'] > 1e-10)
    n_fail_trace_A = sum(1 for r in results_A if r['metrics'].get('trace_err', 0.0) > 1e-12)
    n_fail_trace_B = sum(1 for r in results_B if r['metrics'].get('trace_err', 0.0) > 1e-12)
    max_closure_uv = max((uvr['closure_max'] for uvr in uv_results), default=0.0)
    max_trace_uv = max((uvr.get('trace_max', 0.0) for uvr in uv_results), default=0.0)
    max_closure_ctrl = 0.0
    max_trace_ctrl = 0.0
    for cr in control_results:
        for _, cd in cr['controls'].items():
            max_closure_ctrl = max(max_closure_ctrl, cd['closure'])
            max_trace_ctrl = max(max_trace_ctrl, cd.get('trace', 0.0))
    print(f'  Model A max closure: {max_closure_A:.2e}  max trace: {max_trace_A:.2e}  '
          f'(closure fails: {n_fail_closure_A}, trace fails: {n_fail_trace_A})')
    print(f'  Model B max closure: {max_closure_B:.2e}  max trace: {max_trace_B:.2e}  '
          f'(closure fails: {n_fail_closure_B}, trace fails: {n_fail_trace_B})')
    total_fail_2d = sum(uvr.get('n_fail_points', 0) for uvr in uv_results)
    total_pts_2d = sum(uvr['alpha_uv'].shape[0] * uvr['alpha_uv'].shape[1] for uvr in uv_results)
    print(f'  2D scans max closure: {max_closure_uv:.2e}  max trace: {max_trace_uv:.2e}  '
          f'failed_points={total_fail_2d}/{total_pts_2d} (excluded from morphology)')
    print(f'  Controls max closure: {max_closure_ctrl:.2e}  max trace: {max_trace_ctrl:.2e}')

    step10_figures(all_results, topo_summary, uv_results, orient_results,
                   toy_1d_data, u_grid, refinement_results)

    step11_save_outputs(all_results, toy_1d_data, topo_summary, uv_results,
                        refinement_results, control_results, orient_results,
                        ensemble_data, u_grid)

    elapsed = time.time() - t0

    print('\n' + '=' * 60)
    print('Validation assertions...')
    print('=' * 60)
    cats_A = Counter(r['morph_label'] for r in results_A)
    cats_B = Counter(r['morph_label'] for r in results_B)
    cat_sum_A = sum(cats_A.get(c, 0) for c in STRICT_CATEGORIES)
    cat_sum_B = sum(cats_B.get(c, 0) for c in STRICT_CATEGORIES)
    assert cat_sum_A == len(results_A), f'Model A category sum {cat_sum_A} != {len(results_A)}'
    assert cat_sum_B == len(results_B), f'Model B category sum {cat_sum_B} != {len(results_B)}'
    assert len(results_A) == 162, f'Expected 162 Model A, got {len(results_A)}'
    assert len(results_B) == 216, f'Expected 216 Model B, got {len(results_B)}'

    for uvr in uv_results:
        assert uvr['alpha_uv'].shape == (len(U_2D), len(V_2D)), \
            f'UV shape mismatch for idx={uvr["idx"]}'
        n_fail_uv = uvr.get('n_fail_points', 0)
        n_total_uv = uvr['alpha_uv'].shape[0] * uvr['alpha_uv'].shape[1]
        fail_frac_uv = n_fail_uv / n_total_uv if n_total_uv > 0 else 0.0
        print(f'  UV idx={uvr["idx"]}: closure_max={uvr["closure_max"]:.2e}  '
              f'trace_max={uvr.get("trace_max",0.0):.2e}  '
              f'fail_points={n_fail_uv}/{n_total_uv} ({fail_frac_uv:.1%})')
        assert fail_frac_uv < 0.5, \
            f'UV majority failure for idx={uvr["idx"]}: {n_fail_uv}/{n_total_uv}'

    for rr in refinement_results:
        assert rr['alpha_fine'].shape == (len(U_2D_FINE), len(V_2D_FINE)), \
            f'Fine grid shape mismatch for idx={rr["idx"]}'

    for cr in control_results:
        for name, cd in cr['controls'].items():
            ctrl_closure = cd['closure']
            ctrl_trace = cd.get('trace', 0.0)
            ctrl_label = cd.get('label', '?')
            if ctrl_label == 'NUMERICAL FAILURE':
                continue
            assert ctrl_closure <= CLOSURE_STRICT, \
                f'Control closure too high: cand={cr["candidate_idx"]} ctrl={name} err={ctrl_closure:.2e}'
            assert ctrl_trace <= TRACE_STRICT, \
                f'Control trace too high: cand={cr["candidate_idx"]} ctrl={name} err={ctrl_trace:.2e}'

    assert os.path.exists(f'{RESULTS_DIR}/morphology_atlas.npz'), 'NPZ not written'
    assert os.path.exists(f'{RESULTS_DIR}/morphology_all_curves.csv'), 'CSV not written'
    print('  All assertions passed.')

    step12_write_report(all_results, toy_1d_data, topo_summary, uv_results,
                        refinement_results, control_results, orient_results,
                        ensemble_data, u_grid, elapsed)

    manifest_files = [
        f'{RESULTS_DIR}/morphology_atlas.npz',
        f'{RESULTS_DIR}/uv_phase_maps.npz',
        f'{RESULTS_DIR}/morphology_all_curves.csv',
        f'{RESULTS_DIR}/topology_phase_counts.csv',
        f'{RESULTS_DIR}/uv_component_metrics.csv',
        f'{RESULTS_DIR}/matched_controls_metrics.csv',
        f'{RESULTS_DIR}/orientation_map_summary.csv',
        f'{RESULTS_DIR}/ensemble_morphology_distribution.csv',
        f'{FIGURES_DIR}/morphology_atlas_summary.png',
        f'{FIGURES_DIR}/topology_phase_summary.png',
        f'{FIGURES_DIR}/alpha_uv_heatmaps_top_candidates.png',
        f'{FIGURES_DIR}/orientation_maps_top_candidates.png',
        f'{DOCS_DIR}/TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md',
    ]
    manifest_lines = []
    for p in manifest_files:
        if os.path.exists(p):
            manifest_lines.append(f'{_sha256(p)}  ./{p}')
    mpath = f'{DOCS_DIR}/SHA256_MORPHOLOGY_ATLAS_MANIFEST.txt'
    with open(mpath, 'w') as f:
        f.write('\n'.join(manifest_lines) + '\n')
    print(f'Wrote SHA256 manifest: {mpath}')

    n_loc = cats_B.get('LOCALIZED INTERIOR PEAK', 0)
    n_broad = cats_B.get('BROAD RESPONSE RIDGE', 0)

    print(f'\n{"=" * 60}')
    print(f'MORPHOLOGY ATLAS COMPLETE — {elapsed / 60:.1f} min')
    print('=' * 60)
    print(f'Model A: {len(results_A)} candidates, '
          f'{cats_A.get("LOCALIZED INTERIOR PEAK", 0)} localized')
    print(f'Model B: {len(results_B)} candidates, '
          f'{n_loc} localized, {n_broad} broad')
    print(f'2D scans: {len(uv_results)} candidates')
    print(f'Grid refinement: {len(refinement_results)} candidates')
    print(f'Controls: {len(control_results)} candidates')
    print(f'Orientation maps: {len(orient_results)} candidates')
    print(f'Ensemble: {len(ensemble_data)} runs')
    print(f'1D toy: {toy_1d_data["morph_label"]}')


if __name__ == '__main__':
    main()
