"""
run_focused_cleanup.py — Task #15: Focused cleanup of Task #14 3D geometry results

Usage:
    python -m src.v3.run_focused_cleanup

Items:
    1. Re-run chi=0 matched controls with relaxed trace threshold
    2. Adaptive refined 2D alpha(u,v) maps around high-response bands
    3. Handedness/orientation-address separation for chi -> -chi
    4. Optional 5-site ring sanity check

Thresholds:
    yield_closure_threshold = 1e-10  (hard fail)
    trace_diagnostic_threshold = 1e-9  (informational only)

Classification rule:
    NUMERICAL FAILURE only if yield_closure_err > 1e-10 or solver truly fails.
    trace_diagnostic_err between 1e-12 and 1e-9 is informational, not a physical failure.

Outputs:
    results_v3/toy_3d_geometry/focused_cleanup_metrics.npz
    results_v3/toy_3d_geometry/focused_cleanup_metrics.csv
    results_v3/toy_3d_geometry/focused_refined_uv_maps.npz
    results_v3/toy_3d_geometry/focused_uv_component_metrics.csv
    results_v3/toy_3d_geometry/focused_orientation_handedness.csv
    figures_v3/toy_3d_geometry/focused_chi0_controls.png
    figures_v3/toy_3d_geometry/focused_refined_uv_maps.png
    figures_v3/toy_3d_geometry/focused_orientation_handedness.png
    docs_v3/TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md
    docs_v3/SHA256_FOCUSED_CLEANUP_MANIFEST.txt

Raw data only. No manuscript conclusions drawn.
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
FIGURES_DIR = 'figures_v3/toy_3d_geometry'
DOCS_DIR = 'docs_v3'

for _d in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
    os.makedirs(_d, exist_ok=True)

_phys = multiprocessing.cpu_count()
N_WORKERS = int(os.environ.get('N_WORKERS', max(1, min(_phys - 2, 24))))

N_ORIENT = 100
CLOSURE_THRESHOLD = 1e-10
TRACE_DIAG_THRESHOLD = 1e-9
TRACE_STRICT_OLD = 1e-12
BOUNDARY_MARGIN_FRAC = 0.05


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


CANDIDATES = [
    {
        'idx': 155,
        'label': 'top ring candidate 1',
        't': 1.0, 'eta': 0.5, 'phi': np.pi / 2, 'pitch': 0.2,
        'chi': np.pi / 3, 'topology': 'ring',
    },
    {
        'idx': 158,
        'label': 'top ring candidate 2',
        't': 1.0, 'eta': 0.5, 'phi': np.pi / 2, 'pitch': 0.5,
        'chi': np.pi / 3, 'topology': 'ring',
    },
    {
        'idx': 208,
        'label': 'top ring candidate 3',
        't': 2.0, 'eta': 0.5, 'phi': np.pi / 2, 'pitch': 0.2,
        'chi': np.pi / 6, 'topology': 'ring',
    },
]


def classify_morphology_relaxed(u_grid, alpha, closure_err=0.0, trace_err=0.0):
    from scipy.ndimage import gaussian_filter1d

    if closure_err > CLOSURE_THRESHOLD:
        return 'NUMERICAL FAILURE'

    if len(alpha) < 3:
        return 'NO RESPONSE'

    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star = float(u_grid[peak_idx])

    if peak_amp < 1e-6:
        return 'NO RESPONSE'

    deriv = np.diff(alpha.astype(float))
    peak = float(np.max(np.abs(alpha)))
    tol = max(1e-8, 1e-4 * peak)
    mask = np.abs(deriv) > tol
    signs = np.sign(deriv[mask])
    n_sign = int(np.sum(np.abs(np.diff(signs)) > 0)) if len(signs) >= 2 else 0

    if n_sign == 0:
        return 'MONOTONIC SATURATION'

    threshold = 0.25 * peak_amp
    n_maxima = 0
    for i in range(1, len(sm) - 1):
        if sm[i] > sm[i - 1] and sm[i] > sm[i + 1] and sm[i] > threshold:
            n_maxima += 1
    if sm[0] > sm[1] and sm[0] > threshold:
        n_maxima += 1
    if sm[-1] > sm[-2] and sm[-1] > threshold:
        n_maxima += 1

    if n_maxima > 1:
        return 'MULTI-PEAK STRUCTURE'

    u_min = float(u_grid[0])
    u_max = float(u_grid[-1])
    margin = BOUNDARY_MARGIN_FRAC * (u_max - u_min)
    in_interior = (u_star > u_min + margin) and (u_star < u_max - margin)

    if not in_interior:
        return 'BOUNDARY SHELF'

    half = peak_amp / 2.0
    above = sm >= half
    fwhm = 0.0
    left_crossing = False
    right_crossing = False
    if np.any(above):
        idx_on = np.where(above)[0]
        fwhm = float(u_grid[idx_on[-1]] - u_grid[idx_on[0]])
        if idx_on[0] > 0:
            left_crossing = True
        if idx_on[-1] < len(u_grid) - 1:
            right_crossing = True

    u_range = u_max - u_min
    if left_crossing and right_crossing and fwhm < 0.5 * u_range:
        return 'LOCALIZED INTERIOR PEAK'
    else:
        return 'BROAD RESPONSE RIDGE'


def compute_alpha_1d(params, u_grid, n_orient=N_ORIENT):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts, u_to_rates

    pts = fibonacci_sphere_pts(n_orient)
    n_u = len(u_grid)
    n_o = len(pts)

    t_val = params['t']
    eta = params['eta']
    phi = params['phi']
    pitch = params['pitch']
    chi = params.get('chi', 0.0)
    topology = params.get('topology', 'ring')

    Y1_mat = np.zeros((n_u, n_o))
    closure_max = 0.0
    trace_max = 0.0
    max_neg_pop = 0.0

    for ui, u in enumerate(u_grid):
        k1, k2 = u_to_rates(float(u))
        for oi, nvec in enumerate(pts):
            Y1, Y2, cerr, terr = solve_model_B_yields(
                nvec, t_val, eta, phi, pitch, chi, topology,
                k1, k2, closure_tol=CLOSURE_THRESHOLD, halt_on_violation=False,
            )
            Y1_mat[ui, oi] = Y1
            closure_max = max(closure_max, cerr)
            trace_max = max(trace_max, terr)
            if Y1 < 0:
                max_neg_pop = max(max_neg_pop, abs(Y1))
            if Y2 < 0:
                max_neg_pop = max(max_neg_pop, abs(Y2))

    alpha = Y1_mat.max(axis=1) - Y1_mat.min(axis=1)
    return alpha, closure_max, trace_max, max_neg_pop, Y1_mat


def detect_basin(u_grid, alpha):
    from scipy.ndimage import gaussian_filter1d
    if len(alpha) < 3:
        return {'u_star': float('nan'), 'fwhm': 0.0, 'peak_amplitude': 0.0, 'area': 0.0}
    sm = gaussian_filter1d(alpha.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    u_star = float(u_grid[peak_idx])
    half = peak_amp / 2.0
    above = sm >= half
    fwhm = 0.0
    if np.any(above) and peak_amp > 1e-10:
        idx_on = np.where(above)[0]
        fwhm = float(u_grid[idx_on[-1]] - u_grid[idx_on[0]])
    du = np.diff(u_grid)
    area = float(np.sum(0.5 * (alpha[:-1] + alpha[1:]) * du))
    deriv = np.diff(alpha.astype(float))
    peak = float(np.max(np.abs(alpha)))
    tol = max(1e-8, 1e-4 * peak)
    mask = np.abs(deriv) > tol
    signs = np.sign(deriv[mask])
    n_sign = int(np.sum(np.abs(np.diff(signs)) > 0)) if len(signs) >= 2 else 0
    return {
        'u_star': u_star, 'fwhm': fwhm, 'peak_amplitude': peak_amp,
        'area': area, 'n_sign_changes': n_sign,
    }


def item1_chi0_controls():
    print('\n' + '=' * 70)
    print('ITEM 1: Re-run chi=0 matched controls with relaxed trace threshold')
    print('=' * 70)

    u_grid = np.linspace(-4.0, 4.0, 81)
    results = []

    for ci, cand in enumerate(CANDIDATES):
        chi_val = cand['chi']
        chi_deg = np.degrees(chi_val)
        print(f'\n  Candidate {ci+1}: idx={cand["idx"]} chi={chi_deg:.0f}deg '
              f't={cand["t"]} eta={cand["eta"]} pitch={cand["pitch"]}')

        variants = [
            ('+chi', chi_val),
            ('-chi', -chi_val),
            ('chi=0', 0.0),
        ]
        cand_results = {'idx': cand['idx'], 'params': cand, 'variants': {}}

        for var_name, chi_use in variants:
            p = {k: cand[k] for k in ['t', 'eta', 'phi', 'pitch', 'topology']}
            p['chi'] = chi_use
            alpha, cerr, terr, neg_pop, Y1_mat = compute_alpha_1d(p, u_grid)
            basin = detect_basin(u_grid, alpha)
            morph = classify_morphology_relaxed(u_grid, alpha, cerr, terr)

            num_fail_new = cerr > CLOSURE_THRESHOLD
            num_fail_old = cerr > CLOSURE_THRESHOLD or terr > TRACE_STRICT_OLD
            trace_informational = terr > TRACE_STRICT_OLD and terr <= TRACE_DIAG_THRESHOLD

            result = {
                'chi_label': var_name,
                'chi_rad': chi_use,
                'chi_deg': np.degrees(chi_use),
                'morph_label': morph,
                'u_star': basin['u_star'],
                'fwhm': basin['fwhm'],
                'peak_amplitude': basin['peak_amplitude'],
                'area': basin['area'],
                'n_sign_changes': basin['n_sign_changes'],
                'yield_closure_err': cerr,
                'trace_diagnostic_err': terr,
                'max_negative_population': neg_pop,
                'numerical_failure_new_rule': num_fail_new,
                'numerical_failure_old_rule': num_fail_old,
                'trace_informational': trace_informational,
                'alpha': alpha,
            }
            cand_results['variants'][var_name] = result

            status = 'FAIL(new)' if num_fail_new else ('INFO(trace)' if trace_informational else 'OK')
            was_old = ' [was FAIL under old rule]' if num_fail_old and not num_fail_new else ''
            print(f'    {var_name:6s}: {morph:28s} u*={basin["u_star"]:+.2f} '
                  f'FWHM={basin["fwhm"]:.2f} amp={basin["peak_amplitude"]:.4f} '
                  f'closure={cerr:.2e} trace={terr:.2e} {status}{was_old}')

        results.append(cand_results)

    print('\n  --- Item 1 Summary ---')
    for cr in results:
        v0 = cr['variants'].get('chi=0', {})
        vp = cr['variants'].get('+chi', {})
        old_fail = v0.get('numerical_failure_old_rule', False)
        new_fail = v0.get('numerical_failure_new_rule', False)
        reclassified = old_fail and not new_fail
        print(f'  idx={cr["idx"]}: chi=0 was {"NUMERICAL FAILURE" if old_fail else "OK"} '
              f'under old rule, now {"NUMERICAL FAILURE" if new_fail else v0.get("morph_label", "?")} '
              f'under relaxed rule. {"RECLASSIFIED" if reclassified else ""}')

    return results, u_grid


def _scan_2d_refined(params, u_2d, v_2d, n_orient=N_ORIENT):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts

    pts = fibonacci_sphere_pts(n_orient)
    t_val = params['t']
    eta = params['eta']
    phi = params['phi']
    pitch = params['pitch']
    chi = params.get('chi', 0.0)
    topology = params.get('topology', 'ring')

    n_u = len(u_2d)
    n_v = len(v_2d)
    n_o = len(pts)
    alpha_uv = np.zeros((n_u, n_v))
    closure_uv = np.zeros((n_u, n_v))
    trace_uv = np.zeros((n_u, n_v))
    neg_pop_uv = np.zeros((n_u, n_v))

    for vi in range(n_v):
        k0_v = t_val * (10.0 ** v_2d[vi])
        for ui in range(n_u):
            r = 10.0 ** u_2d[ui]
            k1 = k0_v * np.sqrt(r)
            k2 = k0_v / np.sqrt(r)

            y1_vals = np.zeros(n_o)
            pt_cerr = 0.0
            pt_terr = 0.0
            pt_neg = 0.0
            for oi, nvec in enumerate(pts):
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, t_val, eta, phi, pitch, chi, topology,
                    k1, k2, closure_tol=CLOSURE_THRESHOLD, halt_on_violation=False,
                )
                y1_vals[oi] = Y1
                pt_cerr = max(pt_cerr, cerr)
                pt_terr = max(pt_terr, terr)
                if Y1 < 0: pt_neg = max(pt_neg, abs(Y1))
                if Y2 < 0: pt_neg = max(pt_neg, abs(Y2))

            closure_uv[ui, vi] = pt_cerr
            trace_uv[ui, vi] = pt_terr
            neg_pop_uv[ui, vi] = pt_neg
            alpha_uv[ui, vi] = float(y1_vals.max() - y1_vals.min())

    fail_mask = closure_uv > CLOSURE_THRESHOLD
    n_fail = int(fail_mask.sum())
    alpha_masked = alpha_uv.copy()
    alpha_masked[fail_mask] = np.nan

    return {
        'alpha_uv': alpha_uv,
        'alpha_masked': alpha_masked,
        'closure_uv': closure_uv,
        'trace_uv': trace_uv,
        'neg_pop_uv': neg_pop_uv,
        'fail_mask': fail_mask,
        'n_fail': n_fail,
        'closure_max': float(closure_uv.max()),
        'trace_max': float(trace_uv.max()),
    }


def _connected_components(mask):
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

    components, labeled, n_comp = _connected_components(mask)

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
            comp_class = 'CONNECTED_2D_INTERIOR'
        elif touches_boundary and width_u > 0.8 * (u_2d[-1] - u_2d[0]):
            comp_class = 'BROAD_2D_RIDGE'
        elif touches_boundary:
            comp_class = 'BOUNDARY_MANIFOLD'
        else:
            comp_class = 'CONNECTED_2D_INTERIOR'

        comp_metrics.append({
            'component_id': ci,
            'area_cells': area,
            'centroid_u': centroid_u,
            'centroid_v': centroid_v,
            'max_alpha': max_alpha,
            'width_u': width_u,
            'width_v': width_v,
            'touches_boundary': touches_boundary,
            'touches_u_left': touches_u_left,
            'touches_u_right': touches_u_right,
            'touches_v_left': touches_v_left,
            'touches_v_right': touches_v_right,
            'comp_class': comp_class,
            'threshold': threshold,
            'threshold_type': threshold_type,
        })

    if not comp_metrics:
        comp_metrics.append({
            'component_id': -1,
            'area_cells': 0,
            'centroid_u': float('nan'),
            'centroid_v': float('nan'),
            'max_alpha': 0.0,
            'width_u': 0.0,
            'width_v': 0.0,
            'touches_boundary': False,
            'touches_u_left': False,
            'touches_u_right': False,
            'touches_v_left': False,
            'touches_v_right': False,
            'comp_class': 'NO_RESPONSE',
            'threshold': threshold,
            'threshold_type': threshold_type,
        })

    return comp_metrics


def _slice_metrics(u_or_v, alpha_slice, label):
    from scipy.ndimage import gaussian_filter1d
    if len(alpha_slice) < 3:
        return {'slice_label': label, 'peak': 0.0, 'peak_loc': float('nan'),
                'fwhm': 0.0, 'morph_class': 'NO RESPONSE', 'boundary_flag': False}
    sm = gaussian_filter1d(alpha_slice.astype(float), sigma=1.5)
    peak_idx = int(np.argmax(sm))
    peak_amp = float(sm[peak_idx])
    peak_loc = float(u_or_v[peak_idx])
    half = peak_amp / 2.0
    above = sm >= half
    fwhm = 0.0
    if np.any(above) and peak_amp > 1e-10:
        idx_on = np.where(above)[0]
        fwhm = float(u_or_v[idx_on[-1]] - u_or_v[idx_on[0]])
    margin = BOUNDARY_MARGIN_FRAC * (u_or_v[-1] - u_or_v[0])
    boundary_flag = peak_loc <= u_or_v[0] + margin or peak_loc >= u_or_v[-1] - margin
    morph = classify_morphology_relaxed(u_or_v, alpha_slice, 0.0, 0.0)
    return {
        'slice_label': label,
        'peak': peak_amp,
        'peak_loc': peak_loc,
        'fwhm': fwhm,
        'morph_class': morph,
        'boundary_flag': boundary_flag,
    }


def _get_vpeak_from_task14(candidate_idx, fallback=0.5):
    import os
    npz_path = os.path.join(os.path.dirname(__file__), '..', '..', 'results_v3',
                            'toy_3d_geometry', 'uv_phase_maps.npz')
    if not os.path.exists(npz_path):
        print(f'    [WARN] uv_phase_maps.npz not found, using fallback v_peak={fallback}')
        return fallback
    try:
        d = np.load(npz_path, allow_pickle=True)
        key = f'alpha_uv_{candidate_idx}'
        if key not in d or 'v_2d' not in d:
            print(f'    [WARN] key {key} not in uv_phase_maps.npz, using fallback v_peak={fallback}')
            return fallback
        alpha_uv = d[key]
        v_2d = d['v_2d']
        peak_loc = np.unravel_index(np.argmax(alpha_uv), alpha_uv.shape)
        v_peak = float(v_2d[peak_loc[1]])
        return v_peak
    except Exception as e:
        print(f'    [WARN] Failed to load v_peak from Task #14: {e}, using fallback={fallback}')
        return fallback


def item2_refined_2d_maps(item1_results):
    print('\n' + '=' * 70)
    print('ITEM 2: Adaptive refined 2D alpha(u,v) maps')
    print('=' * 70)

    u_refined = np.linspace(-4.0, 4.0, 161)
    results = []
    all_comp_rows = []

    for ci, cand in enumerate(CANDIDATES):
        chi_val = cand['chi']
        chi_deg = np.degrees(chi_val)

        v_peak_from_task14 = _get_vpeak_from_task14(cand['idx'])
        print(f'\n  Candidate {ci+1}: idx={cand["idx"]} chi={chi_deg:.0f}deg')
        print(f'    v_peak from Task #14: {v_peak_from_task14:.2f}')

        v_refined = np.linspace(v_peak_from_task14 - 1.5, v_peak_from_task14 + 1.5, 121)
        print(f'    Grid: u={len(u_refined)} pts [{u_refined[0]:.1f},{u_refined[-1]:.1f}], '
              f'v={len(v_refined)} pts [{v_refined[0]:.2f},{v_refined[-1]:.2f}]')

        p = {k: cand[k] for k in ['t', 'eta', 'phi', 'pitch', 'chi', 'topology']}
        t0 = time.time()
        scan = _scan_2d_refined(p, u_refined, v_refined, N_ORIENT)
        dt = time.time() - t0

        alpha_m = scan['alpha_masked']
        if np.any(np.isfinite(alpha_m)):
            safe = np.where(np.isfinite(alpha_m), alpha_m, -np.inf)
            peak_loc = np.unravel_index(np.argmax(safe), alpha_m.shape)
            peak_2d = float(alpha_m[peak_loc[0], peak_loc[1]])
            peak_u = float(u_refined[peak_loc[0]])
            peak_v = float(v_refined[peak_loc[1]])
        else:
            peak_2d, peak_u, peak_v = 0.0, 0.0, 0.0

        print(f'    Done in {dt:.1f}s. peak_2d={peak_2d:.4f} at (u={peak_u:.2f}, v={peak_v:.2f})')
        print(f'    closure_max={scan["closure_max"]:.2e} trace_max={scan["trace_max"]:.2e} '
              f'n_fail={scan["n_fail"]}/{len(u_refined)*len(v_refined)}')

        thresholds = [
            (0.25, 'relative'),
            (0.50, 'relative'),
            (0.75, 'relative'),
            (1e-6, 'absolute'),
        ]
        all_comps = {}
        for thresh, ttype in thresholds:
            comps = _analyze_components(alpha_m, u_refined, v_refined, thresh, ttype, scan['fail_mask'])
            all_comps[(thresh, ttype)] = comps
            for cm in comps:
                row = dict(cm)
                row['candidate_idx'] = cand['idx']
                row['chi_deg'] = chi_deg
                all_comp_rows.append(row)
            n_interior = sum(1 for c in comps if c['comp_class'] == 'CONNECTED_2D_INTERIOR')
            n_boundary = sum(1 for c in comps if c['comp_class'] == 'BOUNDARY_MANIFOLD')
            n_ridge = sum(1 for c in comps if c['comp_class'] == 'BROAD_2D_RIDGE')
            print(f'    thresh={thresh:.4f} ({ttype:8s}): '
                  f'{len(comps)} components (interior={n_interior} boundary={n_boundary} ridge={n_ridge})')

        v_peak_idx = np.argmin(np.abs(v_refined - v_peak_from_task14))
        v_zero_idx = np.argmin(np.abs(v_refined - 0.0))
        u_star_idx = np.argmin(np.abs(u_refined - peak_u))

        slice_v_peak = alpha_m[:, v_peak_idx]
        slice_v_zero = alpha_m[:, v_zero_idx]
        slice_u_star = alpha_m[u_star_idx, :]

        slice_v_peak_m = _slice_metrics(u_refined, np.nan_to_num(slice_v_peak, nan=0.0), f'v={v_refined[v_peak_idx]:.2f}')
        slice_v_zero_m = _slice_metrics(u_refined, np.nan_to_num(slice_v_zero, nan=0.0), f'v={v_refined[v_zero_idx]:.2f}')
        slice_u_star_m = _slice_metrics(v_refined, np.nan_to_num(slice_u_star, nan=0.0), f'u={u_refined[u_star_idx]:.2f}')

        print(f'    Slice at v=v_peak: peak={slice_v_peak_m["peak"]:.4f} '
              f'loc={slice_v_peak_m["peak_loc"]:.2f} FWHM={slice_v_peak_m["fwhm"]:.2f} '
              f'{slice_v_peak_m["morph_class"]}')
        print(f'    Slice at v=0:      peak={slice_v_zero_m["peak"]:.4f} '
              f'loc={slice_v_zero_m["peak_loc"]:.2f} FWHM={slice_v_zero_m["fwhm"]:.2f} '
              f'{slice_v_zero_m["morph_class"]}')
        print(f'    Slice at u=u*:     peak={slice_u_star_m["peak"]:.4f} '
              f'loc={slice_u_star_m["peak_loc"]:.2f} FWHM={slice_u_star_m["fwhm"]:.2f} '
              f'{slice_u_star_m["morph_class"]}')

        results.append({
            'idx': cand['idx'],
            'params': p,
            'u_refined': u_refined,
            'v_refined': v_refined,
            'scan': scan,
            'peak_2d': peak_2d,
            'peak_u': peak_u,
            'peak_v': peak_v,
            'components': all_comps,
            'slices': {
                'v_peak': {'data': slice_v_peak, 'metrics': slice_v_peak_m},
                'v_zero': {'data': slice_v_zero, 'metrics': slice_v_zero_m},
                'u_star': {'data': slice_u_star, 'metrics': slice_u_star_m},
            },
        })

    return results, all_comp_rows


def item3_handedness_orientation(item2_results, item1_results=None):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts
    from .orientation_grid import fibonacci_sphere

    print('\n' + '=' * 70)
    print('ITEM 3: Handedness and orientation-address test')
    print('=' * 70)

    pts = fibonacci_sphere(N_ORIENT)
    results = []
    csv_rows = []

    for ci, cand in enumerate(CANDIDATES):
        chi_val = cand['chi']
        chi_deg = np.degrees(chi_val)
        print(f'\n  Candidate {ci+1}: idx={cand["idx"]} chi={chi_deg:.0f}deg')

        uv_data = item2_results[ci] if ci < len(item2_results) else None
        if uv_data:
            u_star = uv_data['peak_u']
            v_peak = uv_data['peak_v']
        else:
            u_star = 0.0
            v_peak = 0.5

        t_val = cand['t']
        test_points = {
            'u_star_v_peak': (u_star, v_peak),
            'u_low_v_peak': (-3.0, v_peak),
            'u_high_v_peak': (3.0, v_peak),
            'u_star_v_zero': (u_star, 0.0),
        }

        orient_data = {}
        for pt_name, (u_val, v_val) in test_points.items():
            k0_v = t_val * (10.0 ** v_val)
            r = 10.0 ** u_val
            k1 = k0_v * np.sqrt(r)
            k2 = k0_v / np.sqrt(r)

            y1_pos = np.zeros(N_ORIENT)
            y1_neg = np.zeros(N_ORIENT)
            cerr_pos_max = 0.0
            terr_pos_max = 0.0
            cerr_neg_max = 0.0
            terr_neg_max = 0.0

            for oi, nvec in enumerate(pts):
                Y1p, Y2p, cerrp, terrp = solve_model_B_yields(
                    nvec, t_val, cand['eta'], cand['phi'], cand['pitch'],
                    +chi_val, 'ring', k1, k2,
                    closure_tol=CLOSURE_THRESHOLD, halt_on_violation=False,
                )
                y1_pos[oi] = Y1p
                cerr_pos_max = max(cerr_pos_max, cerrp)
                terr_pos_max = max(terr_pos_max, terrp)

                Y1n, Y2n, cerrn, terrn = solve_model_B_yields(
                    nvec, t_val, cand['eta'], cand['phi'], cand['pitch'],
                    -chi_val, 'ring', k1, k2,
                    closure_tol=CLOSURE_THRESHOLD, halt_on_violation=False,
                )
                y1_neg[oi] = Y1n
                cerr_neg_max = max(cerr_neg_max, cerrn)
                terr_neg_max = max(terr_neg_max, terrn)

            alpha_pos = float(y1_pos.max() - y1_pos.min())
            alpha_neg = float(y1_neg.max() - y1_neg.min())
            alpha_diff = abs(alpha_pos - alpha_neg)

            max_idx_pos = int(np.argmax(y1_pos))
            min_idx_pos = int(np.argmin(y1_pos))
            max_idx_neg = int(np.argmax(y1_neg))
            min_idx_neg = int(np.argmin(y1_neg))

            n_max_pos = pts[max_idx_pos]
            n_min_pos = pts[min_idx_pos]
            n_max_neg = pts[max_idx_neg]
            n_min_neg = pts[min_idx_neg]

            ang_dist_max = float(np.degrees(np.arccos(np.clip(np.dot(n_max_pos, n_max_neg), -1, 1))))
            ang_dist_min = float(np.degrees(np.arccos(np.clip(np.dot(n_min_pos, n_min_neg), -1, 1))))

            orient_data[pt_name] = {
                'u': u_val, 'v': v_val,
                'alpha_pos': alpha_pos,
                'alpha_neg': alpha_neg,
                'alpha_diff': alpha_diff,
                'alpha_ratio': alpha_pos / max(alpha_neg, 1e-20),
                'max_y1_pos': float(y1_pos.max()),
                'min_y1_pos': float(y1_pos.min()),
                'max_y1_neg': float(y1_neg.max()),
                'min_y1_neg': float(y1_neg.min()),
                'max_orient_idx_pos': max_idx_pos,
                'min_orient_idx_pos': min_idx_pos,
                'max_orient_idx_neg': max_idx_neg,
                'min_orient_idx_neg': min_idx_neg,
                'n_max_pos': n_max_pos.tolist(),
                'n_min_pos': n_min_pos.tolist(),
                'n_max_neg': n_max_neg.tolist(),
                'n_min_neg': n_min_neg.tolist(),
                'angular_dist_max_deg': ang_dist_max,
                'angular_dist_min_deg': ang_dist_min,
                'closure_pos': cerr_pos_max,
                'trace_pos': terr_pos_max,
                'closure_neg': cerr_neg_max,
                'trace_neg': terr_neg_max,
                'y1_pos': y1_pos,
                'y1_neg': y1_neg,
            }

            print(f'    {pt_name:20s} (u={u_val:+.1f},v={v_val:+.2f}): '
                  f'alpha+={alpha_pos:.4f} alpha-={alpha_neg:.4f} '
                  f'ang_max={ang_dist_max:.1f}deg ang_min={ang_dist_min:.1f}deg')

            csv_rows.append({
                'candidate_idx': cand['idx'],
                'chi_deg': chi_deg,
                'test_point': pt_name,
                'u': u_val,
                'v': v_val,
                'alpha_pos_chi': alpha_pos,
                'alpha_neg_chi': alpha_neg,
                'alpha_diff': alpha_diff,
                'alpha_ratio': alpha_pos / max(alpha_neg, 1e-20),
                'angular_dist_max_deg': ang_dist_max,
                'angular_dist_min_deg': ang_dist_min,
                'closure_pos': cerr_pos_max,
                'trace_pos': terr_pos_max,
                'closure_neg': cerr_neg_max,
                'trace_neg': terr_neg_max,
            })

        ustar_data = orient_data.get('u_star_v_peak', {})
        alpha_pos = ustar_data.get('alpha_pos', 0)
        alpha_neg = ustar_data.get('alpha_neg', 0)
        ang_max = ustar_data.get('angular_dist_max_deg', 0)
        ang_min = ustar_data.get('angular_dist_min_deg', 0)

        amp_change = abs(alpha_pos - alpha_neg) / max(alpha_pos, 1e-20)

        morph_u = np.linspace(-4, 4, 81)
        pos_chi_alpha = np.zeros(81)
        neg_chi_alpha = np.zeros(81)
        pos_closure = ustar_data.get('closure_pos', 0)
        pos_trace = ustar_data.get('trace_pos', 0)
        neg_closure = ustar_data.get('closure_neg', 0)
        neg_trace = ustar_data.get('trace_neg', 0)
        if item1_results is not None and ci < len(item1_results):
            pos_var = item1_results[ci].get('variants', {}).get('+chi', {})
            neg_var = item1_results[ci].get('variants', {}).get('-chi', {})
            if 'alpha' in pos_var:
                pos_chi_alpha = pos_var['alpha']
                morph_u = np.linspace(-4, 4, len(pos_chi_alpha))
                pos_closure = pos_var.get('yield_closure_err', pos_closure)
                pos_trace = pos_var.get('trace_diagnostic_err', pos_trace)
            if 'alpha' in neg_var:
                neg_chi_alpha = neg_var['alpha']
                neg_closure = neg_var.get('yield_closure_err', neg_closure)
                neg_trace = neg_var.get('trace_diagnostic_err', neg_trace)
        morph_pos = classify_morphology_relaxed(
            morph_u, pos_chi_alpha, pos_closure, pos_trace)
        morph_neg = classify_morphology_relaxed(
            morph_u, neg_chi_alpha, neg_closure, neg_trace)
        morph_changed = morph_pos != morph_neg

        orient_changed = ang_max > 15.0 or ang_min > 15.0

        changes = []
        if amp_change > 0.1:
            changes.append('amplitude')
        if morph_changed:
            changes.append('morphology')
        if orient_changed:
            changes.append('orientation_address')

        handedness_summary = ' + '.join(changes) if changes else 'negligible'
        print(f'    Handedness summary: {handedness_summary}')
        print(f'      amp_change={amp_change:.3f} morph_changed={morph_changed} '
              f'orient_changed={orient_changed}')

        fold_score_pos = float('nan')
        fold_score_neg = float('nan')
        phi_deg = np.degrees(cand['phi'])

        if abs(phi_deg - 120.0) < 5.0:
            print(f'    Fold-symmetry test (phi~2pi/3):')
            y1_pos_star = ustar_data.get('y1_pos', np.zeros(N_ORIENT))
            y1_neg_star = ustar_data.get('y1_neg', np.zeros(N_ORIENT))

            Rz = np.array([
                [np.cos(2*np.pi/3), -np.sin(2*np.pi/3), 0],
                [np.sin(2*np.pi/3),  np.cos(2*np.pi/3), 0],
                [0, 0, 1],
            ])
            pts_rotated = (Rz @ pts.T).T

            from scipy.spatial import cKDTree
            tree = cKDTree(pts)
            _, nn_idx = tree.query(pts_rotated)

            y1_pos_rotated = y1_pos_star[nn_idx]
            y1_neg_rotated = y1_neg_star[nn_idx]

            corr_pos = float(np.corrcoef(y1_pos_star, y1_pos_rotated)[0, 1])
            corr_neg = float(np.corrcoef(y1_neg_star, y1_neg_rotated)[0, 1])
            rms_pos = float(np.sqrt(np.mean((y1_pos_star - y1_pos_rotated)**2)))
            rms_neg = float(np.sqrt(np.mean((y1_neg_star - y1_neg_rotated)**2)))

            fold_score_pos = corr_pos
            fold_score_neg = corr_neg
            print(f'      +chi: corr={corr_pos:.4f} rms={rms_pos:.6f}')
            print(f'      -chi: corr={corr_neg:.4f} rms={rms_neg:.6f}')

            csv_rows.append({
                'candidate_idx': cand['idx'],
                'chi_deg': chi_deg,
                'test_point': 'fold_symmetry_pos',
                'u': ustar_data.get('u', 0),
                'v': ustar_data.get('v', 0),
                'alpha_pos_chi': 0, 'alpha_neg_chi': 0,
                'alpha_diff': 0, 'alpha_ratio': 0,
                'angular_dist_max_deg': 0, 'angular_dist_min_deg': 0,
                'closure_pos': 0, 'trace_pos': 0,
                'closure_neg': 0, 'trace_neg': 0,
                'fold_corr': corr_pos, 'fold_rms': rms_pos,
            })
            csv_rows.append({
                'candidate_idx': cand['idx'],
                'chi_deg': chi_deg,
                'test_point': 'fold_symmetry_neg',
                'u': ustar_data.get('u', 0),
                'v': ustar_data.get('v', 0),
                'alpha_pos_chi': 0, 'alpha_neg_chi': 0,
                'alpha_diff': 0, 'alpha_ratio': 0,
                'angular_dist_max_deg': 0, 'angular_dist_min_deg': 0,
                'closure_pos': 0, 'trace_pos': 0,
                'closure_neg': 0, 'trace_neg': 0,
                'fold_corr': corr_neg, 'fold_rms': rms_neg,
            })

        results.append({
            'idx': cand['idx'],
            'params': cand,
            'orient_data': orient_data,
            'handedness_summary': handedness_summary,
            'amp_change_frac': amp_change,
            'morph_changed': morph_changed,
            'orient_changed': orient_changed,
            'fold_score_pos': fold_score_pos,
            'fold_score_neg': fold_score_neg,
        })

    return results, csv_rows


def item4_5site_ring(item2_results):
    from .toy_3d_geometry import fibonacci_sphere_pts, u_to_rates
    from .orientation_grid import fibonacci_sphere
    from scipy.linalg import solve as _dense_solve
    from numpy import kron

    print('\n' + '=' * 70)
    print('ITEM 4 (OPTIONAL): 5-site ring sanity check')
    print('=' * 70)

    cand = CANDIDATES[0]
    print(f'  Using top candidate: idx={cand["idx"]} chi={np.degrees(cand["chi"]):.0f}deg')

    n_sites = 5
    d_int = n_sites
    d_full = n_sites + 2

    def helix_site_vectors_5(phi, pitch):
        vecs = np.array([
            [np.cos(j * phi), np.sin(j * phi), pitch * j]
            for j in range(n_sites)
        ], dtype=float)
        norms = np.linalg.norm(vecs, axis=1, keepdims=True)
        norms = np.where(norms < 1e-12, 1.0, norms)
        return vecs / norms

    def _commutator_super(H):
        d = H.shape[0]
        I = np.eye(d, dtype=complex)
        return -1j * (kron(H, I) - kron(I, H.T))

    def _anticommutator_super(A):
        d = A.shape[0]
        I = np.eye(d, dtype=complex)
        return -0.5 * (kron(A, I) + kron(I, A.T))

    def build_5site_H(n_vec, t_val, eta, phi, pitch, chi):
        r_vecs = helix_site_vectors_5(phi, pitch)
        n_arr = np.array([float(n_vec[0]), float(n_vec[1]), float(n_vec[2])])
        eps = eta * (r_vecs @ n_arr)
        H = np.diag(eps.astype(complex))
        for j in range(n_sites - 1):
            H[j, j+1] += t_val
            H[j+1, j] += t_val
        phase = np.exp(1j * chi)
        H[0, n_sites-1] += t_val * phase
        H[n_sites-1, 0] += t_val * np.conj(phase)
        return H

    def solve_5site_yields(n_vec, t_val, eta, phi, pitch, chi, k1, k2):
        H = build_5site_H(n_vec, t_val, eta, phi, pitch, chi)
        P1 = np.zeros((d_int, d_int), dtype=complex)
        P1[1, 1] = 1.0
        P2 = np.zeros((d_int, d_int), dtype=complex)
        P2[4, 4] = 1.0

        L = _commutator_super(H) + _anticommutator_super(k1 * P1 + k2 * P2)
        rho0 = np.zeros(d_int * d_int, dtype=complex)
        rho0[0] = 1.0

        rho_int = _dense_solve(-L, rho0)
        Y1 = k1 * float(np.real(rho_int[d_int + 1]))
        Y2 = k2 * float(np.real(rho_int[d_int * 4 + 4]))
        closure_err = abs(Y1 + Y2 - 1.0)
        trace_err = max(abs(float(np.imag(rho_int[0]))),
                        abs(float(np.imag(rho_int[d_int + 1]))),
                        abs(float(np.imag(rho_int[d_int * 4 + 4]))))
        return Y1, Y2, closure_err, trace_err

    pts = fibonacci_sphere(N_ORIENT)
    uv_data = item2_results[0] if item2_results else None
    v_peak = uv_data['peak_v'] if uv_data else 0.5

    u_5site = np.linspace(-4, 4, 81)
    v_5site = np.linspace(v_peak - 1.5, v_peak + 1.5, 61)
    t_val = cand['t']

    n_total = len(u_5site) * len(v_5site)
    est_per_point = 0.002
    est_minutes = n_total * N_ORIENT * est_per_point / 60.0
    print(f'  Estimated runtime: {est_minutes:.1f} min for {n_total} grid points x {N_ORIENT} orientations')

    if est_minutes > 90:
        print(f'  SKIPPING: estimated runtime {est_minutes:.1f} min exceeds 90 min limit')
        return {'skipped': True, 'reason': f'estimated runtime {est_minutes:.1f} min > 90 min'}

    alpha_uv = np.zeros((len(u_5site), len(v_5site)))
    closure_max_5 = 0.0
    trace_max_5 = 0.0
    n_fail_5 = 0

    t0 = time.time()
    total_pts = len(u_5site) * len(v_5site)
    done = 0

    for vi in range(len(v_5site)):
        k0_v = t_val * (10.0 ** v_5site[vi])
        for ui in range(len(u_5site)):
            r = 10.0 ** u_5site[ui]
            k1 = k0_v * np.sqrt(r)
            k2 = k0_v / np.sqrt(r)

            y1_vals = np.zeros(N_ORIENT)
            pt_cerr = 0.0
            pt_terr = 0.0
            for oi, nvec in enumerate(pts):
                Y1, Y2, cerr, terr = solve_5site_yields(
                    nvec, t_val, cand['eta'], cand['phi'], cand['pitch'],
                    cand['chi'], k1, k2,
                )
                y1_vals[oi] = Y1
                pt_cerr = max(pt_cerr, cerr)
                pt_terr = max(pt_terr, terr)

            alpha_uv[ui, vi] = float(y1_vals.max() - y1_vals.min())
            closure_max_5 = max(closure_max_5, pt_cerr)
            trace_max_5 = max(trace_max_5, pt_terr)
            if pt_cerr > CLOSURE_THRESHOLD:
                n_fail_5 += 1

            done += 1
            if done % 500 == 0:
                elapsed = time.time() - t0
                eta_min = elapsed / done * (total_pts - done) / 60.0
                print(f'    progress: {done}/{total_pts} ({100*done/total_pts:.0f}%) '
                      f'elapsed={elapsed/60:.1f}min ETA={eta_min:.1f}min')

    dt = time.time() - t0

    fail_mask = np.zeros_like(alpha_uv, dtype=bool)
    alpha_masked = alpha_uv.copy()

    if np.any(np.isfinite(alpha_masked)):
        safe = np.where(np.isfinite(alpha_masked), alpha_masked, -np.inf)
        peak_loc = np.unravel_index(np.argmax(safe), alpha_masked.shape)
        peak_5 = float(alpha_masked[peak_loc[0], peak_loc[1]])
        peak_u_5 = float(u_5site[peak_loc[0]])
        peak_v_5 = float(v_5site[peak_loc[1]])
    else:
        peak_5, peak_u_5, peak_v_5 = 0.0, 0.0, 0.0

    comps_50 = _analyze_components(alpha_masked, u_5site, v_5site, 0.50, 'relative', fail_mask)
    comp_types = [c['comp_class'] for c in comps_50]

    print(f'  Done in {dt/60:.1f} min. peak={peak_5:.4f} at (u={peak_u_5:.2f}, v={peak_v_5:.2f})')
    print(f'  closure_max={closure_max_5:.2e} trace_max={trace_max_5:.2e} n_fail={n_fail_5}')
    print(f'  Components @50%: {comp_types}')

    three_site_peak = item2_results[0]['peak_2d'] if item2_results else 0.0
    persists = peak_5 > 0.01

    print(f'  3-site peak={three_site_peak:.4f} vs 5-site peak={peak_5:.4f}')
    print(f'  Structure {"persists" if persists else "does not persist"} in 5-site ring')

    return {
        'skipped': False,
        'alpha_uv': alpha_uv,
        'u_5site': u_5site,
        'v_5site': v_5site,
        'peak_5site': peak_5,
        'peak_u': peak_u_5,
        'peak_v': peak_v_5,
        'closure_max': closure_max_5,
        'trace_max': trace_max_5,
        'n_fail': n_fail_5,
        'component_types_50': comp_types,
        'three_site_peak': three_site_peak,
        'persists': persists,
        'runtime_min': dt / 60.0,
    }


def generate_figures(item1_results, item1_u_grid, item2_results, item3_results, item4_result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    print('\n' + '=' * 70)
    print('Generating figures')
    print('=' * 70)

    fig1, axes1 = plt.subplots(1, 3, figsize=(18, 5))
    for ci, cr in enumerate(item1_results):
        ax = axes1[ci]
        for var_name in ['+chi', '-chi', 'chi=0']:
            vd = cr['variants'][var_name]
            style = '-' if var_name == '+chi' else ('--' if var_name == '-chi' else ':')
            color = 'blue' if var_name == '+chi' else ('red' if var_name == '-chi' else 'green')
            lw = 1.5 if var_name == '+chi' else 1.0
            label = f'{var_name} ({vd["morph_label"][:20]})'
            ax.plot(item1_u_grid, vd['alpha'], style, color=color, lw=lw, label=label)

        ax.set_xlabel('u = log10(k1/k2)')
        ax.set_ylabel('alpha(u)')
        chi_d = np.degrees(cr['params']['chi'])
        ax.set_title(f'Candidate {ci+1}: idx={cr["idx"]}\n'
                     f'chi={chi_d:.0f}deg t={cr["params"]["t"]} pitch={cr["params"]["pitch"]}',
                     fontsize=9)
        ax.legend(fontsize=6, loc='best')
        ax.grid(True, alpha=0.3)

        trace_info = cr['variants']['chi=0'].get('trace_informational', False)
        old_fail = cr['variants']['chi=0'].get('numerical_failure_old_rule', False)
        new_fail = cr['variants']['chi=0'].get('numerical_failure_new_rule', False)
        if old_fail and not new_fail:
            ax.text(0.02, 0.98, 'chi=0 RECLASSIFIED\n(was NUMERICAL FAILURE\nunder old trace rule)',
                    transform=ax.transAxes, fontsize=6, va='top',
                    bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))

    plt.suptitle('Item 1: chi=0 Matched Controls (relaxed trace threshold)', fontsize=12, fontweight='bold')
    plt.tight_layout()
    p1 = f'{FIGURES_DIR}/focused_chi0_controls.png'
    plt.savefig(p1, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p1}')

    n_cand = len(item2_results)
    fig2, axes2 = plt.subplots(n_cand, 4, figsize=(22, 5 * n_cand))
    if n_cand == 1:
        axes2 = axes2.reshape(1, -1)

    for ci, r2 in enumerate(item2_results):
        ax = axes2[ci, 0]
        alpha_m = r2['scan']['alpha_masked']
        u_ref = r2['u_refined']
        v_ref = r2['v_refined']
        im = ax.imshow(alpha_m.T, origin='lower', aspect='auto',
                       extent=[u_ref[0], u_ref[-1], v_ref[0], v_ref[-1]],
                       cmap='inferno')
        plt.colorbar(im, ax=ax, label='alpha', shrink=0.8)
        ax.plot(r2['peak_u'], r2['peak_v'], 'c*', ms=10)
        ax.set_xlabel('u = log10(k1/k2)', fontsize=8)
        ax.set_ylabel('v = log10(k0/t)', fontsize=8)
        chi_d = np.degrees(r2['params']['chi'])
        ax.set_title(f'Cand {ci+1} idx={r2["idx"]} chi={chi_d:.0f}deg\n'
                     f'peak={r2["peak_2d"]:.4f} at (u={r2["peak_u"]:.2f},v={r2["peak_v"]:.2f})',
                     fontsize=8)

        ax = axes2[ci, 1]
        trace_map = r2['scan']['trace_uv']
        im2 = ax.imshow(np.log10(np.maximum(trace_map.T, 1e-20)), origin='lower', aspect='auto',
                        extent=[u_ref[0], u_ref[-1], v_ref[0], v_ref[-1]],
                        cmap='RdYlGn_r')
        plt.colorbar(im2, ax=ax, label='log10(trace_err)', shrink=0.8)
        ax.set_xlabel('u', fontsize=8)
        ax.set_ylabel('v', fontsize=8)
        ax.set_title(f'Trace diagnostic map\nmax={r2["scan"]["trace_max"]:.2e}', fontsize=8)

        ax = axes2[ci, 2]
        s_vp = r2['slices']['v_peak']
        s_vz = r2['slices']['v_zero']
        ax.plot(u_ref, np.nan_to_num(s_vp['data'], nan=0.0), 'b-', lw=1.2,
                label=f'v=v_peak ({s_vp["metrics"]["morph_class"][:15]})')
        ax.plot(u_ref, np.nan_to_num(s_vz['data'], nan=0.0), 'r--', lw=1.0,
                label=f'v=0 ({s_vz["metrics"]["morph_class"][:15]})')
        ax.set_xlabel('u', fontsize=8)
        ax.set_ylabel('alpha', fontsize=8)
        ax.set_title('1D slices alpha(u)', fontsize=8)
        ax.legend(fontsize=6)
        ax.grid(True, alpha=0.3)

        ax = axes2[ci, 3]
        s_us = r2['slices']['u_star']
        ax.plot(v_ref, np.nan_to_num(s_us['data'], nan=0.0), 'g-', lw=1.2,
                label=f'u=u* ({s_us["metrics"]["morph_class"][:15]})')
        ax.set_xlabel('v = log10(k0/t)', fontsize=8)
        ax.set_ylabel('alpha', fontsize=8)
        ax.set_title('1D slice alpha(v) at u=u*', fontsize=8)
        ax.legend(fontsize=6)
        ax.grid(True, alpha=0.3)

    plt.suptitle('Item 2: Refined 2D alpha(u,v) Maps', fontsize=12, fontweight='bold')
    plt.tight_layout()
    p2 = f'{FIGURES_DIR}/focused_refined_uv_maps.png'
    plt.savefig(p2, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p2}')

    from .orientation_grid import fibonacci_angles
    theta_grid, phi_grid = fibonacci_angles(N_ORIENT)

    fig3, axes3 = plt.subplots(n_cand, 4, figsize=(24, 5 * n_cand))
    if n_cand == 1:
        axes3 = axes3.reshape(1, -1)

    for ci, r3 in enumerate(item3_results):
        od = r3['orient_data'].get('u_star_v_peak', {})

        ax = axes3[ci, 0]
        if 'y1_pos' in od:
            sc = ax.scatter(np.degrees(phi_grid), np.degrees(theta_grid),
                           c=od['y1_pos'], s=12, cmap='coolwarm', alpha=0.8)
            plt.colorbar(sc, ax=ax, label='Y1', shrink=0.7)
        ax.set_xlabel('phi (deg)', fontsize=7)
        ax.set_ylabel('theta (deg)', fontsize=7)
        chi_d = np.degrees(r3['params']['chi'])
        ax.set_title(f'Cand {ci+1} +chi={chi_d:.0f}deg\nalpha={od.get("alpha_pos",0):.4f}', fontsize=8)

        ax = axes3[ci, 1]
        if 'y1_neg' in od:
            sc = ax.scatter(np.degrees(phi_grid), np.degrees(theta_grid),
                           c=od['y1_neg'], s=12, cmap='coolwarm', alpha=0.8)
            plt.colorbar(sc, ax=ax, label='Y1', shrink=0.7)
        ax.set_xlabel('phi (deg)', fontsize=7)
        ax.set_ylabel('theta (deg)', fontsize=7)
        ax.set_title(f'Cand {ci+1} -chi={chi_d:.0f}deg\nalpha={od.get("alpha_neg",0):.4f}', fontsize=8)

        ax = axes3[ci, 2]
        if 'y1_pos' in od and 'y1_neg' in od:
            diff = od['y1_pos'] - od['y1_neg']
            sc = ax.scatter(np.degrees(phi_grid), np.degrees(theta_grid),
                           c=diff, s=12, cmap='RdBu', alpha=0.8)
            plt.colorbar(sc, ax=ax, label='Y1(+chi) - Y1(-chi)', shrink=0.7)
        ax.set_xlabel('phi (deg)', fontsize=7)
        ax.set_ylabel('theta (deg)', fontsize=7)
        ax.set_title(f'Handedness difference\nang_max={od.get("angular_dist_max_deg",0):.1f}deg '
                     f'ang_min={od.get("angular_dist_min_deg",0):.1f}deg', fontsize=7)

        ax = axes3[ci, 3]
        pt_names = ['u_star_v_peak', 'u_low_v_peak', 'u_high_v_peak', 'u_star_v_zero']
        pt_short = ['u*,v_pk', 'u_lo,v_pk', 'u_hi,v_pk', 'u*,v=0']
        alpha_p = [r3['orient_data'].get(pn, {}).get('alpha_pos', 0) for pn in pt_names]
        alpha_n = [r3['orient_data'].get(pn, {}).get('alpha_neg', 0) for pn in pt_names]
        x = np.arange(len(pt_short))
        ax.bar(x - 0.15, alpha_p, 0.3, label='+chi', color='steelblue')
        ax.bar(x + 0.15, alpha_n, 0.3, label='-chi', color='salmon')
        ax.set_xticks(x)
        ax.set_xticklabels(pt_short, fontsize=6)
        ax.set_ylabel('alpha', fontsize=8)
        ax.set_title(f'Amplitude: +chi vs -chi\n{r3["handedness_summary"]}', fontsize=8)
        ax.legend(fontsize=6)

    plt.suptitle('Item 3: Handedness / Orientation-Address Test', fontsize=12, fontweight='bold')
    plt.tight_layout()
    p3 = f'{FIGURES_DIR}/focused_orientation_handedness.png'
    plt.savefig(p3, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p3}')


def save_outputs(item1_results, item1_u_grid, item2_results, item2_comp_rows,
                 item3_results, item3_csv_rows, item4_result, elapsed):
    print('\n' + '=' * 70)
    print('Saving outputs')
    print('=' * 70)

    csv_rows = []
    for cr in item1_results:
        for var_name, vd in cr['variants'].items():
            csv_rows.append({
                'item': 1,
                'candidate_idx': cr['idx'],
                'chi_label': var_name,
                'chi_deg': vd['chi_deg'],
                'morph_label': vd['morph_label'],
                'u_star': vd['u_star'],
                'fwhm': vd['fwhm'],
                'peak_amplitude': vd['peak_amplitude'],
                'area': vd['area'],
                'n_sign_changes': vd['n_sign_changes'],
                'yield_closure_err': vd['yield_closure_err'],
                'trace_diagnostic_err': vd['trace_diagnostic_err'],
                'max_negative_population': vd['max_negative_population'],
                'numerical_failure_new_rule': vd['numerical_failure_new_rule'],
                'numerical_failure_old_rule': vd['numerical_failure_old_rule'],
                'trace_informational': vd['trace_informational'],
            })

    path_csv = f'{RESULTS_DIR}/focused_cleanup_metrics.csv'
    if csv_rows:
        all_keys = sorted(set().union(*(r.keys() for r in csv_rows)))
        with open(path_csv, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=all_keys, restval='')
            w.writeheader()
            w.writerows(csv_rows)
        print(f'  Saved: {path_csv} ({len(csv_rows)} rows)')

    path_comp = f'{RESULTS_DIR}/focused_uv_component_metrics.csv'
    if item2_comp_rows:
        all_keys = sorted(set().union(*(r.keys() for r in item2_comp_rows)))
        with open(path_comp, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=all_keys, restval='')
            w.writeheader()
            w.writerows(item2_comp_rows)
        print(f'  Saved: {path_comp} ({len(item2_comp_rows)} rows)')

    path_orient = f'{RESULTS_DIR}/focused_orientation_handedness.csv'
    if item3_csv_rows:
        all_keys = sorted(set().union(*(r.keys() for r in item3_csv_rows)))
        with open(path_orient, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=all_keys, restval='')
            w.writeheader()
            w.writerows(item3_csv_rows)
        print(f'  Saved: {path_orient} ({len(item3_csv_rows)} rows)')

    npz_data = {
        'u_grid_1d': item1_u_grid,
    }
    for cr in item1_results:
        idx = cr['idx']
        for var_name, vd in cr['variants'].items():
            safe_name = var_name.replace('+', 'pos').replace('-', 'neg').replace('=', '_')
            npz_data[f'alpha_1d_{idx}_{safe_name}'] = vd['alpha']

    for r2 in item2_results:
        idx = r2['idx']
        npz_data[f'u_refined_{idx}'] = r2['u_refined']
        npz_data[f'v_refined_{idx}'] = r2['v_refined']
        npz_data[f'alpha_uv_{idx}'] = r2['scan']['alpha_uv']
        npz_data[f'alpha_masked_{idx}'] = r2['scan']['alpha_masked']
        npz_data[f'closure_uv_{idx}'] = r2['scan']['closure_uv']
        npz_data[f'trace_uv_{idx}'] = r2['scan']['trace_uv']

    for r3 in item3_results:
        idx = r3['idx']
        for pt_name, od in r3['orient_data'].items():
            if 'y1_pos' in od:
                npz_data[f'y1_pos_{idx}_{pt_name}'] = od['y1_pos']
            if 'y1_neg' in od:
                npz_data[f'y1_neg_{idx}_{pt_name}'] = od['y1_neg']

    if item4_result and not item4_result.get('skipped', True):
        npz_data['alpha_uv_5site'] = item4_result['alpha_uv']
        npz_data['u_5site'] = item4_result['u_5site']
        npz_data['v_5site'] = item4_result['v_5site']

    npz_data['metadata'] = _jdump({
        'task': 'Task #15 focused cleanup',
        'candidates': [c['idx'] for c in CANDIDATES],
        'closure_threshold': CLOSURE_THRESHOLD,
        'trace_diag_threshold': TRACE_DIAG_THRESHOLD,
        'n_orient': N_ORIENT,
        'elapsed_sec': elapsed,
        'item4_run': not item4_result.get('skipped', True) if item4_result else False,
    })

    path_npz = f'{RESULTS_DIR}/focused_cleanup_metrics.npz'
    _savez(path_npz, **npz_data)
    print(f'  Saved: {path_npz}')

    path_uv_npz = f'{RESULTS_DIR}/focused_refined_uv_maps.npz'
    uv_npz_data = {}
    for r2 in item2_results:
        idx = r2['idx']
        uv_npz_data[f'u_{idx}'] = r2['u_refined']
        uv_npz_data[f'v_{idx}'] = r2['v_refined']
        uv_npz_data[f'alpha_{idx}'] = r2['scan']['alpha_uv']
        uv_npz_data[f'masked_{idx}'] = r2['scan']['alpha_masked']
    _savez(path_uv_npz, **uv_npz_data)
    print(f'  Saved: {path_uv_npz}')


def write_report(item1_results, item2_results, item2_comp_rows,
                 item3_results, item3_csv_rows, item4_result, elapsed):
    print('\n' + '=' * 70)
    print('Writing report')
    print('=' * 70)

    lines = [
        '# TOY 3D GEOMETRY FOCUSED CLEANUP',
        '',
        f'*Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}*',
        f'*Elapsed: {elapsed / 60:.1f} min*',
        '',
        '**Raw data only. No manuscript conclusions drawn.**',
        '',
        '---',
        '',
        '## 1. Purpose',
        '',
        'Focused cleanup of Task #14 morphology atlas results. Three diagnostic gaps addressed:',
        '1. Ring chi=0 may have been falsely classified as NUMERICAL FAILURE due to strict trace threshold',
        '2. 2D alpha(u,v) maps need adaptive refinement around high-response bands',
        '3. Handedness effects under chi -> -chi need separation into amplitude/morphology/orientation changes',
        '',
        '## 2. Inputs Used',
        '',
        '- Task #14 morphology atlas results',
        '- Top 3 ring candidates: idx=' + ', '.join(str(c['idx']) for c in CANDIDATES),
        f'- Yield closure threshold: {CLOSURE_THRESHOLD:.0e}',
        f'- Trace diagnostic threshold: {TRACE_DIAG_THRESHOLD:.0e} (informational only)',
        f'- Old trace threshold: {TRACE_STRICT_OLD:.0e} (was hard fail)',
        f'- Orientation grid: N={N_ORIENT} Fibonacci sphere',
        '',
        '## 3. Thresholds and Classification Rules',
        '',
        '| Parameter | Value | Role |',
        '|-----------|-------|------|',
        f'| yield_closure_threshold | {CLOSURE_THRESHOLD:.0e} | Hard fail: NUMERICAL FAILURE if exceeded |',
        f'| trace_diagnostic_threshold | {TRACE_DIAG_THRESHOLD:.0e} | Informational only; logged but not a failure gate |',
        f'| old trace threshold | {TRACE_STRICT_OLD:.0e} | Was hard fail in Task #14; now relaxed |',
        '',
        'NUMERICAL FAILURE classification requires yield_closure_err > 1e-10 or solver exception.',
        'trace_diagnostic_err between 1e-12 and 1e-9 is reported separately as informational.',
        '',
    ]

    lines.append('## 4. chi=0 Re-analysis')
    lines.append('')
    for cr in item1_results:
        idx = cr['idx']
        chi_d = np.degrees(cr['params']['chi'])
        lines.append(f'### Candidate idx={idx} (chi={chi_d:.0f}deg)')
        lines.append('')
        lines.append('| Variant | Morph Label | u* | FWHM | Peak alpha | Area | Sign changes | Closure err | Trace err | Fail (new) | Fail (old) | Trace info |')
        lines.append('|---------|------------|-----|------|------------|------|-------------|------------|-----------|------------|------------|------------|')
        for var_name in ['+chi', '-chi', 'chi=0']:
            vd = cr['variants'][var_name]
            lines.append(
                f'| {var_name} | {vd["morph_label"]} | {vd["u_star"]:+.2f} | {vd["fwhm"]:.2f} | '
                f'{vd["peak_amplitude"]:.4f} | {vd["area"]:.4f} | {vd["n_sign_changes"]} | '
                f'{vd["yield_closure_err"]:.2e} | {vd["trace_diagnostic_err"]:.2e} | '
                f'{vd["numerical_failure_new_rule"]} | {vd["numerical_failure_old_rule"]} | '
                f'{vd["trace_informational"]} |'
            )
        lines.append('')

    lines.append('## 5. +chi vs -chi vs 0 Matched Curves')
    lines.append('')
    for cr in item1_results:
        idx = cr['idx']
        vp = cr['variants'].get('+chi', {})
        vn = cr['variants'].get('-chi', {})
        v0 = cr['variants'].get('chi=0', {})
        old_fail = v0.get('numerical_failure_old_rule', False)
        new_fail = v0.get('numerical_failure_new_rule', False)
        reclassified = old_fail and not new_fail
        lines.append(f'- idx={idx}: +chi produces {vp.get("morph_label","?")}, '
                     f'-chi produces {vn.get("morph_label","?")}, '
                     f'chi=0 produces {v0.get("morph_label","?")}')
        if reclassified:
            lines.append(f'  - chi=0 was NUMERICAL FAILURE under old trace rule (1e-12), '
                         f'reclassified to {v0.get("morph_label","?")} under relaxed rule (1e-9 informational)')
        lines.append('')

    lines.append('## 6. Refined 2D alpha(u,v) Maps')
    lines.append('')
    for r2 in item2_results:
        idx = r2['idx']
        chi_d = np.degrees(r2['params']['chi'])
        lines.append(f'### Candidate idx={idx} (chi={chi_d:.0f}deg)')
        lines.append(f'- Grid: u [{r2["u_refined"][0]:.1f},{r2["u_refined"][-1]:.1f}] x '
                     f'v [{r2["v_refined"][0]:.2f},{r2["v_refined"][-1]:.2f}] '
                     f'({len(r2["u_refined"])}x{len(r2["v_refined"])} = {len(r2["u_refined"])*len(r2["v_refined"])} points)')
        lines.append(f'- Peak alpha = {r2["peak_2d"]:.4f} at (u={r2["peak_u"]:.2f}, v={r2["peak_v"]:.2f})')
        lines.append(f'- Closure max = {r2["scan"]["closure_max"]:.2e}, Trace max = {r2["scan"]["trace_max"]:.2e}')
        lines.append(f'- Failed points: {r2["scan"]["n_fail"]}')
        lines.append('')

    lines.append('## 7. Connected Component Metrics')
    lines.append('')
    lines.append('| Candidate | Threshold | Type | Components | Largest class | Largest area | Touches boundary |')
    lines.append('|-----------|-----------|------|-----------|--------------|-------------|-----------------|')
    for r2 in item2_results:
        for (thresh, ttype), comps in r2['components'].items():
            largest = max(comps, key=lambda c: c['area_cells'])
            lines.append(
                f'| {r2["idx"]} | {thresh:.4f} | {ttype} | {len(comps)} | '
                f'{largest["comp_class"]} | {largest["area_cells"]} | {largest["touches_boundary"]} |'
            )
    lines.append('')

    lines.append('## 8. 1D Slices from Refined 2D Maps')
    lines.append('')
    for r2 in item2_results:
        idx = r2['idx']
        lines.append(f'### Candidate idx={idx}')
        lines.append('')
        lines.append('| Slice | Peak | Peak loc | FWHM | Morph class | Boundary flag |')
        lines.append('|-------|------|----------|------|-------------|---------------|')
        for sname, sdata in r2['slices'].items():
            m = sdata['metrics']
            lines.append(f'| {m["slice_label"]} | {m["peak"]:.4f} | {m["peak_loc"]:.2f} | '
                         f'{m["fwhm"]:.2f} | {m["morph_class"]} | {m["boundary_flag"]} |')
        lines.append('')

    lines.append('## 9. Handedness Orientation-Address Analysis')
    lines.append('')
    for r3 in item3_results:
        idx = r3['idx']
        chi_d = np.degrees(r3['params']['chi'])
        lines.append(f'### Candidate idx={idx} (chi={chi_d:.0f}deg)')
        lines.append(f'- Handedness summary: **{r3["handedness_summary"]}**')
        lines.append(f'- Amplitude change fraction: {r3["amp_change_frac"]:.3f}')
        lines.append(f'- Morphology changed: {r3["morph_changed"]}')
        lines.append(f'- Orientation address changed: {r3["orient_changed"]}')
        lines.append('')
        lines.append('| Test point | alpha(+chi) | alpha(-chi) | Diff | Ang max (deg) | Ang min (deg) |')
        lines.append('|-----------|-------------|-------------|------|--------------|--------------|')
        for pt_name in ['u_star_v_peak', 'u_low_v_peak', 'u_high_v_peak', 'u_star_v_zero']:
            od = r3['orient_data'].get(pt_name, {})
            lines.append(f'| {pt_name} | {od.get("alpha_pos",0):.4f} | {od.get("alpha_neg",0):.4f} | '
                         f'{od.get("alpha_diff",0):.4f} | {od.get("angular_dist_max_deg",0):.1f} | '
                         f'{od.get("angular_dist_min_deg",0):.1f} |')
        lines.append('')

    lines.append('## 10. Fold-Symmetry Test')
    lines.append('')
    any_fold = False
    for r3 in item3_results:
        if not np.isnan(r3.get('fold_score_pos', float('nan'))):
            any_fold = True
            idx = r3['idx']
            lines.append(f'- idx={idx}: +chi fold correlation = {r3["fold_score_pos"]:.4f}, '
                         f'-chi fold correlation = {r3["fold_score_neg"]:.4f}')
    if not any_fold:
        lines.append('No candidates with phi ~ 2pi/3 tested for fold symmetry.')
        lines.append('(All candidates use phi = pi/2, which does not have 3-fold symmetry.)')
    lines.append('')

    lines.append('## 11. Optional 5-Site Ring Sanity Check')
    lines.append('')
    if item4_result is None or item4_result.get('skipped', True):
        reason = item4_result.get('reason', 'not attempted') if item4_result else 'not attempted'
        lines.append(f'Skipped: {reason}')
    else:
        lines.append(f'- 5-site ring variant of top candidate (idx={CANDIDATES[0]["idx"]})')
        lines.append(f'- Peak alpha: {item4_result["peak_5site"]:.4f} '
                     f'at (u={item4_result["peak_u"]:.2f}, v={item4_result["peak_v"]:.2f})')
        lines.append(f'- 3-site peak for comparison: {item4_result["three_site_peak"]:.4f}')
        lines.append(f'- Closure max: {item4_result["closure_max"]:.2e}')
        lines.append(f'- Trace max: {item4_result["trace_max"]:.2e}')
        lines.append(f'- Components @50%: {item4_result["component_types_50"]}')
        lines.append(f'- Structure {"persists" if item4_result["persists"] else "does not persist"} in 5-site ring')
        lines.append(f'- Runtime: {item4_result["runtime_min"]:.1f} min')
    lines.append('')

    lines.append('## 12. Raw Evidence Summary')
    lines.append('')

    any_reclass = False
    for cr in item1_results:
        v0 = cr['variants'].get('chi=0', {})
        if v0.get('numerical_failure_old_rule') and not v0.get('numerical_failure_new_rule'):
            any_reclass = True
            lines.append(f'A. idx={cr["idx"]}: chi=0 reclassified from NUMERICAL FAILURE to '
                         f'{v0.get("morph_label","?")} under corrected thresholds')
    if not any_reclass:
        lines.append('A. No chi=0 candidates were reclassified under corrected thresholds')
    lines.append('')

    for r3 in item3_results:
        lines.append(f'B. idx={r3["idx"]}: +chi and -chi differ in: {r3["handedness_summary"]}')
    lines.append('')

    for r2 in item2_results:
        comps_50 = r2['components'].get((0.50, 'relative'), [])
        types = [c['comp_class'] for c in comps_50]
        lines.append(f'C. idx={r2["idx"]}: refined 2D map @50% shows: {", ".join(types)}')
    lines.append('')

    lines.append('D. Top 3 candidates after cleanup: '
                 + ', '.join('idx=' + str(c['idx']) for c in CANDIDATES))
    lines.append('')

    for r2 in item2_results:
        s_vp = r2['slices']['v_peak']['metrics']
        s_vz = r2['slices']['v_zero']['metrics']
        same = s_vp['morph_class'] == s_vz['morph_class']
        lines.append(f'E. idx={r2["idx"]}: slice at v_peak={s_vp["morph_class"]} (peak={s_vp["peak"]:.4f}), '
                     f'slice at v=0={s_vz["morph_class"]} (peak={s_vz["peak"]:.4f}) '
                     f'{"SAME" if same else "DIFFERENT"} morphology')
    lines.append('')

    any_fold_2 = False
    for r3 in item3_results:
        if not np.isnan(r3.get('fold_score_pos', float('nan'))):
            any_fold_2 = True
            lines.append(f'F. idx={r3["idx"]}: fold-symmetry correlation +chi={r3["fold_score_pos"]:.4f} '
                         f'-chi={r3["fold_score_neg"]:.4f}')
    if not any_fold_2:
        lines.append('F. Fold-symmetry not applicable (phi=pi/2 candidates)')
    lines.append('')

    if item4_result and not item4_result.get('skipped', True):
        lines.append(f'G. 5-site ring: structure {"persists" if item4_result["persists"] else "does not persist"} '
                     f'(peak={item4_result["peak_5site"]:.4f} vs 3-site={item4_result["three_site_peak"]:.4f})')
    else:
        lines.append('G. 5-site ring: not run or skipped')
    lines.append('')

    lines.append('H. Generated files:')
    for f_name in [
        'focused_chi0_controls.png',
        'focused_refined_uv_maps.png',
        'focused_orientation_handedness.png',
        'focused_cleanup_metrics.csv',
        'focused_cleanup_metrics.npz',
        'focused_refined_uv_maps.npz',
        'focused_uv_component_metrics.csv',
        'focused_orientation_handedness.csv',
    ]:
        lines.append(f'  - {f_name}')
    lines.append('')

    lines.append('## 13. Open Questions')
    lines.append('')
    lines.append('1. Does the chi=0 reclassification change the overall morphology count?')
    lines.append('2. Are the BOUNDARY_MANIFOLD components in refined 2D maps genuine structure or grid-edge artifacts?')
    lines.append('3. Does the handedness orientation change persist across v values?')
    lines.append('4. Would higher N_orient (300+) change the fold-symmetry scores?')
    lines.append('5. Does the 5-site ring effect scale with ring size?')
    lines.append('')
    lines.append('---')
    lines.append('')
    lines.append('*Raw data only. No manuscript conclusions drawn.*')
    lines.append('')

    report_path = f'{DOCS_DIR}/TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md'
    with open(report_path, 'w') as f:
        f.write('\n'.join(lines))
    print(f'  Saved: {report_path}')

    manifest_lines = ['SHA256 Manifest — Task #15 Focused Cleanup', '']
    output_files = [
        f'{FIGURES_DIR}/focused_chi0_controls.png',
        f'{FIGURES_DIR}/focused_refined_uv_maps.png',
        f'{FIGURES_DIR}/focused_orientation_handedness.png',
        f'{RESULTS_DIR}/focused_cleanup_metrics.csv',
        f'{RESULTS_DIR}/focused_cleanup_metrics.npz',
        f'{RESULTS_DIR}/focused_refined_uv_maps.npz',
        f'{RESULTS_DIR}/focused_uv_component_metrics.csv',
        f'{RESULTS_DIR}/focused_orientation_handedness.csv',
        report_path,
    ]
    for fp in output_files:
        if os.path.exists(fp):
            h = _sha256(fp)
            manifest_lines.append(f'{h}  {fp}')
        else:
            manifest_lines.append(f'MISSING  {fp}')

    manifest_path = f'{DOCS_DIR}/SHA256_FOCUSED_CLEANUP_MANIFEST.txt'
    with open(manifest_path, 'w') as f:
        f.write('\n'.join(manifest_lines) + '\n')
    print(f'  Saved: {manifest_path}')


def main():
    t_start = time.time()
    print('=' * 70)
    print('TASK #15: Focused cleanup of Task #14 3D geometry results')
    print(f'  Workers: {N_WORKERS}  CPUs: {_phys}')
    print(f'  Closure threshold: {CLOSURE_THRESHOLD:.0e}')
    print(f'  Trace diagnostic threshold: {TRACE_DIAG_THRESHOLD:.0e} (informational)')
    print('  Candidates: ' + str([c['idx'] for c in CANDIDATES]))
    print('=' * 70)

    item1_results, item1_u_grid = item1_chi0_controls()
    item2_results, item2_comp_rows = item2_refined_2d_maps(item1_results)
    item3_results, item3_csv_rows = item3_handedness_orientation(item2_results, item1_results)

    items_ok = True
    item4_result = None
    if items_ok:
        try:
            item4_result = item4_5site_ring(item2_results)
        except Exception as e:
            print(f'\n  Item 4 failed: {e}')
            traceback.print_exc()
            item4_result = {'skipped': True, 'reason': f'exception: {str(e)}'}

    elapsed = time.time() - t_start
    print(f'\n  Total elapsed: {elapsed / 60:.1f} min')

    generate_figures(item1_results, item1_u_grid, item2_results, item3_results, item4_result)
    save_outputs(item1_results, item1_u_grid, item2_results, item2_comp_rows,
                 item3_results, item3_csv_rows, item4_result, elapsed)
    write_report(item1_results, item2_results, item2_comp_rows,
                 item3_results, item3_csv_rows, item4_result, elapsed)

    total = time.time() - t_start
    print(f'\n{"=" * 70}')
    print(f'TASK #15 COMPLETE in {total / 60:.1f} min')
    print('=' * 70)


if __name__ == '__main__':
    main()
