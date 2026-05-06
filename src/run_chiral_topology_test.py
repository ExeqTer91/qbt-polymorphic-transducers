"""
run_chiral_topology_test.py — Chiral/Phase-Bearing Topology Hypothesis Test

Hypothesis:
    The relevant 3D ingredient may be chiral/phase-bearing topology, not
    generic 3D anisotropy.

Compares five structural arms on matched parameter sets:
    1. tensor-only 3D coupling  (Model A)
    2. chain topology           (Model B, topology='chain')
    3. ring topology, chi = 0   (Model B, topology='ring', chi=0)
    4. ring topology, chi != 0  (Model B, topology='ring', chi=pi/6, pi/3)
    5. handedness reversal      (chi -> -chi)

Key diagnostic:
    If ring chi!=0 produces morphology classes absent in tensor-only, chain,
    and chi=0 controls, report this as raw evidence for phase/topology
    dependence.

Does NOT interpret results as manuscript conclusions.

Steps:
    1. Define matched parameter sets (shared t, eta, phi, pitch)
    2. Run all five arms through the 1D alpha(u) scan
    3. Apply strict 6-category classifier to each
    4. Run 2D (u,v) ratio-space scans for each arm
    5. Connected-component analysis on 2D maps
    6. Rate-scaling test (lambda = 0.1, 1, 10) for each arm
    7. Ensemble robustness (N=128, sigma=0.10, 0.15)
    8. Handedness symmetry test (chi vs -chi orientation overlap)
    9. Summary table: which morphologies are exclusive to ring+chi!=0?
   10. Figures, CSVs, NPZ, report

Usage:
    python -m src.v3.run_chiral_topology_test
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

U_GRID = np.linspace(-4.0, 4.0, 81)
U_2D = np.linspace(-4.0, 4.0, 81)
V_2D = np.linspace(-2.0, 2.0, 41)
N_ORIENT = 100
BOUNDARY_MARGIN_FRAC = 0.05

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

ARM_NAMES = [
    'tensor_3d',
    'chain',
    'ring_chi0',
    'ring_chi_pos',
    'ring_chi_neg',
]

ARM_LABELS = {
    'tensor_3d': 'Model A tensor-only',
    'chain': 'Model B chain',
    'ring_chi0': 'Model B ring chi=0',
    'ring_chi_pos': 'Model B ring chi>0',
    'ring_chi_neg': 'Model B ring chi<0',
}

CHI_VALUES = [np.pi / 6, np.pi / 3]

MATCHED_PARAM_SETS = [
    {'t': 1.0, 'eta': 0.1, 'phi': np.pi / 2, 'pitch': 0.2},
    {'t': 1.0, 'eta': 0.25, 'phi': np.pi / 2, 'pitch': 0.2},
    {'t': 1.0, 'eta': 0.5, 'phi': np.pi / 2, 'pitch': 0.2},
    {'t': 0.5, 'eta': 0.1, 'phi': np.pi / 2, 'pitch': 0.5},
    {'t': 0.5, 'eta': 0.25, 'phi': 2 * np.pi / 3, 'pitch': 0.2},
    {'t': 0.5, 'eta': 0.5, 'phi': 2 * np.pi / 3, 'pitch': 1.0},
    {'t': 1.0, 'eta': 0.1, 'phi': 2 * np.pi / 3, 'pitch': 0.5},
    {'t': 1.0, 'eta': 0.5, 'phi': np.pi / 2, 'pitch': 0.5},
]

MODEL_A_PARAM_MAP = {
    'Delta0': 0.5, 'gx0': 0.1, 'gy0': 0.05,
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


def _make_model_A_params(matched):
    return {
        'Delta0': MODEL_A_PARAM_MAP['Delta0'],
        'gx0': MODEL_A_PARAM_MAP['gx0'],
        'gy0': MODEL_A_PARAM_MAP['gy0'],
        'dz': matched['eta'],
        'ax': matched['t'],
        'ay': matched['pitch'],
    }


def _build_all_arms(matched, chi_val):
    arms = {}
    arms['tensor_3d'] = {
        'arm': 'tensor_3d',
        'model': 'A',
        'params': _make_model_A_params(matched),
    }
    arms['chain'] = {
        'arm': 'chain',
        'model': 'B',
        'params': {**matched, 'chi': 0.0, 'topology': 'chain'},
    }
    arms['ring_chi0'] = {
        'arm': 'ring_chi0',
        'model': 'B',
        'params': {**matched, 'chi': 0.0, 'topology': 'ring'},
    }
    arms['ring_chi_pos'] = {
        'arm': 'ring_chi_pos',
        'model': 'B',
        'params': {**matched, 'chi': chi_val, 'topology': 'ring'},
    }
    arms['ring_chi_neg'] = {
        'arm': 'ring_chi_neg',
        'model': 'B',
        'params': {**matched, 'chi': -chi_val, 'topology': 'ring'},
    }
    return arms


def step1_define_matched_sets():
    print('\n' + '=' * 60)
    print('STEP 1: Define matched parameter sets')
    print('=' * 60)

    all_test_configs = []
    for pi, matched in enumerate(MATCHED_PARAM_SETS):
        for chi_val in CHI_VALUES:
            arms = _build_all_arms(matched, chi_val)
            config = {
                'param_set_idx': pi,
                'matched_params': matched,
                'chi_val': chi_val,
                'chi_deg': np.degrees(chi_val),
                'arms': arms,
            }
            all_test_configs.append(config)
            if pi == 0:
                print(f'  ParamSet {pi} chi={np.degrees(chi_val):.0f}deg:')
                for arm_name, arm_data in arms.items():
                    print(f'    {arm_name}: model={arm_data["model"]} '
                          f'params={arm_data["params"]}')

    print(f'\n  Total test configs: {len(all_test_configs)} '
          f'({len(MATCHED_PARAM_SETS)} param sets x {len(CHI_VALUES)} chi values)')
    return all_test_configs


def step2_1d_scans(all_test_configs):
    from .toy_3d_geometry import scan_model_A, scan_model_B
    print('\n' + '=' * 60)
    print('STEP 2: Run all 1D alpha(u) scans')
    print('=' * 60)

    total_arms = sum(len(cfg['arms']) for cfg in all_test_configs)
    print(f'  Total scans: {total_arms}')

    for ci, cfg in enumerate(all_test_configs):
        chi_deg = cfg['chi_deg']
        pi = cfg['param_set_idx']
        print(f'\n  Config {ci}: ParamSet {pi}, chi={chi_deg:.0f}deg')

        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            p = arm['params']

            if arm['model'] == 'A':
                res = scan_model_A(p, U_GRID, N_ORIENT)
            else:
                res = scan_model_B(p, U_GRID, N_ORIENT)

            alpha = res['alpha']
            closure = res['closure_max_err']
            trace = res.get('trace_max_err', 0.0)
            morph_label, basin = classify_morphology(U_GRID, alpha, closure, trace)
            n_sign = count_deriv_sign_changes_strict(alpha)
            n_maxima = count_local_maxima(alpha)

            arm['alpha'] = alpha
            arm['closure'] = closure
            arm['trace'] = trace
            arm['morph_label'] = morph_label
            arm['basin'] = basin
            arm['n_sign_changes'] = n_sign
            arm['n_local_maxima'] = n_maxima

            b = basin
            print(f'    {arm_name:16s}: {morph_label:28s}  '
                  f'u*={b["u_star"]:+.2f}  FWHM={b["fwhm"]:.2f}  '
                  f'amp={b["peak_amplitude"]:.4f}  '
                  f'closure={closure:.2e}  trace={trace:.2e}')

    return all_test_configs


def step3_classify_summary(all_test_configs):
    print('\n' + '=' * 60)
    print('STEP 3: Classification summary across arms')
    print('=' * 60)

    arm_morph_counts = {arm: Counter() for arm in ARM_NAMES}
    for cfg in all_test_configs:
        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            arm_morph_counts[arm_name][arm['morph_label']] += 1

    total_per_arm = len(all_test_configs)
    print(f'\n  Morphology counts per arm (total {total_per_arm} configs each):')
    print(f'  {"Category":<28s}', end='')
    for arm_name in ARM_NAMES:
        print(f'  {arm_name:>12s}', end='')
    print()
    print('  ' + '-' * 28 + '  ' + '  '.join(['-' * 12] * len(ARM_NAMES)))

    for cat in STRICT_CATEGORIES:
        print(f'  {cat:<28s}', end='')
        for arm_name in ARM_NAMES:
            c = arm_morph_counts[arm_name].get(cat, 0)
            print(f'  {c:>12d}', end='')
        print()

    exclusive_to_ring_chi = set()
    ring_chi_cats = set(arm_morph_counts['ring_chi_pos'].keys()) | set(arm_morph_counts['ring_chi_neg'].keys())
    control_cats = set(arm_morph_counts['tensor_3d'].keys()) | \
                   set(arm_morph_counts['chain'].keys()) | \
                   set(arm_morph_counts['ring_chi0'].keys())

    for cat in ring_chi_cats:
        n_ring_chi = arm_morph_counts['ring_chi_pos'].get(cat, 0) + \
                     arm_morph_counts['ring_chi_neg'].get(cat, 0)
        n_control = arm_morph_counts['tensor_3d'].get(cat, 0) + \
                    arm_morph_counts['chain'].get(cat, 0) + \
                    arm_morph_counts['ring_chi0'].get(cat, 0)
        if n_ring_chi > 0 and n_control == 0:
            exclusive_to_ring_chi.add(cat)
            print(f'\n  ** EXCLUSIVE to ring chi!=0: {cat} '
                  f'({n_ring_chi} instances, 0 in controls)')

    if not exclusive_to_ring_chi:
        print('\n  No morphology categories exclusive to ring chi!=0.')
        dominant_in_ring_chi = set()
        for cat in STRICT_CATEGORIES:
            n_rc = arm_morph_counts['ring_chi_pos'].get(cat, 0) + \
                   arm_morph_counts['ring_chi_neg'].get(cat, 0)
            n_ctrl = arm_morph_counts['tensor_3d'].get(cat, 0) + \
                     arm_morph_counts['chain'].get(cat, 0) + \
                     arm_morph_counts['ring_chi0'].get(cat, 0)
            if n_rc > n_ctrl:
                dominant_in_ring_chi.add(cat)
                print(f'  Ring chi!=0 DOMINANT for: {cat} '
                      f'(ring_chi={n_rc} vs controls={n_ctrl})')

    return arm_morph_counts, exclusive_to_ring_chi


def step4_2d_scans(all_test_configs):
    from .toy_3d_geometry import scan_model_A, scan_model_B, solve_model_A_yields, \
        solve_model_B_yields, fibonacci_sphere_pts, u_to_rates
    print('\n' + '=' * 60)
    print('STEP 4: 2D (u,v) ratio-space scans for each arm')
    print('=' * 60)

    pts = fibonacci_sphere_pts(N_ORIENT)

    best_configs = sorted(all_test_configs,
                          key=lambda c: -max(
                              c['arms'][a]['basin']['peak_amplitude']
                              for a in ARM_NAMES if 'basin' in c['arms'][a]
                          ))[:4]

    uv_results = []

    for ci, cfg in enumerate(best_configs):
        pi = cfg['param_set_idx']
        chi_deg = cfg['chi_deg']
        matched = cfg['matched_params']
        print(f'\n  Config {ci}: ParamSet {pi}, chi={chi_deg:.0f}deg')

        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            p = arm['params']
            model = arm['model']

            print(f'    {arm_name}: computing 2D...', end='', flush=True)
            t0 = time.time()

            alpha_uv = np.zeros((len(U_2D), len(V_2D)))
            closure_max = 0.0
            trace_max = 0.0

            if model == 'A':
                Delta0 = p['Delta0']
                gx0 = p['gx0']
                gy0 = p['gy0']
                dz = p['dz']
                ax_val = p['ax']
                ay = p['ay']
                for vi in range(len(V_2D)):
                    k0_v = 10.0 ** V_2D[vi]
                    for ui in range(len(U_2D)):
                        r = 10.0 ** U_2D[ui]
                        k1 = k0_v * np.sqrt(r)
                        k2 = k0_v / np.sqrt(r)
                        y1_vals = np.zeros(len(pts))
                        for oi, nvec in enumerate(pts):
                            Y1, Y2, cerr, terr = solve_model_A_yields(
                                nvec, Delta0, gx0, gy0, dz, ax_val, ay,
                                k1, k2, closure_tol=1e-10, halt_on_violation=False,
                            )
                            y1_vals[oi] = Y1
                            closure_max = max(closure_max, cerr)
                            trace_max = max(trace_max, terr)
                        alpha_uv[ui, vi] = float(y1_vals.max() - y1_vals.min())
            else:
                t_val = p['t']
                eta = p['eta']
                phi_val = p['phi']
                pitch = p['pitch']
                chi = p.get('chi', 0.0)
                topology = p.get('topology', 'chain')
                for vi in range(len(V_2D)):
                    k0_v = t_val * (10.0 ** V_2D[vi])
                    for ui in range(len(U_2D)):
                        r = 10.0 ** U_2D[ui]
                        k1 = k0_v * np.sqrt(r)
                        k2 = k0_v / np.sqrt(r)
                        y1_vals = np.zeros(len(pts))
                        for oi, nvec in enumerate(pts):
                            Y1, Y2, cerr, terr = solve_model_B_yields(
                                nvec, t_val, eta, phi_val, pitch, chi, topology,
                                k1, k2, closure_tol=1e-10, halt_on_violation=False,
                            )
                            y1_vals[oi] = Y1
                            closure_max = max(closure_max, cerr)
                            trace_max = max(trace_max, terr)
                        alpha_uv[ui, vi] = float(y1_vals.max() - y1_vals.min())

            peak_2d = float(alpha_uv.max())
            peak_loc = np.unravel_index(np.argmax(alpha_uv), alpha_uv.shape)
            peak_u = float(U_2D[peak_loc[0]])
            peak_v = float(V_2D[peak_loc[1]])

            from scipy.ndimage import label as ndlabel
            comp_data = {}
            for thresh_name, thresh_val in [('50pct', 0.5), ('25pct', 0.25)]:
                mask = alpha_uv >= thresh_val * peak_2d
                labeled, n_comp = ndlabel(mask)
                areas = []
                for c in range(1, n_comp + 1):
                    areas.append(int(np.sum(labeled == c)))
                touches_boundary = False
                if n_comp > 0:
                    for c in range(1, n_comp + 1):
                        rows, cols = np.where(labeled == c)
                        if (rows.min() == 0 or rows.max() == len(U_2D) - 1 or
                            cols.min() == 0 or cols.max() == len(V_2D) - 1):
                            touches_boundary = True
                            break
                comp_data[thresh_name] = {
                    'n_components': n_comp,
                    'areas': areas,
                    'touches_boundary': touches_boundary,
                    'interior_basins': n_comp if not touches_boundary else 0,
                }

            dt = time.time() - t0
            print(f' {dt:.1f}s  peak={peak_2d:.4f} ({peak_u:.1f},{peak_v:.1f})  '
                  f'comps@50%={comp_data["50pct"]["n_components"]}  '
                  f'closure={closure_max:.2e}  trace={trace_max:.2e}')

            arm['alpha_uv'] = alpha_uv
            arm['uv_peak_2d'] = peak_2d
            arm['uv_peak_u'] = peak_u
            arm['uv_peak_v'] = peak_v
            arm['uv_closure_max'] = closure_max
            arm['uv_trace_max'] = trace_max
            arm['uv_components'] = comp_data

            uv_results.append({
                'config_idx': ci,
                'param_set_idx': pi,
                'chi_deg': chi_deg,
                'arm': arm_name,
                'alpha_uv': alpha_uv,
                'peak_2d': peak_2d,
                'peak_u': peak_u,
                'peak_v': peak_v,
                'closure_max': closure_max,
                'trace_max': trace_max,
                'components': comp_data,
            })

    return uv_results


def step5_rate_scaling(all_test_configs):
    from .toy_3d_geometry import scan_model_A, scan_model_B
    print('\n' + '=' * 60)
    print('STEP 5: Rate-scaling test (lambda = 0.1, 1, 10)')
    print('=' * 60)

    LAMBDAS = [0.1, 1.0, 10.0]

    top_configs = sorted(all_test_configs,
                         key=lambda c: -max(
                             c['arms'][a]['basin']['peak_amplitude']
                             for a in ARM_NAMES if 'basin' in c['arms'][a]
                         ))[:4]

    scaling_results = []

    for ci, cfg in enumerate(top_configs):
        pi = cfg['param_set_idx']
        chi_deg = cfg['chi_deg']
        print(f'\n  Config {ci}: ParamSet {pi}, chi={chi_deg:.0f}deg')

        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            p = arm['params']
            model = arm['model']

            ref_alpha_norm = None
            metrics = {}

            for lam in LAMBDAS:
                if model == 'A':
                    res = scan_model_A(p, U_GRID, N_ORIENT, k0=lam)
                else:
                    res = scan_model_B(p, U_GRID, N_ORIENT, k0=lam)

                alpha = res['alpha']
                basin = detect_basin_strict(U_GRID, alpha)
                peak = basin['peak_amplitude']
                alpha_norm = alpha / max(peak, 1e-20)

                if abs(lam - 1.0) < 1e-9:
                    ref_alpha_norm = alpha_norm

                metrics[lam] = {
                    'u_star': basin['u_star'],
                    'fwhm': basin['fwhm'],
                    'peak_amplitude': peak,
                    'alpha_norm': alpha_norm,
                }

            rms_off = []
            for lam in LAMBDAS:
                if abs(lam - 1.0) > 1e-9 and ref_alpha_norm is not None:
                    rms = float(np.sqrt(np.mean(
                        (metrics[lam]['alpha_norm'] - ref_alpha_norm) ** 2)))
                    metrics[lam]['rms_norm'] = rms
                    rms_off.append(rms)

                    ref_u = metrics[1.0]['u_star']
                    lam_u = metrics[lam]['u_star']
                    if not np.isnan(ref_u) and not np.isnan(lam_u):
                        metrics[lam]['delta_u_star'] = abs(lam_u - ref_u)
                    else:
                        metrics[lam]['delta_u_star'] = float('nan')

                    ref_amp = metrics[1.0]['peak_amplitude']
                    metrics[lam]['amp_ratio'] = float(
                        metrics[lam]['peak_amplitude'] / max(ref_amp, 1e-20))

            rms_max = max(rms_off) if rms_off else 0.0
            arm['scaling_rms_max'] = rms_max
            arm['scaling_metrics'] = metrics

            print(f'    {arm_name:16s}: RMS_max={rms_max:.4f}  '
                  f'amp_ratio_01={metrics.get(0.1, {}).get("amp_ratio", 0):.3f}  '
                  f'amp_ratio_10={metrics.get(10.0, {}).get("amp_ratio", 0):.3f}')

            scaling_results.append({
                'config_idx': ci,
                'arm': arm_name,
                'rms_max': rms_max,
                'metrics_01': {k: v for k, v in metrics.get(0.1, {}).items()
                               if k != 'alpha_norm'},
                'metrics_10': {k: v for k, v in metrics.get(10.0, {}).items()
                               if k != 'alpha_norm'},
            })

    return scaling_results


def step6_ensemble(all_test_configs):
    from .toy_3d_geometry import run_ensemble_A, run_ensemble_B
    print('\n' + '=' * 60)
    print('STEP 6: Ensemble robustness (N=128, sigma=0.10, 0.15)')
    print('=' * 60)

    best_cfg_idx = max(range(len(all_test_configs)),
                       key=lambda i: max(
                           all_test_configs[i]['arms'][a]['basin']['peak_amplitude']
                           for a in ARM_NAMES if 'basin' in all_test_configs[i]['arms'][a]
                       ))
    cfg = all_test_configs[best_cfg_idx]
    pi = cfg['param_set_idx']
    chi_deg = cfg['chi_deg']
    print(f'  Using best config: ParamSet {pi}, chi={chi_deg:.0f}deg')

    N_VALS = [128]
    SIGMA_VALS = [0.10, 0.15]
    ensemble_results = []

    for arm_name in ARM_NAMES:
        arm = cfg['arms'][arm_name]
        p = arm['params']
        model = arm['model']
        print(f'\n  {arm_name} ({model}):')

        for sigma in SIGMA_VALS:
            for N in N_VALS:
                if model == 'A':
                    ens = run_ensemble_A(
                        p, U_GRID, n_orientations=N_ORIENT,
                        N=N, sigma=sigma, n_jobs=N_WORKERS, seed=RANDOM_SEED + 30,
                    )
                else:
                    ens = run_ensemble_B(
                        p, U_GRID, n_orientations=N_ORIENT,
                        N=N, sigma=sigma, n_jobs=N_WORKERS, seed=RANDOM_SEED + 30,
                    )

                morph_labels_ens = []
                for j in range(N):
                    ml, _ = classify_morphology(U_GRID, ens['alpha_all'][j])
                    morph_labels_ens.append(ml)

                fracs = {}
                for cat in STRICT_CATEGORIES:
                    cnt = sum(1 for ml in morph_labels_ens if ml == cat)
                    fracs[cat] = float(cnt) / N

                frac_loc = fracs.get('LOCALIZED INTERIOR PEAK', 0.0)
                ci_lo, ci_hi = wilson_ci_95(frac_loc, N)

                basins_ens = ens['basins']
                valid_u = [b['u_star'] for b in basins_ens if not np.isnan(b['u_star'])]
                mean_u = float(np.mean(valid_u)) if valid_u else float('nan')
                mean_fwhm = float(np.mean([b['fwhm'] for b in basins_ens]))
                mean_amp = float(np.mean([b['peak_amplitude'] for b in basins_ens]))

                print(f'    sigma={sigma} N={N}: '
                      f'localized={frac_loc:.3f} [{ci_lo:.3f}-{ci_hi:.3f}]  '
                      f'broad={fracs.get("BROAD RESPONSE RIDGE", 0.0):.3f}  '
                      f'mono={fracs.get("MONOTONIC SATURATION", 0.0):.3f}')

                ensemble_results.append({
                    'arm': arm_name,
                    'model': model,
                    'sigma': sigma, 'N': N,
                    'fracs': fracs,
                    'frac_localized': frac_loc,
                    'ci_lo': ci_lo, 'ci_hi': ci_hi,
                    'mean_u_star': mean_u,
                    'mean_fwhm': mean_fwhm,
                    'mean_peak_amp': mean_amp,
                })

    return ensemble_results


def step7_handedness_symmetry(all_test_configs):
    from .toy_3d_geometry import solve_model_B_yields, fibonacci_sphere_pts
    print('\n' + '=' * 60)
    print('STEP 7: Handedness symmetry test (chi vs -chi)')
    print('=' * 60)

    pts = fibonacci_sphere_pts(N_ORIENT)
    handedness_results = []

    for ci, cfg in enumerate(all_test_configs[:4]):
        pi = cfg['param_set_idx']
        chi_deg = cfg['chi_deg']
        chi_val = cfg['chi_val']
        matched = cfg['matched_params']

        p_pos = {**matched, 'chi': chi_val, 'topology': 'ring'}
        p_neg = {**matched, 'chi': -chi_val, 'topology': 'ring'}

        u_star_pos = cfg['arms']['ring_chi_pos']['basin']['u_star']
        u_test = u_star_pos if not np.isnan(u_star_pos) else 0.0

        r = 10.0 ** u_test
        k1 = np.sqrt(r)
        k2 = 1.0 / np.sqrt(r)

        y1_pos = np.zeros(N_ORIENT)
        y1_neg = np.zeros(N_ORIENT)
        for oi, nvec in enumerate(pts):
            Y1p, _, _, _ = solve_model_B_yields(
                nvec, matched['t'], matched['eta'], matched['phi'],
                matched['pitch'], chi_val, 'ring', k1, k2,
                closure_tol=1e-10, halt_on_violation=False)
            Y1n, _, _, _ = solve_model_B_yields(
                nvec, matched['t'], matched['eta'], matched['phi'],
                matched['pitch'], -chi_val, 'ring', k1, k2,
                closure_tol=1e-10, halt_on_violation=False)
            y1_pos[oi] = Y1p
            y1_neg[oi] = Y1n

        overlap = float(np.dot(y1_pos, y1_neg) /
                        (np.linalg.norm(y1_pos) * np.linalg.norm(y1_neg) + 1e-20))

        rms_diff = float(np.sqrt(np.mean((y1_pos - y1_neg) ** 2)))
        range_pos = float(y1_pos.max() - y1_pos.min())
        range_neg = float(y1_neg.max() - y1_neg.min())

        max_idx_pos = int(np.argmax(y1_pos))
        max_idx_neg = int(np.argmax(y1_neg))
        same_max_orient = max_idx_pos == max_idx_neg

        print(f'  Config {ci} (chi={chi_deg:.0f}deg, u={u_test:+.2f}): '
              f'overlap={overlap:.6f}  RMS_diff={rms_diff:.6f}  '
              f'range_pos={range_pos:.4f}  range_neg={range_neg:.4f}  '
              f'same_max={same_max_orient}')

        handedness_results.append({
            'config_idx': ci,
            'param_set_idx': pi,
            'chi_deg': chi_deg,
            'u_test': u_test,
            'overlap': overlap,
            'rms_diff': rms_diff,
            'range_pos': range_pos,
            'range_neg': range_neg,
            'same_max_orient': same_max_orient,
            'morph_pos': cfg['arms']['ring_chi_pos']['morph_label'],
            'morph_neg': cfg['arms']['ring_chi_neg']['morph_label'],
        })

    return handedness_results


def step8_exclusivity_analysis(all_test_configs, arm_morph_counts, exclusive_cats):
    print('\n' + '=' * 60)
    print('STEP 8: Detailed exclusivity analysis')
    print('=' * 60)

    evidence_rows = []

    for cat in STRICT_CATEGORIES:
        n_tensor = arm_morph_counts['tensor_3d'].get(cat, 0)
        n_chain = arm_morph_counts['chain'].get(cat, 0)
        n_ring0 = arm_morph_counts['ring_chi0'].get(cat, 0)
        n_ring_pos = arm_morph_counts['ring_chi_pos'].get(cat, 0)
        n_ring_neg = arm_morph_counts['ring_chi_neg'].get(cat, 0)

        n_controls = n_tensor + n_chain + n_ring0
        n_ring_chi = n_ring_pos + n_ring_neg
        total = n_controls + n_ring_chi

        if total == 0:
            continue

        if n_ring_chi > 0 and n_controls == 0:
            status = 'EXCLUSIVE to ring chi!=0'
        elif n_ring_chi > n_controls:
            status = 'DOMINANT in ring chi!=0'
        elif n_ring_chi < n_controls and n_ring_chi > 0:
            status = 'SHARED (more common in controls)'
        elif n_ring_chi == 0:
            status = 'ABSENT from ring chi!=0'
        else:
            status = 'EQUAL'

        evidence_rows.append({
            'category': cat,
            'tensor_3d': n_tensor,
            'chain': n_chain,
            'ring_chi0': n_ring0,
            'ring_chi_pos': n_ring_pos,
            'ring_chi_neg': n_ring_neg,
            'controls_total': n_controls,
            'ring_chi_total': n_ring_chi,
            'status': status,
        })

        print(f'  {cat:28s}: tensor={n_tensor} chain={n_chain} ring0={n_ring0} '
              f'ring+={n_ring_pos} ring-={n_ring_neg}  => {status}')

    per_config_summary = []
    for ci, cfg in enumerate(all_test_configs):
        labels = {arm: cfg['arms'][arm]['morph_label'] for arm in ARM_NAMES}
        ring_chi_labels = {labels['ring_chi_pos'], labels['ring_chi_neg']}
        control_labels = {labels['tensor_3d'], labels['chain'], labels['ring_chi0']}
        unique_to_ring = ring_chi_labels - control_labels

        amps = {arm: cfg['arms'][arm]['basin']['peak_amplitude'] for arm in ARM_NAMES}
        ring_chi_amp = max(amps['ring_chi_pos'], amps['ring_chi_neg'])
        control_amp = max(amps['tensor_3d'], amps['chain'], amps['ring_chi0'])
        amp_enhancement = ring_chi_amp / max(control_amp, 1e-20)

        per_config_summary.append({
            'config_idx': ci,
            'param_set_idx': cfg['param_set_idx'],
            'chi_deg': cfg['chi_deg'],
            'unique_to_ring_chi': list(unique_to_ring),
            'amp_enhancement': amp_enhancement,
            'labels': labels,
            'amps': amps,
        })

        if unique_to_ring:
            print(f'\n  Config {ci}: unique to ring chi!=0: {unique_to_ring}')

    n_with_unique = sum(1 for s in per_config_summary if s['unique_to_ring_chi'])
    print(f'\n  Configs with unique-to-ring-chi morphologies: '
          f'{n_with_unique}/{len(per_config_summary)}')

    amp_enhancements = [s['amp_enhancement'] for s in per_config_summary]
    print(f'  Amplitude enhancement (ring_chi/controls): '
          f'mean={np.mean(amp_enhancements):.2f}  '
          f'min={np.min(amp_enhancements):.2f}  '
          f'max={np.max(amp_enhancements):.2f}')

    return evidence_rows, per_config_summary


def step9_figures(all_test_configs, arm_morph_counts, evidence_rows,
                  handedness_results, uv_results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    print('\n' + '=' * 60)
    print('STEP 9: Generate figures')
    print('=' * 60)

    fig1, axes1 = plt.subplots(2, 3, figsize=(22, 13))

    ax = axes1[0, 0]
    cat_names = [c for c in STRICT_CATEGORIES
                 if any(arm_morph_counts[a].get(c, 0) > 0 for a in ARM_NAMES)]
    x = np.arange(len(cat_names))
    n_arms = len(ARM_NAMES)
    w = 0.8 / n_arms
    arm_colors = ['#7f7f7f', '#1f77b4', '#ff7f0e', '#2ca02c', '#9467bd']
    for ai, arm_name in enumerate(ARM_NAMES):
        vals = [arm_morph_counts[arm_name].get(c, 0) for c in cat_names]
        ax.bar(x + ai * w - (n_arms - 1) * w / 2, vals, w,
               color=arm_colors[ai], label=ARM_LABELS[arm_name], alpha=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace(' ', '\n') for c in cat_names], fontsize=6)
    ax.set_ylabel('Count')
    ax.set_title('Morphology by structural arm', fontsize=10)
    ax.legend(fontsize=6, loc='upper right')

    ax = axes1[0, 1]
    for er in evidence_rows:
        cat = er['category']
        ax.barh(cat[:20],
                [er['tensor_3d'], er['chain'], er['ring_chi0'],
                 er['ring_chi_pos'], er['ring_chi_neg']],
                color=arm_colors, height=0.6)
    ax.set_xlabel('Count')
    ax.set_title('Evidence table breakdown', fontsize=10)

    ax = axes1[0, 2]
    cfg0 = all_test_configs[0]
    for arm_name in ARM_NAMES:
        arm = cfg0['arms'][arm_name]
        if 'alpha' in arm:
            color = LABEL_COLORS.get(arm['morph_label'], 'gray')
            ax.plot(U_GRID, arm['alpha'], '-', lw=1.2,
                    label=f'{arm_name[:12]} ({arm["morph_label"][:12]})',
                    color=color)
    ax.set_xlabel('u = log10(k1/k2)', fontsize=8)
    ax.set_ylabel('alpha(u)', fontsize=8)
    ax.set_title('Config 0: alpha(u) all 5 arms', fontsize=10)
    ax.legend(fontsize=6)

    ax = axes1[1, 0]
    if handedness_results:
        overlaps = [hr['overlap'] for hr in handedness_results]
        rms_diffs = [hr['rms_diff'] for hr in handedness_results]
        chi_degs = [hr['chi_deg'] for hr in handedness_results]
        sc = ax.scatter(chi_degs, overlaps, c=rms_diffs, cmap='coolwarm', s=40)
        plt.colorbar(sc, ax=ax, label='RMS diff')
        ax.set_xlabel('chi (degrees)', fontsize=8)
        ax.set_ylabel('Y1 overlap (cos sim)', fontsize=8)
        ax.set_title('Handedness: chi vs -chi overlap', fontsize=10)

    n_uv = min(len(uv_results), 10)
    if n_uv > 0:
        ax = axes1[1, 1]
        uv_sample = uv_results[:5]
        for uvr in uv_sample:
            ax.scatter(uvr['peak_u'], uvr['peak_v'], s=30,
                       label=f'{uvr["arm"][:8]} pk={uvr["peak_2d"]:.3f}')
        ax.set_xlabel('peak u', fontsize=8)
        ax.set_ylabel('peak v', fontsize=8)
        ax.set_title('2D peak positions by arm', fontsize=10)
        ax.legend(fontsize=5)

    ax = axes1[1, 2]
    arm_amp_data = {arm: [] for arm in ARM_NAMES}
    for cfg in all_test_configs:
        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            if 'basin' in arm:
                arm_amp_data[arm_name].append(arm['basin']['peak_amplitude'])
    bp_data = [arm_amp_data[a] for a in ARM_NAMES if arm_amp_data[a]]
    bp_labels = [a[:12] for a in ARM_NAMES if arm_amp_data[a]]
    if bp_data:
        ax.boxplot(bp_data, labels=bp_labels)
    ax.set_ylabel('Peak amplitude')
    ax.set_title('Amplitude distribution by arm', fontsize=10)
    ax.tick_params(axis='x', labelsize=7)

    plt.suptitle('Chiral/Phase Topology Hypothesis Test', fontsize=13, fontweight='bold')
    plt.tight_layout()
    p1 = f'{FIGURES_DIR}/chiral_topology_test_summary.png'
    plt.savefig(p1, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {p1}')

    n_uv_fig = min(len(uv_results), 20)
    if n_uv_fig > 0:
        by_config = {}
        for uvr in uv_results[:n_uv_fig]:
            ci = uvr['config_idx']
            if ci not in by_config:
                by_config[ci] = []
            by_config[ci].append(uvr)

        n_configs_show = min(len(by_config), 4)
        fig2, axes2 = plt.subplots(n_configs_show, 5, figsize=(25, 5 * n_configs_show))
        if n_configs_show == 1:
            axes2 = axes2.reshape(1, -1)

        for row, (ci, uvrs) in enumerate(sorted(by_config.items())[:n_configs_show]):
            arm_map = {uvr['arm']: uvr for uvr in uvrs}
            for col, arm_name in enumerate(ARM_NAMES):
                ax = axes2[row, col]
                if arm_name in arm_map:
                    uvr = arm_map[arm_name]
                    im = ax.imshow(uvr['alpha_uv'].T, origin='lower', aspect='auto',
                                   extent=[U_2D[0], U_2D[-1], V_2D[0], V_2D[-1]],
                                   cmap='inferno')
                    ax.plot(uvr['peak_u'], uvr['peak_v'], 'c*', ms=8)
                    ax.set_title(f'{arm_name}\npeak={uvr["peak_2d"]:.3f}', fontsize=8)
                else:
                    ax.text(0.5, 0.5, 'N/A', transform=ax.transAxes, ha='center')
                    ax.set_title(arm_name, fontsize=8)
                ax.set_xlabel('u', fontsize=7)
                ax.set_ylabel('v', fontsize=7)
                ax.tick_params(labelsize=6)

        plt.suptitle('2D alpha(u,v) Heatmaps by Arm — Chiral Topology Test',
                     fontsize=12, fontweight='bold')
        plt.tight_layout()
        p2 = f'{FIGURES_DIR}/chiral_topology_2d_heatmaps.png'
        plt.savefig(p2, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'  Saved: {p2}')


def step10_save_outputs(all_test_configs, arm_morph_counts, evidence_rows,
                        per_config_summary, handedness_results, uv_results,
                        scaling_results, ensemble_results):
    print('\n' + '=' * 60)
    print('STEP 10: Save outputs')
    print('=' * 60)

    rows_all = []
    for ci, cfg in enumerate(all_test_configs):
        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            b = arm.get('basin', {})
            rows_all.append({
                'config_idx': ci,
                'param_set_idx': cfg['param_set_idx'],
                'chi_deg': cfg['chi_deg'],
                'arm': arm_name,
                'model': arm['model'],
                'morph_label': arm.get('morph_label', ''),
                'u_star': b.get('u_star', float('nan')),
                'fwhm': b.get('fwhm', 0.0),
                'peak_amplitude': b.get('peak_amplitude', 0.0),
                'area': b.get('area', 0.0),
                'n_sign_changes': arm.get('n_sign_changes', 0),
                'n_local_maxima': arm.get('n_local_maxima', 0),
                'closure': arm.get('closure', 0.0),
                'trace': arm.get('trace', 0.0),
                'scaling_rms_max': arm.get('scaling_rms_max', float('nan')),
            })
    path1 = f'{RESULTS_DIR}/chiral_topology_all_arms.csv'
    if rows_all:
        with open(path1, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_all[0].keys()))
            w.writeheader()
            w.writerows(rows_all)
        print(f'  Saved: {path1} ({len(rows_all)} rows)')

    path2 = f'{RESULTS_DIR}/chiral_topology_evidence_table.csv'
    if evidence_rows:
        with open(path2, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(evidence_rows[0].keys()))
            w.writeheader()
            w.writerows(evidence_rows)
        print(f'  Saved: {path2}')

    path3 = f'{RESULTS_DIR}/chiral_topology_handedness.csv'
    if handedness_results:
        rows_h = [{k: v for k, v in hr.items()}
                  for hr in handedness_results]
        with open(path3, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_h[0].keys()))
            w.writeheader()
            w.writerows(rows_h)
        print(f'  Saved: {path3}')

    rows_ens = []
    for ed in ensemble_results:
        row = {
            'arm': ed['arm'],
            'model': ed['model'],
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
    path4 = f'{RESULTS_DIR}/chiral_topology_ensemble.csv'
    if rows_ens:
        with open(path4, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_ens[0].keys()))
            w.writeheader()
            w.writerows(rows_ens)
        print(f'  Saved: {path4}')

    save_data = {
        'u_grid': U_GRID,
        'u_2d': U_2D,
        'v_2d': V_2D,
        'arm_morph_counts': _jdump({k: dict(v) for k, v in arm_morph_counts.items()}),
        'evidence_rows': _jdump(evidence_rows),
        'per_config_summary': _jdump(per_config_summary),
        'handedness_results': _jdump(handedness_results),
    }

    for uvr in uv_results:
        key = f'alpha_uv_{uvr["config_idx"]}_{uvr["arm"]}'
        save_data[key] = uvr['alpha_uv']

    for ci, cfg in enumerate(all_test_configs):
        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            if 'alpha' in arm:
                save_data[f'alpha_1d_{ci}_{arm_name}'] = arm['alpha']

    _savez(f'{RESULTS_DIR}/chiral_topology_test.npz', **save_data)
    print(f'  Saved: {RESULTS_DIR}/chiral_topology_test.npz')


def step11_write_report(all_test_configs, arm_morph_counts, exclusive_cats,
                        evidence_rows, per_config_summary, handedness_results,
                        uv_results, scaling_results, ensemble_results, elapsed):
    print('\n' + '=' * 60)
    print('STEP 11: Write report')
    print('=' * 60)

    lines = [
        '# CHIRAL/PHASE-BEARING TOPOLOGY HYPOTHESIS TEST',
        '',
        f'*Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}*',
        f'*Elapsed: {elapsed / 60:.1f} min*',
        '',
        '## Hypothesis',
        '',
        'The relevant 3D ingredient may be chiral/phase-bearing topology, not generic',
        '3D anisotropy. This test explicitly compares five structural arms on matched',
        'parameter sets:',
        '',
        '1. **tensor-only** 3D coupling (Model A)',
        '2. **chain** topology (Model B, chain, no ring closure)',
        '3. **ring chi=0** (Model B, ring closure, no chiral phase)',
        '4. **ring chi>0** (Model B, ring with positive chiral phase)',
        '5. **ring chi<0** (handedness reversal, chi -> -chi)',
        '',
        '**Key diagnostic:** If ring chi!=0 produces morphology classes absent in',
        'tensor-only, chain, and chi=0 controls, report as raw evidence for',
        'phase/topology dependence.',
        '',
        '**This does NOT constitute a manuscript conclusion.**',
        '',
        '---',
        '',
        '## 1. Matched Parameter Sets',
        '',
        f'- {len(MATCHED_PARAM_SETS)} base parameter sets',
        f'- {len(CHI_VALUES)} chi values: {[np.degrees(c) for c in CHI_VALUES]} degrees',
        f'- Total configs: {len(all_test_configs)}',
        f'- 5 arms per config = {len(all_test_configs) * 5} total scans',
        '',
        '## 2. Morphology Counts by Arm',
        '',
    ]

    total_per_arm = len(all_test_configs)
    header = f'| {"Category":<28s} |'
    sep = f'| {"-" * 28} |'
    for arm_name in ARM_NAMES:
        header += f' {ARM_LABELS[arm_name]:>20s} |'
        sep += f' {"-" * 20} |'
    lines.append(header)
    lines.append(sep)

    for cat in STRICT_CATEGORIES:
        row = f'| {cat:<28s} |'
        for arm_name in ARM_NAMES:
            c = arm_morph_counts[arm_name].get(cat, 0)
            row += f' {c:>20d} |'
        lines.append(row)

    lines += ['', '## 3. Evidence Table: Exclusivity Analysis', '']
    lines.append('| Category | Tensor | Chain | Ring chi=0 | Ring chi>0 | Ring chi<0 | Status |')
    lines.append('|----------|--------|-------|------------|------------|------------|--------|')
    for er in evidence_rows:
        lines.append(
            f'| {er["category"]} | {er["tensor_3d"]} | {er["chain"]} | '
            f'{er["ring_chi0"]} | {er["ring_chi_pos"]} | {er["ring_chi_neg"]} | '
            f'**{er["status"]}** |'
        )

    if exclusive_cats:
        lines += [
            '',
            '### Categories EXCLUSIVE to ring chi!=0:',
            '',
        ]
        for cat in exclusive_cats:
            lines.append(f'- **{cat}**')
    else:
        lines += [
            '',
            '### No morphology categories found exclusively in ring chi!=0.',
            '',
        ]

    n_with_unique = sum(1 for s in per_config_summary if s['unique_to_ring_chi'])
    lines.append(f'Per-config unique morphologies: {n_with_unique}/{len(per_config_summary)} '
                 f'configs have morphologies unique to ring chi!=0.')

    amp_enhancements = [s['amp_enhancement'] for s in per_config_summary]
    lines.append(f'Amplitude enhancement: mean={np.mean(amp_enhancements):.2f}, '
                 f'range=[{np.min(amp_enhancements):.2f}, {np.max(amp_enhancements):.2f}]')

    lines += ['', '## 4. Handedness Symmetry (chi vs -chi)', '']
    if handedness_results:
        lines.append('| Config | chi(deg) | Overlap | RMS diff | range(+chi) | range(-chi) | Same max orient |')
        lines.append('|--------|----------|---------|----------|-------------|-------------|-----------------|')
        for hr in handedness_results:
            lines.append(
                f'| {hr["config_idx"]} | {hr["chi_deg"]:.0f} | '
                f'{hr["overlap"]:.6f} | {hr["rms_diff"]:.6f} | '
                f'{hr["range_pos"]:.4f} | {hr["range_neg"]:.4f} | '
                f'{hr["same_max_orient"]} |'
            )
        lines.append('')
        overlaps = [hr['overlap'] for hr in handedness_results]
        lines.append(f'Mean overlap: {np.mean(overlaps):.6f}')
        same_morph = sum(1 for hr in handedness_results
                         if hr['morph_pos'] == hr['morph_neg'])
        lines.append(f'Same morphology label for +chi/-chi: '
                     f'{same_morph}/{len(handedness_results)}')

    lines += ['', '## 5. 2D Ratio-Space (u,v) Maps', '']
    if uv_results:
        lines.append(f'{len(uv_results)} 2D scans performed.')
        lines.append('')
        lines.append('| Config | Arm | 2D peak | Peak (u,v) | Comps @50% | Boundary? |')
        lines.append('|--------|-----|---------|-----------|------------|-----------|')
        for uvr in uv_results:
            comp50 = uvr['components'].get('50pct', {})
            lines.append(
                f'| {uvr["config_idx"]} | {uvr["arm"]} | '
                f'{uvr["peak_2d"]:.4f} | ({uvr["peak_u"]:.1f}, {uvr["peak_v"]:.1f}) | '
                f'{comp50.get("n_components", 0)} | '
                f'{comp50.get("touches_boundary", "?")} |'
            )

    lines += ['', '## 6. Rate-Scaling Results', '']
    if scaling_results:
        lines.append('| Config | Arm | RMS_max | amp_ratio(0.1) | amp_ratio(10) |')
        lines.append('|--------|-----|---------|----------------|---------------|')
        for sr in scaling_results:
            ar01 = sr['metrics_01'].get('amp_ratio', float('nan'))
            ar10 = sr['metrics_10'].get('amp_ratio', float('nan'))
            lines.append(
                f'| {sr["config_idx"]} | {sr["arm"]} | '
                f'{sr["rms_max"]:.4f} | {ar01:.3f} | {ar10:.3f} |'
            )

    lines += ['', '## 7. Ensemble Robustness', '']
    if ensemble_results:
        lines.append('| Arm | sigma | N | Localized | CI 95% | Broad | Mono |')
        lines.append('|-----|-------|---|-----------|--------|-------|------|')
        for ed in ensemble_results:
            lines.append(
                f'| {ed["arm"]} | {ed["sigma"]} | {ed["N"]} | '
                f'{ed["frac_localized"]:.3f} | {ed["ci_lo"]:.3f}-{ed["ci_hi"]:.3f} | '
                f'{ed["fracs"].get("BROAD RESPONSE RIDGE", 0.0):.3f} | '
                f'{ed["fracs"].get("MONOTONIC SATURATION", 0.0):.3f} |'
            )

    lines += [
        '',
        '## 8. Raw Summary',
        '',
    ]

    if exclusive_cats:
        lines.append(f'**FINDING:** Ring chi!=0 produces morphology class(es) '
                     f'{exclusive_cats} that are ABSENT in tensor-only, chain, '
                     f'and ring chi=0 controls.')
        lines.append('This is raw evidence for phase/topology dependence.')
    else:
        lines.append('**FINDING:** No morphology classes are exclusive to ring chi!=0.')
        dominant = [er for er in evidence_rows if er['status'] == 'DOMINANT in ring chi!=0']
        if dominant:
            lines.append(f'However, ring chi!=0 is DOMINANT for: '
                         f'{[d["category"] for d in dominant]}')
            lines.append('This is weaker evidence: the categories exist in controls '
                         'but are more common with chiral phase.')
        else:
            lines.append('No clear dominance pattern detected either.')

    lines += [
        '',
        '## 9. Open Questions',
        '',
        '1. Is the chiral phase necessary or merely sufficient for localization?',
        '2. Does the ring closure (without phase) already change morphology?',
        '3. What is the minimal chi value that produces exclusive morphologies?',
        '4. Do the 2D (u,v) maps show structure invisible in the 1D slice?',
        '5. Is the amplitude enhancement robust to parameter perturbation?',
        '',
        '---',
        '',
        '*Raw data only. No manuscript conclusions drawn.*',
    ]

    path = f'{DOCS_DIR}/CHIRAL_TOPOLOGY_HYPOTHESIS_TEST.md'
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'  Saved: {path}')


def main():
    t0 = time.time()
    print('=' * 60)
    print('CHIRAL/PHASE-BEARING TOPOLOGY HYPOTHESIS TEST')
    print(f'N_WORKERS = {N_WORKERS}')
    print('=' * 60)

    all_test_configs = step1_define_matched_sets()

    all_test_configs = step2_1d_scans(all_test_configs)

    arm_morph_counts, exclusive_cats = step3_classify_summary(all_test_configs)

    uv_results = step4_2d_scans(all_test_configs)

    scaling_results = step5_rate_scaling(all_test_configs)

    ensemble_results = step6_ensemble(all_test_configs)

    handedness_results = step7_handedness_symmetry(all_test_configs)

    evidence_rows, per_config_summary = step8_exclusivity_analysis(
        all_test_configs, arm_morph_counts, exclusive_cats)

    step9_figures(all_test_configs, arm_morph_counts, evidence_rows,
                  handedness_results, uv_results)

    step10_save_outputs(all_test_configs, arm_morph_counts, evidence_rows,
                        per_config_summary, handedness_results, uv_results,
                        scaling_results, ensemble_results)

    elapsed = time.time() - t0

    print('\n' + '=' * 60)
    print('Validation assertions...')
    print('=' * 60)
    total_configs = len(all_test_configs)
    assert total_configs == len(MATCHED_PARAM_SETS) * len(CHI_VALUES), \
        f'Expected {len(MATCHED_PARAM_SETS) * len(CHI_VALUES)} configs, got {total_configs}'

    for ci, cfg in enumerate(all_test_configs):
        for arm_name in ARM_NAMES:
            arm = cfg['arms'][arm_name]
            assert 'morph_label' in arm, f'Missing morph_label: config={ci} arm={arm_name}'
            assert 'alpha' in arm, f'Missing alpha: config={ci} arm={arm_name}'
            assert arm['closure'] <= 1e-8, \
                f'Closure too high: config={ci} arm={arm_name} err={arm["closure"]:.2e}'
            assert arm.get('trace', 0.0) <= 1e-8, \
                f'Trace too high: config={ci} arm={arm_name} err={arm["trace"]:.2e}'

    for cat_counts in arm_morph_counts.values():
        assert sum(cat_counts.values()) == total_configs, 'Category count mismatch'

    assert os.path.exists(f'{RESULTS_DIR}/chiral_topology_test.npz'), 'NPZ not written'
    assert os.path.exists(f'{RESULTS_DIR}/chiral_topology_all_arms.csv'), 'CSV not written'
    print('  All assertions passed.')

    step11_write_report(all_test_configs, arm_morph_counts, exclusive_cats,
                        evidence_rows, per_config_summary, handedness_results,
                        uv_results, scaling_results, ensemble_results, elapsed)

    manifest_files = [
        f'{RESULTS_DIR}/chiral_topology_test.npz',
        f'{RESULTS_DIR}/chiral_topology_all_arms.csv',
        f'{RESULTS_DIR}/chiral_topology_evidence_table.csv',
        f'{RESULTS_DIR}/chiral_topology_handedness.csv',
        f'{RESULTS_DIR}/chiral_topology_ensemble.csv',
        f'{FIGURES_DIR}/chiral_topology_test_summary.png',
        f'{FIGURES_DIR}/chiral_topology_2d_heatmaps.png',
        f'{DOCS_DIR}/CHIRAL_TOPOLOGY_HYPOTHESIS_TEST.md',
    ]
    manifest_lines = []
    for p in manifest_files:
        if os.path.exists(p):
            manifest_lines.append(f'{_sha256(p)}  ./{p}')
    mpath = f'{DOCS_DIR}/SHA256_CHIRAL_TOPOLOGY_MANIFEST.txt'
    with open(mpath, 'w') as f:
        f.write('\n'.join(manifest_lines) + '\n')
    print(f'Wrote SHA256 manifest: {mpath}')

    n_loc_ring_chi = arm_morph_counts['ring_chi_pos'].get('LOCALIZED INTERIOR PEAK', 0) + \
                     arm_morph_counts['ring_chi_neg'].get('LOCALIZED INTERIOR PEAK', 0)
    n_loc_controls = arm_morph_counts['tensor_3d'].get('LOCALIZED INTERIOR PEAK', 0) + \
                     arm_morph_counts['chain'].get('LOCALIZED INTERIOR PEAK', 0) + \
                     arm_morph_counts['ring_chi0'].get('LOCALIZED INTERIOR PEAK', 0)

    print(f'\n{"=" * 60}')
    print(f'CHIRAL TOPOLOGY TEST COMPLETE — {elapsed / 60:.1f} min')
    print('=' * 60)
    print(f'Total configs: {len(all_test_configs)}')
    print(f'Localized peaks in ring chi!=0: {n_loc_ring_chi}')
    print(f'Localized peaks in controls: {n_loc_controls}')
    if exclusive_cats:
        print(f'EXCLUSIVE morphologies in ring chi!=0: {exclusive_cats}')
    else:
        print('No exclusive morphologies found.')
    print(f'Handedness tests: {len(handedness_results)}')
    print(f'2D scans: {len(uv_results)}')
    print(f'Ensemble runs: {len(ensemble_results)}')


if __name__ == '__main__':
    main()
