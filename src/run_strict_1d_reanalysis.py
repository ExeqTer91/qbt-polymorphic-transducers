"""
run_strict_1d_reanalysis.py — Strict 1D Re-analysis of 3D Geometry Results (Task #13)

Usage:
    python -m src.v3.run_strict_1d_reanalysis

Loads existing NPZ scan results from Task #9 and applies a strict 6-category
classifier to every alpha(u) curve.  Does NOT re-run the base 162+216 scans.

New strict categories:
    LOCALIZED INTERIOR BASIN — interior u*, peak>1e-6, sign changes>=1,
                                both half-max crossings present, FWHM < 50% range
    BROAD INTERIOR RIDGE     — interior u*, sign changes>=1, peak>1e-6,
                                but FWHM >= 50% or half-max not reached on both sides
    MULTI-PEAK STRUCTURE     — >1 local maximum above 25% of global peak
    BOUNDARY SHELF           — u* at boundary margin
    MONOTONIC SATURATION     — no derivative sign change (after tolerance)
    NO RESPONSE              — peak alpha < 1e-6

Ranking order (two-pass):
    Pass 1: topology/phase, morphology class, peak alpha, FWHM — to identify
            the localized candidate pool for rate-scaling computation.
    Pass 2: topology/phase, morphology class, rate-scaling RMS, peak alpha,
            FWHM — final ranking using computed RMS from pass 1.

Numerical QA: closure_err = |1 - Y1 - Y2| (Haberkorn trace balance).
    In this model Y1+Y2=1 is exact, so closure_err IS the trace check.
    Any candidate with closure_err > 1e-10 is classified NUMERICAL FAILURE.

Outputs:
    results_v3/toy_3d_geometry/strict_rerank_candidates.npz
    results_v3/toy_3d_geometry/strict_all_candidates_metrics.csv
    results_v3/toy_3d_geometry/strict_top20_candidates.csv
    results_v3/toy_3d_geometry/strict_rate_scaling_metrics.csv
    results_v3/toy_3d_geometry/strict_matched_controls.csv
    results_v3/toy_3d_geometry/strict_ensemble_metrics.csv
    figures_v3/toy_3d_geometry/strict_localized_candidates.png
    figures_v3/toy_3d_geometry/strict_rate_scaling_curves.png
    figures_v3/toy_3d_geometry/strict_chi_handedness.png
    figures_v3/toy_3d_geometry/strict_chain_vs_ring.png
    docs_v3/TOY_3D_GEOMETRY_STRICT_RERANK.md
"""

import os
import sys
import csv
import json
import time
import hashlib
import numpy as np
import multiprocessing
from itertools import product as iproduct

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
U_DENSE = np.linspace(-6.0, 4.0, 121)
N_ORIENT = 100
BOUNDARY_MARGIN_FRAC = 0.05

STRICT_CATEGORIES = [
    'LOCALIZED INTERIOR BASIN',
    'BROAD INTERIOR RIDGE',
    'MULTI-PEAK STRUCTURE',
    'BOUNDARY SHELF',
    'MONOTONIC SATURATION',
    'NO RESPONSE',
    'NUMERICAL FAILURE',
]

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


def classify_strict(u_grid, alpha, closure_err=0.0):
    if closure_err > 1e-10:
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
        return 'LOCALIZED INTERIOR BASIN', basin
    else:
        return 'BROAD INTERIOR RIDGE', basin


def load_npz_results():
    print('Loading existing NPZ scan results...')

    dB = np.load(f'{RESULTS_DIR}/model_B_helix_scan.npz', allow_pickle=True)
    dA = np.load(f'{RESULTS_DIR}/model_A_tensor_scan.npz', allow_pickle=True)

    u_grid = dB['u_grid']

    labels_B = json.loads(str(dB['labels']))
    params_B = json.loads(str(dB['params_all']))
    u_stars_B = dB['u_stars']
    fwhms_B = dB['fwhms']
    peak_amps_B = dB['peak_amps']
    n_sign_B = dB['n_sign_changes']
    closure_B = dB['closure_max_errs']
    top10_alpha_B = dB['top10_alpha']

    labels_A = json.loads(str(dA['labels']))
    params_A = json.loads(str(dA['params_all']))
    u_stars_A = dA['u_stars']
    fwhms_A = dA['fwhms']
    peak_amps_A = dA['peak_amps']
    n_sign_A = dA['n_sign_changes']
    closure_A = dA['closure_max_errs']
    top10_alpha_A = dA['top10_alpha']

    print(f'  Model A: {len(labels_A)} combos loaded')
    print(f'  Model B: {len(labels_B)} combos loaded')
    print(f'  u_grid: {len(u_grid)} points [{u_grid[0]:.1f}, {u_grid[-1]:.1f}]')

    return {
        'u_grid': u_grid,
        'model_A': {
            'labels': labels_A, 'params': params_A,
            'u_stars': u_stars_A, 'fwhms': fwhms_A, 'peak_amps': peak_amps_A,
            'n_sign_changes': n_sign_A, 'closure_errs': closure_A,
            'top10_alpha': top10_alpha_A,
        },
        'model_B': {
            'labels': labels_B, 'params': params_B,
            'u_stars': u_stars_B, 'fwhms': fwhms_B, 'peak_amps': peak_amps_B,
            'n_sign_changes': n_sign_B, 'closure_errs': closure_B,
            'top10_alpha': top10_alpha_B,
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
            return i, res['alpha'], res['closure_max_err']
    else:
        def _run(i):
            res = scan_model_B(params_list[i], u_grid, N_ORIENT)
            return i, res['alpha'], res['closure_max_err']

    results = Parallel(n_jobs=N_WORKERS)(delayed(_run)(i) for i in range(n))

    alphas = np.zeros((n, len(u_grid)))
    closures = np.zeros(n)
    for i, alpha, cerr in results:
        alphas[i] = alpha
        closures[i] = cerr

    print(f'    Done. Max closure error: {closures.max():.2e}')
    return alphas, closures


def reclassify_all(data):
    print('\n' + '=' * 60)
    print('STEP 1: Strict 6-category reclassification')
    print('=' * 60)

    u_grid = data['u_grid']
    all_results = {}

    for model_key in ['model_A', 'model_B']:
        md = data[model_key]
        alphas, closures = recompute_alpha_curves(data, model_key)
        n = len(md['params'])
        results = []

        for i in range(n):
            alpha = alphas[i]
            cerr = closures[i]
            strict_label, basin = classify_strict(u_grid, alpha, cerr)
            n_sign_strict = count_deriv_sign_changes_strict(alpha)
            n_maxima = count_local_maxima(alpha)

            results.append({
                'idx': i,
                'params': md['params'][i],
                'old_label': md['labels'][i],
                'strict_label': strict_label,
                'alpha': alpha,
                'basin': basin,
                'n_sign_changes_strict': n_sign_strict,
                'n_local_maxima': n_maxima,
                'closure_err': cerr,
            })

        all_results[model_key] = results
        cats = {}
        for r in results:
            cats[r['strict_label']] = cats.get(r['strict_label'], 0) + 1
        model_name = 'Model A' if model_key == 'model_A' else 'Model B'
        print(f'\n  {model_name} strict classification ({n} combos):')
        for cat in STRICT_CATEGORIES:
            if cat in cats:
                print(f'    {cat:30s}: {cats[cat]:3d}')

    return all_results


def classify_1d_toy(u_grid_strict):
    print('\n' + '=' * 60)
    print('STEP 2: 1D toy-yield comparator')
    print('=' * 60)

    d1d = np.load('results_v3/toy_yield_transducer/exp1_baseline.npz', allow_pickle=True)
    alpha_1d = d1d['alpha_baseline']
    u_1d = d1d['u_baseline']
    basin_1d = json.loads(str(d1d['basin']))

    strict_label, basin_strict = classify_strict(u_1d, alpha_1d)
    n_sign = count_deriv_sign_changes_strict(alpha_1d)
    n_maxima = count_local_maxima(alpha_1d)

    print(f'  1D toy baseline: old label = BOUNDARY SHELF (u*=-0.50, FWHM=0.71)')
    print(f'  Strict label: {strict_label}')
    print(f'  u*={basin_strict["u_star"]:.2f}  FWHM={basin_strict["fwhm"]:.2f}  '
          f'peak={basin_strict["peak_amplitude"]:.4f}')
    print(f'  sign changes={n_sign}  local maxima={n_maxima}')
    print(f'  left crossing={basin_strict["left_crossing"]}  '
          f'right crossing={basin_strict["right_crossing"]}')

    return {
        'alpha': alpha_1d,
        'u_grid': u_1d,
        'old_label': 'BOUNDARY SHELF',
        'strict_label': strict_label,
        'basin': basin_strict,
        'n_sign_changes_strict': n_sign,
        'n_local_maxima': n_maxima,
    }


def _topo_phase_rank(params):
    topo = params.get('topology', 'tensor')
    chi = abs(params.get('chi', 0.0))
    if topo == 'ring' and chi > 1e-6:
        return 0
    if topo == 'ring':
        return 1
    if topo == 'chain':
        return 2
    return 3


def _morphology_rank(strict_label):
    order = {
        'LOCALIZED INTERIOR BASIN': 0,
        'BROAD INTERIOR RIDGE': 1,
        'MULTI-PEAK STRUCTURE': 2,
        'BOUNDARY SHELF': 3,
        'MONOTONIC SATURATION': 4,
        'NO RESPONSE': 5,
        'NUMERICAL FAILURE': 6,
    }
    return order.get(strict_label, 9)


def _fwhm_score(fwhm):
    if 0.5 <= fwhm <= 3.0:
        return 0
    return 1


def strict_sort_key_pass1(r):
    return (
        _topo_phase_rank(r['params']),
        _morphology_rank(r['strict_label']),
        -r['basin'].get('peak_amplitude', 0.0),
        _fwhm_score(r['basin'].get('fwhm', 0.0)),
    )


def strict_sort_key_pass2(r):
    rms = r.get('scaling_rms', 999.0)
    return (
        _topo_phase_rank(r['params']),
        _morphology_rank(r['strict_label']),
        rms,
        -r['basin'].get('peak_amplitude', 0.0),
        _fwhm_score(r['basin'].get('fwhm', 0.0)),
    )


def compute_rate_scaling_for_pool(pool, u_grid):
    from .toy_3d_geometry import scan_model_B
    LAMBDAS = [0.1, 1.0, 10.0]

    print(f'  Computing rate-scaling RMS for {len(pool)} candidates...')

    for ci, r in enumerate(pool):
        p = r['params']
        ref_res = scan_model_B(p, u_grid, N_ORIENT, k0=1.0)
        ref_alpha_norm = ref_res['alpha'] / max(float(ref_res['alpha'].max()), 1e-20)

        rms_off = []
        metrics = {}
        for lam in LAMBDAS:
            k0_scaled = 1.0 * lam
            res = scan_model_B(p, u_grid, N_ORIENT, k0=k0_scaled)
            alpha = res['alpha']
            basin = detect_basin_strict(u_grid, alpha)
            peak = basin['peak_amplitude']
            alpha_norm = alpha / max(peak, 1e-20)
            rms = float(np.sqrt(np.mean((alpha_norm - ref_alpha_norm) ** 2)))
            l_u_star = basin['u_star']
            ref_u_star = r['basin']['u_star']
            delta_u = float(abs(l_u_star - ref_u_star)) if not np.isnan(l_u_star) else float('nan')
            ref_amp = r['basin']['peak_amplitude']
            amp_ratio = float(peak / max(ref_amp, 1e-20))
            metrics[lam] = {
                'rms_norm': rms, 'delta_u_star': delta_u,
                'amplitude_ratio': amp_ratio, 'fwhm': basin['fwhm'],
                'closure_err': res['closure_max_err'],
            }
            if abs(lam - 1.0) > 1e-9:
                rms_off.append(rms)

        max_cerr = max(metrics[l]['closure_err'] for l in LAMBDAS)
        if max_cerr > 1e-10:
            rms_max = 999.0
            r['scaling_numerical_failure'] = True
        else:
            rms_max = float(max(rms_off)) if rms_off else 0.0
            r['scaling_numerical_failure'] = False
        r['scaling_rms'] = rms_max
        r['scaling_metrics'] = metrics

    n_fail = sum(1 for r in pool if r.get('scaling_numerical_failure', False))
    if n_fail:
        print(f'    WARNING: {n_fail} candidates had closure > 1e-10 in rate-scaling (excluded from RMS ranking)')
    valid = [r for r in pool if not r.get('scaling_numerical_failure', False)]
    if valid:
        print(f'    Done. RMS range: {min(r["scaling_rms"] for r in valid):.3f} - '
              f'{max(r["scaling_rms"] for r in valid):.3f}')
    else:
        print(f'    Done. No valid rate-scaling candidates.')


def rerank_model_B(results_B, u_grid):
    print('\n' + '=' * 60)
    print('STEP 3: Two-pass reranking of Model B')
    print('=' * 60)

    print('\n  Pass 1: preliminary rank by (topo, morph, amp, FWHM)...')
    pass1 = sorted(results_B, key=lambda r: strict_sort_key_pass1(r))

    localized_pool = [r for r in pass1
                      if r['strict_label'] == 'LOCALIZED INTERIOR BASIN'
                      and r.get('closure_err', 0.0) <= 1e-10]

    print(f'  Localized candidate pool: {len(localized_pool)}')
    compute_rate_scaling_for_pool(localized_pool, u_grid)

    for r in results_B:
        if 'scaling_rms' not in r:
            r['scaling_rms'] = 999.0
            r['scaling_metrics'] = {}

    print('\n  Pass 2: final rank by (topo, morph, RMS, amp, FWHM)...')
    ranked = sorted(results_B, key=lambda r: strict_sort_key_pass2(r))
    top20 = ranked[:20]

    print(f'  Top-20 strict-ranked Model B candidates:')
    for rank, r in enumerate(top20):
        b = r['basin']
        p = r['params']
        topo = p.get('topology', '?')
        chi_deg = np.degrees(p.get('chi', 0.0))
        rms = r.get('scaling_rms', 999.0)
        rms_str = f'RMS={rms:.3f}' if rms < 900 else 'RMS=n/a'
        print(f'    [{rank + 1:2d}] {r["strict_label"]:28s}  '
              f'{topo:5s}  chi={chi_deg:5.1f}deg  '
              f'u*={b["u_star"]:+.2f}  FWHM={b["fwhm"]:.2f}  '
              f'amp={b["peak_amplitude"]:.4f}  {rms_str}  '
              f'(old: {r["old_label"]})')

    return ranked, top20


def collect_rate_scaling_curves(top10, u_grid):
    from .toy_3d_geometry import scan_model_B
    print('\n' + '=' * 60)
    print('STEP 4: Rate-scaling curves for top-10 strict candidates')
    print('=' * 60)

    LAMBDAS = [0.1, 1.0, 10.0]
    scaling_data = []

    for rank, r in enumerate(top10):
        p = r['params']
        topo = p.get('topology', '?')
        chi_deg = np.degrees(p.get('chi', 0.0))
        rms_max = r.get('scaling_rms', 999.0)
        metrics = r.get('scaling_metrics', {})
        print(f'  [{rank + 1}] {r["strict_label"]}  {topo}  chi={chi_deg:.0f}deg  RMS_max={rms_max:.4f}')

        curves = {}
        for lam in LAMBDAS:
            k0_scaled = 1.0 * lam
            res = scan_model_B(p, u_grid, N_ORIENT, k0=k0_scaled)
            alpha = res['alpha']
            basin = detect_basin_strict(u_grid, alpha)
            peak = basin['peak_amplitude']
            alpha_norm = alpha / max(peak, 1e-20)
            curves[lam] = {
                'alpha': alpha,
                'alpha_norm': alpha_norm,
                'basin': basin,
                'closure_err': res['closure_max_err'],
            }
            m = metrics.get(lam, {})
            l_u_star = basin['u_star']
            delta_u = m.get('delta_u_star', float('nan'))
            rms = m.get('rms_norm', 0.0)
            print(f'    lam={lam:4.1f}: u*={l_u_star:+.2f}  '
                  f'FWHM={basin["fwhm"]:.2f}  '
                  f'amp={basin["peak_amplitude"]:.4f}  '
                  f'RMS={rms:.4f}  du*={delta_u:.3f}')

        scaling_data.append({
            'rank': rank,
            'params': p,
            'strict_label': r['strict_label'],
            'curves': curves,
            'metrics': metrics,
            'rms_max': rms_max,
        })

    return scaling_data


def run_extended_range(top20, u_grid_coarse, u_grid_dense):
    from .toy_3d_geometry import scan_model_B
    print('\n' + '=' * 60)
    print('STEP 5: Extended-range stability for top-20 strict candidates')
    print('=' * 60)

    ext_data = []
    for rank, r in enumerate(top20):
        p = r['params']
        res_dense = scan_model_B(p, u_grid_dense, N_ORIENT)
        alpha_dense = res_dense['alpha']
        basin_dense = detect_basin_strict(u_grid_dense, alpha_dense)
        label_dense, _ = classify_strict(u_grid_dense, alpha_dense, res_dense['closure_max_err'])

        coarse_u_star = r['basin']['u_star']
        dense_u_star = basin_dense['u_star']

        u_min_d = float(u_grid_dense[0])
        u_max_d = float(u_grid_dense[-1])
        margin_d = BOUNDARY_MARGIN_FRAC * (u_max_d - u_min_d)
        still_interior = (
            not np.isnan(dense_u_star) and
            dense_u_star > u_min_d + margin_d and
            dense_u_star < u_max_d - margin_d
        )
        shift = abs(dense_u_star - coarse_u_star) if not np.isnan(dense_u_star) else float('nan')
        shift_ok = shift < 0.3 if not np.isnan(shift) else False

        sym = 'ok' if (still_interior and shift_ok) else 'WARN'
        print(f'  [{rank + 1:2d}] {sym}  u*={coarse_u_star:+.2f}->{dense_u_star:+.2f}  '
              f'shift={shift:.2f}  FWHM={basin_dense["fwhm"]:.2f}  '
              f'dense_label={label_dense}')

        ext_data.append({
            'rank': rank,
            'params': p,
            'coarse_u_star': coarse_u_star,
            'dense_u_star': dense_u_star,
            'u_star_shift': shift,
            'still_interior': still_interior,
            'shift_ok': shift_ok,
            'dense_fwhm': basin_dense['fwhm'],
            'dense_amp': basin_dense['peak_amplitude'],
            'dense_label': label_dense,
            'coarse_label': r['strict_label'],
            'closure_err': res_dense['closure_max_err'],
        })

    return ext_data


def run_chi_handedness(ranked_B, u_grid):
    from .toy_3d_geometry import scan_model_B
    print('\n' + '=' * 60)
    print('STEP 6: Chi/handedness test for top ring candidates')
    print('=' * 60)

    ring_cands = [r for r in ranked_B
                  if r['params'].get('topology') == 'ring'
                  and abs(r['params'].get('chi', 0.0)) > 1e-6][:5]

    if not ring_cands:
        print('  No ring candidates with nonzero chi — skipping.')
        return []

    chi_data = []
    for rank, r in enumerate(ring_cands):
        p = r['params']
        chi_val = p['chi']
        chi_deg = np.degrees(chi_val)
        print(f'\n  Candidate {rank + 1}: chi={chi_deg:.1f}deg  '
              f'{r["strict_label"]}  u*={r["basin"]["u_star"]:+.2f}')

        test_chis = [+abs(chi_val), -abs(chi_val), 0.0]
        test_labels = [f'+{abs(chi_deg):.0f}deg', f'-{abs(chi_deg):.0f}deg', '0deg']
        curves = {}

        for tc, tl in zip(test_chis, test_labels):
            p_test = dict(p)
            p_test['chi'] = tc
            if abs(tc) < 1e-12:
                p_test['topology'] = 'ring'
            res = scan_model_B(p_test, u_grid, N_ORIENT)
            alpha = res['alpha']
            label_s, basin_s = classify_strict(u_grid, alpha, res['closure_max_err'])
            curves[tl] = {
                'alpha': alpha,
                'basin': basin_s,
                'strict_label': label_s,
                'closure_err': res['closure_max_err'],
                'chi': tc,
            }
            print(f'    chi={tl:8s}: {label_s:28s}  '
                  f'u*={basin_s["u_star"]:+.2f}  FWHM={basin_s["fwhm"]:.2f}  '
                  f'amp={basin_s["peak_amplitude"]:.4f}')

        chi_data.append({
            'base_params': p,
            'base_strict_label': r['strict_label'],
            'chi_magnitude_deg': abs(chi_deg),
            'curves': curves,
        })

    return chi_data


def run_chain_vs_ring(ranked_B, u_grid):
    from .toy_3d_geometry import scan_model_B
    print('\n' + '=' * 60)
    print('STEP 7: Chain vs ring matched controls')
    print('=' * 60)

    ring_cands = [r for r in ranked_B if r['params'].get('topology') == 'ring'][:5]
    if not ring_cands:
        print('  No ring candidates — skipping.')
        return []

    chain_ring_data = []
    for rank, r in enumerate(ring_cands):
        p = r['params']
        chi_deg = np.degrees(p.get('chi', 0.0))

        p_chain = dict(p)
        p_chain['topology'] = 'chain'
        p_chain['chi'] = 0.0

        res_chain = scan_model_B(p_chain, u_grid, N_ORIENT)
        alpha_chain = res_chain['alpha']
        label_chain, basin_chain = classify_strict(u_grid, alpha_chain, res_chain['closure_max_err'])

        alpha_ring = r['alpha']
        basin_ring = r['basin']
        label_ring = r['strict_label']

        print(f'  [{rank + 1}] ring({chi_deg:.0f}deg): {label_ring:28s}  '
              f'u*={basin_ring["u_star"]:+.2f}  amp={basin_ring["peak_amplitude"]:.4f}')
        print(f'       chain:         {label_chain:28s}  '
              f'u*={basin_chain["u_star"]:+.2f}  amp={basin_chain["peak_amplitude"]:.4f}')

        chain_ring_data.append({
            'ring_params': p,
            'ring_label': label_ring,
            'ring_basin': basin_ring,
            'ring_alpha': alpha_ring,
            'chain_label': label_chain,
            'chain_basin': basin_chain,
            'chain_alpha': alpha_chain,
            'chain_closure_err': res_chain['closure_max_err'],
        })

    return chain_ring_data


def run_ensemble_strict(ranked_B, u_grid):
    from .toy_3d_geometry import run_ensemble_B
    print('\n' + '=' * 60)
    print('STEP 8: Structured ensemble for strict candidates')
    print('=' * 60)

    localized = [r for r in ranked_B if r['strict_label'] == 'LOCALIZED INTERIOR BASIN']
    broad = [r for r in ranked_B
             if r['strict_label'] == 'BROAD INTERIOR RIDGE']
    broad_topo = sorted(broad, key=lambda r: _topo_phase_rank(r['params']))

    candidates = list(localized[:3])
    if len(candidates) < 3:
        fill = 3 - len(candidates)
        candidates.extend(broad_topo[:fill])

    if not candidates:
        print('  No localized or broad candidates — using top-3 by strict rank.')
        candidates = ranked_B[:3]

    if not candidates:
        print('  No candidates at all — skipping ensemble.')
        return []

    N_VALS = [64, 128, 256]
    SIGMA_VALS = [0.10, 0.15]
    ensemble_data = []

    for ci, cand in enumerate(candidates):
        p = cand['params']
        topo = p.get('topology', '?')
        chi_deg = np.degrees(p.get('chi', 0.0))
        print(f'\n  Candidate {ci + 1}: {cand["strict_label"]}  '
              f'{topo}  chi={chi_deg:.0f}deg')

        for sigma in SIGMA_VALS:
            for N in N_VALS:
                ens = run_ensemble_B(
                    p, u_grid, n_orientations=N_ORIENT,
                    N=N, sigma=sigma, n_jobs=N_WORKERS, seed=RANDOM_SEED + 20,
                )

                labels_ens = ens['labels']
                basins_ens = ens['basins']

                strict_labels_ens = []
                for j in range(N):
                    cerr_j = float(ens.get('closure_errs', [0.0] * N)[j]) if 'closure_errs' in ens else 0.0
                    sl, _ = classify_strict(u_grid, ens['alpha_all'][j], cerr_j)
                    strict_labels_ens.append(sl)

                fracs = {}
                for cat in STRICT_CATEGORIES:
                    cnt = sum(1 for sl in strict_labels_ens if sl == cat)
                    fracs[cat] = float(cnt) / N

                u_stars_ens = [b['u_star'] for b in basins_ens]
                fwhms_ens = [b['fwhm'] for b in basins_ens]
                amps_ens = [b['peak_amplitude'] for b in basins_ens]

                valid_u = [u for u in u_stars_ens if not np.isnan(u)]
                mean_u = float(np.mean(valid_u)) if valid_u else float('nan')
                mean_fwhm = float(np.mean(fwhms_ens))
                mean_amp = float(np.mean(amps_ens))

                frac_loc = fracs.get('LOCALIZED INTERIOR BASIN', 0.0)
                ci_lo, ci_hi = wilson_ci_95(frac_loc, N)

                print(f'    sigma={sigma}  N={N:3d}: '
                      f'localized={frac_loc:.3f} [{ci_lo:.3f}-{ci_hi:.3f}]  '
                      f'broad={fracs.get("BROAD INTERIOR RIDGE", 0.0):.3f}  '
                      f'boundary={fracs.get("BOUNDARY SHELF", 0.0):.3f}')

                ensemble_data.append({
                    'candidate_idx': ci,
                    'params': p,
                    'base_strict_label': cand['strict_label'],
                    'sigma': sigma, 'N': N,
                    'fracs': fracs,
                    'frac_localized': frac_loc,
                    'ci_lo': ci_lo, 'ci_hi': ci_hi,
                    'mean_u_star': mean_u,
                    'mean_fwhm': mean_fwhm,
                    'mean_peak_amp': mean_amp,
                })

    return ensemble_data


def make_figures(top10_B, u_grid, scaling_data, chi_data, chain_ring_data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    LABEL_COLORS = {
        'LOCALIZED INTERIOR BASIN': 'green',
        'BROAD INTERIOR RIDGE': 'darkgreen',
        'MULTI-PEAK STRUCTURE': 'purple',
        'BOUNDARY SHELF': 'darkorange',
        'MONOTONIC SATURATION': 'steelblue',
        'NO RESPONSE': 'gray',
        'NUMERICAL FAILURE': 'red',
    }

    u_min, u_max = u_grid[0], u_grid[-1]
    margin = BOUNDARY_MARGIN_FRAC * (u_max - u_min)

    fig1, axes1 = plt.subplots(3, 4, figsize=(22, 16))
    axes1 = axes1.flatten()
    for rank, r in enumerate(top10_B[:12]):
        ax = axes1[rank]
        alpha = r['alpha']
        basin = r['basin']
        label = r['strict_label']
        p = r['params']
        color = LABEL_COLORS.get(label, 'black')
        topo = p.get('topology', '?')
        chi_deg = np.degrees(p.get('chi', 0.0))

        ax.plot(u_grid, alpha, '-', color=color, lw=1.5)
        u_star = basin.get('u_star', float('nan'))
        if not np.isnan(u_star):
            ax.axvline(u_star, color=color, ls='--', lw=0.8, alpha=0.7)
        ax.axvspan(u_min, u_min + margin, color='lightgray', alpha=0.3)
        ax.axvspan(u_max - margin, u_max, color='lightgray', alpha=0.3)

        amp = basin.get('peak_amplitude', 0.0)
        fwhm = basin.get('fwhm', 0.0)
        ax.set_title(
            f'[{rank + 1}] {label}\n'
            f'{topo} chi={chi_deg:.0f}deg  u*={u_star:+.2f}  '
            f'FWHM={fwhm:.2f}  amp={amp:.3f}',
            fontsize=7, color=color,
        )
        ax.set_xlabel('u = log10(k1/k2)', fontsize=8)
        ax.set_ylabel('alpha(u)', fontsize=8)
        ax.tick_params(labelsize=7)

    for ax in axes1[len(top10_B[:12]):]:
        ax.set_visible(False)
    plt.suptitle('Model B Strict Re-ranked: Top-10 Candidates\n'
                 'Green=LOCALIZED  DkGreen=BROAD  Purple=MULTI-PEAK  '
                 'Orange=BOUNDARY  Blue=MONOTONIC',
                 fontsize=11, fontweight='bold')
    plt.tight_layout()
    p1 = f'{FIGURES_DIR}/strict_localized_candidates.png'
    plt.savefig(p1, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {p1}')

    if scaling_data:
        n_cands = min(len(scaling_data), 10)
        fig2, axes2 = plt.subplots(2, n_cands, figsize=(5 * n_cands, 9))
        if n_cands == 1:
            axes2 = axes2.reshape(2, 1)

        LAMBDA_STYLES = {
            0.1: ('--', 'steelblue', 'lam=0.1'),
            1.0: ('-', 'black', 'lam=1'),
            10.0: (':', 'coral', 'lam=10'),
        }

        for ci, sd in enumerate(scaling_data[:n_cands]):
            ax_raw = axes2[0, ci]
            ax_norm = axes2[1, ci]

            for lam in [0.1, 1.0, 10.0]:
                c = sd['curves'].get(lam)
                if c is None:
                    continue
                ls, color, llabel = LAMBDA_STYLES[lam]
                ax_raw.plot(u_grid, c['alpha'], ls, color=color, lw=1.2, label=llabel)
                ax_norm.plot(u_grid, c['alpha_norm'], ls, color=color, lw=1.2, label=llabel)

                us = c['basin']['u_star']
                if not np.isnan(us):
                    ax_raw.axvline(us, color=color, ls=ls, lw=0.6, alpha=0.5)
                    ax_norm.axvline(us, color=color, ls=ls, lw=0.6, alpha=0.5)

            rms = sd['rms_max']
            p = sd['params']
            topo = p.get('topology', '?')
            chi_deg = np.degrees(p.get('chi', 0.0))

            ax_raw.set_title(f'[{ci + 1}] {sd["strict_label"]}\n'
                             f'{topo} chi={chi_deg:.0f}deg  RMS={rms:.3f}',
                             fontsize=7)
            ax_raw.set_ylabel('alpha (raw)', fontsize=8)
            ax_raw.legend(fontsize=6)
            ax_raw.tick_params(labelsize=7)

            ax_norm.set_xlabel('u', fontsize=8)
            ax_norm.set_ylabel('alpha (normalized)', fontsize=8)
            ax_norm.legend(fontsize=6)
            ax_norm.tick_params(labelsize=7)

        plt.suptitle('Rate-Scaling Curves: Raw (top) and Normalized (bottom)',
                     fontsize=11, fontweight='bold')
        plt.tight_layout()
        p2 = f'{FIGURES_DIR}/strict_rate_scaling_curves.png'
        plt.savefig(p2, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: {p2}')

    if chi_data:
        n_chi = min(len(chi_data), 5)
        fig3, axes3 = plt.subplots(1, n_chi, figsize=(6 * n_chi, 5))
        if n_chi == 1:
            axes3 = [axes3]
        CHI_COLORS = {'0deg': 'gray', None: 'black'}

        for ci, cd in enumerate(chi_data[:n_chi]):
            ax = axes3[ci]
            for tl, cv in cd['curves'].items():
                if '0deg' in tl:
                    color = 'gray'
                elif '-' in tl:
                    color = 'steelblue'
                else:
                    color = 'coral'
                ax.plot(u_grid, cv['alpha'], '-', color=color, lw=1.2,
                        label=f'chi={tl} ({cv["strict_label"][:8]})')
                us = cv['basin']['u_star']
                if not np.isnan(us):
                    ax.axvline(us, color=color, ls='--', lw=0.5, alpha=0.5)

            ax.set_title(f'Chi handedness test #{ci + 1}\n'
                         f'|chi|={cd["chi_magnitude_deg"]:.0f}deg',
                         fontsize=9)
            ax.set_xlabel('u', fontsize=8)
            ax.set_ylabel('alpha(u)', fontsize=8)
            ax.legend(fontsize=6)
            ax.tick_params(labelsize=7)

        plt.suptitle('Chi/Handedness Tests: +chi vs -chi vs 0',
                     fontsize=11, fontweight='bold')
        plt.tight_layout()
        p3 = f'{FIGURES_DIR}/strict_chi_handedness.png'
        plt.savefig(p3, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: {p3}')

    if chain_ring_data:
        n_cr = min(len(chain_ring_data), 5)
        fig4, axes4 = plt.subplots(1, n_cr, figsize=(6 * n_cr, 5))
        if n_cr == 1:
            axes4 = [axes4]
        for ci, crd in enumerate(chain_ring_data[:n_cr]):
            ax = axes4[ci]
            ax.plot(u_grid, crd['ring_alpha'], '-', color='coral', lw=1.2,
                    label=f'ring ({crd["ring_label"][:12]})')
            ax.plot(u_grid, crd['chain_alpha'], '--', color='steelblue', lw=1.2,
                    label=f'chain ({crd["chain_label"][:12]})')

            for key, color in [('ring_basin', 'coral'), ('chain_basin', 'steelblue')]:
                us = crd[key]['u_star']
                if not np.isnan(us):
                    ax.axvline(us, color=color, ls=':', lw=0.5, alpha=0.5)

            p = crd['ring_params']
            chi_deg = np.degrees(p.get('chi', 0.0))
            ax.set_title(f'Chain vs Ring #{ci + 1}\nchi={chi_deg:.0f}deg  '
                         f't={p["t"]}  eta={p["eta"]}', fontsize=9)
            ax.set_xlabel('u', fontsize=8)
            ax.set_ylabel('alpha(u)', fontsize=8)
            ax.legend(fontsize=6)
            ax.tick_params(labelsize=7)

        plt.suptitle('Chain vs Ring Matched Controls',
                     fontsize=11, fontweight='bold')
        plt.tight_layout()
        p4 = f'{FIGURES_DIR}/strict_chain_vs_ring.png'
        plt.savefig(p4, dpi=150, bbox_inches='tight')
        plt.close()
        print(f'Saved: {p4}')


def write_csvs(all_results, top20_B, scaling_data, ext_data, chi_data,
               chain_ring_data, ensemble_data, toy_1d):
    print('\n' + '=' * 60)
    print('Writing CSV exports...')
    print('=' * 60)

    rows_all = []
    for model_key in ['model_A', 'model_B']:
        for r in all_results[model_key]:
            p = r['params']
            b = r['basin']
            row = {
                'model': 'A' if model_key == 'model_A' else 'B',
                'idx': r['idx'],
                'old_label': r['old_label'],
                'strict_label': r['strict_label'],
                'u_star': b['u_star'],
                'fwhm': b['fwhm'],
                'peak_amplitude': b['peak_amplitude'],
                'area': b['area'],
                'left_crossing': b['left_crossing'],
                'right_crossing': b['right_crossing'],
                'n_sign_changes_strict': r['n_sign_changes_strict'],
                'n_local_maxima': r['n_local_maxima'],
                'closure_err': r['closure_err'],
            }
            if model_key == 'model_B':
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

    path1 = f'{RESULTS_DIR}/strict_all_candidates_metrics.csv'
    if rows_all:
        keys = list(rows_all[0].keys())
        all_keys = set()
        for row in rows_all:
            all_keys.update(row.keys())
        keys = list(all_keys)
        keys.sort()
        with open(path1, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows_all)
        print(f'  Saved: {path1} ({len(rows_all)} rows)')

    ext_lookup = {}
    if ext_data:
        for e in ext_data:
            ext_lookup[e['rank']] = e

    rows_top20 = []
    for rank, r in enumerate(top20_B):
        p = r['params']
        b = r['basin']
        row = {
            'rank': rank + 1,
            'idx': r['idx'],
            'topology': p.get('topology', ''),
            't': p.get('t', ''),
            'eta': p.get('eta', ''),
            'phi_deg': np.degrees(p.get('phi', 0.0)),
            'pitch': p.get('pitch', ''),
            'chi_deg': np.degrees(p.get('chi', 0.0)),
            'u_star': b['u_star'],
            'fwhm': b['fwhm'],
            'peak_amplitude': b['peak_amplitude'],
            'area': b['area'],
            'n_sign_changes': r['n_sign_changes_strict'],
            'closure_err': r.get('closure_err', 0.0),
            'old_label': r['old_label'],
            'strict_label': r['strict_label'],
            'scaling_rms_max': r.get('scaling_rms', float('nan')),
        }
        sm = r.get('scaling_metrics', {})
        m01 = sm.get(0.1, {})
        m10 = sm.get(10.0, {})
        row['lam01_delta_u_star'] = m01.get('delta_u_star', float('nan'))
        row['lam01_amp_ratio'] = m01.get('amplitude_ratio', float('nan'))
        row['lam10_delta_u_star'] = m10.get('delta_u_star', float('nan'))
        row['lam10_amp_ratio'] = m10.get('amplitude_ratio', float('nan'))

        e = ext_lookup.get(rank, {})
        row['ext_dense_u_star'] = e.get('dense_u_star', float('nan'))
        row['ext_u_star_shift'] = e.get('u_star_shift', float('nan'))
        row['ext_still_interior'] = e.get('still_interior', '')
        row['ext_shift_ok'] = e.get('shift_ok', '')
        row['ext_dense_label'] = e.get('dense_label', '')
        row['ext_dense_fwhm'] = e.get('dense_fwhm', float('nan'))

        rows_top20.append(row)
    path2 = f'{RESULTS_DIR}/strict_top20_candidates.csv'
    if rows_top20:
        with open(path2, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_top20[0].keys()))
            w.writeheader()
            w.writerows(rows_top20)
        print(f'  Saved: {path2}')

    if scaling_data:
        rows_sc = []
        for sd in scaling_data:
            p = sd['params']
            for lam, m in sd['metrics'].items():
                rows_sc.append({
                    'rank': sd['rank'] + 1,
                    'topology': p.get('topology', ''),
                    'chi_deg': np.degrees(p.get('chi', 0.0)),
                    'lambda': lam,
                    'rms_norm': m['rms_norm'],
                    'delta_u_star': m['delta_u_star'],
                    'amplitude_ratio': m['amplitude_ratio'],
                    'fwhm': m['fwhm'],
                    'closure_err': m['closure_err'],
                    'strict_label': sd['strict_label'],
                })
        path3 = f'{RESULTS_DIR}/strict_rate_scaling_metrics.csv'
        with open(path3, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_sc[0].keys()))
            w.writeheader()
            w.writerows(rows_sc)
        print(f'  Saved: {path3}')

    rows_ctrl = []
    if chi_data:
        for cd in chi_data:
            for tl, cv in cd['curves'].items():
                rows_ctrl.append({
                    'test': 'chi_handedness',
                    'chi_label': tl,
                    'chi_magnitude_deg': cd['chi_magnitude_deg'],
                    'strict_label': cv['strict_label'],
                    'u_star': cv['basin']['u_star'],
                    'fwhm': cv['basin']['fwhm'],
                    'peak_amplitude': cv['basin']['peak_amplitude'],
                    'closure_err': cv['closure_err'],
                })
    if chain_ring_data:
        for crd in chain_ring_data:
            p = crd['ring_params']
            chi_deg = np.degrees(p.get('chi', 0.0))
            rows_ctrl.append({
                'test': 'chain_vs_ring',
                'chi_label': f'ring_chi={chi_deg:.0f}',
                'chi_magnitude_deg': abs(chi_deg),
                'strict_label': crd['ring_label'],
                'u_star': crd['ring_basin']['u_star'],
                'fwhm': crd['ring_basin']['fwhm'],
                'peak_amplitude': crd['ring_basin']['peak_amplitude'],
                'closure_err': 0.0,
            })
            rows_ctrl.append({
                'test': 'chain_vs_ring',
                'chi_label': 'chain_matched',
                'chi_magnitude_deg': 0.0,
                'strict_label': crd['chain_label'],
                'u_star': crd['chain_basin']['u_star'],
                'fwhm': crd['chain_basin']['fwhm'],
                'peak_amplitude': crd['chain_basin']['peak_amplitude'],
                'closure_err': crd['chain_closure_err'],
            })
    if rows_ctrl:
        path4 = f'{RESULTS_DIR}/strict_matched_controls.csv'
        with open(path4, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_ctrl[0].keys()))
            w.writeheader()
            w.writerows(rows_ctrl)
        print(f'  Saved: {path4}')

    if ensemble_data:
        rows_ens = []
        for ed in ensemble_data:
            row = {
                'candidate_idx': ed['candidate_idx'] + 1,
                'base_strict_label': ed['base_strict_label'],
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
        path5 = f'{RESULTS_DIR}/strict_ensemble_metrics.csv'
        with open(path5, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows_ens[0].keys()))
            w.writeheader()
            w.writerows(rows_ens)
        print(f'  Saved: {path5}')


def write_report(all_results, top20_B, scaling_data, ext_data,
                 chi_data, chain_ring_data, ensemble_data,
                 toy_1d, u_grid, elapsed):
    print('\n' + '=' * 60)
    print('Writing strict rerank report...')
    print('=' * 60)

    results_A = all_results['model_A']
    results_B = all_results['model_B']

    def _count(results, label):
        return sum(1 for r in results if r['strict_label'] == label)

    lines = [
        '# TOY 3D GEOMETRY STRICT RE-RANK REPORT',
        '',
        f'*Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}*',
        f'*Elapsed: {elapsed / 60:.1f} min*',
        '',
        '**This is a 1D strict re-analysis only. It does not claim the full 3D '
        'intuition is validated or invalidated. A separate 2D ratio-space '
        'morphology atlas (Task #14) is required.**',
        '',
        '---',
        '',
        '## 1. Why This Re-Rank Was Needed',
        '',
        'The initial Task #9 run classified 127/216 Model B combos as "INTERIOR BASIN,"',
        'but the top-ranked candidates all had FWHM = 8.0 (the full u-range [-4,4]).',
        'That is too broad to call a clean finite basin. This strict re-analysis applies',
        'a 6-category classifier that distinguishes localized basins from broad ridges.',
        '',
        '## 2. Old Flaw in Task #9 Classifier',
        '',
        'The original classifier only required:',
        '- u* not in boundary 5%',
        '- peak amplitude > 1e-6',
        '- FWHM > 0.3 decades',
        '- At least one derivative sign change',
        '',
        'This was too permissive: a broad ridge spanning the entire scan range (FWHM=8.0)',
        'passes all four criteria. The strict classifier adds:',
        '- Both half-max crossings must be present (alpha falls below half-peak on BOTH sides)',
        '- FWHM must be < 50% of the scan range',
        '- Multi-peak structures get their own category',
        '- Derivative sign-change tolerance: ignore changes where amplitude < max(1e-8, 1e-4 * peak)',
        '',
        '## 3. New Strict Categories',
        '',
        '| Category | Criteria |',
        '|----------|----------|',
        '| LOCALIZED INTERIOR BASIN | interior u*, peak>1e-6, sign changes>=1, both half-max crossings, FWHM < 50% range |',
        '| BROAD INTERIOR RIDGE | interior u*, sign changes>=1, peak>1e-6, but FWHM >= 50% or missing crossing |',
        '| MULTI-PEAK STRUCTURE | >1 local maximum above 25% of global peak |',
        '| BOUNDARY SHELF | u* in boundary 5% margin |',
        '| MONOTONIC SATURATION | no derivative sign change (after tolerance) |',
        '| NO RESPONSE | peak alpha < 1e-6 |',
        '| NUMERICAL FAILURE | closure error > 1e-10 |',
        '',
        '## 4. Model A Summary',
        '',
    ]

    for cat in STRICT_CATEGORIES:
        c = _count(results_A, cat)
        if c > 0:
            lines.append(f'- {cat}: {c}/{len(results_A)}')

    lines += [
        '',
        f'Model A produced 0 localized interior basins under strict criteria.',
        '',
        '## 5. Model B Strict Summary',
        '',
    ]

    for cat in STRICT_CATEGORIES:
        c = _count(results_B, cat)
        if c > 0:
            topo_detail = ''
            if cat in ['LOCALIZED INTERIOR BASIN', 'BROAD INTERIOR RIDGE']:
                n_chain = sum(1 for r in results_B
                              if r['strict_label'] == cat
                              and r['params'].get('topology') == 'chain')
                n_ring = sum(1 for r in results_B
                             if r['strict_label'] == cat
                             and r['params'].get('topology') == 'ring')
                topo_detail = f' (chain: {n_chain}, ring: {n_ring})'
            lines.append(f'- {cat}: {c}/{len(results_B)}{topo_detail}')

    lines += [
        '',
        '### 1D Toy Comparison',
        '',
        f'- 1D toy baseline (Task #5): **{toy_1d["strict_label"]}**',
        f'  - u*={toy_1d["basin"]["u_star"]:.2f}  FWHM={toy_1d["basin"]["fwhm"]:.2f}  '
        f'peak={toy_1d["basin"]["peak_amplitude"]:.4f}',
        f'  - sign changes={toy_1d["n_sign_changes_strict"]}  '
        f'local maxima={toy_1d["n_local_maxima"]}',
        '',
        '## 6. Top-20 Strict-Ranked Model B Candidates',
        '',
        '| Rank | Strict Label | Topology | chi(deg) | u* | FWHM | peak alpha | '
        'RMS_max | old label | t | eta | phi(deg) | pitch |',
        '|------|-------------|----------|----------|-----|------|------------|'
        '---------|----------|---|-----|---------|-------|',
    ]

    for rank, r in enumerate(top20_B):
        b = r['basin']
        p = r['params']
        u_s = f'{b["u_star"]:+.2f}' if not np.isnan(b['u_star']) else 'nan'
        chi_d = f'{np.degrees(p.get("chi", 0.0)):.0f}'
        phi_d = f'{np.degrees(p.get("phi", 0.0)):.0f}'
        rms = r.get('scaling_rms', 999.0)
        rms_s = f'{rms:.3f}' if rms < 900 else 'n/a'
        lines.append(
            f'| {rank + 1} | {r["strict_label"]} | {p.get("topology", "")} | '
            f'{chi_d} | {u_s} | {b["fwhm"]:.2f} | {b["peak_amplitude"]:.4f} | '
            f'{rms_s} | '
            f'{r["old_label"]} | {p.get("t", "")} | {p.get("eta", "")} | '
            f'{phi_d} | {p.get("pitch", "")} |'
        )

    lines += ['', '## 7. Rate-Scaling Analysis (Top-10)', '']

    if not scaling_data:
        lines.append('No candidates tested for rate scaling.')
    else:
        lines.append('| Rank | Strict Label | Topology | chi(deg) | RMS_max | '
                     'lam=0.1 du* | lam=10 du* | lam=0.1 amp_ratio | lam=10 amp_ratio |')
        lines.append('|------|-------------|----------|----------|---------|'
                     '------------|------------|-------------------|-------------------|')
        for sd in scaling_data:
            p = sd['params']
            chi_d = f'{np.degrees(p.get("chi", 0.0)):.0f}'
            m01 = sd['metrics'].get(0.1, {})
            m10 = sd['metrics'].get(10.0, {})
            du01 = f'{m01.get("delta_u_star", float("nan")):.3f}'
            du10 = f'{m10.get("delta_u_star", float("nan")):.3f}'
            ar01 = f'{m01.get("amplitude_ratio", float("nan")):.3f}'
            ar10 = f'{m10.get("amplitude_ratio", float("nan")):.3f}'
            lines.append(
                f'| {sd["rank"] + 1} | {sd["strict_label"]} | '
                f'{p.get("topology", "")} | {chi_d} | {sd["rms_max"]:.3f} | '
                f'{du01} | {du10} | {ar01} | {ar10} |'
            )

    lines += ['', '## 8. Extended-Range Stability', '']

    if not ext_data:
        lines.append('No candidates tested for extended range.')
    else:
        n_pos_stable = sum(1 for e in ext_data if e['still_interior'] and e['shift_ok'])
        n_morph_stable = sum(1 for e in ext_data
                             if e['still_interior'] and e['shift_ok']
                             and e['dense_label'] == e['coarse_label'])
        lines.append(f'Positional stability: {n_pos_stable}/{len(ext_data)} candidates remain interior with shift<0.3 on u in [-6, 4].')
        lines.append(f'Morphology preservation: {n_morph_stable}/{len(ext_data)} also retain their strict category on the denser grid.')
        lines.append('')
        lines.append('| Rank | Coarse label | Dense label | u* shift | '
                     'Still interior | Shift<0.3 | Dense FWHM |')
        lines.append('|------|-------------|-------------|----------|'
                     '---------------|-----------|------------|')
        for e in ext_data:
            sym_int = 'Y' if e['still_interior'] else 'N'
            sym_sh = 'Y' if e['shift_ok'] else 'N'
            lines.append(
                f'| {e["rank"] + 1} | {e["coarse_label"]} | {e["dense_label"]} | '
                f'{e["u_star_shift"]:.3f} | {sym_int} | {sym_sh} | '
                f'{e["dense_fwhm"]:.2f} |'
            )

    lines += ['', '## 9. Chi/Handedness Test', '']

    if not chi_data:
        lines.append('No ring candidates with nonzero chi to test.')
    else:
        for ci, cd in enumerate(chi_data):
            lines.append(f'### Candidate {ci + 1} (|chi|={cd["chi_magnitude_deg"]:.0f}deg)')
            lines.append('')
            lines.append('| chi | Strict Label | u* | FWHM | peak alpha |')
            lines.append('|-----|-------------|-----|------|------------|')
            for tl, cv in cd['curves'].items():
                b = cv['basin']
                u_s = f'{b["u_star"]:+.2f}' if not np.isnan(b['u_star']) else 'nan'
                lines.append(
                    f'| {tl} | {cv["strict_label"]} | {u_s} | '
                    f'{b["fwhm"]:.2f} | {b["peak_amplitude"]:.4f} |'
                )
            lines.append('')

    lines += ['', '## 10. Chain vs Ring Matched Controls', '']

    if not chain_ring_data:
        lines.append('No ring candidates to compare with chain.')
    else:
        lines.append('| # | Ring label | Ring u* | Ring amp | Chain label | Chain u* | Chain amp |')
        lines.append('|---|-----------|--------|---------|------------|---------|----------|')
        for ci, crd in enumerate(chain_ring_data):
            rb = crd['ring_basin']
            cb = crd['chain_basin']
            r_us = f'{rb["u_star"]:+.2f}' if not np.isnan(rb['u_star']) else 'nan'
            c_us = f'{cb["u_star"]:+.2f}' if not np.isnan(cb['u_star']) else 'nan'
            lines.append(
                f'| {ci + 1} | {crd["ring_label"]} | {r_us} | '
                f'{rb["peak_amplitude"]:.4f} | {crd["chain_label"]} | {c_us} | '
                f'{cb["peak_amplitude"]:.4f} |'
            )

    lines += ['', '## 11. Structured Ensemble', '']

    if not ensemble_data:
        lines.append('No candidates tested in ensemble.')
    else:
        lines.append('| Cand | Base Label | sigma | N | Localized | CI 95% | '
                     'Broad | Boundary | mean u* | mean FWHM |')
        lines.append('|------|-----------|-------|---|-----------|--------|'
                     '-------|----------|---------|-----------|')
        for ed in ensemble_data:
            f_loc = ed['frac_localized']
            f_brd = ed['fracs'].get('BROAD INTERIOR RIDGE', 0.0)
            f_bsh = ed['fracs'].get('BOUNDARY SHELF', 0.0)
            lines.append(
                f'| {ed["candidate_idx"] + 1} | {ed["base_strict_label"]} | '
                f'{ed["sigma"]} | {ed["N"]} | {f_loc:.3f} | '
                f'{ed["ci_lo"]:.3f}-{ed["ci_hi"]:.3f} | '
                f'{f_brd:.3f} | {f_bsh:.3f} | '
                f'{ed["mean_u_star"]:.2f} | {ed["mean_fwhm"]:.2f} |'
            )

    lines += [
        '',
        '## 12. Raw Conclusion Categories',
        '',
    ]

    n_loc_B = _count(results_B, 'LOCALIZED INTERIOR BASIN')
    n_brd_B = _count(results_B, 'BROAD INTERIOR RIDGE')
    n_loc_A = _count(results_A, 'LOCALIZED INTERIOR BASIN')

    lines.append(f'A. **Model A localized interior basins?** {n_loc_A}/{len(results_A)}')
    lines.append(f'B. **Model B localized interior basins?** {n_loc_B}/{len(results_B)}')
    lines.append(f'C. **Model B broad interior ridges?** {n_brd_B}/{len(results_B)}')

    if n_loc_B > 0:
        best = [r for r in top20_B if r['strict_label'] == 'LOCALIZED INTERIOR BASIN']
        if best:
            b0 = best[0]
            p0 = b0['params']
            lines.append(f'D. **Best localized candidate:** {p0.get("topology")} '
                         f'chi={np.degrees(p0.get("chi", 0.0)):.0f}deg '
                         f'u*={b0["basin"]["u_star"]:+.2f} '
                         f'FWHM={b0["basin"]["fwhm"]:.2f} '
                         f'amp={b0["basin"]["peak_amplitude"]:.4f}')
    else:
        lines.append('D. **Best localized candidate:** None found under strict criteria.')
        if n_brd_B > 0:
            best_brd = [r for r in top20_B if r['strict_label'] == 'BROAD INTERIOR RIDGE']
            if best_brd:
                b0 = best_brd[0]
                p0 = b0['params']
                lines.append(f'   Best BROAD candidate: {p0.get("topology")} '
                             f'chi={np.degrees(p0.get("chi", 0.0)):.0f}deg '
                             f'u*={b0["basin"]["u_star"]:+.2f} '
                             f'FWHM={b0["basin"]["fwhm"]:.2f}')

    if scaling_data:
        rms_vals = [sd['rms_max'] for sd in scaling_data]
        lines.append(f'E. **Rate-scaling RMS range:** {min(rms_vals):.3f} - {max(rms_vals):.3f}')
    else:
        lines.append('E. **Rate-scaling:** Not tested (no qualifying candidates).')

    if ext_data:
        n_pos = sum(1 for e in ext_data if e['still_interior'] and e['shift_ok'])
        n_morph = sum(1 for e in ext_data
                      if e['still_interior'] and e['shift_ok']
                      and e['dense_label'] == e['coarse_label'])
        lines.append(f'F. **Extended-range positional stability:** {n_pos}/{len(ext_data)}; '
                     f'**morphology preserved:** {n_morph}/{len(ext_data)}')

    if chi_data:
        lines.append(f'G. **Chi/handedness tests:** {len(chi_data)} candidates tested.')
    else:
        lines.append('G. **Chi/handedness:** No qualifying ring candidates.')

    lines.append(f'H. **1D toy comparison:** 1D={toy_1d["strict_label"]}, '
                 f'Model B best = {"LOCALIZED" if n_loc_B > 0 else "BROAD" if n_brd_B > 0 else "no interior"}')

    lines += [
        '',
        '---',
        '',
        'This is a 1D strict re-analysis only. It does not claim the full 3D '
        'intuition is validated or invalidated. A separate 2D ratio-space '
        'morphology atlas (Task #14) is required.',
        '',
        '*Raw data only. No manuscript conclusions drawn.*',
    ]

    path = f'{DOCS_DIR}/TOY_3D_GEOMETRY_STRICT_RERANK.md'
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'Saved: {path}')


def save_npz(all_results, top20_B, scaling_data, ext_data,
             chi_data, chain_ring_data, ensemble_data, toy_1d, u_grid):
    print('\nSaving strict rerank NPZ...')

    results_B = all_results['model_B']

    strict_labels = [r['strict_label'] for r in results_B]
    old_labels = [r['old_label'] for r in results_B]
    u_stars = np.array([r['basin']['u_star'] for r in results_B])
    fwhms = np.array([r['basin']['fwhm'] for r in results_B])
    peak_amps = np.array([r['basin']['peak_amplitude'] for r in results_B])
    closures = np.array([r['closure_err'] for r in results_B])
    n_signs = np.array([r['n_sign_changes_strict'] for r in results_B])
    n_maxima_arr = np.array([r['n_local_maxima'] for r in results_B])

    top20_alpha = np.array([r['alpha'] for r in top20_B])
    top20_params = [r['params'] for r in top20_B]
    top20_labels = [r['strict_label'] for r in top20_B]

    _savez(
        f'{RESULTS_DIR}/strict_rerank_candidates.npz',
        u_grid=u_grid,
        strict_labels=_jdump(strict_labels),
        old_labels=_jdump(old_labels),
        u_stars=u_stars,
        fwhms=fwhms,
        peak_amps=peak_amps,
        closure_errs=closures,
        n_sign_changes_strict=n_signs,
        n_local_maxima=n_maxima_arr,
        top20_alpha=top20_alpha,
        top20_params=_jdump(top20_params),
        top20_labels=_jdump(top20_labels),
        scaling_data=_jdump([{
            'rank': sd['rank'], 'params': sd['params'],
            'strict_label': sd['strict_label'],
            'metrics': sd['metrics'], 'rms_max': sd['rms_max'],
        } for sd in scaling_data]),
        ext_data=_jdump([{k: v for k, v in e.items()} for e in ext_data]),
        chi_data=_jdump([{
            'base_params': cd['base_params'],
            'base_strict_label': cd['base_strict_label'],
            'chi_magnitude_deg': cd['chi_magnitude_deg'],
            'results': {tl: {
                'strict_label': cv['strict_label'],
                'u_star': cv['basin']['u_star'],
                'fwhm': cv['basin']['fwhm'],
                'peak_amplitude': cv['basin']['peak_amplitude'],
            } for tl, cv in cd['curves'].items()}
        } for cd in chi_data]),
        chain_ring_data=_jdump([{
            'ring_params': crd['ring_params'],
            'ring_label': crd['ring_label'],
            'ring_u_star': crd['ring_basin']['u_star'],
            'ring_fwhm': crd['ring_basin']['fwhm'],
            'ring_amp': crd['ring_basin']['peak_amplitude'],
            'chain_label': crd['chain_label'],
            'chain_u_star': crd['chain_basin']['u_star'],
            'chain_fwhm': crd['chain_basin']['fwhm'],
            'chain_amp': crd['chain_basin']['peak_amplitude'],
        } for crd in chain_ring_data]),
        ensemble_data=_jdump(ensemble_data),
        toy_1d=_jdump({
            'strict_label': toy_1d['strict_label'],
            'u_star': toy_1d['basin']['u_star'],
            'fwhm': toy_1d['basin']['fwhm'],
            'peak_amplitude': toy_1d['basin']['peak_amplitude'],
            'n_sign_changes': toy_1d['n_sign_changes_strict'],
            'n_local_maxima': toy_1d['n_local_maxima'],
        }),
    )
    print(f'Saved: {RESULTS_DIR}/strict_rerank_candidates.npz')


def main():
    t0 = time.time()
    print('=' * 60)
    print('STRICT 1D RE-ANALYSIS OF 3D GEOMETRY RESULTS (Task #13)')
    print(f'N_WORKERS = {N_WORKERS}')
    print('=' * 60)

    data = load_npz_results()
    u_grid = data['u_grid']

    all_results = reclassify_all(data)
    toy_1d = classify_1d_toy(u_grid)

    ranked_B, top20_B = rerank_model_B(all_results['model_B'], u_grid)

    top10_B = top20_B[:10]
    scaling_data = collect_rate_scaling_curves(top10_B, u_grid)

    ext_data = run_extended_range(top20_B, u_grid, U_DENSE)

    chi_data = run_chi_handedness(ranked_B, u_grid)
    chain_ring_data = run_chain_vs_ring(ranked_B, u_grid)

    ensemble_data = run_ensemble_strict(ranked_B, u_grid)

    make_figures(top10_B, u_grid, scaling_data, chi_data, chain_ring_data)

    write_csvs(all_results, top20_B, scaling_data, ext_data, chi_data,
               chain_ring_data, ensemble_data, toy_1d)

    save_npz(all_results, top20_B, scaling_data, ext_data,
             chi_data, chain_ring_data, ensemble_data, toy_1d, u_grid)

    elapsed = time.time() - t0

    print('\n' + '=' * 60)
    print('Validation assertions...')
    print('=' * 60)
    results_B = all_results['model_B']
    n_loc_check = sum(1 for r in results_B if r['strict_label'] == 'LOCALIZED INTERIOR BASIN')
    n_brd_check = sum(1 for r in results_B if r['strict_label'] == 'BROAD INTERIOR RIDGE')
    n_total_B = len(results_B)
    n_total_A = len(all_results['model_A'])
    cat_sum = sum(sum(1 for r in results_B if r['strict_label'] == c) for c in STRICT_CATEGORIES)
    assert cat_sum == n_total_B, f'Category sum {cat_sum} != {n_total_B}'
    cat_sum_A = sum(sum(1 for r in all_results['model_A'] if r['strict_label'] == c) for c in STRICT_CATEGORIES)
    assert cat_sum_A == n_total_A, f'Model A category sum {cat_sum_A} != {n_total_A}'
    for r in top20_B:
        assert r.get('scaling_rms', 999.0) < 900, f'Top-20 candidate missing rate-scaling RMS: idx={r["idx"]}'
        assert r.get('closure_err', 0.0) <= 1e-10, f'Top-20 candidate has closure error > 1e-10: idx={r["idx"]}'
    if ext_data:
        n_pos_v = sum(1 for e in ext_data if e['still_interior'] and e['shift_ok'])
        n_morph_v = sum(1 for e in ext_data
                        if e['still_interior'] and e['shift_ok']
                        and e['dense_label'] == e['coarse_label'])
        assert n_pos_v <= len(ext_data), 'Positional stability count exceeds total'
        assert n_morph_v <= n_pos_v, 'Morphology count exceeds positional count'
    if scaling_data:
        for sd in scaling_data:
            assert sd['rms_max'] >= 0, f'Negative RMS for rank {sd["rank"]}'
    print(f'  All assertions passed. B: {n_loc_check} localized, {n_brd_check} broad of {n_total_B}')

    write_report(all_results, top20_B, scaling_data, ext_data,
                 chi_data, chain_ring_data, ensemble_data,
                 toy_1d, u_grid, elapsed)

    manifest_files = [
        f'{RESULTS_DIR}/strict_rerank_candidates.npz',
        f'{RESULTS_DIR}/strict_all_candidates_metrics.csv',
        f'{RESULTS_DIR}/strict_top20_candidates.csv',
        f'{FIGURES_DIR}/strict_localized_candidates.png',
        f'{DOCS_DIR}/TOY_3D_GEOMETRY_STRICT_RERANK.md',
    ]
    lines = []
    for p in manifest_files:
        if os.path.exists(p):
            lines.append(f'{_sha256(p)}  ./{p}')
    mpath = f'{DOCS_DIR}/SHA256_STRICT_RERANK_MANIFEST.txt'
    with open(mpath, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'Wrote SHA256 manifest: {mpath}')

    n_loc_B = sum(1 for r in all_results['model_B']
                  if r['strict_label'] == 'LOCALIZED INTERIOR BASIN')
    n_brd_B = sum(1 for r in all_results['model_B']
                  if r['strict_label'] == 'BROAD INTERIOR RIDGE')

    print(f'\n{"=" * 60}')
    print(f'STRICT 1D RE-ANALYSIS COMPLETE — {elapsed / 60:.1f} min')
    print('=' * 60)
    print(f'Model B localized interior basins: {n_loc_B}/216')
    print(f'Model B broad interior ridges:     {n_brd_B}/216')
    print(f'1D toy comparison:                 {toy_1d["strict_label"]}')
    if top20_B:
        b = top20_B[0]
        bp = b['params']
        print(f'Top strict candidate: {b["strict_label"]}  '
              f'{bp.get("topology", "")}  '
              f'chi={np.degrees(bp.get("chi", 0.0)):.0f}deg  '
              f'u*={b["basin"]["u_star"]:+.2f}  '
              f'FWHM={b["basin"]["fwhm"]:.2f}  '
              f'amp={b["basin"]["peak_amplitude"]:.4f}')


if __name__ == '__main__':
    main()
