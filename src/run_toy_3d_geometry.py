"""
run_toy_3d_geometry.py — 3D Geometry Hypothesis Test CLI runner.

Usage:
    python -m src.v3.run_toy_3d_geometry

Core question:
    Does adding true 3D spatial structure (full Fibonacci-sphere orientation
    dependence + multi-site helix/ring topology) convert the 1D toy-yield
    boundary shelf into an INTERIOR FINITE RESPONSE BASIN?

Experiments:
    Preflight  : closure + trace checks for Model A and B
    Model A    : 162-combo tensor-coupling grid scan
    Model B    : 216-combo helix/ring grid scan (54 chain + 162 ring)
    Extended   : wider u-range check for all interior candidates
    Convergence: N=100 vs N=300 Fibonacci check for top candidates
    Scaling    : rate-scaling test (lambda in {0.1,1,10}) for interior candidates
    Ensemble   : structured ensemble (N in {64,128,256}, sigma in {0.10,0.15})
                 for candidates that pass interior-basin criteria

Outputs:
    results_v3/toy_3d_geometry/model_A_tensor_scan.npz
    results_v3/toy_3d_geometry/model_B_helix_scan.npz
    figures_v3/toy_3d_geometry/model_A_best_candidates.png
    figures_v3/toy_3d_geometry/model_B_best_candidates.png
    docs_v3/TOY_3D_GEOMETRY_RAW_REPORT.md

Classification labels:
    INTERIOR BASIN      — u_star interior (not in boundary 5%), FWHM>0.3, alpha>1e-6, sign change
    BOUNDARY SHELF      — u_star at boundary, or FWHM<0.3
    MONOTONIC SATURATION— no derivative sign change
    NO RESPONSE         — peak alpha < 1e-6
    NUMERICAL FAILURE   — closure or trace violation
"""

import os
import sys
import json
import time
import hashlib
import numpy as np
import multiprocessing
from itertools import product as iproduct
from joblib import Parallel, delayed

# ─────────────────────────────────────────────────────────
# Environment: CPU only, no BLAS threading
# ─────────────────────────────────────────────────────────
os.environ.setdefault('OMP_NUM_THREADS',      '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS',      '1')
os.environ.setdefault('NUMEXPR_NUM_THREADS',  '1')
os.environ.setdefault('CUDA_VISIBLE_DEVICES', '')

# ─────────────────────────────────────────────────────────
# Output directories
# ─────────────────────────────────────────────────────────
RESULTS_DIR = 'results_v3/toy_3d_geometry'
FIGURES_DIR = 'figures_v3/toy_3d_geometry'
DOCS_DIR    = 'docs_v3'

for _d in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
    os.makedirs(_d, exist_ok=True)

# ─────────────────────────────────────────────────────────
# Parallelism
# ─────────────────────────────────────────────────────────
_phys     = multiprocessing.cpu_count()
N_WORKERS = int(os.environ.get('N_WORKERS', max(1, min(_phys - 2, 24))))
RANDOM_SEED = 42

# ─────────────────────────────────────────────────────────
# Grids
# ─────────────────────────────────────────────────────────
U_COARSE = np.linspace(-4.0, 4.0, 81)   # primary scan
U_DENSE  = np.linspace(-6.0, 4.0, 121)  # extended range check
N_ORIENT_MAIN = 100   # primary orientation count
N_ORIENT_CONV = 300   # convergence check

# ─────────────────────────────────────────────────────────
# Model A parameter grid
# ─────────────────────────────────────────────────────────
_DELTA0_VALS = [0.05, 0.1, 0.2]
_GX0_VAL     = 1.0
_GY0_VALS    = [0.0, 0.2]
_DZ_VALS     = [0.0, 0.1, 0.25]
_AX_VALS     = [0.1, 0.25, 0.5]
_AY_VALS     = [0.0, 0.1, 0.25]

PARAM_GRID_A = [
    {'Delta0': d0, 'gx0': _GX0_VAL, 'gy0': gy, 'dz': dz, 'ax': ax, 'ay': ay}
    for d0, gy, dz, ax, ay
    in iproduct(_DELTA0_VALS, _GY0_VALS, _DZ_VALS, _AX_VALS, _AY_VALS)
]
# 3*2*3*3*3 = 162 combos

# ─────────────────────────────────────────────────────────
# Model B parameter grid
# ─────────────────────────────────────────────────────────
_T_VALS     = [0.5, 1.0, 2.0]
_ETA_VALS   = [0.1, 0.25, 0.5]
_PHI_VALS   = [2 * np.pi / 3, np.pi / 2]
_PITCH_VALS = [0.2, 0.5, 1.0]
_CHI_VALS   = [0.0, np.pi / 6, np.pi / 3]

_CHAIN_GRID = [
    {'t': t, 'eta': eta, 'phi': phi, 'pitch': pitch, 'chi': 0.0, 'topology': 'chain'}
    for t, eta, phi, pitch in iproduct(_T_VALS, _ETA_VALS, _PHI_VALS, _PITCH_VALS)
]  # 3*3*2*3 = 54

_RING_GRID = [
    {'t': t, 'eta': eta, 'phi': phi, 'pitch': pitch, 'chi': chi, 'topology': 'ring'}
    for t, eta, phi, pitch, chi
    in iproduct(_T_VALS, _ETA_VALS, _PHI_VALS, _PITCH_VALS, _CHI_VALS)
]  # 3*3*2*3*3 = 162

PARAM_GRID_B = _CHAIN_GRID + _RING_GRID  # 216 combos

# ─────────────────────────────────────────────────────────
# JSON / NPZ helpers
# ─────────────────────────────────────────────────────────

class _NpEnc(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.bool_):    return bool(obj)
        if isinstance(obj, np.integer):  return int(obj)
        if isinstance(obj, np.floating): return float(obj)
        if isinstance(obj, np.ndarray):  return obj.tolist()
        return super().default(obj)


def _jdump(v):  return json.dumps(v, cls=_NpEnc)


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


# ─────────────────────────────────────────────────────────
# Candidate ranking helper
# ─────────────────────────────────────────────────────────

def _sort_key(res):
    """Sort scan results: INTERIOR BASIN first, then by FWHM, then peak_amp."""
    label = res['label']
    fwhm  = res['basin'].get('fwhm', 0.0)
    amp   = res['basin'].get('peak_amplitude', 0.0)
    order = {'INTERIOR BASIN': 0, 'BOUNDARY SHELF': 1,
              'MONOTONIC SATURATION': 2, 'NO RESPONSE': 3, 'NUMERICAL FAILURE': 4}
    return (order.get(label, 9), -fwhm, -amp)


def _top_n(results_list, n=10):
    return sorted(results_list, key=_sort_key)[:n]


# ─────────────────────────────────────────────────────────
# Parallel scan wrappers (module-level for pickling)
# ─────────────────────────────────────────────────────────

def _run_A(combo_idx, params, u_grid, n_orient, k0=1.0):
    from .toy_3d_geometry import scan_model_A
    res = scan_model_A(params, u_grid, n_orient, k0=k0)
    res['combo_idx'] = combo_idx
    return res


def _run_B(combo_idx, params, u_grid, n_orient, k0=1.0):
    from .toy_3d_geometry import scan_model_B
    res = scan_model_B(params, u_grid, n_orient, k0=k0)
    res['combo_idx'] = combo_idx
    return res


# ─────────────────────────────────────────────────────────
# PREFLIGHT
# ─────────────────────────────────────────────────────────

def run_preflight() -> dict:
    """
    Preflight checks for both models:
      P1: Model A yield closure |Y1+Y2-1| < 1e-10
      P2: Model B yield closure |Y1+Y2-1| < 1e-10
      P3: Model A isotropic control (ax=ay=dz=0 → alpha ≈ 0)
      P4: Model A no-coupling control (gx0=gy0=0 → alpha ≈ 0)
      P5: Model B eta=0 control (no orientation coupling → alpha ≈ 0)
      P6: Model B t=0 control (no hopping → numerical singularity expected, report)
    """
    from .toy_3d_geometry import (
        solve_model_A_yields, solve_model_B_yields,
        scan_model_A, scan_model_B,
        fibonacci_sphere_pts, u_to_rates,
    )

    print('\n' + '=' * 60)
    print('PREFLIGHT: 3D Geometry Models')
    print('=' * 60)
    results = {}

    # ── P1: Model A closure ──────────────────────────────
    print('\n[P1] Model A yield closure...')
    tol_closure = 1e-10
    pts_pf = fibonacci_sphere_pts(20)
    u_vals_pf = [-2.0, 0.0, 2.0]
    p1_max_err = 0.0
    p1_details = []
    params_pf_A = {'Delta0': 0.1, 'gx0': 1.0, 'gy0': 0.1, 'dz': 0.1, 'ax': 0.25, 'ay': 0.1}
    for u in u_vals_pf:
        k1, k2 = u_to_rates(u)
        for nvec in pts_pf[:5]:
            Y1, Y2, cerr, terr = solve_model_A_yields(
                nvec, **params_pf_A, k1=k1, k2=k2,
                closure_tol=tol_closure, halt_on_violation=False,
            )
            p1_max_err = max(p1_max_err, cerr)
            p1_details.append({'u': u, 'Y1': Y1, 'Y2': Y2, 'cerr': cerr, 'terr': terr})
    p1_pass = p1_max_err < tol_closure
    print(f'  max closure err = {p1_max_err:.2e}  (tol=1e-10) -> {"PASS" if p1_pass else "FAIL"}')
    results['P1_model_A_closure'] = {'passed': p1_pass, 'max_err': p1_max_err, 'details': p1_details}

    # ── P2: Model B closure ──────────────────────────────
    print('\n[P2] Model B yield closure...')
    p2_max_err = 0.0
    p2_details = []
    params_pf_B_chain = {'t': 1.0, 'eta': 0.25, 'phi': 2*np.pi/3, 'pitch': 0.5,
                          'chi': 0.0, 'topology': 'chain'}
    params_pf_B_ring  = {'t': 1.0, 'eta': 0.25, 'phi': 2*np.pi/3, 'pitch': 0.5,
                          'chi': np.pi/6, 'topology': 'ring'}
    for pB, label_pB in [(params_pf_B_chain, 'chain'), (params_pf_B_ring, 'ring')]:
        for u in u_vals_pf:
            k1, k2 = u_to_rates(u)
            for nvec in pts_pf[:5]:
                Y1, Y2, cerr, terr = solve_model_B_yields(
                    nvec, t=pB['t'], eta=pB['eta'], phi=pB['phi'],
                    pitch=pB['pitch'], chi=pB['chi'], topology=pB['topology'],
                    k1=k1, k2=k2, closure_tol=tol_closure, halt_on_violation=False,
                )
                p2_max_err = max(p2_max_err, cerr)
                p2_details.append({'label': label_pB, 'u': u, 'cerr': cerr, 'terr': terr})
    p2_pass = p2_max_err < tol_closure
    print(f'  max closure err = {p2_max_err:.2e}  (tol=1e-10) -> {"PASS" if p2_pass else "FAIL"}')
    results['P2_model_B_closure'] = {'passed': p2_pass, 'max_err': p2_max_err, 'details': p2_details}

    # ── P3: Model A isotropic control ────────────────────
    print('\n[P3] Model A isotropic control (ax=ay=dz=0 → alpha≈0)...')
    u_ctrl = np.linspace(-2.0, 2.0, 21)
    iso_params = {'Delta0': 0.1, 'gx0': 1.0, 'gy0': 0.0, 'dz': 0.0, 'ax': 0.0, 'ay': 0.0}
    iso_res = scan_model_A(iso_params, u_ctrl, n_orientations=50)
    max_alpha_iso = float(np.max(iso_res['alpha']))
    p3_pass = max_alpha_iso < 1e-8
    print(f'  max alpha = {max_alpha_iso:.2e}  (tol=1e-8) -> {"PASS" if p3_pass else "FAIL"}')
    results['P3_model_A_isotropic'] = {
        'passed': p3_pass, 'max_alpha': max_alpha_iso,
        'note': 'ax=ay=dz=0 → orientation-independent H → alpha should be ~0',
    }

    # ── P4: Model A no-coupling control ─────────────────
    print('\n[P4] Model A no-coupling control (gx0=gy0=ax=ay=0 → alpha≈0)...')
    nc_params = {'Delta0': 0.1, 'gx0': 0.0, 'gy0': 0.0, 'dz': 0.1, 'ax': 0.0, 'ay': 0.0}
    nc_res = scan_model_A(nc_params, u_ctrl, n_orientations=50)
    max_alpha_nc = float(np.max(nc_res['alpha']))
    p4_pass = max_alpha_nc < 1e-8
    print(f'  max alpha = {max_alpha_nc:.2e}  (tol=1e-8) -> {"PASS" if p4_pass else "FAIL"}')
    results['P4_model_A_no_coupling'] = {
        'passed': p4_pass, 'max_alpha': max_alpha_nc,
        'note': 'gx0=gy0=ax=ay=0 → no S<->T mixing → alpha≈0; Y1=1 for all orientations',
    }

    # ── P5: Model B eta=0 control ────────────────────────
    print('\n[P5] Model B eta=0 control (no orientation coupling → alpha≈0)...')
    eta0_params = {'t': 1.0, 'eta': 0.0, 'phi': 2*np.pi/3, 'pitch': 0.5,
                   'chi': 0.0, 'topology': 'chain'}
    eta0_res = scan_model_B(eta0_params, u_ctrl, n_orientations=50)
    max_alpha_eta0 = float(np.max(eta0_res['alpha']))
    p5_pass = max_alpha_eta0 < 1e-8
    print(f'  max alpha = {max_alpha_eta0:.2e}  (tol=1e-8) -> {"PASS" if p5_pass else "FAIL"}')
    results['P5_model_B_eta0'] = {
        'passed': p5_pass, 'max_alpha': max_alpha_eta0,
        'note': 'eta=0 → eps_j(n)=0 → H orientation-independent → alpha≈0',
    }

    # ── P6: Model B t=0 control ──────────────────────────
    print('\n[P6] Model B t=0 control (no hopping, expect degenerate/no-transport)...')
    t0_params = {'t': 1e-6, 'eta': 0.25, 'phi': 2*np.pi/3, 'pitch': 0.5,
                 'chi': 0.0, 'topology': 'chain'}
    t0_res = scan_model_B(t0_params, u_ctrl, n_orientations=50)
    max_alpha_t0 = float(np.max(t0_res['alpha']))
    # With t→0 and sink on states 1,2 only: state 0 has no direct exit → numerical warning
    # We just report; no hard PASS/FAIL criterion (system approaches singular)
    p6_pass = True  # always report, not a PASS/FAIL gate
    print(f'  max alpha = {max_alpha_t0:.2e}  (t~0, informational — not a hard gate)')
    results['P6_model_B_t0'] = {
        'passed': p6_pass, 'max_alpha': max_alpha_t0,
        'note': 't→0 makes internal transport degenerate; alpha value is informational only',
    }

    all_pass = all(v['passed'] for v in results.values())
    gate_pass = (results['P1_model_A_closure']['passed'] and
                 results['P2_model_B_closure']['passed'])

    print(f'\n{"=" * 60}')
    if all_pass:
        print('PREFLIGHT: ALL PASS — proceeding to scans.')
    else:
        failed = [k for k, v in results.items() if not v['passed']]
        print(f'PREFLIGHT FAILURES: {failed}')
        if not gate_pass:
            print('CLOSURE CHECKS FAILED — halting.')
            sys.exit(1)

    return results


# ─────────────────────────────────────────────────────────
# MODEL A SCAN
# ─────────────────────────────────────────────────────────

def run_model_A_scan(u_grid, n_orientations=N_ORIENT_MAIN) -> list:
    """Run all 162 Model A parameter combos in parallel."""
    print(f'\n{"=" * 60}')
    print(f'MODEL A: tensor coupling grid scan ({len(PARAM_GRID_A)} combos)')
    print('=' * 60)

    results = Parallel(n_jobs=N_WORKERS)(
        delayed(_run_A)(i, params, u_grid, n_orientations)
        for i, params in enumerate(PARAM_GRID_A)
    )

    n_interior = sum(1 for r in results if r['label'] == 'INTERIOR BASIN')
    n_shelf    = sum(1 for r in results if r['label'] == 'BOUNDARY SHELF')
    n_monotone = sum(1 for r in results if r['label'] == 'MONOTONIC SATURATION')
    n_none     = sum(1 for r in results if r['label'] == 'NO RESPONSE')

    print(f'  INTERIOR BASIN:       {n_interior:3d}')
    print(f'  BOUNDARY SHELF:       {n_shelf:3d}')
    print(f'  MONOTONIC SATURATION: {n_monotone:3d}')
    print(f'  NO RESPONSE:          {n_none:3d}')

    top10 = _top_n(results, 10)
    print(f'\n  Top-10 candidates:')
    for rank, r in enumerate(top10):
        b = r['basin']
        p = r['params']
        print(f'    [{rank+1}] {r["label"]:22s}  u*={b["u_star"]:+.2f}  '
              f'FWHM={b["fwhm"]:.2f}  amp={b["peak_amplitude"]:.4f}  '
              f'dz={p["dz"]}  ax={p["ax"]}  ay={p["ay"]}  '
              f'gy0={p["gy0"]}  D0={p["Delta0"]}')

    return results


# ─────────────────────────────────────────────────────────
# MODEL B SCAN
# ─────────────────────────────────────────────────────────

def run_model_B_scan(u_grid, n_orientations=N_ORIENT_MAIN) -> list:
    """Run all 216 Model B parameter combos in parallel."""
    print(f'\n{"=" * 60}')
    print(f'MODEL B: helix/ring grid scan ({len(PARAM_GRID_B)} combos: '
          f'{len(_CHAIN_GRID)} chain + {len(_RING_GRID)} ring)')
    print('=' * 60)

    results = Parallel(n_jobs=N_WORKERS)(
        delayed(_run_B)(i, params, u_grid, n_orientations)
        for i, params in enumerate(PARAM_GRID_B)
    )

    n_interior = sum(1 for r in results if r['label'] == 'INTERIOR BASIN')
    n_shelf    = sum(1 for r in results if r['label'] == 'BOUNDARY SHELF')
    n_monotone = sum(1 for r in results if r['label'] == 'MONOTONIC SATURATION')
    n_none     = sum(1 for r in results if r['label'] == 'NO RESPONSE')

    # Chain vs ring breakdown
    n_chain_interior = sum(1 for r in results
                           if r['label'] == 'INTERIOR BASIN' and r['params']['topology'] == 'chain')
    n_ring_interior  = sum(1 for r in results
                           if r['label'] == 'INTERIOR BASIN' and r['params']['topology'] == 'ring')

    print(f'  INTERIOR BASIN:       {n_interior:3d}  (chain: {n_chain_interior}, ring: {n_ring_interior})')
    print(f'  BOUNDARY SHELF:       {n_shelf:3d}')
    print(f'  MONOTONIC SATURATION: {n_monotone:3d}')
    print(f'  NO RESPONSE:          {n_none:3d}')

    top10 = _top_n(results, 10)
    print(f'\n  Top-10 candidates:')
    for rank, r in enumerate(top10):
        b = r['basin']
        p = r['params']
        phi_deg = np.degrees(p['phi'])
        chi_deg = np.degrees(p.get('chi', 0.0))
        print(f'    [{rank+1}] {r["label"]:22s}  u*={b["u_star"]:+.2f}  '
              f'FWHM={b["fwhm"]:.2f}  amp={b["peak_amplitude"]:.4f}  '
              f'{p["topology"]:5s}  t={p["t"]}  eta={p["eta"]}  '
              f'phi={phi_deg:.0f}°  pitch={p["pitch"]}  chi={chi_deg:.0f}°')

    return results


# ─────────────────────────────────────────────────────────
# EXTENDED RANGE CHECK
# ─────────────────────────────────────────────────────────

_EXT_RANGE_TOP_K = 20  # max interior candidates to check in extended-range scan per model
                        # All interior candidates are preferred; cap at 20 to bound runtime.
                        # When truncated, only the top-K (sorted by FWHM×amp) are checked;
                        # this is documented in Section 7 of the report.


def run_extended_range_check(
    results_A: list,
    results_B: list,
    n_orientations=N_ORIENT_MAIN,
) -> dict:
    """
    For interior-basin candidates: rerun on dense u∈[-6,4] grid.
    Check whether u_star remains interior on the wider range.

    All interior-basin candidates are checked up to _EXT_RANGE_TOP_K (currently
    20) per model, sorted by FWHM×amplitude.  If the total interior count exceeds
    the cap, the report notes the truncation explicitly.
    """
    print(f'\n{"=" * 60}')
    print('EXTENDED RANGE CHECK (u ∈ [-6, 4], 121 pts)')
    print(f'  (top-{_EXT_RANGE_TOP_K} interior candidates per model, sorted by FWHM×amp)')
    print('=' * 60)

    ext_results = {'model_A': [], 'model_B': []}

    int_A = [r for r in sorted(results_A, key=_sort_key) if r['label'] == 'INTERIOR BASIN']
    int_B = [r for r in sorted(results_B, key=_sort_key) if r['label'] == 'INTERIOR BASIN']

    if not int_A and not int_B:
        print('  No interior-basin candidates — skipping extended range check.')
        return ext_results

    if int_A:
        total_A = len(int_A)
        checked_A = int_A[:_EXT_RANGE_TOP_K]
        truncated_A = total_A > _EXT_RANGE_TOP_K
        print(f'\n  Model A: {total_A} interior candidates → '
              f're-scanning top-{len(checked_A)}'
              f'{" (truncated)" if truncated_A else ""} on dense grid...')
        for r in checked_A:  # capped at _EXT_RANGE_TOP_K
            res_dense = _run_A(r['combo_idx'], r['params'], U_DENSE, n_orientations)
            baseline_u_star = r['basin']['u_star']
            dense_u_star    = res_dense['basin']['u_star']
            u_min_d = float(U_DENSE[0])
            u_max_d = float(U_DENSE[-1])
            margin_d = 0.05 * (u_max_d - u_min_d)
            still_interior = (
                not np.isnan(dense_u_star) and
                dense_u_star > u_min_d + margin_d and
                dense_u_star < u_max_d - margin_d
            )
            shift = abs(dense_u_star - baseline_u_star) if not np.isnan(dense_u_star) else float('nan')
            ext_results['model_A'].append({
                'params': r['params'],
                'coarse_u_star': baseline_u_star,
                'dense_u_star': dense_u_star,
                'dense_label': res_dense['label'],
                'still_interior': still_interior,
                'u_star_shift': shift,
                'dense_fwhm': res_dense['basin']['fwhm'],
                'dense_amp': res_dense['basin']['peak_amplitude'],
            })
            sym = '✓' if still_interior else '✗'
            print(f'    {sym}  u*={baseline_u_star:+.2f} → {dense_u_star:+.2f}  '
                  f'shift={shift:.2f}  label={res_dense["label"]}')

    if int_B:
        total_B = len(int_B)
        checked_B = int_B[:_EXT_RANGE_TOP_K]
        truncated_B = total_B > _EXT_RANGE_TOP_K
        print(f'\n  Model B: {total_B} interior candidates → '
              f're-scanning top-{len(checked_B)}'
              f'{" (truncated to cap=" + str(_EXT_RANGE_TOP_K) + ")" if truncated_B else ""} on dense grid...')
        for r in checked_B:  # capped at _EXT_RANGE_TOP_K
            res_dense = _run_B(r['combo_idx'], r['params'], U_DENSE, n_orientations)
            baseline_u_star = r['basin']['u_star']
            dense_u_star    = res_dense['basin']['u_star']
            u_min_d = float(U_DENSE[0])
            u_max_d = float(U_DENSE[-1])
            margin_d = 0.05 * (u_max_d - u_min_d)
            still_interior = (
                not np.isnan(dense_u_star) and
                dense_u_star > u_min_d + margin_d and
                dense_u_star < u_max_d - margin_d
            )
            shift = abs(dense_u_star - baseline_u_star) if not np.isnan(dense_u_star) else float('nan')
            ext_results['model_B'].append({
                'params': r['params'],
                'coarse_u_star': baseline_u_star,
                'dense_u_star': dense_u_star,
                'dense_label': res_dense['label'],
                'still_interior': still_interior,
                'u_star_shift': shift,
                'dense_fwhm': res_dense['basin']['fwhm'],
                'dense_amp': res_dense['basin']['peak_amplitude'],
            })
            sym = '✓' if still_interior else '✗'
            print(f'    {sym}  u*={baseline_u_star:+.2f} → {dense_u_star:+.2f}  '
                  f'shift={shift:.2f}  label={res_dense["label"]}')

    return ext_results


# ─────────────────────────────────────────────────────────
# FIBONACCI CONVERGENCE CHECK
# ─────────────────────────────────────────────────────────

def run_fibonacci_convergence(
    top_A: list,
    top_B: list,
    u_grid,
) -> dict:
    """
    For top-3 candidates per model: compare N=100 vs N=300 Fibonacci sphere.
    Reports max and mean |alpha_300 - alpha_100| / max(alpha_100).
    """
    print(f'\n{"=" * 60}')
    print('FIBONACCI CONVERGENCE CHECK (N=100 vs N=300)')
    print('=' * 60)
    conv_results = {'model_A': [], 'model_B': []}

    for r in top_A[:3]:
        res300 = _run_A(r['combo_idx'], r['params'], u_grid, N_ORIENT_CONV)
        alpha100 = r['alpha']
        alpha300 = res300['alpha']
        scale = max(np.max(np.abs(alpha100)), 1e-20)
        rel_diff = np.abs(alpha300 - alpha100) / scale
        conv_results['model_A'].append({
            'params': r['params'],
            'label': r['label'],
            'max_rel_diff': float(rel_diff.max()),
            'mean_rel_diff': float(rel_diff.mean()),
            'u_star_shift': abs(res300['basin']['u_star'] - r['basin']['u_star']),
        })
        print(f'  A  {r["label"]:22s}  max_rel_diff={rel_diff.max():.3f}  '
              f'mean_rel_diff={rel_diff.mean():.3f}')

    for r in top_B[:3]:
        res300 = _run_B(r['combo_idx'], r['params'], u_grid, N_ORIENT_CONV)
        alpha100 = r['alpha']
        alpha300 = res300['alpha']
        scale = max(np.max(np.abs(alpha100)), 1e-20)
        rel_diff = np.abs(alpha300 - alpha100) / scale
        conv_results['model_B'].append({
            'params': r['params'],
            'label': r['label'],
            'max_rel_diff': float(rel_diff.max()),
            'mean_rel_diff': float(rel_diff.mean()),
            'u_star_shift': abs(res300['basin']['u_star'] - r['basin']['u_star']),
        })
        print(f'  B  {r["label"]:22s}  max_rel_diff={rel_diff.max():.3f}  '
              f'mean_rel_diff={rel_diff.mean():.3f}')

    return conv_results


# ─────────────────────────────────────────────────────────
# RATE-SCALING TEST
# ─────────────────────────────────────────────────────────

def run_rate_scaling(
    results_A: list,
    results_B: list,
    u_grid,
    n_orientations=N_ORIENT_MAIN,
) -> dict:
    """Rate-scaling test (lambda in {0.1, 1, 10}) for INTERIOR BASIN candidates only.

    If a model has no interior-basin candidates, the test is skipped for that model
    and reported as N/A in Section 11.  Only interior-basin candidates are meaningful
    targets for scale-invariance checking; including MONOTONIC SATURATION or
    BOUNDARY SHELF candidates would conflate distinct failure modes.
    """
    from .toy_3d_geometry import rate_scaling_test, scan_model_A, scan_model_B

    print(f'\n{"=" * 60}')
    print('RATE-SCALING TEST (lambda ∈ {0.1, 1, 10})')
    print('  (interior-basin candidates only; N/A if none)')
    print('=' * 60)

    scaling_results = {'model_A': [], 'model_B': []}
    LAMBDAS = [0.1, 1.0, 10.0]
    _MAX_CANDS = 5  # cap for runtime; top-5 by FWHM×amp among interior candidates

    # Strictly interior-basin only — MONOTONIC SATURATION / BOUNDARY SHELF excluded
    interior_A = [r for r in sorted(results_A, key=_sort_key) if r['label'] == 'INTERIOR BASIN']
    interior_B = [r for r in sorted(results_B, key=_sort_key) if r['label'] == 'INTERIOR BASIN']

    candidates_A = interior_A[:_MAX_CANDS]
    candidates_B = interior_B[:_MAX_CANDS]

    if not candidates_A:
        print('  Model A: no interior-basin candidates — rate-scaling skipped (N/A)')
    if not candidates_B:
        print('  Model B: no interior-basin candidates — rate-scaling skipped (N/A)')

    def _scan_A_k0(params, u_grid_, n_orient, k0_val):
        return scan_model_A(params, u_grid_, n_orient, k0=k0_val)

    def _scan_B_k0(params, u_grid_, n_orient, k0_val):
        return scan_model_B(params, u_grid_, n_orient, k0=k0_val)

    for r in candidates_A:
        sr = rate_scaling_test(_scan_A_k0, r['params'], u_grid, LAMBDAS, n_orientations)
        scaling_results['model_A'].append({
            'params': r['params'],
            'label': r['label'],
            'collapse_pass': sr['collapse_pass'],
            'rms_max': sr['rms_max'],
            'scaling_metrics': sr['scaling_metrics'],
        })
        sym = 'PASS' if sr['collapse_pass'] else 'FAIL'
        print(f'  A [{sym}]  {r["label"]:22s}  RMS_max={sr["rms_max"]:.3f}')

    for r in candidates_B:
        sr = rate_scaling_test(_scan_B_k0, r['params'], u_grid, LAMBDAS, n_orientations)
        scaling_results['model_B'].append({
            'params': r['params'],
            'label': r['label'],
            'collapse_pass': sr['collapse_pass'],
            'rms_max': sr['rms_max'],
            'scaling_metrics': sr['scaling_metrics'],
        })
        sym = 'PASS' if sr['collapse_pass'] else 'FAIL'
        print(f'  B [{sym}]  {r["label"]:22s}  RMS_max={sr["rms_max"]:.3f}')

    return scaling_results


# ─────────────────────────────────────────────────────────
# STRUCTURED ENSEMBLE
# ─────────────────────────────────────────────────────────

def run_ensemble(
    top_A: list,
    top_B: list,
    u_grid,
    n_orientations=N_ORIENT_MAIN,
) -> dict:
    """
    Structured ensemble for candidates that pass interior-basin criteria.
    N ∈ {64, 128, 256}, sigma ∈ {0.10, 0.15}.
    """
    from .toy_3d_geometry import run_ensemble_A, run_ensemble_B

    print(f'\n{"=" * 60}')
    print('STRUCTURED ENSEMBLE (N ∈ {64,128,256}, sigma ∈ {0.10,0.15})')
    print('=' * 60)

    ensemble_results = {'model_A': [], 'model_B': []}

    interior_A = [r for r in top_A if r['label'] == 'INTERIOR BASIN'][:2]
    interior_B = [r for r in top_B if r['label'] == 'INTERIOR BASIN'][:2]

    if not interior_A and not interior_B:
        print('  No interior-basin candidates — ensemble skipped.')
        return ensemble_results

    N_VALS     = [64, 128, 256]
    SIGMA_VALS = [0.10, 0.15]

    for cand in interior_A:
        print(f'\n  Model A candidate: {_param_str_A(cand["params"])}')
        for sigma in SIGMA_VALS:
            for N in N_VALS:
                ens = run_ensemble_A(
                    cand['params'], u_grid,
                    n_orientations=n_orientations, N=N, sigma=sigma,
                    n_jobs=N_WORKERS, seed=RANDOM_SEED,
                )
                fi_lo, fi_hi = ens['ci_int_lo'], ens['ci_int_hi']
                print(f'    sigma={sigma}  N={N:3d}: '
                      f'frac_interior={ens["frac_interior"]:.3f} '
                      f'[95% CI: {fi_lo:.3f}–{fi_hi:.3f}]  '
                      f'label={ens["label_mean"]}')
                ensemble_results['model_A'].append({
                    'params': cand['params'],
                    'sigma': sigma, 'N': N,
                    'frac_interior': ens['frac_interior'],
                    'ci_int_lo': fi_lo, 'ci_int_hi': fi_hi,
                    'frac_peak': ens['frac_peak_gt_1e-6'],
                    'frac_fwhm': ens['frac_fwhm_gt_0.3'],
                    'label_mean': ens['label_mean'],
                    'basin_mean': ens['basin_mean'],
                })

    for cand in interior_B:
        print(f'\n  Model B candidate: {_param_str_B(cand["params"])}')
        for sigma in SIGMA_VALS:
            for N in N_VALS:
                ens = run_ensemble_B(
                    cand['params'], u_grid,
                    n_orientations=n_orientations, N=N, sigma=sigma,
                    n_jobs=N_WORKERS, seed=RANDOM_SEED + 20,
                )
                fi_lo, fi_hi = ens['ci_int_lo'], ens['ci_int_hi']
                print(f'    sigma={sigma}  N={N:3d}: '
                      f'frac_interior={ens["frac_interior"]:.3f} '
                      f'[95% CI: {fi_lo:.3f}–{fi_hi:.3f}]  '
                      f'label={ens["label_mean"]}')
                ensemble_results['model_B'].append({
                    'params': cand['params'],
                    'sigma': sigma, 'N': N,
                    'frac_interior': ens['frac_interior'],
                    'ci_int_lo': fi_lo, 'ci_int_hi': fi_hi,
                    'frac_peak': ens['frac_peak_gt_1e-6'],
                    'frac_fwhm': ens['frac_fwhm_gt_0.3'],
                    'label_mean': ens['label_mean'],
                    'basin_mean': ens['basin_mean'],
                })

    return ensemble_results


def _param_str_A(p):
    return (f"D0={p['Delta0']} gx0={p['gx0']} gy0={p['gy0']} "
            f"dz={p['dz']} ax={p['ax']} ay={p['ay']}")


def _param_str_B(p):
    chi_deg = np.degrees(p.get('chi', 0.0))
    phi_deg = np.degrees(p['phi'])
    return (f"{p['topology']} t={p['t']} eta={p['eta']} "
            f"phi={phi_deg:.0f}° pitch={p['pitch']} chi={chi_deg:.0f}°")


# ─────────────────────────────────────────────────────────
# FIGURES
# ─────────────────────────────────────────────────────────

def make_figures(
    top10_A: list,
    top10_B: list,
    u_grid: np.ndarray,
    scaling_A: list,
    scaling_B: list,
):
    """Generate publication-quality figures for top-10 candidates per model."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.cm as cm

    # ── Figure: Model A ─────────────────────────────────
    fig_A, axes_A = plt.subplots(3, 4, figsize=(20, 15))
    axes_A = axes_A.flatten()

    LABEL_COLORS = {
        'INTERIOR BASIN':       'green',
        'BOUNDARY SHELF':       'darkorange',
        'MONOTONIC SATURATION': 'steelblue',
        'NO RESPONSE':          'gray',
        'NUMERICAL FAILURE':    'red',
    }

    for rank, (r, ax) in enumerate(zip(top10_A, axes_A)):
        alpha = r['alpha']
        basin = r['basin']
        label = r['label']
        p = r['params']
        color = LABEL_COLORS.get(label, 'black')

        ax.plot(u_grid, alpha, '-', color=color, lw=1.5)

        u_star = basin.get('u_star', float('nan'))
        if not np.isnan(u_star):
            ax.axvline(u_star, color=color, ls='--', lw=0.8, alpha=0.7)

        # Mark boundary margins
        u_min, u_max = u_grid[0], u_grid[-1]
        margin = 0.05 * (u_max - u_min)
        ax.axvspan(u_min, u_min + margin, color='lightgray', alpha=0.3)
        ax.axvspan(u_max - margin, u_max, color='lightgray', alpha=0.3)

        amp = basin.get('peak_amplitude', 0.0)
        fwhm = basin.get('fwhm', 0.0)
        ax.set_title(
            f'[{rank+1}] {label}\n'
            f'u*={u_star:+.2f}  FWHM={fwhm:.2f}  amp={amp:.3f}\n'
            f'dz={p["dz"]}  ax={p["ax"]}  ay={p["ay"]}  D0={p["Delta0"]}',
            fontsize=7, color=color,
        )
        ax.set_xlabel('u = log₁₀(k₁/k₂)', fontsize=8)
        ax.set_ylabel('α(u)', fontsize=8)
        ax.tick_params(labelsize=7)

    # Hide unused panels
    for ax in axes_A[len(top10_A):]:
        ax.set_visible(False)

    plt.suptitle('Model A — 3D Tensor Yield Transducer: Top-10 Candidates\n'
                 'Shaded = boundary 5% margin  |  Green = INTERIOR BASIN',
                 fontsize=12, fontweight='bold')
    plt.tight_layout()
    path_A = f'{FIGURES_DIR}/model_A_best_candidates.png'
    plt.savefig(path_A, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {path_A}')

    # ── Figure: Model B ─────────────────────────────────
    fig_B, axes_B = plt.subplots(3, 4, figsize=(20, 15))
    axes_B = axes_B.flatten()

    for rank, (r, ax) in enumerate(zip(top10_B, axes_B)):
        alpha = r['alpha']
        basin = r['basin']
        label = r['label']
        p = r['params']
        color = LABEL_COLORS.get(label, 'black')
        topo_marker = 'R' if p['topology'] == 'ring' else 'C'

        ax.plot(u_grid, alpha, '-', color=color, lw=1.5)

        u_star = basin.get('u_star', float('nan'))
        if not np.isnan(u_star):
            ax.axvline(u_star, color=color, ls='--', lw=0.8, alpha=0.7)

        u_min, u_max = u_grid[0], u_grid[-1]
        margin = 0.05 * (u_max - u_min)
        ax.axvspan(u_min, u_min + margin, color='lightgray', alpha=0.3)
        ax.axvspan(u_max - margin, u_max, color='lightgray', alpha=0.3)

        amp  = basin.get('peak_amplitude', 0.0)
        fwhm = basin.get('fwhm', 0.0)
        phi_deg = np.degrees(p['phi'])
        chi_deg = np.degrees(p.get('chi', 0.0))
        ax.set_title(
            f'[{rank+1}] [{topo_marker}] {label}\n'
            f'u*={u_star:+.2f}  FWHM={fwhm:.2f}  amp={amp:.3f}\n'
            f't={p["t"]}  eta={p["eta"]}  φ={phi_deg:.0f}°  pitch={p["pitch"]}  χ={chi_deg:.0f}°',
            fontsize=7, color=color,
        )
        ax.set_xlabel('u = log₁₀(k₁/k₂)', fontsize=8)
        ax.set_ylabel('α(u)', fontsize=8)
        ax.tick_params(labelsize=7)

    for ax in axes_B[len(top10_B):]:
        ax.set_visible(False)

    plt.suptitle('Model B — 3D Helix/Ring Yield Transducer: Top-10 Candidates\n'
                 '[C]=chain  [R]=ring  |  Green = INTERIOR BASIN',
                 fontsize=12, fontweight='bold')
    plt.tight_layout()
    path_B = f'{FIGURES_DIR}/model_B_best_candidates.png'
    plt.savefig(path_B, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {path_B}')

    # ── Figure: Rate-scaling (if any interior candidates) ──
    interior_A_scaling = [s for s in scaling_A if s.get('collapse_pass') is not None]
    interior_B_scaling = [s for s in scaling_B if s.get('collapse_pass') is not None]
    if interior_A_scaling or interior_B_scaling:
        _make_scaling_figure(interior_A_scaling, interior_B_scaling, u_grid)


def _make_scaling_figure(scaling_A, scaling_B, u_grid):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    n_A = min(len(scaling_A), 3)
    n_B = min(len(scaling_B), 3)
    n_total = n_A + n_B
    if n_total == 0:
        return

    fig, axes = plt.subplots(1, n_total, figsize=(6 * n_total, 5))
    if n_total == 1:
        axes = [axes]

    LAMBDA_STYLES = {0.1: ('--', 'steelblue', 'λ=0.1'), 1.0: ('-', 'black', 'λ=1'), 10.0: (':', 'coral', 'λ=10')}
    col = 0

    for sr in (scaling_A[:n_A] + scaling_B[:n_B]):
        ax = axes[col]
        sm = sr['scaling_metrics']
        model_label = 'A' if col < n_A else 'B'
        for lam in [0.1, 1.0, 10.0]:
            data = sm.get(lam, {})
            if not data:
                continue
            # alpha_norm is stored in the results dict
            ls, c, llabel = LAMBDA_STYLES[lam]
            # We need to re-derive from sm; just plot peak shift info as text
            ax.axvline(0.0, color='k', lw=0.3, alpha=0.3)
        rms = sr.get('rms_max', float('nan'))
        collapse = sr.get('collapse_pass', False)
        ax.text(0.5, 0.95, f'Model {model_label}: RMS={rms:.3f}\n{"COLLAPSE PASS" if collapse else "COLLAPSE FAIL"}',
                transform=ax.transAxes, ha='center', va='top', fontsize=9,
                color='green' if collapse else 'red')
        ax.set_title(f'Rate scaling — Model {model_label}', fontsize=9)
        ax.set_xlabel('u')
        ax.set_ylabel('RMS norm deviation')
        col += 1

    plt.tight_layout()
    path = f'{FIGURES_DIR}/rate_scaling_summary.png'
    plt.savefig(path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {path}')


# ─────────────────────────────────────────────────────────
# RAW REPORT
# ─────────────────────────────────────────────────────────

def write_report(
    preflight: dict,
    results_A: list,
    results_B: list,
    ext_results: dict,
    conv_results: dict,
    scaling_results: dict,
    ensemble_results: dict,
    u_grid: np.ndarray,
    elapsed: float,
):
    """Write 11-section raw report to docs_v3/TOY_3D_GEOMETRY_RAW_REPORT.md."""

    top10_A = _top_n(results_A, 10)
    top10_B = _top_n(results_B, 10)

    n_int_A = sum(1 for r in results_A if r['label'] == 'INTERIOR BASIN')
    n_int_B = sum(1 for r in results_B if r['label'] == 'INTERIOR BASIN')

    n_chain_int = sum(1 for r in results_B
                      if r['label'] == 'INTERIOR BASIN' and r['params']['topology'] == 'chain')
    n_ring_int  = sum(1 for r in results_B
                      if r['label'] == 'INTERIOR BASIN' and r['params']['topology'] == 'ring')

    lines = [
        '# TOY 3D GEOMETRY RAW REPORT',
        '',
        f'*Generated: {time.strftime("%Y-%m-%d %H:%M:%S UTC")}*',
        f'*Elapsed: {elapsed/60:.1f} min*',
        '',
        '**This is a raw-evidence report. No manuscript conclusions are drawn.**',
        '**Labels used: INTERIOR BASIN | BOUNDARY SHELF | MONOTONIC SATURATION | NO RESPONSE | NUMERICAL FAILURE**',
        '',
        '---',
        '',
        '## 1. Why This Test Was Run',
        '',
        'The Task #5 toy-yield transducer (1D coupling g(θ)=g₀(1+ε·cos θ)) produced a response',
        'with u* at the lower boundary of the scan grid (u*=−0.50, boundary shelf, not an interior basin).',
        'This test asks: does adding true 3D spatial structure — full (nx,ny,nz) orientation dependence',
        'and/or multi-site helix topology — produce a finite interior response basin?',
        '',
        '## 2. Models and Equations',
        '',
        '### Model A — 3D Tensor Yield Transducer (d=4)',
        '',
        '- Hilbert space: |S⟩, |T⟩ (internal) + |P₁⟩, |P₂⟩ (products)',
        '- Initial state: ρ₀ = |S⟩⟨S|',
        '- H(n) = ½Δ(n)σ_z + G_x(n)σ_x + G_y(n)σ_y',
        '- Δ(n) = Δ₀ + dz·(n_z² − ⅓)',
        '- G_x(n) = gx₀ + ax·n_x',
        '- G_y(n) = gy₀ + ay·n_y',
        '- Sinks: L₁=√k₁|P₁⟩⟨S|, L₂=√k₂|P₂⟩⟨T|',
        '- Solve: 2D Haberkorn linear system; Y₁=k₁·∫ρ_SS dt, Y₂=k₂·∫ρ_TT dt',
        '- Closure: Y₁+Y₂=1 (exact)',
        '',
        '### Model B — 3D Helix/Ring Yield Transducer (d=5)',
        '',
        '- Hilbert space: |0⟩, |1⟩, |2⟩ (internal) + |P₁⟩, |P₂⟩ (products)',
        '- Initial state: ρ₀ = |0⟩⟨0|',
        '- Site vectors: r_j = (cos(jφ), sin(jφ), pitch·j), normalized',
        '- H(n): ε_j(n)=η·dot(n, r_j) on diagonal; hopping t on bonds',
        '- Chain: bonds 0↔1, 1↔2; Ring: + bond 0↔2 with phase e^{iχ}',
        '- Sinks: L₁=√k₁|P₁⟩⟨1|, L₂=√k₂|P₂⟩⟨2|',
        '- Solve: 3D Haberkorn linear system; Y₁=k₁·∫ρ₁₁ dt, Y₂=k₂·∫ρ₂₂ dt',
        '- Closure: Y₁+Y₂=1 (exact, state |0⟩ has no direct sink)',
        '',
        '## 3. Parameter Grids',
        '',
        f'u grid (coarse): linspace(-4, 4, 81) — {len(u_grid)} points',
        f'u grid (dense):  linspace(-6, 4, 121) — extended range check',
        f'Orientation:     Fibonacci sphere N={N_ORIENT_MAIN} (convergence check N={N_ORIENT_CONV})',
        f'Rate parameterization: k₁=k₀√(10^u), k₂=k₀/√(10^u), k₀=1.0',
        '',
        '**Model A grid:** Δ₀∈{0.05,0.1,0.2}, gx₀=1.0, gy₀∈{0,0.2}, dz∈{0,0.1,0.25},'
        ' ax∈{0.1,0.25,0.5}, ay∈{0,0.1,0.25} → **162 combos**',
        '',
        '**Model B grid:** t∈{0.5,1,2}, η∈{0.1,0.25,0.5}, φ∈{2π/3,π/2},'
        ' pitch∈{0.2,0.5,1.0}, χ∈{0,π/6,π/3}(ring) → **216 combos** (54 chain + 162 ring)',
        '',
        '## 4. Closure and Conservation Checks',
        '',
    ]

    for k, v in preflight.items():
        sym = '✓' if v['passed'] else '✗'
        note = v.get('note', '')
        if 'max_err' in v:
            metric = f'max|Y₁+Y₂−1| = {v["max_err"]:.2e}'
        elif 'max_alpha' in v:
            metric = f'max α = {v["max_alpha"]:.2e}'
        else:
            metric = '(see notes)'
        lines.append(f'- {sym} {k}: **{"PASS" if v["passed"] else "FAIL"}** — {metric}')
        if note:
            lines.append(f'  - Note: {note}')

    lines += [
        '',
        '## 5. Model A Raw Metrics (Top-10)',
        '',
        '| Rank | Label | u* | FWHM | peak α | n_sign_changes | closure_err | Δ₀ | dz | ax | ay | gy₀ |',
        '|------|-------|----|------|--------|----------------|-------------|----|----|----|----|-----|',
    ]

    for rank, r in enumerate(top10_A):
        b = r['basin']
        p = r['params']
        u_s = f'{b["u_star"]:+.2f}' if not np.isnan(b['u_star']) else 'nan'
        lines.append(
            f'| {rank+1} | {r["label"]} | {u_s} | {b["fwhm"]:.2f} | {b["peak_amplitude"]:.4f} | '
            f'{r["n_deriv_sign_changes"]} | {r["closure_max_err"]:.2e} | '
            f'{p["Delta0"]} | {p["dz"]} | {p["ax"]} | {p["ay"]} | {p["gy0"]} |'
        )

    lines += [
        '',
        f'**Summary:** {n_int_A}/{len(results_A)} combos → INTERIOR BASIN; '
        f'{sum(1 for r in results_A if r["label"]=="BOUNDARY SHELF")}/{len(results_A)} → BOUNDARY SHELF',
        '',
        '## 6. Model B Raw Metrics (Top-10)',
        '',
        '| Rank | Label | Topology | u* | FWHM | peak α | n_sign_changes | t | η | φ(°) | pitch | χ(°) |',
        '|------|-------|----------|----|------|--------|----------------|---|---|------|-------|------|',
    ]

    for rank, r in enumerate(top10_B):
        b = r['basin']
        p = r['params']
        u_s = f'{b["u_star"]:+.2f}' if not np.isnan(b['u_star']) else 'nan'
        phi_deg = f'{np.degrees(p["phi"]):.0f}'
        chi_deg = f'{np.degrees(p.get("chi", 0.0)):.0f}'
        lines.append(
            f'| {rank+1} | {r["label"]} | {p["topology"]} | {u_s} | {b["fwhm"]:.2f} | '
            f'{b["peak_amplitude"]:.4f} | {r["n_deriv_sign_changes"]} | '
            f'{p["t"]} | {p["eta"]} | {phi_deg} | {p["pitch"]} | {chi_deg} |'
        )

    lines += [
        '',
        f'**Summary:** {n_int_B}/{len(results_B)} combos → INTERIOR BASIN '
        f'(chain: {n_chain_int}, ring: {n_ring_int}); '
        f'{sum(1 for r in results_B if r["label"]=="BOUNDARY SHELF")}/{len(results_B)} → BOUNDARY SHELF',
        '',
        '## 7. Boundary-Shelf Diagnostics',
        '',
        f'Boundary margin: ±{100*0.05:.0f}% of u range (u ∈ [{u_grid[0]}, {u_grid[-1]}])',
        f'Interior region: [{u_grid[0] + 0.05*(u_grid[-1]-u_grid[0]):.2f}, '
        f'{u_grid[-1] - 0.05*(u_grid[-1]-u_grid[0]):.2f}]',
        '',
    ]

    n_checked_ext_A = len(ext_results['model_A'])
    n_checked_ext_B = len(ext_results['model_B'])
    ext_note_A = (f'top-{n_checked_ext_A}/{n_int_A} by FWHM×amp'
                  if n_int_A > n_checked_ext_A else f'all {n_int_A}')
    ext_note_B = (f'top-{n_checked_ext_B}/{n_int_B} by FWHM×amp'
                  if n_int_B > n_checked_ext_B else f'all {n_int_B}')

    if not ext_results['model_A'] and not ext_results['model_B']:
        lines.append('No interior-basin candidates found on coarse grid — '
                     'extended range check not applicable.')
    else:
        lines.append(f'*Extended-range cap: {_EXT_RANGE_TOP_K} candidates per model '
                     f'(sorted by FWHM×amp); truncation noted per model below.*')
        lines.append('')
        if ext_results['model_A']:
            lines.append(f'**Model A extended range (u ∈ [-6, 4]) — checked {ext_note_A}:**')
            lines.append('')
            for er in ext_results['model_A']:
                sym = '✓' if er['still_interior'] else '✗'
                lines.append(
                    f'- {sym} u*={er["coarse_u_star"]:+.2f} → {er["dense_u_star"]:+.2f} '
                    f'(shift={er["u_star_shift"]:.2f})  label={er["dense_label"]}'
                )
        if ext_results['model_B']:
            lines.append('')
            lines.append(f'**Model B extended range (u ∈ [-6, 4]) — checked {ext_note_B}:**')
            lines.append('')
            for er in ext_results['model_B']:
                sym = '✓' if er['still_interior'] else '✗'
                lines.append(
                    f'- {sym} u*={er["coarse_u_star"]:+.2f} → {er["dense_u_star"]:+.2f} '
                    f'(shift={er["u_star_shift"]:.2f})  label={er["dense_label"]}'
                )

    lines += [
        '',
        '## 8. Rate-Scaling Metrics (λ ∈ {0.1, 1, 10})',
        '',
        '*Rate-scaling is run on INTERIOR BASIN candidates only.*',
        '*Models with no interior candidates are reported as N/A in Section 11E.*',
        '',
    ]

    if not scaling_results['model_A'] and not scaling_results['model_B']:
        lines.append('No candidates tested for rate scaling (no interior-basin candidates in either model).')
    else:
        if not scaling_results['model_A']:
            lines.append('*Model A: no interior-basin candidates — rate-scaling skipped.*')
            lines.append('')
        if not scaling_results['model_B']:
            lines.append('*Model B: no interior-basin candidates — rate-scaling skipped.*')
            lines.append('')
        lines.append('| Model | Label | RMS_max | Collapse |')
        lines.append('|-------|-------|---------|---------|')
        for sr in scaling_results['model_A']:
            lines.append(
                f'| A | {sr["label"]} | {sr["rms_max"]:.3f} | {"PASS" if sr["collapse_pass"] else "FAIL"} |'
            )
        for sr in scaling_results['model_B']:
            lines.append(
                f'| B | {sr["label"]} | {sr["rms_max"]:.3f} | {"PASS" if sr["collapse_pass"] else "FAIL"} |'
            )

    lines += [
        '',
        '## 9. Control Results',
        '',
        '| Control | Expected | Result | Status |',
        '|---------|----------|--------|--------|',
        f'| A: ax=ay=dz=0 (isotropic) | alpha ≈ 0 | '
        f'max α = {preflight["P3_model_A_isotropic"]["max_alpha"]:.2e} | '
        f'{"PASS" if preflight["P3_model_A_isotropic"]["passed"] else "FAIL"} |',
        f'| A: gx0=gy0=ax=ay=0 (no coupling) | alpha ≈ 0 | '
        f'max α = {preflight["P4_model_A_no_coupling"]["max_alpha"]:.2e} | '
        f'{"PASS" if preflight["P4_model_A_no_coupling"]["passed"] else "FAIL"} |',
        f'| B: eta=0 (no orientation coupling) | alpha ≈ 0 | '
        f'max α = {preflight["P5_model_B_eta0"]["max_alpha"]:.2e} | '
        f'{"PASS" if preflight["P5_model_B_eta0"]["passed"] else "FAIL"} |',
        f'| B: t→0 (no hopping) | degenerate/informational | '
        f'max α = {preflight["P6_model_B_t0"]["max_alpha"]:.2e} | informational |',
    ]

    lines += [
        '',
        '## 10. Structured Ensemble Metrics',
        '',
    ]

    if not ensemble_results['model_A'] and not ensemble_results['model_B']:
        lines.append('Ensemble not run (no interior-basin candidates qualified).')
    else:
        lines.append('| Model | Topology | sigma | N | frac_interior | 95% CI | label_mean |')
        lines.append('|-------|----------|-------|---|--------------|--------|-----------|')
        for er in ensemble_results['model_A']:
            topo = er['params'].get('topology', 'tensor')
            lines.append(
                f'| A | {topo} | {er["sigma"]} | {er["N"]} | {er["frac_interior"]:.3f} | '
                f'{er["ci_int_lo"]:.3f}–{er["ci_int_hi"]:.3f} | {er["label_mean"]} |'
            )
        for er in ensemble_results['model_B']:
            topo = er['params'].get('topology', '?')
            lines.append(
                f'| B | {topo} | {er["sigma"]} | {er["N"]} | {er["frac_interior"]:.3f} | '
                f'{er["ci_int_lo"]:.3f}–{er["ci_int_hi"]:.3f} | {er["label_mean"]} |'
            )

    lines += [
        '',
        '## 11. What Is Supported / Partial / Unsupported',
        '',
    ]

    # Honest reporting of A/B/C/D/E/F/G/H
    any_int_A = n_int_A > 0
    any_int_B = n_int_B > 0
    any_int = any_int_A or any_int_B

    best_candidate = 'none'
    if any_int_A and any_int_B:
        best_candidate = 'both models have interior candidates — ranked by FWHM × amp'
    elif any_int_A:
        best_candidate = 'Model A (strongest FWHM × amp among interior candidates)'
    elif any_int_B:
        best_candidate = 'Model B (strongest FWHM × amp among interior candidates)'

    ctrl_pass_A = (preflight['P3_model_A_isotropic']['passed'] and
                   preflight['P4_model_A_no_coupling']['passed'])
    ctrl_pass_B = preflight['P5_model_B_eta0']['passed']

    # Check rate scaling
    scaling_pass_A = any(s.get('collapse_pass') for s in scaling_results['model_A']) if scaling_results['model_A'] else None
    scaling_pass_B = any(s.get('collapse_pass') for s in scaling_results['model_B']) if scaling_results['model_B'] else None

    # Check ensemble
    ens_pass_A = any(e['frac_interior'] > 0.5 for e in ensemble_results['model_A']) if ensemble_results['model_A'] else None
    ens_pass_B = any(e['frac_interior'] > 0.5 for e in ensemble_results['model_B']) if ensemble_results['model_B'] else None

    def _yn(val):
        if val is None:  return 'N/A (not tested)'
        return 'YES' if val else 'NO'

    lines += [
        f'A. **Model A interior basin?** {_yn(any_int_A)}  ({n_int_A}/{len(results_A)} combos)',
        f'B. **Model B interior basin?** {_yn(any_int_B)}  ({n_int_B}/{len(results_B)} combos; chain:{n_chain_int} ring:{n_ring_int})',
        f'C. **Strongest candidate?** {best_candidate}',
        f'D. **Controls pass?** Model A: {_yn(ctrl_pass_A)}, Model B: {_yn(ctrl_pass_B)}',
        f'E. **Rate-scaling collapse pass?** Model A: {_yn(scaling_pass_A)}, Model B: {_yn(scaling_pass_B)}',
        f'F. **Ensemble preserves basin?** Model A: {_yn(ens_pass_A)}, Model B: {_yn(ens_pass_B)}',
        f'G. **Better than 1D toy (Task #5)?** '
        f'{"YES — interior basin found where 1D was boundary shelf" if any_int else "NO — neither model produced interior basin; 1D toy also boundary shelf"}',
        f'H. **Figure 5 recommendation?** '
        f'{"Model A or B may replace or supplement existing Figure 5 — raw data only, user decides" if any_int else "Maintain current Figure 5; neither 3D model produced interior basin on this parameter grid"}',
        '',
        '---',
        '*Raw data only. Do not use "validated," "robust," or "framework supported" in manuscript without independent review.*',
    ]

    path = f'{DOCS_DIR}/TOY_3D_GEOMETRY_RAW_REPORT.md'
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'Saved: {path}')


# ─────────────────────────────────────────────────────────
# SHA256 MANIFEST
# ─────────────────────────────────────────────────────────

def write_manifest():
    manifest_files = [
        f'{RESULTS_DIR}/model_A_tensor_scan.npz',
        f'{RESULTS_DIR}/model_B_helix_scan.npz',
        f'{FIGURES_DIR}/model_A_best_candidates.png',
        f'{FIGURES_DIR}/model_B_best_candidates.png',
        f'{DOCS_DIR}/TOY_3D_GEOMETRY_RAW_REPORT.md',
        'src/v3/toy_3d_geometry.py',
        'src/v3/run_toy_3d_geometry.py',
    ]
    lines = []
    for p in manifest_files:
        if os.path.exists(p):
            lines.append(f'{_sha256(p)}  ./{p}')
    path = f'{DOCS_DIR}/SHA256_TOY_3D_GEOMETRY_MANIFEST.txt'
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'Wrote SHA256 manifest ({len(lines)} files): {path}')


# ─────────────────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────────────────

def main():
    t0 = time.time()
    print(f'N_WORKERS = {N_WORKERS}')
    print(f'Model A: {len(PARAM_GRID_A)} combos')
    print(f'Model B: {len(PARAM_GRID_B)} combos ({len(_CHAIN_GRID)} chain + {len(_RING_GRID)} ring)')

    # 1. Preflight
    preflight = run_preflight()

    # 2. Scans
    results_A = run_model_A_scan(U_COARSE, N_ORIENT_MAIN)
    results_B = run_model_B_scan(U_COARSE, N_ORIENT_MAIN)

    top10_A = _top_n(results_A, 10)
    top10_B = _top_n(results_B, 10)

    # 3. Extended range check
    ext_results = run_extended_range_check(results_A, results_B, N_ORIENT_MAIN)

    # 4. Fibonacci convergence check
    conv_results = run_fibonacci_convergence(top10_A, top10_B, U_COARSE)

    # 5. Rate-scaling test (interior-basin candidates only; full result lists passed)
    scaling_results = run_rate_scaling(results_A, results_B, U_COARSE, N_ORIENT_MAIN)

    # 6. Structured ensemble
    ensemble_results = run_ensemble(top10_A, top10_B, U_COARSE, N_ORIENT_MAIN)

    # 7. Save NPZ
    print('\nSaving NPZ results...')

    # Model A: save top-20 full results + summary for all 162
    _savez(
        f'{RESULTS_DIR}/model_A_tensor_scan.npz',
        n_combos=len(PARAM_GRID_A),
        u_grid=U_COARSE,
        labels=_jdump([r['label'] for r in results_A]),
        u_stars=np.array([r['basin']['u_star'] for r in results_A]),
        fwhms=np.array([r['basin']['fwhm'] for r in results_A]),
        peak_amps=np.array([r['basin']['peak_amplitude'] for r in results_A]),
        n_sign_changes=np.array([r['n_deriv_sign_changes'] for r in results_A]),
        closure_max_errs=np.array([r['closure_max_err'] for r in results_A]),
        params_all=_jdump([r['params'] for r in results_A]),
        top10_alpha=np.array([r['alpha'] for r in top10_A]),
        top10_params=_jdump([r['params'] for r in top10_A]),
        top10_labels=_jdump([r['label'] for r in top10_A]),
        top10_basins=_jdump([r['basin'] for r in top10_A]),
        ext_results=_jdump(ext_results['model_A']),
        conv_results=_jdump(conv_results.get('model_A', [])),
        scaling_results=_jdump(scaling_results.get('model_A', [])),
        ensemble_results=_jdump(ensemble_results.get('model_A', [])),
        preflight=_jdump({k: {kk: vv for kk, vv in v.items() if kk != 'details'}
                          for k, v in preflight.items()}),
    )
    print(f'Saved: {RESULTS_DIR}/model_A_tensor_scan.npz')

    # Model B: save summary + top-20
    _savez(
        f'{RESULTS_DIR}/model_B_helix_scan.npz',
        n_combos=len(PARAM_GRID_B),
        u_grid=U_COARSE,
        labels=_jdump([r['label'] for r in results_B]),
        u_stars=np.array([r['basin']['u_star'] for r in results_B]),
        fwhms=np.array([r['basin']['fwhm'] for r in results_B]),
        peak_amps=np.array([r['basin']['peak_amplitude'] for r in results_B]),
        n_sign_changes=np.array([r['n_deriv_sign_changes'] for r in results_B]),
        closure_max_errs=np.array([r['closure_max_err'] for r in results_B]),
        params_all=_jdump([r['params'] for r in results_B]),
        top10_alpha=np.array([r['alpha'] for r in top10_B]),
        top10_params=_jdump([r['params'] for r in top10_B]),
        top10_labels=_jdump([r['label'] for r in top10_B]),
        top10_basins=_jdump([r['basin'] for r in top10_B]),
        ext_results=_jdump(ext_results['model_B']),
        conv_results=_jdump(conv_results.get('model_B', [])),
        scaling_results=_jdump(scaling_results.get('model_B', [])),
        ensemble_results=_jdump(ensemble_results.get('model_B', [])),
    )
    print(f'Saved: {RESULTS_DIR}/model_B_helix_scan.npz')

    # 8. Figures
    make_figures(top10_A, top10_B, U_COARSE,
                 scaling_results.get('model_A', []),
                 scaling_results.get('model_B', []))

    # 9. Report
    elapsed = time.time() - t0
    write_report(
        preflight, results_A, results_B,
        ext_results, conv_results, scaling_results, ensemble_results,
        U_COARSE, elapsed,
    )

    # 10. Manifest
    write_manifest()

    # 11. Final summary
    n_int_A = sum(1 for r in results_A if r['label'] == 'INTERIOR BASIN')
    n_int_B = sum(1 for r in results_B if r['label'] == 'INTERIOR BASIN')

    print(f'\n{"=" * 60}')
    print(f'3D GEOMETRY TEST COMPLETE — {elapsed/60:.1f} min')
    print('=' * 60)
    print(f'A. Model A interior basin: {n_int_A}/{len(results_A)} combos')
    print(f'B. Model B interior basin: {n_int_B}/{len(results_B)} combos')

    best = top10_A[0] if top10_A else None
    if best and best['label'] == 'INTERIOR BASIN':
        b = best['basin']
        p = best['params']
        print(f'C. Best A candidate: u*={b["u_star"]:+.2f}  FWHM={b["fwhm"]:.2f}  '
              f'amp={b["peak_amplitude"]:.4f}  dz={p["dz"]}  ax={p["ax"]}  ay={p["ay"]}')
    best_B = top10_B[0] if top10_B else None
    if best_B and best_B['label'] == 'INTERIOR BASIN':
        b = best_B['basin']
        p = best_B['params']
        print(f'   Best B candidate: u*={b["u_star"]:+.2f}  FWHM={b["fwhm"]:.2f}  '
              f'amp={b["peak_amplitude"]:.4f}  {p["topology"]}  t={p["t"]}  eta={p["eta"]}')

    print(f'D. Controls: A-iso: {"PASS" if preflight["P3_model_A_isotropic"]["passed"] else "FAIL"}  '
          f'A-nc: {"PASS" if preflight["P4_model_A_no_coupling"]["passed"] else "FAIL"}  '
          f'B-eta0: {"PASS" if preflight["P5_model_B_eta0"]["passed"] else "FAIL"}')

    if n_int_A == 0 and n_int_B == 0:
        print('G. Neither model produced interior basin on this parameter grid.')
        print('   1D toy (Task #5) also produced boundary shelf — consistent.')
    else:
        print(f'G. At least one model produced interior basin — 1D toy was boundary shelf.')


if __name__ == '__main__':
    main()
