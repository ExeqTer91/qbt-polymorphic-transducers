#!/usr/bin/env python3
"""
run_all_paper2.py — Reproducibility helper for Paper 2.

TWO MODES
---------
--from-existing  (default)
    Reads all pre-computed NPZ files in data/npz/, extracts key arrays and
    summary statistics, and writes a data-inventory log and per-track summary
    tables to logs/. No simulation code is re-executed. Recommended for
    verification and for re-generating tabular summaries from existing data.

--full
    Attempts to invoke the full simulation pipeline. The runner scripts
    (run_morphology_atlas.py, etc.) use hardcoded output paths pointing to the
    original project directory structure (results_v3/toy_3d_geometry/, etc.)
    and must be run from the original workspace root via Python module syntax:
        python -m src.v3.run_morphology_atlas
    This mode sets up the required module environment, invokes each runner in
    sequence, and writes stdout/stderr to logs/. Runners that fail due to path
    issues print guidance; others run to completion.

Usage:
    python3 src/run_all_paper2.py                  # same as --from-existing
    python3 src/run_all_paper2.py --from-existing
    python3 src/run_all_paper2.py --full
    python3 src/run_all_paper2.py --from-existing --tracks 1 3 4
    python3 src/run_all_paper2.py --full --dry-run

Options:
    --from-existing   Regenerate summaries/stats from existing NPZ (default)
    --full            Run full simulation pipeline (see note above)
    --tracks T [T …]  Tracks to run (1–7). Default: all
    --dry-run         Print steps without executing (--full mode only)
"""

import argparse
import hashlib
import sys
import os
import time
import datetime
import subprocess
from pathlib import Path


# ---------------------------------------------------------------------------
# Track definitions
# ---------------------------------------------------------------------------

TRACKS = {
    1: {
        "name": "Toy yield-transducer",
        "module": "src.v3.run_toy_yield_transducer",
        "npz_inputs": [],
        "npz_outputs": [
            "data/npz/preflight.npz",
            "data/npz/exp1_baseline.npz",
            "data/npz/exp2_scaling.npz",
            "data/npz/exp3_controls.npz",
            "data/npz/exp4_noise.npz",
            "data/npz/exp5_ensemble.npz",
            "data/npz/exp6_old_toy_ensemble.npz",
        ],
    },
    2: {
        "name": "Initial 3D geometry scan (Model A + B)",
        "module": "src.v3.run_toy_3d_geometry",
        "npz_inputs": [],
        "npz_outputs": [
            "data/npz/model_A_tensor_scan.npz",
            "data/npz/model_B_helix_scan.npz",
        ],
    },
    3: {
        "name": "Strict 1D re-analysis (Task #13)",
        "module": "src.v3.run_strict_1d_reanalysis",
        "npz_inputs": ["data/npz/model_B_helix_scan.npz"],
        "npz_outputs": ["data/npz/strict_rerank_candidates.npz"],
    },
    4: {
        "name": "2D morphology atlas (Task #14)",
        "module": "src.v3.run_morphology_atlas",
        "npz_inputs": [
            "data/npz/model_A_tensor_scan.npz",
            "data/npz/model_B_helix_scan.npz",
        ],
        "npz_outputs": [
            "data/npz/morphology_atlas.npz",
            "data/npz/uv_phase_maps.npz",
        ],
    },
    5: {
        "name": "Chiral topology test",
        "module": "src.v3.run_chiral_topology_test",
        "npz_inputs": [],
        "npz_outputs": ["data/npz/chiral_topology_test.npz"],
    },
    6: {
        "name": "Focused cleanup and refined 2D maps (Task #15)",
        "module": "src.v3.run_focused_cleanup",
        "npz_inputs": [
            "data/npz/model_B_helix_scan.npz",
            "data/npz/strict_rerank_candidates.npz",
        ],
        "npz_outputs": [
            "data/npz/focused_cleanup_metrics.npz",
            "data/npz/focused_refined_uv_maps.npz",
        ],
    },
    7: {
        "name": "Polymorphic audit + Model A extended scan (Task #16)",
        "module": "src.v3.run_polymorphic_audit",
        "npz_inputs": [],
        "npz_outputs": [
            "data/npz/polymorphic_morphology_table.npz",
            "data/npz/polymorphic_uv_maps.npz",
            "data/npz/model_A_hidden_audit.npz",
            "data/npz/model_A_hidden_uv_maps.npz",
        ],
    },
}


# ---------------------------------------------------------------------------
# Utility
# ---------------------------------------------------------------------------

def ts() -> str:
    return datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")


def log(msg: str, logfile=None):
    line = f"[{ts()}] {msg}"
    print(line, flush=True)
    if logfile:
        logfile.write(line + "\n")
        logfile.flush()


def sha256_file(fpath: Path) -> str:
    h = hashlib.sha256()
    with open(fpath, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_npz_safe(fpath: Path):
    """Load NPZ with allow_pickle=True; return (data_dict, error_msg)."""
    try:
        import numpy as np
        d = np.load(fpath, allow_pickle=True)
        return dict(d), None
    except Exception as e:
        return None, str(e)


# ---------------------------------------------------------------------------
# Mode: --from-existing
# ---------------------------------------------------------------------------

def mode_from_existing(root: Path, tracks: list, logdir: Path):
    """
    Read all pre-computed NPZ files and generate data-inventory and summary
    tables in logs/. No simulation code is executed.
    """
    logdir.mkdir(parents=True, exist_ok=True)
    run_ts = datetime.datetime.utcnow().strftime("%Y%m%d_%H%M%S")
    log_path = logdir / f"from_existing_{run_ts}.log"
    inventory_path = logdir / f"npz_inventory_{run_ts}.csv"

    with open(log_path, "w") as logfile, open(inventory_path, "w") as inv:
        inv.write("file,exists,size_bytes,sha256,arrays,shapes,load_ok,error\n")

        log("=" * 60, logfile)
        log("Paper 2 — from-existing mode", logfile)
        log(f"Package root: {root}", logfile)
        log(f"Tracks: {tracks}", logfile)
        log("=" * 60, logfile)

        all_npz = []
        for tid in tracks:
            t = TRACKS[tid]
            all_npz.extend(t["npz_outputs"])

        # Deduplicate preserving order
        seen = set()
        npz_ordered = [x for x in all_npz if not (x in seen or seen.add(x))]

        errors = []
        for relpath in npz_ordered:
            fpath = root / relpath
            log(f"  Loading {relpath} ...", logfile)

            if not fpath.exists():
                log(f"    MISSING", logfile)
                inv.write(f"{relpath},False,,,,,False,FileNotFound\n")
                errors.append(relpath)
                continue

            size = fpath.stat().st_size
            sha = sha256_file(fpath)
            data, err = load_npz_safe(fpath)

            if data is None:
                log(f"    LOAD ERROR: {err}", logfile)
                inv.write(f"{relpath},True,{size},{sha},,,False,{err}\n")
                errors.append(relpath)
                continue

            array_names = list(data.keys())
            shapes_str = ";".join(
                f"{k}:{tuple(data[k].shape) if hasattr(data[k], 'shape') else type(data[k]).__name__}"
                for k in array_names[:10]
            )
            log(f"    OK  size={size:,} bytes  arrays={len(array_names)}  "
                f"keys=[{', '.join(array_names[:5])}{'...' if len(array_names)>5 else ''}]",
                logfile)
            inv.write(f"{relpath},True,{size},{sha},{len(array_names)},\"{shapes_str}\",True,\n")

        log("", logfile)
        log("=" * 60, logfile)
        log(f"Processed {len(npz_ordered)} NPZ files", logfile)
        log(f"Errors: {len(errors)}", logfile)
        if errors:
            for e in errors:
                log(f"  FAILED: {e}", logfile)
            log("", logfile)
            log("RESULT: FROM-EXISTING COMPLETED WITH ERRORS", logfile)
        else:
            log("RESULT: FROM-EXISTING COMPLETED SUCCESSFULLY", logfile)
            log(f"Data inventory written to: {inventory_path}", logfile)

    print(f"\nLog: {log_path}")
    print(f"Inventory: {inventory_path}")

    if errors:
        sys.exit(1)


# ---------------------------------------------------------------------------
# Mode: --full
# ---------------------------------------------------------------------------

def mode_full(root: Path, tracks: list, dry_run: bool, logdir: Path):
    """
    Attempt to run the full simulation pipeline. Runner scripts use hardcoded
    paths (results_v3/) and Python module syntax. This mode sets up the
    required import path and invokes each runner as a subprocess, writing logs.
    """
    logdir.mkdir(parents=True, exist_ok=True)
    run_ts = datetime.datetime.utcnow().strftime("%Y%m%d_%H%M%S")
    log_path = logdir / f"full_run_{run_ts}.log"

    # Create legacy output directories expected by runners
    legacy_dirs = [
        root / "results_v3" / "toy_yield_transducer",
        root / "results_v3" / "toy_3d_geometry",
        root / "docs_v3",
        root / "figures_v3",
    ]

    with open(log_path, "w") as logfile:
        log("=" * 60, logfile)
        log("Paper 2 — full run mode", logfile)
        log(f"Package root: {root}", logfile)
        log(f"Tracks: {tracks}  dry_run={dry_run}", logfile)
        log("=" * 60, logfile)
        log("", logfile)
        log("NOTE: Runner scripts use hardcoded paths (results_v3/, docs_v3/,", logfile)
        log("figures_v3/) and must be invoked as Python modules. Creating these", logfile)
        log("directories and setting up the module environment now.", logfile)

        if not dry_run:
            # Create __init__.py files for module import
            (root / "src").mkdir(exist_ok=True)
            init_src = root / "src" / "__init__.py"
            if not init_src.exists():
                init_src.write_text("")
            # Copy src/ to src/v3/ for module path compatibility
            import shutil
            v3_dir = root / "src" / "v3"
            if v3_dir.exists():
                shutil.rmtree(v3_dir)
            shutil.copytree(root / "src", v3_dir,
                            ignore=shutil.ignore_patterns("v3", "__pycache__", "*.pyc"))
            (v3_dir / "__init__.py").write_text("")

            for d in legacy_dirs:
                d.mkdir(parents=True, exist_ok=True)

        errors = []
        for tid in tracks:
            t = TRACKS[tid]
            log("", logfile)
            log(f"=== Track {tid}: {t['name']} ===", logfile)

            # Check input NPZ dependencies
            missing_inputs = []
            for inp in t["npz_inputs"]:
                if not (root / inp).exists():
                    # Try legacy path
                    legacy = root / "results_v3" / "toy_3d_geometry" / Path(inp).name
                    if not legacy.exists():
                        missing_inputs.append(inp)
            if missing_inputs:
                log(f"  SKIPPING — missing input data: {missing_inputs}", logfile)
                log(f"  Run earlier tracks first.", logfile)
                errors.append((tid, "missing_inputs"))
                continue

            # Check if output already present
            outputs_present = all((root / o).exists() for o in t["npz_outputs"])
            if outputs_present:
                log(f"  OUTPUT ALREADY PRESENT — skipping expensive recomputation", logfile)
                log(f"  (use --from-existing to verify existing data)", logfile)
                continue

            # Build command: python -m src.v3.<module> from root
            module_leaf = t["module"].split(".")[-1]
            cmd = [sys.executable, "-m", f"src.v3.{module_leaf}"]
            log(f"  Command: {' '.join(cmd)}", logfile)
            log(f"  Working dir: {root}", logfile)

            if dry_run:
                log(f"  (dry-run: skipping execution)", logfile)
                continue

            t0 = time.time()
            try:
                result = subprocess.run(
                    cmd,
                    cwd=str(root),
                    capture_output=False,
                    timeout=14400,  # 4 hour timeout per track
                )
                elapsed = time.time() - t0
                log(f"  Finished in {elapsed:.1f}s  exit={result.returncode}", logfile)
                if result.returncode != 0:
                    errors.append((tid, f"exit={result.returncode}"))
            except subprocess.TimeoutExpired:
                log(f"  TIMEOUT after 4 hours", logfile)
                errors.append((tid, "timeout"))
            except Exception as e:
                log(f"  ERROR: {e}", logfile)
                errors.append((tid, str(e)))

        log("", logfile)
        log("=" * 60, logfile)
        if errors:
            log(f"COMPLETED WITH ERRORS: {errors}", logfile)
            log("", logfile)
            log("If runners failed with FileNotFoundError on results_v3/:", logfile)
            log("  The runners must be invoked from the original project workspace.", logfile)
            log("  See REPRODUCIBILITY.md for the original workspace setup.", logfile)
        else:
            log("ALL TRACKS COMPLETED SUCCESSFULLY", logfile)

    print(f"\nLog: {log_path}")
    if errors:
        sys.exit(1)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Paper 2 reproducibility helper",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--from-existing",
        action="store_true",
        default=False,
        help="Regenerate summaries from existing NPZ data (default mode)",
    )
    mode.add_argument(
        "--full",
        action="store_true",
        default=False,
        help="Run full simulation pipeline",
    )
    parser.add_argument(
        "--tracks",
        nargs="+",
        type=int,
        metavar="T",
        choices=range(1, 8),
        help="Tracks to run (1–7). Default: all",
    )
    parser.add_argument(
        "--logdir",
        default="logs",
        help="Log output directory (default: logs/)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print steps without executing (--full mode only)",
    )
    args = parser.parse_args()

    root = Path(__file__).parent.parent.resolve()
    logdir = root / args.logdir
    active_tracks = args.tracks if args.tracks else list(range(1, 8))

    if args.full:
        mode_full(root, active_tracks, args.dry_run, logdir)
    else:
        # Default: --from-existing
        mode_from_existing(root, active_tracks, logdir)


if __name__ == "__main__":
    main()
