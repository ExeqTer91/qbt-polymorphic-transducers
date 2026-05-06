# Release Verification Report

Package: `qbt_polymorphic_transducers_v1.0.0.tar.gz`  
Generated: 2026-05-06  
Verification environment: Linux-6.14.11-x86_64-with-glibc2.40 / Python 3.11.14

---

## Archive details

| Item | Value |
|---|---|
| Archive filename | `qbt_polymorphic_transducers_v1.0.0.tar.gz` |
| Archive size | 39.1 MB (see sidecar for exact byte count) |
| Archive SHA-256 | See external `.sha256` sidecar (authoritative; not embedded to avoid circular dependency) |
| Sidecar file | `qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256` |
| Internal SHA256SUMS.txt entries | 116 files (SHA256SUMS.txt and MANIFEST_VERIFICATION.txt excluded per convention) |

---

## Extraction test

Archive extracted to `/tmp/release_test` on the reference system. All checks below
were performed against the extracted contents.

### Structure check

| Directory / file | Present | Count |
|---|---|---|
| `release_paper2/` root | yes | — |
| `src/*.py` | yes | 11 files |
| `data/npz/*.npz` | yes | 19 files |
| `data/csv/*.csv` | yes | 26 files |
| `figures/` (PNG) | yes | 24 PNG files |
| `figures/` (TIF) | yes | 1 TIF file (25 figure files total) |
| `reports/*.md` | yes | 7 files |
| `raw_archives/` | yes | 5 archives |
| `manuscript_support/` | yes | 5 files |

### Required file check

| File | Present |
|---|---|
| `README.md` | PASS |
| `CITATION.cff` | PASS |
| `.zenodo.json` | PASS |
| `REPRODUCIBILITY.md` | PASS |
| `DATA_DICTIONARY.md` | PASS |
| `CLAIM_AUDIT.md` | PASS |
| `FILE_MANIFEST.md` | PASS |
| `LICENSE` | PASS |
| `LICENSE-DATA` | PASS |
| `SHA256SUMS.txt` | PASS |
| `requirements.txt` | PASS |
| `environment.yml` | PASS |
| `src/run_all_paper2.py` | PASS |

### SHA-256 internal verification

Command: `sha256sum -c SHA256SUMS.txt` (inside extracted `release_paper2/`)

Result: **PASS — 116/116 files OK, 0 FAILED**
(SHA256SUMS.txt and MANIFEST_VERIFICATION.txt excluded per standard convention.)

---

## Unresolved issues

None. All verification checks passed.

---

## Notes

- The `logs/` directory is present but empty in the package; it is populated at runtime.
- The archive SHA-256 sidecar (`qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256`)
  is in `sha256sum -c` compatible format and can be verified with:
  `sha256sum -c qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256`
