# Paper 2 GitHub + Zenodo Preparation Report

Generated: 2026-05-06  
Task: #35 — Paper 2 GitHub + Zenodo release package  
Status: **PACKAGE COMPLETE — user action required for push and Zenodo upload**

---

## Package summary

| Item | Value |
|---|---|
| Package directory | `release_paper2/` |
| Archive filename | `qbt_polymorphic_transducers_v1.0.0.tar.gz` |
| Archive size | 39.1 MB (see sidecar for exact bytes) |
| Archive SHA-256 | See `qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256` (external sidecar — authoritative) |
| SHA-256 sidecar | `qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256` |
| Internal file count | 118 files in package; 116 hashed in SHA256SUMS.txt (SHA256SUMS.txt and MANIFEST_VERIFICATION.txt excluded per convention) |
| Internal SHA256SUMS verification | **PASS — see MANIFEST_VERIFICATION.txt; authoritative archive SHA-256 is in external sidecar** |
| Extraction test | **PASS — all required files present** |

---

## Git status

| Item | Value |
|---|---|
| Git repo | Prepared; git init/commit/tag blocked by agent sandbox — user must run (see `GITHUB_PUSH_INSTRUCTIONS.md`) |
| Commit message | Prepared (see `GITHUB_PUSH_INSTRUCTIONS.md`) |
| Tag | `v1.0.0` (to be created by user) |
| GitHub remote URL | `https://github.com/ExeqTer91/qbt-polymorphic-transducers.git` |
| Push status | **PENDING — user must run push commands** |
| Instructions | `release_paper2/GITHUB_PUSH_INSTRUCTIONS.md` |

The git init and push cannot be performed automatically. Exact commands with copy-paste
text are in `GITHUB_PUSH_INSTRUCTIONS.md`.

---

## Zenodo status

| Item | Value |
|---|---|
| ZENODO_TOKEN | Not found — manual upload required |
| Upload status | **PENDING — user must upload manually** |
| Instructions | `release_paper2/ZENODO_MANUAL_UPLOAD_INSTRUCTIONS.md` |
| Metadata file | `release_paper2/.zenodo.json` (ready to use) |
| Related Paper 1 DOI | 10.5281/zenodo.20046997 (do NOT reuse for Paper 2) |
| Reserved DOI | To be recorded after Zenodo draft creation |

---

## Files included in package

| Category | Count | Notes |
|---|---|---|
| Source code (`src/`) | 11 Python files | All 10 original modules + run_all_paper2.py |
| NPZ data (`data/npz/`) | 19 files | All computational tracks |
| CSV data (`data/csv/`) | 26 files | All morphology, ranking, ensemble tables |
| Figures (`figures/`) | 25 PNG + 1 TIF | All priority and supporting figures |
| Reports (`reports/`) | 7 Markdown files | Full computation reports |
| Manuscript support | 5 files | Evidence digest, compute status, handoff |
| Raw archives | 5 files | Per-task ZIP/tar originals |
| Root documentation | 15 files | README, REPRODUCIBILITY, DATA_DICTIONARY, CLAIM_AUDIT, FILE_MANIFEST, SHA256SUMS, MANIFEST_VERIFICATION, CITATION.cff, .zenodo.json, LICENSE, LICENSE-DATA, requirements.txt, environment.yml, pip_freeze.txt, python_version.txt, system_info.txt |
| Verification reports | 2 files | RELEASE_VERIFICATION_REPORT.md, this file |
| Instructions | 2 files | GITHUB_PUSH_INSTRUCTIONS.md, ZENODO_MANUAL_UPLOAD_INSTRUCTIONS.md |

**Total: 118 files**

---

## Files excluded from release

- Paper 1 files (`papers/paper1_rpm_pccp_final/`)
- Runtime logs (the `logs/` directory exists but is empty at package time)
- Compute environment files not relevant to the paper (workspace scaffolding)
- Any credentials, tokens, or API keys

---

## Unresolved scientific issues

The following items are documented in `manuscript_support/PAPER2_RAW_RESULTS_DIGEST.md`
and `release_paper2/CLAIM_AUDIT.md` and must not be papered over in the manuscript:

1. **Model A localized interior peaks (Task #16):** 64/729 localized cases in extended
   scan require parameter-level inspection before any Model A claim is made.
   (See Task #34, proposed.)

2. **2D boundary manifold vs closed interior basin:** No CONNECTED_2D_INTERIOR was
   confirmed above 25% threshold in any tested projection.

3. **Rate-scaling failure for Model B ring basins:** RMS > 0.467 for all top candidates.
   The safe claim is absence of rate-scaling collapse, not presence.

4. **5-site ring:** Only one candidate tested; no systematic N-site study.

---

## Suggested citation text

For the GitHub repository:

```
Ursachi, A.-S. (2026). Polymorphic response manifolds in minimal open quantum
transducers — computational reproducibility package (v1.0.0).
GitHub: https://github.com/ExeqTer91/qbt-polymorphic-transducers
```

For the Zenodo archive (after DOI is assigned):

```
Ursachi, A.-S. (2026). Polymorphic response manifolds in minimal open quantum
transducers — computational reproducibility package (v1.0.0).
Zenodo. https://doi.org/10.5281/zenodo.XXXXXXX
```

---

## User action checklist

- [ ] Create GitHub repository `ExeqTer91/qbt-polymorphic-transducers` (public, empty)
- [ ] Run git commands from `GITHUB_PUSH_INSTRUCTIONS.md` (init, commit, tag, push)
- [ ] Create GitHub Release for `v1.0.0` with archive attached
- [ ] Upload archive to Zenodo per `ZENODO_MANUAL_UPLOAD_INSTRUCTIONS.md`
- [ ] Reserve Zenodo DOI and save as draft
- [ ] Update this report with: git commit hash, GitHub release URL, Zenodo DOI
- [ ] Publish Zenodo record when manuscript is accepted / submitted
