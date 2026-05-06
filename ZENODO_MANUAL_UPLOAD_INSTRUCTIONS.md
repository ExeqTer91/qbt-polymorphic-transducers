# Zenodo Manual Upload Instructions

Paper 2: Polymorphic response manifolds in minimal open quantum transducers  
Status: ZENODO_TOKEN not found — manual upload required

---

## What to upload

Upload the release archive:
```
qbt_polymorphic_transducers_v1.0.0.tar.gz  (39.1 MB)
qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256
```

Both files are in the workspace root (one level above `release_paper2/`).

---

## Step-by-step instructions

### Step 1: Log in to Zenodo

Go to https://zenodo.org and log in with your ORCID or GitHub account.

### Step 2: Create a new upload

Click the "+" button (or go to https://zenodo.org/uploads/new).

### Step 3: Upload files

Drag and drop (or browse to) both files:
- `qbt_polymorphic_transducers_v1.0.0.tar.gz`
- `qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256`

### Step 4: Fill in the metadata

Use the following values (all pre-populated in `.zenodo.json`):

**Title:**
```
Polymorphic response manifolds in minimal open quantum transducers — computational reproducibility package
```

**Upload type:** Software

**Authors:**
- Name: Ursachi, Andrei-Sebastian
- ORCID: 0009-0002-6114-5011

**Description:**
```
Computational reproducibility package for a study of polymorphic response manifolds
in minimal open quantum transducers. Contains simulation code (Python 3.11,
NumPy, SciPy), numerical data (19 NPZ, 26 CSV), and 25 figures for a 1D toy
yield-transducer and two 3D-geometry transducer models (Model A tensor-only,
Model B helix/ring). Tracks covered: strict 1D re-analysis, 2D ratio-space
morphology atlas, focused cleanup with refined 2D maps, and a polymorphic
response manifold audit (742-row master table). All computations are complete
and reproducible from existing NPZ data files.
```

**Keywords (enter each separately):**
```
quantum biology
open quantum systems
Lindblad master equation
radical pair mechanism
quantum transduction
morphology classification
response manifolds
chirality
helix-ring model
polymorphic response
```

**License:** MIT (for code); CC-BY-4.0 (for data/figures) — select "Creative Commons
Attribution 4.0" in the dropdown (the split-license note is documented in the package).

**Version:** 1.0.0

**Related identifiers:**
- DOI 10.5281/zenodo.20046997 — is supplemented by this upload (Paper 1 / PCCP)
- URL https://github.com/ExeqTer91/qbt-polymorphic-transducers — is supplemented by this upload

**Notes:**
```
Code is licensed MIT; data and figures are licensed CC-BY-4.0.
See LICENSE and LICENSE-DATA in the package root.
```

### Step 5: Reserve a DOI

Click "Reserve DOI" before saving. Record the reserved DOI.

### Step 6: Save as draft (DO NOT publish yet)

Click "Save" to create a draft. Do not click "Publish" until you are satisfied
with all metadata and the manuscript is ready for submission.

### Step 7: Publish

When ready to make the record public, click "Publish".

---

## After publishing

Record the Zenodo DOI and update `PAPER2_GITHUB_ZENODO_PREP_REPORT.md` with:
- The Zenodo deposition ID
- The reserved/assigned DOI
- The Zenodo record URL

---

## Important notes

- Do NOT use the Paper 1 DOI (10.5281/zenodo.20046997) for this package.
  Paper 1 and Paper 2 are separate Zenodo records.
- The `.zenodo.json` file in the repository root can also be used to auto-fill
  metadata if you connect your GitHub repository to Zenodo for automatic archiving
  (via https://zenodo.org/account/settings/github/).
- If connecting via GitHub: push the v1.0.0 tag FIRST, then trigger the Zenodo
  webhook from the GitHub Releases page. Zenodo will automatically pick up `.zenodo.json`.
