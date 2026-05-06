# GitHub Push Instructions

Paper 2: Polymorphic response manifolds in minimal open quantum transducers

The local git repository has been prepared inside `release_paper2/` but the initial commit
and push must be performed by you (the author) to authenticate with GitHub.

---

## Prerequisites

1. Create the GitHub repository at:
   `https://github.com/ExeqTer91/qbt-polymorphic-transducers`

   Settings to use:
   - Visibility: Public
   - Initialize with: No README (the package already has one)
   - Default branch: `main`

2. Ensure you have `git` installed and are authenticated with GitHub
   (either via SSH key or a Personal Access Token).

---

## Step 1: Initialize the git repository

Navigate to the `release_paper2/` directory and run:

```bash
cd release_paper2/

git init
git config user.name "Andrei-Sebastian Ursachi"
git config user.email "YOUR_EMAIL@example.com"

git add .
git commit -m "Initial reproducibility package for polymorphic transducer simulations

Paper 2: Polymorphic response manifolds in minimal open quantum transducers
Version: v1.0.0
Author: Andrei-Sebastian Ursachi (ORCID: 0009-0002-6114-5011)

Contents:
- 11 Python source modules (src/)
- 19 NPZ data files (data/npz/)
- 26 CSV data files (data/csv/)
- 25 PNG + 1 TIF figures (figures/)
- 7 computational reports (reports/)
- Full documentation: README, REPRODUCIBILITY, DATA_DICTIONARY, CLAIM_AUDIT
- Metadata: CITATION.cff, .zenodo.json, LICENSE (MIT), LICENSE-DATA (CC-BY-4.0)
- SHA256SUMS.txt verified: 112 files PASS"
```

---

## Step 2: Create and push the v1.0.0 tag

```bash
git tag -a v1.0.0 -m "v1.0.0 reproducibility release"
```

---

## Step 3: Add the remote and push

### Option A: SSH (recommended if you have an SSH key on GitHub)

```bash
git remote add origin git@github.com:ExeqTer91/qbt-polymorphic-transducers.git
git branch -M main
git push -u origin main
git push origin v1.0.0
```

### Option B: HTTPS with Personal Access Token

```bash
git remote add origin https://github.com/ExeqTer91/qbt-polymorphic-transducers.git
git branch -M main
git push -u origin main
git push origin v1.0.0
```

When prompted for a password, enter your Personal Access Token (not your GitHub password).
Tokens can be generated at: https://github.com/settings/tokens

---

## Step 4: Create a GitHub Release

1. Go to `https://github.com/ExeqTer91/qbt-polymorphic-transducers/releases`
2. Click "Draft a new release"
3. Tag: `v1.0.0` (select the tag you just pushed)
4. Title: `v1.0.0 — Initial reproducibility release`
5. Description: paste the following:

```
Computational reproducibility package for Paper 2:
"Polymorphic response manifolds in minimal open quantum transducers"

Version: v1.0.0
Author: Andrei-Sebastian Ursachi (ORCID: 0009-0002-6114-5011)

Includes all simulation code (Python 3.11), numerical data (19 NPZ, 26 CSV),
25 figures, 7 computation reports, and full documentation.

SHA-256 of archive: see qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256
```

6. Upload `qbt_polymorphic_transducers_v1.0.0.tar.gz` and
   `qbt_polymorphic_transducers_v1.0.0.tar.gz.sha256` as release assets.
7. Click "Publish release".

---

## After pushing

Record the git commit hash and update `PAPER2_GITHUB_ZENODO_PREP_REPORT.md` with:
- The actual commit hash (`git rev-parse HEAD`)
- The GitHub release URL
- The Zenodo DOI (after Zenodo archiving; see `ZENODO_MANUAL_UPLOAD_INSTRUCTIONS.md`)
