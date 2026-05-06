# Claude Paper 2 Handoff

**Date prepared:** 2026-05-06
**Prepared by:** Replit agent (Task #32)
**For:** Claude / GPT evidence-map and claim-audit work on Paper 2

---

## Warning

> **Do not force a single finite-basin narrative. The emerging framing is polymorphic
> response manifolds.**

Do not assume that all models produce the same qualitative behavior. Do not assume that
Model A and Model B tell the same story. Do not assume that a localized 1D peak implies
a localized 2D interior basin. Inspect the evidence first.

---

## Context

Paper 1 (PCCP radical-pair manuscript) is finalized. DOI: `10.5281/zenodo.20046997`.
Paper 2 is based on the computational work done on toy transducer models (Models A and B)
and the polymorphic response manifold structure found in the 3D geometry parameter scans.
The paper is not drafted yet. Your first job is to build an evidence map and a claim audit,
not to write the manuscript.

---

## Read Order (Follow Exactly)

### Step 1: File index and provenance

Read `PAPER2_FILE_INDEX.md`.

This tells you what files exist, what task they came from, what model they cover, and
whether they are potential manuscript candidates. Do not proceed until you know what
evidence is available.

### Step 2: Compute status by task

Read `PAPER2_COMPUTE_STATUS.md`.

This tells you what ran to completion, what is partially complete, what is absent, and
what needs inspection or rerun. Pay special attention to:
- Track 4 (Task #16): MODEL_A_TENSOR_HIDDEN_AUDIT.md is absent as a standalone file.
  Model A localized cases (64/729) were found in the extended scan and must be inspected.
- Track 1 (toy yield-transducer): 1D boundary shelf, not interior basin.

### Step 3: Neutral raw-results digest

Read `PAPER2_RAW_RESULTS_DIGEST.md`.

Sections F (unsafe claims) and G (inspect-first files) are especially important. Do not
skip section F. No claim in section F should appear in any draft.

### Step 4: Inspect figures in this order

Open and examine:

1. `figures/morphology_atlas_summary.png` — overview of what Model A and B produce
2. `figures/topology_phase_summary.png` — how chi and ring topology affect morphology counts
3. `figures/alpha_uv_heatmaps_top_candidates.png` — 2D ratio-space alpha maps (Task #14)
4. `figures/focused_chi0_controls.png` — effect of chi sign on morphology
5. `figures/focused_refined_uv_maps.png` — refined high-resolution 2D maps (Task #15)
6. `figures/focused_orientation_handedness.png` — handedness amplitude/morphology/orientation decomposition
7. `figures/polymorphic_phase_diagram.png` — unified Model A/B phase diagram (Task #16)
8. `figures/morphology_transition_maps.png` — chi/topology phase transitions

Additional figures as needed:
- `figures/strict_localized_candidates.png`
- `figures/strict_chi_handedness.png`
- `figures/polymorphic_uv_heatmaps.png`
- `figures/polymorphic_orientation_maps.png`
- `figures/model_A_hidden_uv_maps.png`

### Step 5: Build evidence map

Before drafting, construct an evidence map with these columns:

| Claim | Supporting files | Counter-evidence | Confidence | Safe to state |
|---|---|---|---|---|

Be explicit about which claims are safe to state, which require caveats, and which are
currently unsafe (see `PAPER2_RAW_RESULTS_DIGEST.md` section F).

Key questions for the evidence map:
- Which parameter combinations produce localized interior peaks in Model B (1D)?
- Which combinations produce multi-peak structure?
- Does chi nonzero appear to be necessary for localization in Model B ring topology?
- Does Model A produce localized peaks in the tested projections? Under which parameters?
- What does the 2D ratio-space show — interior basins or boundary manifolds?
- Is the chi handedness effect robust (amplitude? morphology? orientation address?)?
- What does the ensemble distribution show for the top candidates at different sigma/N?

### Step 6: Claim audit

For each potential Paper 2 claim:
1. Name the specific result file(s) that support it.
2. Name any result file(s) that complicate it or require a caveat.
3. Assign: supported / partially supported / unsupported / needs inspection.
4. Write the exact cautious wording if supported.

Use wording patterns from `PAPER2_RAW_RESULTS_DIGEST.md` section D as examples.

Allowed wording patterns (examples):
- "Model A showed monotonic saturation in the tested 1D projection (162 combos, ax ≤ 0.5)."
- "Model A showed localized interior peaks in 64/729 combos in an extended scan covering ax > 0.5; these cases require inspection."
- "No global absence claim should be made for Model A."
- "Model B produced localized peaks, broad ridges, multi-peak structures, and boundary manifolds in tested projections."
- "Chi sign changes appear to affect morphology and/or orientation address in focused cleanup outputs."
- "2D high-response structures often appear boundary-connected; closed interior basins require careful verification."

### Step 7: Draft Paper 2 — only if evidence map supports it

Only begin drafting if the evidence map shows sufficient support for a coherent set of
claims. If key evidence is ambiguous or missing, flag what additional computation is
needed before drafting.

---

## Key Files for Inspection (Priority)

| Priority | File | Why |
|---|---|---|
| 1 | `reports/POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` | Most comprehensive; covers Model A extended scan |
| 2 | `reports/TOY_3D_GEOMETRY_STRICT_RERANK.md` | Definitive 1D classification of 34 localized candidates |
| 3 | `reports/TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` | 2D refined maps; chi handedness; 5-site ring |
| 4 | `reports/TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md` | 2D atlas; matched controls; orientation maps |
| 5 | `reports/TOY_3D_GEOMETRY_RAW_REPORT.md` | Original raw evidence baseline |
| 6 | `data_csv/polymorphic_morphology_table.csv` | 742 rows; find Model A localized rows |
| 7 | `data_csv/strict_top20_candidates.csv` | Top 20 localized candidates with full parameters |
| 8 | `data_npz/focused_refined_uv_maps.npz` | Numpy arrays for 161x121 high-res 2D maps |

---

## What Is NOT Your Job

- Do not run new simulations.
- Do not modify any result file.
- Do not write the manuscript without completing the evidence map and claim audit first.
- Do not state "Model A absent" — this is explicitly unsafe per `PAPER2_RAW_RESULTS_DIGEST.md`.
- Do not use "validated", "universal", "proves", "framework proven", "PRX Life ready".
