# Validation against the published study

The scripts in this folder reproduce the comparisons reported in the methods paper: the Soma Detector Suite
v3.0 against the hand-traced measurements of Prina, Goyette et al., *Brain* 2026 (Figures 1B(ii), 1B(iv),
1C(ii), 1C(iv) and 2B of that study; Figs 5–12 and Tables 2–3 of the methods paper). Everything they read is
in `data/`; the image stacks themselves are not needed, because the comparisons use the saved outlines and
the measurement workbooks.

| folder / file | contents |
|---|---|
| `soma_size/human_vs_npz_size.py` | cross-sectional area: hand-traced Fiji polygons against the suite's ROI archives, cell by cell (methods paper Figs 5 and 6, Table 2) |
| `reporter_intensity/human_vs_program_farred.py` | normalized far-red reporter intensity (total AKT or phospho-S6): the published per-cell values against the suite, by condition and cell by cell (panel C of Figs 7–11, Fig 12) |
| `reporter_intensity/farred_mixed_model.py` | the mixed-effects model of the published study fitted to the published values, the hand-traced cells and the suite's cells (Table 3) |
| `plos_figure_style.py` | figure style shared by the scripts |
| `data/<image set>/` | per image set: the suite's ROI archives (`*_ROIs.npz`), the hand-traced Fiji ROI sets (`*_ROI.zip`), the manual quantification workbook, and the suite's measurement and classified workbooks |
| `data/published/` | the per-cell values of the five published panels (`published_datasheets_Fig1-2.xlsx`) and the hand-traced *Pten;Akt1;Akt2;Akt3* cells (`hand_traced_Pten_Akt1_Akt2_Akt3.xlsx`) |

The workbooks and figures beside each script are the output of the scripts on these data.

## Image sets

The folders keep the panel names of the published study; the methods paper names each set by the figure that
shows it.

| folder | published panel | methods paper | ROI archives | hand-traced ROI sets |
|---|---|---|---|---|
| `Fig 1B ii` | Figure 1B(ii) | Fig 7 | 15 | 14 |
| `Fig 1B iv` | Figure 1B(iv) | Fig 8 | 27 | 27 |
| `Fig 1C ii` | Figure 1C(ii) | Fig 9 | 7 | 3 |
| `Fig 1C iv` | Figure 1C(iv) | Fig 10 | 18 | 18 |
| `Fig 2B` | Figure 2B | Fig 11 | 30 | 30 |

## Which images are compared

An image enters the cell-by-cell comparisons when it has both a hand-traced ROI set and an ROI archive made
with the fine-tuned weights of version 3.0 (`engine` = `cellpose` and a model name beginning `cpsam_luikart` in
the archive's `meta_json`). Archives made with the earlier classical detector or with the unmodified
Cellpose-SAM weights are scored the same way but reported separately (sheets "Archives not in comparison" and
"Mixed-engine sets by archive"). At present that applies to 19 of the 27 stacks of `Fig 1B iv`.

The classification is the one recorded in each classified workbook (sheet `Classification settings`). The
workbook of `Fig 2B` holds seven manual overrides: red-only control cells of two images (image 01 of
CC123802_011423_1 and of CC126907_122622_4) that the folder-wide cutoff had classed "Both positive", which left
those two mice without a Cre⁻ reference. They are listed in the `Override` column and in the
`.overrides.json` file beside the measurement workbook.

The published per-cell values carry one correction, in `Fig 1B iv` (Fig 8 of the methods paper). In the
published data set (sheet `Figure 1e tAKT`), animals 17, 18 and 19 of the *Pten;Akt1* group hold, value for
value, the cells of the *Pten;Akt3* animals 22, 23 and 24. `human_vs_program_farred.py` replaces those 57 values
with the 50 hand-traced values of the group's own three mice (CC130622_112822_3, _4 and _5; sheet `PtenAkt1` of
the manual quantification workbook), which gives 401 cells in place of 408. The corrected set is sheet
"Published cells" of the output workbook and the set exactly as printed is sheet "Published cells (as printed)".
None of the four comparisons drawn in the published panel changes its significance. `farred_mixed_model.py`
still checks the model against the data set as printed.

Cells are paired one to one by centroid (Hungarian assignment; at most 6 µm apart and within three optical
sections). The suite's normalized intensity is the Group Analysis value with a Cre⁻ normalization window of ±6
optical sections.

## Running

Use the Python environment of the suite (see [`../requirements.txt`](../requirements.txt)); the scripts import
`group_analysis_gui.py` and `mixed_stats.py` from [`../suite`](../suite).

```bat
python soma_size\human_vs_npz_size.py
python reporter_intensity\human_vs_program_farred.py
python reporter_intensity\farred_mixed_model.py
```

Each script rewrites the workbook and the figures in its own folder. `farred_mixed_model.py` reads the workbook
written by `human_vs_program_farred.py`, so run it second.

## Main numbers (as reported in the methods paper)

* Soma size: 73 stacks, 1,211 hand-traced cells, 1,055 (87.1%) matched; median area ratio 0.997, concordance
  correlation 0.937, 94% of cells within ±25% of the traced area, median overlap (IoU) of the two outlines 0.88.
* Reporter intensity: 988 cells traced in both analyses, 918 of them with a normalized value from the suite;
  r = 0.85 and concordance 0.85 for the normalized values; the Cre-positive/negative call agrees for 97% of cells.
* Statistics: every published contrast, standard error, z statistic and Scheffé p-value is reproduced from the
  published values by `mixed_stats.py`.
