# Soma Detector Suite version 3.0: installation and user guide

## 1. Overview

The Soma Detector Suite measures the cross-sectional area and fluorescence intensity of neuronal cell bodies (somata) in three-channel confocal Z-stacks (Zeiss `.czi` and `.lsm`). Version 3.0 segments every optical section with fine-tuned Cellpose-SAM, links the labels through Z into one track per soma, and offers one outline per soma for curation. The cells are then classified as Cre-positive or Cre-negative, and the conditions are compared with a mixed-effects model. Each stack needs two detection channels (Ch1, green; Ch2, red) and a third, measured channel.

The three programs, in order of use:

1. **Soma Detector** (`suite/soma_area_and_intensity_gui_3.0.py`): detection, curation, measurement.
2. **Cre Classifier** (`suite/cre_classifier_gui.py`): classification of each soma.
3. **Group Analysis** (`suite/group_analysis_gui.py`): normalization, plot, statistics.

## 2. Requirements

- Windows 10 or 11 (64-bit).
- An NVIDIA GPU with a current driver (version 570 or later for the CUDA 12.8 build of PyTorch). 8 GB of GPU memory is enough for detection; fine-tuning needs 16 GB. Without a GPU, detection runs about 50 times slower. Only detection uses the GPU.
- From source: Python 3.12 with the versions pinned in `requirements.txt`: torch 2.11.0+cu128, torchvision 0.26.0+cu128, cellpose 4.2.1.1, numpy 2.5.2, scipy 1.18.1, scikit-image 0.26.0, scikit-learn 1.9.1, pandas 3.0.5, matplotlib 3.11.2, openpyxl 3.1.5, tifffile 2026.9.9, czifile 2026.8.16, imagecodecs 2026.8.16, roifile 2026.7.30, joblib 1.6.0.
- Portable bundle: about 15 GB of free disk space; no Python and no internet access.

## 3. Installation

### 3.1 From source

1. Install Python 3.12 and clone or download <https://github.com/LuikartLab/soma_detector_suite>.
2. Create the environment inside `suite\`, where the launchers look for it:

   ```bat
   cd suite
   python -m venv .venv-cellpose
   .venv-cellpose\Scripts\activate
   pip install -r ..\requirements.txt --extra-index-url https://download.pytorch.org/whl/cu128
   ```

3. Download the fine-tuned weights `cpsam_luikart_v2` (1.2 GB, no file extension) from the [v3.0 release page](https://github.com/LuikartLab/soma_detector_suite/releases/tag/v3.0) into `suite\models\`. `suite\models\README.md` gives the SHA-256 and the license terms.

Cellpose downloads the published weights (`cpsam_v2`), the fallback model, when they are first used.

### 3.2 Portable Windows bundle

The bundle is a folder (about 5 GB zipped) with its own Python 3.12, all packages and both models, distributed by the laboratory (see the repository README).

1. Unzip `SomaDetector_3.0_portable.zip` on the PC.
2. Double-click `Soma_Detector_3.0.bat` in the unzipped folder. The first start takes about 30 s.
3. Check the title of the detector window: `Soma Detector v3.0 — model: cpsam_luikart_v2`.

### 3.3 Starting the programs

| Command | Starts |
|---|---|
| `suite\Soma_Detector_3.0.bat` | Soma Detector, then Group Analysis and Cre Classifier |
| `suite\Cre_Classifier.bat` | Cre Classifier |
| `python suite\soma_area_and_intensity_gui_3.0.py [image]` | Soma Detector, optionally with a stack to open |
| `python suite\cre_classifier_gui.py`, `python suite\group_analysis_gui.py` | Cre Classifier, Group Analysis |

The launchers use `python312\pythonw.exe` next to them (portable bundle), else `.venv-cellpose\Scripts\pythonw.exe` next to them, else `pythonw` on the `PATH`. The `python` commands need the active environment.

## 4. Program 1: Soma Detector

### 4.1 Open a stack

1. Click **Open image** and select a `.czi` or `.lsm` file.
2. Complete the **File info — channels, animal, genotype** dialog. Under **Channel Assignment**, select the physical channel for `Ch1 – detect (green):`, `Ch2 – detect (red):` and `Ch3 – measure only:` and type a name in each **name:** field; the names label the channels in all exports. Check **Animal ID** (one per mouse; the statistics cluster the cells by it) and **Mouse Genotype** (format selected text with **Italic** and **x²**). Both are guessed from the file name, the channels from the metadata.
3. Click **OK — detect** to start detection on both detection channels. **Cancel** closes the dialog without detecting; **Edit file info…** reopens it.

**Open image** never loads an existing `_ROIs.npz` archive, and **OK — detect** always runs a new detection. To continue with saved outlines, open the image, click **Load ROI Set** and select the archive: it replaces the outlines on screen and restores channel names, animal ID and genotype. Click **Cancel** in the dialog to skip the new detection. If a detection has run, leave the sliders alone after loading, because a new selection replaces the loaded automatic outlines.

**View** shows `Ch1`, `Ch2` or `Both` (the third channel with all outlines); **Slice:** shows the maximum projection (0) or one plane. Scroll to zoom, middle-drag to pan, double-click away from outlines to reset. Outlines are green (Ch1), red (Ch2), cyan (force-detected) or gray (rejected).

### 4.2 Control panel

| Control (default) | Function |
|---|---|
| **Detect somas (Cellpose-SAM)** | Runs the model on both detection channels, then applies the selection rules. The model output is cached. |
| **Selectivity (ranking model: cells a person would circle)** (0.30) | Minimum ranking score; higher values offer fewer candidates. |
| **Min contrast Ch1 (more ←→ fewer cells)**, **Min contrast Ch2** (3.0) | Minimum contrast (soma mean ÷ plane background) per detection channel. |
| **Outline breadth µm (tighter ←→ broader)** (0) | Shrinks or expands every outline. |
| **Outline smoothing µm (removes dendrite stubs)** (1.8) | Morphological opening of every outline. |
| **Advanced settings…** | **Min z-slices per soma** (2), **Min area µm²** (25), **Max area µm²** (600), **Exclude surface-cut somas (largest cross-section on the top/bottom plane)** (on), **Representative plane of each soma** (`brightest plane near the largest cross-section (size-adaptive)`). **⟳ Cell probability threshold (lower = more cells)** (0) and **⟳ Cell diameter px (0 = automatic)** (0) run the model again and reset the curation. |
| **Force-detect: OFF**, **Edit outline: OFF**, **Draw ROI**, **Clear** | Curation tools (section 4.3). |
| **Intensity Scaling: OFF**, **clip %** (0.05) | Displays each plane clipped at the clip % percentiles and rescaled. **clip %** also sets the intensity-scaled export. |
| **Min/Max Mask: OFF** | Marks zero pixels (dark blue) and saturated pixels (pink). |
| **Export measurements**, **Batch process directory (saved ROI sets)** | Sections 4.4 and 4.5. |

The sliders act on mouse release, reuse the cached model output and keep the curation.

### 4.3 Curate the outlines

- **Reject or restore.** Click an outline. Rejected outlines turn gray and are left out of the workbooks.
- **Force-detect a missed soma.** On the plane where the soma is clearest, hold **F** and click it, or click **Force-detect: OFF** (it changes to **Force-detect: ON**) and then click the soma. After a detection in the current session, the outline that the model drew for that cell on this plane is added, even if the selection rules had hidden it; otherwise a region is grown from the click. The soma joins the channel in view (Ch2 in `Both`).
- **Edit an outline.** Click **Edit outline: OFF** (it changes to **Edit outline: ON**), then click the outline. Drag a handle, click the outline to add a handle, right-click a handle to remove it.
- **Restrict detection to a region.** Click **Draw ROI**, click the corners of a polygon, double-click to close it, then click **Detect somas (Cellpose-SAM)**. Only somata centered inside the polygon are offered; **Clear** removes the region.

### 4.4 Export

**Export measurements** writes four files to the folder of the image. `<Folder>` is the name of that folder without spaces (`Fig 1C ii` gives `Fig1Cii`).

| File | Content |
|---|---|
| `<Folder>_soma_measurements.xlsx` | Area and raw intensities of every accepted outline (section 8) |
| `<Folder>_intensity_scaled_soma_measurements.xlsx` | The same after each plane was clipped at the **clip %** percentiles and rescaled |
| `<Folder>_refiner_training_data.csv` | Diagnostics of every outline; rows are appended at each export |
| `<image name>_ROIs.npz` | ROI archive: all outlines, their rejection status and the metadata |

Existing workbooks keep the rows of other images and replace those of the exported image. The archive of the open image is overwritten.

### 4.5 Batch processing

Batch processing measures all curated stacks of a folder again from their archives, without detection and without the GPU.

1. Check that every image has its `<image name>_ROIs.npz` beside it.
2. Click **Batch process directory (saved ROI sets)** and select the folder; no image needs to be open.
3. In the **Batch Process Directory** dialog, check the list (✓ archive with image, ✗ archive without image) and click **Proceed**.
4. Wait for the message `Batch complete`.

The workbooks and the CSV are written to that folder under the names above; files of an earlier run are renamed with the suffix `(previous <date-time>)`. Channel names, animal ID and genotype come from each archive; a channel named differently across images is headed by all names (`GFP-AKT1-Cre / GFP-AKT3-Cre`). Channels are assigned automatically from the metadata; the archive stores no manual assignment.

## 5. Program 2: Cre Classifier

1. Click **Open soma_measurements.xlsx** and select a measurement workbook, normally the intensity-scaled one. One row per soma is kept; for a soma detected in both channels, one row is chosen at random with a fixed seed.
2. Check **Cre channel:** and **Counter channel:** (the first channel named with "Cre" is preselected).
3. For **Cre metric:** and **Counter metric:**, select `Mean (raw)`, `F/F0 (mean / background)` (mean divided by the plane background) or `Mean - BG`.
4. Set the two **Classification Cutoffs** (see the table below). The scatter plots show them as dashed lines, and the counts at the top right follow.
5. Optional: **Bleed-through slope:** raises the Cre cutoff by slope × counter value. **Fit** estimates it by Theil–Sen regression on the cells below the Cre cutoff; **0** resets it.
6. Optional: override a cell. Click its point, then **Cre+ (1)**, **Cre- (2)**, **Both (3)** or **Auto (0)**, or press that key. Overrides and slope are saved in `<workbook name>.overrides.json` beside the workbook and loaded with it. The keys act in the whole window, so set metrics, cutoffs and slope before selecting a cell, or use the spin-box arrows.
7. To inspect a cell, double-click its point or click **Show in Soma Detector**. The detector (started if necessary) opens the image, loads its saved archive in place of the outlines on screen and marks the cell in magenta on its plane; Esc clears the mark. If the image is not in the folder of the workbook or a subfolder, the detector asks for its folder.
8. Click **Export classified workbook** to write `classified_<workbook name>` beside the input.

| Class | Rule | Color |
|---|---|---|
| `Cre+` | Cre ≥ cutoff, counter < cutoff | green |
| `Cre-` | Cre < cutoff, counter ≥ cutoff | red |
| `Both positive` | Both ≥ cutoff | purple |
| Unclassified (not exported) | Both < cutoff | gray |

## 6. Program 3: Group Analysis

1. Click **Open file(s)** and select one or more classified workbooks (**Add file(s)** adds more, **Clear** removes all).
2. Check the conditions under **Reference condition (model base):**. The Cre-negative cells of all images form the control, `Cre-`. Cre-positive cells (`Cre+` and `Both positive`) are named `<genotype> Cre+`, or `<genotype> <Cre channel name>+` when the data contain several Cre-channel names. Genotypes differing only in case or spacing are merged; the animal is read from `AnimalID`. **Grouping setup** (condition and animal) and **Edit Animal IDs** override these per file.
3. Tick **Incl** for the conditions to analyze, select the reference with **Ref** (default: the control), order the groups with ▲ and ▼, and tick the pairs to mark under **Show brackets for:**.
4. Set **Window ±** in **Cre⁻ normalization window** with its arrows (default 4 slices). The third-channel value of each cell is divided by the mean of the Cre-negative cells of the same image within ±N optical sections; without such cells it gets no normalized value. The line below reports the coverage.
5. Select the **Outcome variable:** `Area (um2)` (default), another measured column, or the normalized `Mean <Ch3 name> / Cre-` or `F/F0 <Ch3 name> / Cre-`.
6. Optional: **Limit to z_rel ≤** (**Slice depth filter**) keeps the cells nearest the stack surface; **Exclude / Include** (**Animal explorer**) removes or restores an animal.
7. Click **Run statistical tests**, and again after any change: brackets and export show the last run.
8. Click **View full results**, **Export stats xlsx** or **Export figure (300 dpi)**.

The plot shows one point per cell and a line at each median. Clicking a point opens **Cell Info**, whose **Open in soma detector** button shows the cell in the detector.

**Statistics.** The test of record (`mixed_stats.py`) is a linear mixed-effects model of the per-cell outcome with the condition as fixed effect and a random intercept per animal, fitted by maximum likelihood. Standard errors are cluster-robust on animal (sandwich estimator with the factor G/(G − 1) for G animals). Each pairwise contrast is tested with z = estimate / standard error, and its Scheffé-adjusted p-value is P[χ²(k − 1) ≥ z²] for k conditions, as in Stata's `pwcompare, mcompare(scheffe)`. Brackets show this p-value (`*` < 0.05, `**` < 0.01, `***` < 0.001, `****` < 0.0001). Bonferroni-adjusted Welch and Mann–Whitney tests are added as descriptive tests.

**Export.** The statistics workbook has four sheets: `Pairwise` (per pair of conditions: animals, cells, `Mixed model contrast (2 − 1)`, `Mixed model robust SE`, `Mixed model z`, `p_mixed_Scheffe`, descriptive p-values), `Model Info`, `Condition Summary` and `Individual Cells` (value, `animalid`, `conditionid`).

## 7. Reproducing the results on the test data

`test_data/` holds the image set of Figure 1C(ii) of Prina, Goyette et al. (*Brain*, 2026): total-AKT staining of neurons overexpressing AKT1 (three mice) or AKT3 (four mice), one stack per mouse.

```text
test_data/
  README.md
  Fig 1C ii/           7 Zeiss .lsm stacks, each with its curated *_ROIs.npz archive
  expected_output/     the workbooks the authors generated from these archives
  hand_traced_ROIs/    Fiji ROI zips of 3 of the stacks and the manual quantification workbook
```

### 7.1 Parameter settings

| Program | Setting | Value |
|---|---|---|
| Soma Detector (recorded in every archive) | Model | `cpsam_luikart_v2` |
| | Channel names; genotype | `GFP-AKT1-Cre` or `GFP-AKT3-Cre`, `mCherry`, `tAkt`; `C57BL/6` |
| | **Selectivity**; **Min contrast Ch1**, **Ch2** | 0.30; 3.0, 3.0 |
| | **Outline breadth µm**; **Outline smoothing µm** | 0; 1.8 |
| | **Min z-slices per soma**; **Min area µm²**, **Max area µm²** | 2; 25, 600 |
| | **Exclude surface-cut somas**; **Representative plane of each soma** | on; `highest mean intensity` |
| | **⟳ Cell probability threshold**; **⟳ Cell diameter px** | 0; 0 |
| Soma Detector (export) | **clip %** | 0.05 |
| Cre Classifier | **Cre metric:**; cutoff | `F/F0 (mean / background)`; 1.65 |
| | **Counter metric:**; cutoff | `F/F0 (mean / background)`; 2.10 |
| | **Bleed-through slope:**; manual overrides | 0.010; none |
| Group Analysis | **Window ±**; **Outcome variable:**; reference | 6; `Mean tAkt / Cre-`; `Cre-` |
| | **Slice depth filter**; excluded animals | off; none |

These are the current defaults of the detector except for the representative plane, which now defaults to the size-adaptive rule. The archives hold 587 outlines, 52 of them rejected.

### 7.2 Walkthrough

1. Start the suite with `suite\Soma_Detector_3.0.bat`.
2. In the Soma Detector, leave **clip %** at 0.05, click **Batch process directory (saved ROI sets)**, select `test_data\Fig 1C ii`, check that seven files are listed with ✓ and click **Proceed**.
3. After `Batch complete: 7/7 files processed.`, compare the two new workbooks in `Fig 1C ii\` with those in `expected_output\`: `Cells` has 535 rows for 424 somata, `Backgrounds` has 225 rows, and the measurements are equal. Two differences are expected: the batch heads the Ch1 columns `GFP-AKT1-Cre / GFP-AKT3-Cre` (expected workbooks: `GFP-AKT3-Cre`) and numbers the somata consecutively (expected workbooks: with a gap).
4. In the Cre Classifier, click **Open soma_measurements.xlsx** and select the new `Fig1Cii_intensity_scaled_soma_measurements.xlsx`. The status line reads `Loaded 424 unique somas.`
5. Set **Cre metric:** and **Counter metric:** to `F/F0 (mean / background)`. Then, with the spin-box arrows, set the Cre cutoff to 1.65, the counter cutoff to 2.10 and **Bleed-through slope:** to 0.010. The counts read `Cre+: 36   Cre-: 225   Both: 163   Unclassified: 0`.
6. Click **Export classified workbook**. `classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` (424 cells) is written to `Fig 1C ii\`; its sheet `Classification settings` lists the settings of step 5.
7. In Group Analysis, click **Open file(s)** and select that workbook. The conditions are `Cre-` (reference), `C57BL/6 GFP-AKT1-Cre+` and `C57BL/6 GFP-AKT3-Cre+`.
8. Click the upper arrow of **Window ±** twice to set 6. The line below reads `Normalization: 199 of 199 kept Cre⁺ cells have a Cre⁻ reference within ±6 slices (100%)`.
9. Select `Mean tAkt / Cre-` as **Outcome variable:**, click **Run statistical tests**, then **Export stats xlsx**.

Steps 4 and 7 can also start from the workbooks in `expected_output\`; the slope is then loaded from the `.overrides.json` file beside the workbook. Use a copy of that folder, because step 6 overwrites the classified workbook beside its input.

### 7.3 Expected results

| Condition in the program | Group in the paper | Animals | Cells | Mean |
|---|---|---|---|---|
| `Cre-` | Wild type (Cre-negative) | 7 | 225 | 1.001 |
| `C57BL/6 GFP-AKT1-Cre+` | C57 + AKT1 overexpression | 3 | 130 | 2.097 |
| `C57BL/6 GFP-AKT3-Cre+` | C57 + AKT3 overexpression | 4 | 69 | 1.380 |

| Contrast | Estimate | Robust SE | z | Scheffé p |
|---|---|---|---|---|
| AKT1 overexpression − wild type | +1.068 | 0.264 | 4.05 | 0.0003 |
| AKT3 overexpression − wild type | +0.373 | 0.026 | 14.42 | < 0.0001 |
| AKT3 − AKT1 overexpression | −0.695 | 0.266 | −2.62 | 0.033 |

These values are in the sheets `Condition Summary` and `Pairwise`. With the default window of ±4 slices, two Cre-positive cells have no reference and the estimates differ. The expected workbook `tAkt Intensity soma_size classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` combines two exports, with the suffix `(tAkt)` on the sheets for `Mean tAkt / Cre-` and `(soma size)` on those for `Area (um2)`; the authors added its sheet `Export settings`.

To view the curated outlines of a stack, open it, click **Cancel** in the File-info dialog and load its archive with **Load ROI Set**. To try detection, work on a copy of the stack in another folder, because **Export measurements** overwrites the archive beside the image.

## 8. File formats

**ROI archive (`<image name>_ROIs.npz`).** A compressed NumPy archive with one entry per outline, accepted or rejected:

| Key | Content |
|---|---|
| `czi_fname`, `px_um`, `stack_shape` | Image file name, pixel size (µm), stack shape (channels, planes, rows, columns) |
| `ch_idx` | Detection channel (0 = Ch1, 1 = Ch2) |
| `z`, `z_min`, `z_max` | Measurement plane and Z-extent, counted from 0 |
| `cy`, `cx`, `area_um2` | Centroid (pixels) and area (µm²) |
| `mask_0`, `mask_1`, … | Outline of each soma as a Boolean image of its measurement plane |
| `rejected`, `source` | Rejection flag; `auto` (detected) or `manual` (force-detected or imported) |
| `meta_json` | Channel names, genotype, animal ID and, under `engine_params`, the model and detection settings |

**Measurement workbooks.** Sheet `Cells` has its column names in row 2 and one row per accepted outline: `File`, `AnimalID`, `Genotype`, `Channel detected`, `Source channel`, `Soma #`, `Area (um2)`, `Slice` (counted from 1), the centroid in µm and, per channel, `Mean`, `BG`, `F/F0` and `Range`. A soma detected in both channels has a row for each of its outlines, with the same `Soma #`. `BG` is the median of the plane outside all accepted outlines, ignoring pixels at or below 1% of the maximum gray value; `F/F0` is `Mean` / `BG`; `Range` is the 99th minus the 1st percentile of the raw plane. Sheet `Backgrounds` lists `BG` per plane.

**Classified workbook.** Sheet `Cells` has one row per classified soma and the added columns `Classification`, `Group`, `Cre channel` and `Override`. Sheet `Classification settings` records channels, metrics, cutoffs, slope and the numbers of overrides and of exported and excluded cells.

**Fiji ROI sets.** `python suite\convert_roi_zip_to_npz.py <folder>` converts ImageJ/Fiji ROI sets named `<image name>_ROI.zip`, stored beside their stacks, into ROI archives (assigned to Ch1; existing archives are kept).

## 9. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| The window title reads `model: cpsam_v2 (base)` | `suite\models\cpsam_luikart_v2` is missing. Without warning, the program uses the published weights, the default **Outline breadth µm** becomes −0.5, and archives record `cpsam_v2 (base)`. Add the file (section 3.1) and restart. |
| **Detect somas (Cellpose-SAM)** is disabled, or `Cellpose unavailable` appears | The Python that started the program cannot import PyTorch or Cellpose. Use `Soma_Detector_3.0.bat` with `python312\` or `.venv-cellpose\` next to it. Loading ROI sets, export and batch processing still work. |
| The line below the detect button reads `GPU: CPU only — slow` | PyTorch found no usable NVIDIA GPU; detection runs on the CPU. Update the NVIDIA driver and restart the PC. |
| A `Detection error` message appears | It shows the error of the engine. If GPU memory is exhausted, close other programs that use the GPU and detect again. |
| An export fails, or batch processing reports `Cannot set aside the previous output` | The workbook is open in Excel. Close it and repeat. |
| A double-click on a point does not show the cell | Only one Soma Detector receives these requests (port 5099 on `127.0.0.1`). Close additional detector windows. |
| A launcher does nothing | Run the `.bat` file from a Command Prompt to see the error. Without a console, the detector logs to `soma_detector_3.0.log` in `%TEMP%`. |

## 10. Legacy detector and validation scripts

`legacy/` holds the classical detector that preceded the Cellpose-SAM engine. Its last version, 2.1 (`soma_area_and_intensity_gui_2.1.py`), thresholds each optical section, splits touching cells with a watershed and runs on the CPU; use it on a computer without a GPU. It writes the same workbooks and ROI archives as version 3.0, and `legacy\Soma_Detector_2.1.bat` starts it with the current Group Analysis and Cre Classifier.

`validation/` holds the scripts that reproduce the paper's comparisons with the hand-traced data.
