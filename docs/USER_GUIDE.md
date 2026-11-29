# Soma Detector Suite version 3.0: installation and user guide

## 1. Overview

The Soma Detector Suite measures the cross-sectional area and the fluorescence intensity of neuronal cell bodies (somata) in three-channel confocal Z-stacks (Zeiss `.czi` and `.lsm`). Version 3.0 segments every optical section with Cellpose-SAM, fine-tuned on hand-traced somata, links the labels through Z into one track per soma, and offers one outline per soma, on a representative plane, for curation by the investigator. Two companion programs then classify the cells as Cre-positive or Cre-negative and compare the experimental conditions with a mixed-effects model. Every stack needs two detection channels (Ch1, green; Ch2, red) and a third channel that is measured only, for example an antibody stain.

Use the three programs in this order:

| Step | Program | File in `suite/` | Purpose |
|---|---|---|---|
| 1 | Soma Detector | `soma_area_and_intensity_gui_3.0.py` | Detect somata, curate the outlines, export the measurements |
| 2 | Cre Classifier | `cre_classifier_gui.py` | Classify each soma as Cre-positive, Cre-negative or double-positive |
| 3 | Group Analysis | `group_analysis_gui.py` | Normalize intensities to the Cre-negative cells, plot the conditions, run the statistics |

## 2. Requirements

- Windows 10 or 11, 64-bit.
- An NVIDIA GPU with a current driver (the CUDA 12.8 build of PyTorch needs driver version 570 or later). 8 GB of GPU memory is enough for detection; fine-tuning the model needs 16 GB. Detection of a 30-plane stack takes about 18 s on an RTX 5080. Without a GPU the programs run, but detection is about 50 times slower. Only detection uses the GPU.
- For installation from source: Python 3.12 and the versions pinned in `requirements.txt`: torch 2.11.0+cu128, torchvision 0.26.0+cu128, cellpose 4.2.1.1, numpy 2.5.2, scipy 1.18.1, scikit-image 0.26.0, scikit-learn 1.9.1, pandas 3.0.5, matplotlib 3.11.2, openpyxl 3.1.5, tifffile 2026.9.9, czifile 2026.8.16, imagecodecs 2026.8.16, roifile 2026.7.30 and joblib 1.6.0.
- For the portable bundle: about 15 GB of free disk space. Python and internet access are not required.

## 3. Installation

### 3.1 From source

1. Install Python 3.12 and download or clone <https://github.com/LuikartLab/soma_detector_suite> into any folder.
2. Open a Command Prompt in the repository folder, create the environment inside `suite\` (the launchers look for it there) and install the packages:

   ```bat
   cd suite
   python -m venv .venv-cellpose
   .venv-cellpose\Scripts\activate
   pip install -r ..\requirements.txt --extra-index-url https://download.pytorch.org/whl/cu128
   ```

   The extra index supplies the CUDA 12.8 build of PyTorch.
3. Download the fine-tuned weights `cpsam_luikart_v2` (1.2 GB; the file has no extension) from the [v3.0 release page](https://github.com/LuikartLab/soma_detector_suite/releases/tag/v3.0) and put the file in `suite\models\`, next to the ranking model `soma_pick_model.joblib`. The license terms of the weights are given in `suite\models\README.md`.
4. Optional: check the download with `certutil -hashfile models\cpsam_luikart_v2 SHA256`. The expected SHA-256 is `d5a95454cd39d6ff5fc712ce9cf1101aa32e342d77113a8291da5f2611ec8767`.

The published Cellpose-SAM weights (`cpsam_v2`) are the fallback when the fine-tuned file is missing. Cellpose downloads them to `~/.cellpose/models/` the first time they are used.

### 3.2 Portable Windows bundle

The bundle is a self-contained folder (about 5 GB zipped) with a private Python 3.12, all packages, the programs and both Cellpose models. The repository README states how to obtain it.

1. Copy `SomaDetector_3.0_portable.zip` to the PC and unzip it (right-click > **Extract All…**).
2. Open the unzipped folder and double-click `Soma_Detector_3.0.bat`.
3. Allow about 30 s for the first start, then check the title of the detector window: `Soma Detector v3.0 — model: cpsam_luikart_v2`.

### 3.3 Starting the programs

| Command | Starts |
|---|---|
| `suite\Soma_Detector_3.0.bat` (double-click) | Soma Detector, then Group Analysis and Cre Classifier |
| `suite\Cre_Classifier.bat` (double-click) | Cre Classifier only |
| `python suite\soma_area_and_intensity_gui_3.0.py [image]` | Soma Detector; the optional argument is a stack to open |
| `python suite\cre_classifier_gui.py` | Cre Classifier |
| `python suite\group_analysis_gui.py` | Group Analysis |

The launchers use the first Python they find: `python312\pythonw.exe` next to the launcher (portable bundle), `.venv-cellpose\Scripts\pythonw.exe` next to the launcher, then `pythonw` on the `PATH`. The `python` commands require the environment to be active. In the portable bundle the launchers and programs are in the top folder.

## 4. Program 1: Soma Detector

### 4.1 Open a stack

1. Click **Open image** and select a `.czi` or `.lsm` file. The top bar shows the file name, the pixel size read from the metadata and the bit depth.
2. Complete the **File info — channels, animal, genotype** dialog, which opens for every image:
   - **Channel Assignment.** For `Ch1 – detect (green):`, `Ch2 – detect (red):` and `Ch3 – measure only:`, select the physical channel, listed by emission band and laser line (for example `0: Em 505–550 nm (Ex 488)`), and type a **name** (the virus or antibody). The names label the channels in all exports. The channels are preassigned from the dye names or excitation wavelengths when the metadata allow it.
   - **Animal ID.** One ID per mouse, guessed from the file name. The statistical model clusters the cells by this ID.
   - **Mouse Genotype.** Guessed from the file name. Select text and click **Italic** or **x²** to format gene names and allele superscripts.
   - **Re-guess** restores the file-name guess. Where the file name gives no guess, the values of the previous image are kept.
3. Click **OK — detect**. Detection runs on both detection channels. **Cancel** closes the dialog without detecting; **Edit file info…** reopens it.

Opening a stack does not load an existing `_ROIs.npz` archive, and **OK — detect** always runs a new detection. To continue with saved outlines, open the image, click **Load ROI Set** and select the archive. Its outlines and rejections replace those on screen, and its channel names, animal ID and genotype are restored. Click **Cancel** in the File-info dialog to skip the new detection.

At the top of the control panel, **View** shows `Ch1`, `Ch2` or `Both` (the third channel with the outlines of both detection channels). The **Slice:** slider below the image selects the maximum projection (position 0, `Z-proj`) or a single plane. Scroll to zoom about the cursor, drag with the middle mouse button to pan and double-click to reset the view. Outlines are green (Ch1), red (Ch2), cyan (force-detected) or gray (rejected).

### 4.2 Control panel

| Control (default) | Function |
|---|---|
| **Detect somas (Cellpose-SAM)** | Runs the model on both detection channels and applies the selection rules. The line below the button names the GPU. The model output is cached, so later clicks only repeat the selection. |
| **Selectivity (ranking model: cells a person would circle)** (0.30) | Minimum score of the ranking model, 0 to 0.95. Higher values offer fewer candidates. |
| **Min contrast Ch1 (more ←→ fewer cells)**, **Min contrast Ch2** (3.0) | Minimum contrast of a soma (mean ÷ background of its plane) in each detection channel. |
| **Outline breadth µm (tighter ←→ broader)** (0) | Shrinks (negative) or expands (positive) every outline. |
| **Outline smoothing µm (removes dendrite stubs)** (1.8) | Size of the morphological opening applied to every outline. |
| **Advanced settings…** | Selection rules: **Min z-slices per soma** (2), **Min area µm²** (25), **Max area µm²** (600), **Exclude surface-cut somas (largest cross-section on the top/bottom plane)** (on), **Representative plane of each soma** (`brightest plane near the largest cross-section (size-adaptive)`). Model settings, which run the model again and reset the curation: **⟳ Cell probability threshold (lower = more cells)** (0) and **⟳ Cell diameter px (0 = automatic)** (0). |
| **Force-detect: OFF**, **Edit outline: OFF**, **Draw ROI**, **Clear** | Curation tools (section 4.3). |
| **Intensity Scaling: OFF**, **clip %** (0.05) | Displays every plane clipped at the clip % percentiles and rescaled to the full gray range. **clip %** also sets the intensity-scaled export, which is written whether the button is on or off. |
| **Min/Max Mask: OFF** | Marks zero pixels in dark blue and saturated pixels in pink. Their percentages are shown beside the button. |
| **Export measurements** | Writes the workbooks and the ROI archive (section 4.4). |
| **Batch process directory (saved ROI sets)** | Re-measures a folder of curated stacks (section 4.5). |

The sliders act when you release the mouse button. They select again from the cached model output and keep rejections, force-detected somata and edited outlines.

### 4.3 Curate the outlines

- **Reject or restore an outline.** Click it. A rejected outline turns gray and is left out of the measurement workbooks. Click it again to restore it.
- **Force-detect a missed soma.** Go to the plane on which the soma is clearest, hold the **F** key and click the soma. Alternatively, click **Force-detect: OFF** to switch the mode on, then click the soma. After a detection in the current session, the program adds the model's own outline of that cell on the current plane, also for cells that the selection rules had hidden. If the model segmented nothing at that position, the program grows a region from the click. The soma is added to the channel in view (Ch2 in the `Both` view).
- **Move a soma to another plane.** Reject it, go to the plane you want and force-detect it there.
- **Edit an outline.** Click **Edit outline: OFF** to switch editing on, then click the outline. Drag a handle to move it, click the outline between two handles to add a handle, and right-click a handle to remove it. Area and centroid are updated when you release the mouse button.
- **Restrict detection to a region.** Click **Draw ROI**, click the corners of a polygon, double-click to close it, then click **Detect somas (Cellpose-SAM)**. Only somata whose center lies inside the polygon are offered. **Clear** removes the region.

### 4.4 Export

Click **Export measurements**. Four files are written to the folder that contains the image. The prefix `<Folder>` is the name of that folder without spaces (`Fig 1C ii` gives `Fig1Cii`).

| File | Content |
|---|---|
| `<Folder>_soma_measurements.xlsx` | Area and raw intensities of every accepted outline (section 8) |
| `<Folder>_intensity_scaled_soma_measurements.xlsx` | The same measurements after every plane of every channel was clipped at the **clip %** percentiles and rescaled to the full gray range |
| `<Folder>_refiner_training_data.csv` | Shape and intensity diagnostics of every outline, accepted or rejected. Rows are appended at each export. |
| `<image name>_ROIs.npz` | ROI archive of the image: all outlines, their rejection status and the metadata |

If the workbooks exist, the rows of the exported image are replaced and the rows of other images are kept, so the workbooks of a folder collect all of its images. The archive of the open image is overwritten at every export.

### 4.5 Batch processing

Batch processing measures every curated stack of a folder again from its ROI archive. It runs no detection and does not need the GPU.

1. Make sure that every image (`.czi` or `.lsm`) has its `<image name>_ROIs.npz` in the same folder.
2. Click **Batch process directory (saved ROI sets)** and select the folder. No image needs to be open.
3. In the **Batch Process Directory** dialog, check the file list (✓ archive with image; ✗ archive without image, skipped) and the clip %, then click **Proceed**.
4. Wait for the message `Batch complete`.

The two workbooks and the CSV are written to the selected folder under the names of section 4.4. Files of an earlier run are kept and renamed with the suffix `(previous <date-time>)`. Channel names, animal ID and genotype are read from each archive. A channel whose name differs between images is headed by all of its names, for example `GFP-AKT1-Cre / GFP-AKT3-Cre`. Batch processing assigns the channels automatically from the image metadata; a manual channel assignment is not stored in the archive.

## 5. Program 2: Cre Classifier

1. Click **Open soma_measurements.xlsx** and select a measurement workbook, normally the intensity-scaled one. The program keeps one row per soma. For a soma detected in both channels it picks one of its rows at random with a fixed seed.
2. Under **Channel Assignment**, check **Cre channel:** and **Counter channel:**. The first channel whose name contains "Cre" is preselected as the Cre channel.
3. Select **Cre metric:** and **Counter metric:**.

   | Metric | Value that is compared with the cutoff |
   |---|---|
   | `Mean (raw)` | Mean intensity of the soma |
   | `F/F0 (mean / background)` | Mean divided by the background of the same plane |
   | `Mean - BG` | Mean minus that background |

4. Set the two **Classification Cutoffs** with the spin boxes or the sliders. The three scatter plots (Cre against counter, area against Cre, area against counter) show the cutoffs as dashed lines, and the counts at the top right are updated.

   | Class in the export | Rule | Color |
   |---|---|---|
   | `Cre+` | Cre ≥ cutoff and counter < cutoff | green |
   | `Cre-` | Cre < cutoff and counter ≥ cutoff | red |
   | `Both positive` | Both ≥ cutoff | purple |
   | Unclassified (not exported) | Both below the cutoff | gray |

5. Optional: set **Bleed-through slope:**. A cell is then Cre-positive when its Cre value is at least cutoff + slope × counter value. **Fit** estimates the slope by Theil–Sen regression on the cells below the Cre cutoff; **0** resets it.
6. Optional: override single cells. Click a point to select the cell, then click **Cre+ (1)**, **Cre- (2)**, **Both (3)** or **Auto (0)**, or press the key in parentheses. Overrides and the slope are saved next to the workbook in `<workbook name>.overrides.json` and are loaded with it.
7. To inspect a cell, double-click its point, or select it and click **Show in Soma Detector**. The Soma Detector, which is started if necessary, opens the image, loads its ROI archive, goes to the plane of the cell and marks the outline in magenta. Press Esc there to clear the mark. The image is searched in the folder of the workbook and its subfolders. If it is not found, the detector asks for the folder.
8. Click **Export classified workbook**. The file `classified_<workbook name>` is written next to the input workbook.

The keys 0 to 3 are bound for the whole window. Set metrics, cutoffs and slope before you select a cell, or use the spin-box arrows. The names under **Genotype Group Names (used in Group column)** only fill the `Group` column of the export.

## 6. Program 3: Group Analysis

1. Click **Open file(s)** and select one or more classified workbooks. **Add file(s)** adds workbooks to the loaded data and **Clear** removes all.
2. Check the conditions under **Reference condition (model base):**. They are derived as follows:
   - The Cre-negative cells of all images are pooled as the control condition, `Cre-`.
   - Cre-positive cells (`Cre+` and `Both positive`) are named after the genotype of their image: `<genotype> Cre+`, or `<genotype> <Cre channel name>+` when the data contain more than one Cre-channel name.
   - Genotypes that differ only in case or spacing are merged. The animal is read from the `AnimalID` column.
   - **Grouping setup** and **Edit Animal IDs** change the condition of the Cre-positive cells and the animal ID of a file.
3. In the condition table, tick **Incl** for the conditions to plot and test, select the reference with **Ref** (the control by default) and order the groups with ▲ and ▼. Under **Show brackets for:**, tick the pairs to mark on the plot.
4. Set the **Cre⁻ normalization window** with the arrows of **Window ±** (default 4 slices). The value of every cell in the third channel is divided by the mean of the Cre-negative cells of the same image within ±N optical sections. A cell without a Cre-negative cell in its window gets no normalized value. The line below the field reports how many Cre-positive cells have a reference.
5. Select the **Outcome variable:** `Area (um2)` (default), another measured column, or the normalized intensity `Mean <Ch3 name> / Cre-` or `F/F0 <Ch3 name> / Cre-`.
6. Optional: **Slice depth filter** (**Limit to z_rel ≤**) keeps only the cells near the surface of each stack. In **Animal explorer**, **Exclude / Include** removes or restores the selected animal.
7. Click **Run statistical tests**. Run the tests again after every change of outcome, window, filter or conditions, because the brackets and the export show the last run.
8. Click **View full results** to read the tables, **Export stats xlsx** to save them and **Export figure (300 dpi)** to save the plot.

The plot shows one point per cell and a line at the median of each condition. Click a point to open the **Cell Info** window; its button **Open in soma detector** shows the cell in the Soma Detector.

**Statistics.** The test of record is a linear mixed-effects model of the per-cell outcome, with the condition as fixed effect and a random intercept for each animal, fitted by maximum likelihood (`mixed_stats.py`, which needs only NumPy and SciPy). The standard errors are cluster-robust on animal (sandwich estimator with the factor G/(G − 1) for G animals). Each pairwise contrast is tested with z = estimate / standard error. Its Scheffé-adjusted p-value is P[χ²(k − 1) ≥ z²] for k conditions, as reported by Stata's `pwcompare, mcompare(scheffe)`. The brackets show this p-value (`*` < 0.05, `**` < 0.01, `***` < 0.001, `****` < 0.0001). Welch tests on per-animal means and on cells and a Mann–Whitney test, all Bonferroni-adjusted, are reported as descriptive secondary tests.

**Export.** The statistics workbook has four sheets:

| Sheet | Content |
|---|---|
| `Pairwise` | One row per pair of conditions: numbers of animals and cells, `Mixed model contrast (2 − 1)`, `Mixed model robust SE`, `Mixed model z`, `p_mixed_Scheffe`, the secondary p-values and the significance label |
| `Model Info` | Outcome, reference, numbers of cells and animals, variance components and log-likelihood |
| `Condition Summary` | Animals, cells, median, mean and SD of every condition |
| `Individual Cells` | Outcome value, `animalid` and `conditionid` of every cell |

## 7. Reproducing the results on the test data

The folder `test_data/` holds the image set of Figure 1C(ii) of Prina, Goyette et al. (*Brain*, 2026): total-AKT staining of neurons that overexpress AKT1 (three mice) or AKT3 (four mice), one stack per mouse.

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
| | Channel names | `GFP-AKT1-Cre` or `GFP-AKT3-Cre`, `mCherry`, `tAkt` |
| | Genotype | `C57BL/6` |
| | **Selectivity** | 0.30 |
| | **Min contrast Ch1**, **Min contrast Ch2** | 3.0, 3.0 |
| | **Outline breadth µm**, **Outline smoothing µm** | 0, 1.8 |
| | **Min z-slices per soma** | 2 |
| | **Min area µm²**, **Max area µm²** | 25, 600 |
| | **Exclude surface-cut somas** | on |
| | **Representative plane of each soma** | `highest mean intensity` |
| | **⟳ Cell probability threshold**, **⟳ Cell diameter px** | 0, 0 |
| Soma Detector, export | **clip %** | 0.05 |
| Cre Classifier | **Cre metric:**, cutoff | `F/F0 (mean / background)`, 1.65 |
| | **Counter metric:**, cutoff | `F/F0 (mean / background)`, 2.10 |
| | **Bleed-through slope:** | 0.010 |
| | Manual overrides | none |
| Group Analysis | **Window ±** | 6 |
| | **Outcome variable:** | `Mean tAkt / Cre-` |
| | Reference condition | `Cre-` |
| | **Slice depth filter**, excluded animals | off, none |

The detection values are the current defaults except for the representative plane, whose default is now the size-adaptive rule. The archives hold 587 outlines, of which the investigator rejected 52; none was force-detected or edited.

### 7.2 Walkthrough

1. Start the suite with `suite\Soma_Detector_3.0.bat`.
2. In the Soma Detector, leave **clip %** at 0.05. Click **Batch process directory (saved ROI sets)**, select `test_data\Fig 1C ii`, check that seven files are listed with ✓ and click **Proceed**.
3. After the message `Batch complete: 7/7 files processed.`, find `Fig1Cii_soma_measurements.xlsx`, `Fig1Cii_intensity_scaled_soma_measurements.xlsx` and `Fig1Cii_refiner_training_data.csv` in `Fig 1C ii\`. In both workbooks the sheet `Cells` has 535 rows for 424 somata and the sheet `Backgrounds` has 225 rows. The measurements equal those in `expected_output\`. Two differences are expected, because the expected workbooks were exported image by image: their Ch1 columns are headed `GFP-AKT3-Cre` instead of `GFP-AKT1-Cre / GFP-AKT3-Cre`, and their `Soma #` values are not consecutive.
4. In the Cre Classifier, click **Open soma_measurements.xlsx** and select the new `Fig1Cii_intensity_scaled_soma_measurements.xlsx`. The status line reads `Loaded 424 unique somas.`
5. Set **Cre metric:** and **Counter metric:** to `F/F0 (mean / background)`. Then set the Cre cutoff to 1.65, the counter cutoff to 2.10 and **Bleed-through slope:** to 0.010 with the spin-box arrows. The counts read `Cre+: 36   Cre-: 225   Both: 163   Unclassified: 0`.
6. Click **Export classified workbook**. The file `classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` (424 cells) is written to `Fig 1C ii\`. Its sheet `Classification settings` lists the settings of step 5.
7. In Group Analysis, click **Open file(s)** and select the classified workbook. The conditions are `Cre-` (reference), `C57BL/6 GFP-AKT1-Cre+` and `C57BL/6 GFP-AKT3-Cre+`.
8. Click the upper arrow of **Window ±** twice to set 6. The line below reads `Normalization: 199 of 199 kept Cre⁺ cells have a Cre⁻ reference within ±6 slices (100%)`.
9. Select `Mean tAkt / Cre-` as **Outcome variable:** and click **Run statistical tests**.
10. Click **View full results**, then **Export stats xlsx**, and save the workbook.

Steps 4 and 7 can also start from the workbooks in `expected_output\`. The slope of 0.010 is then loaded from the `.overrides.json` file beside the workbook.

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

These values are in the sheets `Condition Summary` and `Pairwise`. With the default window of ±4 slices, only 197 of the 199 Cre-positive cells have a reference and the estimates differ. The expected workbook `tAkt Intensity soma_size classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` combines two exports: the four sheets for `Mean tAkt / Cre-` carry the suffix `(tAkt)` and those for `Area (um2)` the suffix `(soma size)`. Its sheet `Export settings` was added by the authors. To reproduce the second set, select `Area (um2)` and run the tests again; none of its contrasts is significant (Scheffé p = 0.054, 0.64 and 0.20).

To view curated outlines, click **Open image**, select a stack, click **Cancel** in the File-info dialog, then click **Load ROI Set** and select its archive. The stack `CC126927_082522_4_C57_pRubiGAKT1_RedRubi_tAKT_01.lsm`, for example, has 109 outlines, of which 7 are rejected. To try detection and curation, copy a stack to another folder first, because **Export measurements** overwrites the archive beside the image. A new detection offers uncurated candidates, which are not identical to the archived outlines.

## 8. File formats

**ROI archive (`<image name>_ROIs.npz`).** A compressed NumPy archive with one entry per outline, accepted or rejected:

| Key | Content |
|---|---|
| `czi_fname`, `px_um`, `stack_shape` | Image file name, pixel size in µm, shape of the stack (channels, planes, rows, columns) |
| `ch_idx` | Detection channel of the outline (0 = Ch1, 1 = Ch2) |
| `z`, `z_min`, `z_max` | Measurement plane and Z-extent of the soma (planes counted from 0) |
| `cy`, `cx`, `area_um2` | Centroid in pixels and area in µm² |
| `cell_mean`, `peak_intensity` | Mean and maximum intensity in the detection channel |
| `mask_0`, `mask_1`, … | Outline of each soma as a Boolean image of its measurement plane |
| `rejected` | True for outlines rejected during curation |
| `source` | `auto` (detected) or `manual` (force-detected or imported) |
| `meta_json` | Channel names, genotype, animal ID and, under `engine_params`, the model and the detection settings |

**Measurement workbooks.** The sheet `Cells` has group titles in row 1, column names in row 2 and one row per accepted outline: `File`, `AnimalID`, `Genotype`, `Channel detected`, `Source channel`, `Soma #`, `Area (um2)`, `Slice` (counted from 1), `Centroid X (µm)`, `Centroid Y (µm)` and, for every channel, `Mean`, `BG`, `F/F0` and `Range` followed by the channel name. A soma detected in both channels has one row per channel with the same `Soma #`. `BG` is the background of the plane: the median of the pixels outside all accepted outlines, without the pixels at or below 1% of the maximum gray value. `F/F0` is `Mean` divided by `BG`, and `Range` is the difference between the 99th and 1st percentiles of the raw plane. The sheet `Backgrounds` lists `BG` for every plane of every image.

**Classified workbook.** The sheet `Cells` has one row per classified soma. It adds the columns `Classification`, `Group`, `Cre channel` and `Override` and omits `Channel detected` and `Source channel`. The sheet `Classification settings` records the source workbook, the channels, metrics, cutoffs and slope, the number of overrides and the numbers of exported and excluded cells.

**Fiji ROI sets.** `python suite\convert_roi_zip_to_npz.py <folder>` converts ImageJ/Fiji ROI sets named `<image name>_ROI.zip`, stored beside their stacks, into ROI archives. The outlines are assigned to Ch1, and existing archives are not overwritten.

## 9. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| The window title reads `model: cpsam_v2 (base)` | The file `suite\models\cpsam_luikart_v2` is missing. The program then uses the published Cellpose-SAM weights without a warning, the default **Outline breadth µm** becomes −0.5, and the archives record `cpsam_v2 (base)`. Put the file in place (section 3.1) and restart. |
| **Detect somas (Cellpose-SAM)** is disabled, or the message `Cellpose unavailable` appears | PyTorch or Cellpose cannot be imported by the Python that started the program. Start the program with `Soma_Detector_3.0.bat` and check that `python312\` or `.venv-cellpose\` exists next to it. Loading ROI sets, export and batch processing work without the engine. |
| The line below the detect button reads `GPU: CPU only — slow` | PyTorch found no usable NVIDIA GPU. Detection runs on the CPU. Update the NVIDIA driver and restart the PC. |
| A `Detection error` message appears | The message shows the error of the engine. If it reports that GPU memory is exhausted, close other programs that use the GPU and detect again. |
| The **Selectivity** slider is labeled `(no ranking model installed — inactive)` | `suite\models\soma_pick_model.joblib` is missing. Candidates are then selected by contrast and Z-extent only. |
| A `Check pixel size` warning appears | The pixel size in the metadata is outside 0.1 to 1.2 µm. Areas would be wrong by the square of the error. |
| Batch processing reports `No NPZ files`, or marks a file with ✗ | The folder holds no `*_ROIs.npz`, or an archive has no `.czi` or `.lsm` with the same name in that folder. |
| An export fails, or batch processing reports `Cannot set aside the previous output` | The workbook is open in Excel. Close it and repeat. |
| A double-click on a point does not show the cell | Only one Soma Detector can receive the request (port 5099 on `127.0.0.1`). Close additional detector windows. |
| Nothing happens when you double-click a launcher | Run the `.bat` file from a Command Prompt to see the error. Without a console, the detector writes its messages to `soma_detector_3.0.log` in the `%TEMP%` folder. |

## 10. Legacy detector and validation scripts

The folder `legacy/` holds the classical detector that preceded the Cellpose-SAM engine. Version 2.1 (`soma_area_and_intensity_gui_2.1.py`) is its last version and the one to use on a computer without a GPU: it thresholds each optical section, splits touching cells with a watershed and runs on the CPU. It writes the same workbooks and ROI archives as version 3.0, so the Cre Classifier and Group Analysis work with its output. `legacy\Soma_Detector_2.1.bat` starts it together with the current Group Analysis and Cre Classifier. Versions 1.0, 1.1 and 2.0 are kept beside it as a record.

The folder `validation/` holds the scripts, with their input data, that reproduce the paper's comparisons with the hand-traced measurements.
