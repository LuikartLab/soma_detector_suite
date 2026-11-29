# Test dataset

Seven confocal stacks from seven C57BL/6 mice, the image set of Figure 1C(ii) of Prina, Goyette et al.,
*Brain* 2026 (Fig 9 of the methods paper). GFP marks neurons that overexpress AKT1 (three mice, retrovirus
GFP-AKT1-Cre) or AKT3 (four mice, GFP-AKT3-Cre), mCherry marks control neurons of the same section, and the
far-red channel is total-AKT immunostaining. Zeiss LSM files, three channels, 512 × 512 pixels at 0.62 µm per
pixel, 17 to 51 optical sections.

The set is small enough to run in a few minutes and exercises all three programs: detection and curation,
Cre classification, and group analysis with the mixed-effects model.

| folder | contents |
|---|---|
| `Fig 1C ii/` | the seven `.lsm` stacks, each with its curated ROI archive (`*_ROIs.npz`) as saved by the Soma Detector |
| `expected_output/` | the workbooks the authors obtained from these archives (see below) |
| `hand_traced_ROIs/` | the Fiji ROI sets traced by hand for three of the stacks, and the manual quantification workbook of the published study |

## Parameter settings used for the expected output

**Soma Detector** (recorded in every archive under `meta_json`): fine-tuned weights `cpsam_luikart_v2`;
selectivity 0.3; contrast threshold 3.0 for both detection channels; outline breadth 0 µm; cell-probability
threshold 0; no diameter rescaling; tracks of at least 2 optical sections; opening 1.8 µm; area 25–600 µm².
These are the program defaults. Channel assignment in the file-information dialog: channel 1 `GFP-AKT1-Cre` or
`GFP-AKT3-Cre` (as in the file name), channel 2 `mCherry`, channel 3 `tAkt`; genotype `C57BL/6`. No cell in
these archives was force-detected or drawn by hand; outlines the investigator rejected are stored as rejected.

**Cre Classifier** (sheet `Classification settings` of the classified workbook): metric F/F0 (mean / background)
for both channels; Cre cutoff ≥ 1.65; counter-channel (mCherry) cutoff ≥ 2.1; bleed-through slope 0.01;
no manual overrides. 424 cells exported.

**Group Analysis**: outcome `Mean tAkt / Cre-`; Cre⁻ normalization window ±6 optical sections; reference
condition `Cre-`.

## Expected result

| condition | animals | cells | mean normalized total AKT |
|---|---|---|---|
| Cre- (control neurons) | 7 | 225 | 1.00 |
| C57BL/6 GFP-AKT1-Cre+ | 3 | 130 | 2.10 |
| C57BL/6 GFP-AKT3-Cre+ | 4 | 69 | 1.38 |

Mixed-effects model (random intercept per animal, cluster-robust standard errors, Scheffé-adjusted contrasts):

| contrast | estimate | Scheffé p |
|---|---|---|
| GFP-AKT1-Cre+ vs Cre- | +1.068 | 0.0003 |
| GFP-AKT3-Cre+ vs Cre- | +0.373 | < 0.0001 |
| GFP-AKT3-Cre+ vs GFP-AKT1-Cre+ | −0.695 | 0.033 |

These are the values of the row "Fig 9" in Table 3 of the methods paper.

## Files in `expected_output/`

| file | written by | contents |
|---|---|---|
| `Fig1Cii_soma_measurements.xlsx` | Soma Detector, batch export | one row per accepted outline: area, mean intensity of every channel, position |
| `Fig1Cii_intensity_scaled_soma_measurements.xlsx` | Soma Detector, batch export | the same after per-plane intensity scaling; the input of the Cre Classifier |
| `classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` | Cre Classifier | one row per soma with its class, and the settings sheet |
| `tAkt Intensity soma_size classified_Fig1Cii_intensity_scaled_soma_measurements.xlsx` | Group Analysis, "Save statistics" | pairwise contrasts, model information, condition summary and the individual cells for total AKT and for soma size. The sheet `Export settings` was added by the authors to record the window and the conditions. |

## How to use it

The step-by-step walkthrough is in [`../docs/USER_GUIDE.md`](../docs/USER_GUIDE.md), section "Reproducing the
results on the test data". In short:

1. Open a stack of `Fig 1C ii/` in the Soma Detector. Its archive is loaded with the image, so the curated
   outlines appear at once. To run detection from scratch, copy the stack to an empty folder and open it there.
2. Batch-process the folder to obtain the two measurement workbooks.
3. Classify the intensity-scaled workbook in the Cre Classifier with the settings above.
4. Open the classified workbook in Group Analysis, set the normalization window to ±6 sections and compare the
   statistics with the table above.

Steps 3 and 4 can also be started directly from the workbooks in `expected_output/`.

## Source

The images, ROI archives and workbooks in this folder are data of the published study; please cite Prina,
Goyette et al., *Brain* 2026 (doi:10.1093/brain/awag098) when using them.
