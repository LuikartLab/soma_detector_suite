# Legacy: the classical detector (versions 1.0 to 2.1)

These are the versions that preceded the Cellpose-SAM engine; the methods paper calls them "the classical
detector". They threshold each optical section and split touching cells with a watershed, need no GPU, and are
kept here as the record of how the suite developed.

| file | version | what it added |
|---|---|---|
| `soma_area_and_intensity_gui_1.0.py` | 1.0 | first interface: detection with sensitivity, outline-breadth and shape-filter controls, click to reject an outline, export of area and intensity |
| `soma_area_and_intensity_gui_1.1.py` | 1.1 | saving and reloading of a curated ROI set (`*_ROIs.npz`) |
| `soma_area_and_intensity_gui_2.0.py` | 2.0 | detection improved from curated detections (distance-transform fallback, per-section adaptive threshold), force-detect mode, Zeiss `.lsm` files |
| `soma_area_and_intensity_gui_2.1.py` | 2.1, with the additions the methods paper describes as version 2.2 | per-plane intensity scaling with a second, intensity-scaled export, co-detection across channels, batch processing, channel assignment from the image metadata, genotype and animal identifier stored in the ROI archive |

`soma_area_and_intensity_gui_2.1.py` is the last version of the classical detector and the one to use on a
computer without a GPU. It writes the same workbooks and ROI archives as v3.0, so the companion tools in
`../suite` work with its output. `Soma_Detector_2.1.bat` starts it together with the current Group Analysis and
Cre classifier from `../suite`; it runs from wherever this folder is placed and uses the same Python search
order as the v3.0 launcher (`python312\` or `.venv-cellpose\` inside `../suite`, else `pythonw` on PATH).
`cell_jump_ipc.py` is a copy of the suite's module, which the 2.1 program imports.

Versions 1.0, 1.1 and 2.0 are single files that are started with `python <file>` and have no launcher.
