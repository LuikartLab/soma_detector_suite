# Model files

| file | what | where to get it |
|---|---|---|
| `soma_pick_model.joblib` (0.3 MB, included) | the human-pick ranking model (scikit-learn HistGradientBoosting; 47,097 tracks from 76 curated stacks) | this folder |
| `cellpose/cpsam_v2` (1.2 GB) | the published Cellpose-SAM weights | Cellpose downloads them on first use into `~/.cellpose/models/`; the portable bundle ships a copy in `models/cellpose/` and `cellpose_engine.py` points Cellpose there when that folder exists |
| `cpsam_luikart_v2` (1.2 GB) | Cellpose-SAM fine-tuned on the laboratory's hand-traced somata (2026-09-23; see the paper) — the default model of v3.0 | download it from the [v3.0 release](https://github.com/LuikartLab/soma_detector_suite/releases/download/v3.0/cpsam_luikart_v2) and place it in this folder (SHA-256 `d5a95454cd39d6ff5fc712ce9cf1101aa32e342d77113a8291da5f2611ec8767`). Without it the engine falls back to `cpsam_v2` and the window title says so (and the outline-breadth default returns to −0.5 µm) |

`cellpose_engine.py` selects the weights with the `CUSTOM_MODEL` constant near its top.

## Terms of the model files

* `soma_pick_model.joblib` was trained by the authors on their own curated data and is covered by the MIT
  license of this repository.
* `cpsam_luikart_v2` is a fine-tuned copy of the Cellpose-SAM weights (`cpsam_v2`; Pachitariu, Rariden &
  Stringer 2025). The Cellpose repository states that all Cellpose models are trained on data licensed
  CC-BY-NC. The fine-tuned weights are therefore provided under the Creative Commons
  Attribution-NonCommercial 4.0 license (CC BY-NC 4.0), not under the MIT license of the code. Please cite
  Cellpose-SAM and the methods paper when using them.
