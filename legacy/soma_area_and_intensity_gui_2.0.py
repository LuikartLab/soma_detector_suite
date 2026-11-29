"""
soma_area_and_intensity_gui_2.0.py
------------------------------------
Detection improvements over v1.1 / refiner (evidence-based from 265-row
training dataset):

  1. Distance-transform peak fallback  — when peak_local_max finds 0 peaks
     inside a valid region, use the distance-transform maximum instead of
     silently dropping the cell.  Training data showed 27/28 missed cells
     had hp_val > threshold, so the problem was downstream peak detection.

  2. Per-slice adaptive sigma  — pre-compute hp_mad for every slice before
     detection; reduce sigma by 0.5 (floor SENSITIVITY_MIN) for slices whose
     hp_mad > 2× the file-median hp_mad to compensate for locally noisy frames.

Refiner feature (carry-over from refiner.py):
  - Force-detect mode, manual soma tracking, full diagnostic CSV export.
"""

import sys, os, warnings, threading
import numpy as np
import czifile
import tifffile
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import matplotlib
matplotlib.use('TkAgg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Polygon as MplPolygon
from skimage import filters, measure, morphology
from skimage.segmentation import watershed
from skimage.feature import peak_local_max
from skimage.draw import polygon as sk_polygon
from scipy import ndimage
import xml.etree.ElementTree as ET
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
import csv

warnings.filterwarnings('ignore')

# ── Constants ──────────────────────────────────────────────────────────────────
PIXEL_SIZE_UM_DEFAULT   = 0.4457
MIN_AREA_UM2            = 60
MAX_AREA_UM2            = 400
MIN_SOLIDITY            = 0.75
MAX_ECCENTRICITY        = 0.93
MIN_COMPACTNESS         = 0.40
MIN_MINOR_AXIS_UM       = 7.0
MIN_INSCRIBED_RADIUS_UM = 3.5
BG_SIGMA_PX             = 15.0
SMOOTH_SIGMA_PX         = 1.0
WS_MIN_DIST_PX          = 7
NMS_XY_RADIUS           = 25
NMS_Z_RADIUS            = 15

SENSITIVITY_MIN, SENSITIVITY_MAX = 0.5, 6.0
BREADTH_MIN,     BREADTH_MAX     = -2.0, 4.0

MANUAL_COLOUR = '#00E5FF'


# ── Detection helpers ──────────────────────────────────────────────────────────

def get_pixel_size(meta_xml):
    try:
        meta = ET.fromstring(meta_xml)
        for elem in meta.iter():
            if elem.get('Id') == 'X':
                val = float(elem.findtext('Value', '0'))
                if val > 0:
                    return val * 1e6
    except Exception:
        pass
    return PIXEL_SIZE_UM_DEFAULT


def load_lsm(path):
    """
    Read a Zeiss LSM file and return (stack, px_um).
    stack shape: (n_ch, nz, ny, nx)  — same convention as czifile output.
    """
    with tifffile.TiffFile(path) as tif:
        data = tif.asarray()   # typically (Z, C, Y, X) for LSM

        px_um = PIXEL_SIZE_UM_DEFAULT
        lsm = tif.lsm_metadata
        if lsm:
            vx = lsm.get('VoxelSizeX', 0)
            if vx and float(vx) > 0:
                px_um = float(vx) * 1e6

        axes = tif.series[0].axes.upper() if tif.series else ''

    # Remove time axis if present (take first time point)
    if 'T' in axes:
        t_idx = axes.index('T')
        data  = data.take(0, axis=t_idx)
        axes  = axes.replace('T', '')

    # Normalise to (C, Z, Y, X)
    if axes == 'CZYX':
        pass
    elif axes == 'ZCYX':
        data = data.transpose(1, 0, 2, 3)
    elif axes == 'ZYX':
        data = data[np.newaxis]           # single channel → (1, Z, Y, X)
    elif axes == 'CYX':
        data = data[:, np.newaxis]        # single slice   → (C, 1, Y, X)
    elif axes == 'YX':
        data = data[np.newaxis, np.newaxis]
    else:
        # Generic fallback: try to put C before Z based on index
        if data.ndim == 4:
            # Assume ZCYX (most common LSM layout)
            data = data.transpose(1, 0, 2, 3)
        elif data.ndim == 3:
            data = data[np.newaxis]

    return data, px_um


def detect_slice(img, px_um, sigma_mult, mask_expand_um, shape_params):
    ny, nx = img.shape
    img_f  = img.astype(np.float32)
    if img_f.max() < 1:
        return []

    smoothed = ndimage.gaussian_filter(img_f, sigma=SMOOTH_SIGMA_PX)
    bg       = ndimage.gaussian_filter(smoothed, sigma=BG_SIGMA_PX)
    hp       = smoothed - bg
    hp      -= hp.min()
    if hp.max() < 1e-6:
        return []

    hp_med = float(np.median(hp))
    hp_mad = float(np.median(np.abs(hp - hp_med)))
    if hp_mad < 1e-6:
        hp_mad = max(float(hp.std()) / 1.4826, 1e-6)
    thr = hp_med + sigma_mult * hp_mad * 1.4826
    bw  = hp > thr

    min_area_px = max(1, int(round(shape_params['min_area_um2'] / px_um ** 2)))
    max_area_px = max(1, int(round(shape_params['max_area_um2'] / px_um ** 2)))

    bw = ndimage.binary_fill_holes(bw)
    bw = morphology.remove_small_objects(bw, min_size=min_area_px)
    if not bw.any():
        return []

    if mask_expand_um > 0:
        expand_px = max(1, int(round(mask_expand_um / px_um)))
        bw_expand = morphology.binary_dilation(bw, morphology.disk(expand_px))
        bw_expand = ndimage.binary_fill_holes(bw_expand)
    elif mask_expand_um < 0:
        erode_px  = max(1, int(round(abs(mask_expand_um) / px_um)))
        bw_expand = morphology.binary_erosion(bw, morphology.disk(erode_px))
        if not bw_expand.any():
            bw_expand = bw.copy()
    else:
        bw_expand = bw.copy()

    dist        = ndimage.distance_transform_edt(bw)
    peak_coords = peak_local_max(dist, min_distance=WS_MIN_DIST_PX,
                                 labels=bw, exclude_border=False)
    markers = np.zeros(dist.shape, dtype=np.int32)
    for i, (r, c) in enumerate(peak_coords, start=1):
        markers[r, c] = i
    markers = measure.label(markers > 0)
    labels  = watershed(-dist, markers, mask=bw_expand)

    min_sol   = shape_params['min_solidity']
    max_ecc   = shape_params['max_eccentricity']
    min_comp  = shape_params['min_compactness']
    min_minor = shape_params['min_minor_axis_um']
    min_ins   = shape_params['min_inscribed_radius_um']

    candidates = []

    for rp in measure.regionprops(labels, intensity_image=img_f):
        if rp.area < min_area_px or rp.area > max_area_px:
            continue
        ecc  = float(rp.eccentricity)
        sol  = float(rp.solidity)
        per  = float(rp.perimeter) if rp.perimeter > 0 else 1e-6
        comp = 4.0 * np.pi * rp.area / (per * per)

        if ecc  > max_ecc:  continue
        if sol  < min_sol:  continue
        if comp < min_comp: continue
        if rp.minor_axis_length * px_um < min_minor: continue

        mask2d = labels == rp.label

        rr, cc = np.where(mask2d)
        if rr.min() == 0 or rr.max() == ny - 1 or cc.min() == 0 or cc.max() == nx - 1:
            continue
        if float(np.max(dist[rr, cc])) * px_um < min_ins:
            continue

        min_peak_dist = max(3, int(round(3.0 / px_um)))
        smoothed_roi  = ndimage.gaussian_filter(img_f * mask2d, sigma=2.0)
        peaks         = peak_local_max(smoothed_roi, min_distance=min_peak_dist,
                                       labels=mask2d.astype(np.uint8))
        if len(peaks) == 0:
            # Fallback: distance-transform maximum as the single peak
            dt_peak = np.unravel_index(np.argmax(dist * mask2d), dist.shape)
            peaks   = np.array([dt_peak])

        peak_vals    = smoothed_roi[peaks[:, 0], peaks[:, 1]]
        bright_peaks = peaks[peak_vals >= 0.25 * peak_vals.max()]

        if len(bright_peaks) == 1:
            cy, cx = rp.centroid
            candidates.append({
                'cy': cy, 'cx': cx,
                'area_um2':       rp.area * px_um ** 2,
                'cell_mean':      float(rp.mean_intensity),
                'peak_intensity': float(img_f[mask2d].max()),
                'mask2d':         mask2d,
            })
        else:
            peak_markers = np.zeros(img_f.shape, dtype=np.int32)
            for k, (pr, pc) in enumerate(bright_peaks, start=1):
                peak_markers[pr, pc] = k
            peak_markers = measure.label(peak_markers > 0)
            sub_dist   = ndimage.distance_transform_edt(mask2d)
            sub_labels = watershed(-sub_dist, peak_markers, mask=mask2d)
            for sub_rp in measure.regionprops(sub_labels, intensity_image=img_f):
                if sub_rp.area < min_area_px or sub_rp.area > max_area_px:
                    continue
                if sub_rp.minor_axis_length * px_um < min_minor:
                    continue
                sub_mask = sub_labels == sub_rp.label
                rr2, cc2 = np.where(sub_mask)
                if rr2.min() == 0 or rr2.max() == ny - 1 or cc2.min() == 0 or cc2.max() == nx - 1:
                    continue
                if float(np.max(sub_dist[rr2, cc2])) * px_um < min_ins:
                    continue
                cy, cx = sub_rp.centroid
                candidates.append({
                    'cy': cy, 'cx': cx,
                    'area_um2':       sub_rp.area * px_um ** 2,
                    'cell_mean':      float(sub_rp.mean_intensity),
                    'peak_intensity': float(img_f[sub_mask].max()),
                    'mask2d':         sub_mask,
                })

    return candidates


def _region_compactness(mask2d):
    props = measure.regionprops(mask2d.astype(np.uint8))
    if not props:
        return 0.0
    per = props[0].perimeter if props[0].perimeter > 0 else 1e-6
    return 4.0 * np.pi * props[0].area / (per * per)


def deduplicate_3d(candidates_by_z, min_best_compactness=0.0):
    flat = []
    for z, cands in candidates_by_z.items():
        for c in cands:
            flat.append({**c, 'z': z})

    n = len(flat)
    if n == 0:
        return []

    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if abs(flat[i]['z'] - flat[j]['z']) > NMS_Z_RADIUS:
                continue
            dxy = np.hypot(flat[i]['cy'] - flat[j]['cy'],
                           flat[i]['cx'] - flat[j]['cx'])
            if dxy < NMS_XY_RADIUS:
                adj[i].append(j)
                adj[j].append(i)

    visited = [False] * n
    output  = []
    for start in range(n):
        if visited[start]:
            continue
        group  = []
        queue  = [start]
        visited[start] = True
        while queue:
            node = queue.pop()
            group.append(flat[node])
            for nb in adj[node]:
                if not visited[nb]:
                    visited[nb] = True
                    queue.append(nb)

        best = max(group, key=lambda d: d['peak_intensity'])
        if min_best_compactness > 0:
            if _region_compactness(best['mask2d']) < min_best_compactness:
                continue
        best['z_min'] = min(d['z'] for d in group)
        best['z_max'] = max(d['z'] for d in group)
        output.append(best)

    return output


def _default_shape_params():
    return {
        'min_area_um2':            MIN_AREA_UM2,
        'max_area_um2':            MAX_AREA_UM2,
        'min_solidity':            MIN_SOLIDITY,
        'max_eccentricity':        MAX_ECCENTRICITY,
        'min_compactness':         MIN_COMPACTNESS,
        'min_minor_axis_um':       MIN_MINOR_AXIS_UM,
        'min_inscribed_radius_um': MIN_INSCRIBED_RADIUS_UM,
    }


def _compute_slice_hp_mad(stack, ch_idx, z):
    """Return the hp_mad scalar for a single slice."""
    img      = stack[ch_idx, z].astype(np.float32)
    smoothed = ndimage.gaussian_filter(img, sigma=SMOOTH_SIGMA_PX)
    bg       = ndimage.gaussian_filter(smoothed, sigma=BG_SIGMA_PX)
    hp       = smoothed - bg
    hp      -= hp.min()
    hp_med   = float(np.median(hp))
    hp_mad   = float(np.median(np.abs(hp - hp_med)))
    if hp_mad < 1e-6:
        hp_mad = max(float(hp.std()) / 1.4826, 1e-6)
    return hp_mad


def run_detection_channel(stack, ch_idx, px_um, sigma_mult, mask_expand_um,
                          roi_mask=None, shape_params=None):
    if shape_params is None:
        shape_params = _default_shape_params()
    nz = stack.shape[1]

    # Pre-pass: hp_mad per slice for adaptive sigma (improvement 3)
    interior_zs = list(range(1, nz - 1))
    hp_mads     = [_compute_slice_hp_mad(stack, ch_idx, z) for z in interior_zs]
    file_med_mad = float(np.median(hp_mads)) if hp_mads else 1.0

    cands_by_z = {}
    for i, z in enumerate(interior_zs):
        img = stack[ch_idx, z]
        if roi_mask is not None:
            img = img.copy()
            img[~roi_mask] = 0

        # Noisy slice: lower threshold so detection is easier, not harder
        effective_sigma = sigma_mult
        if hp_mads[i] > 2.0 * file_med_mad:
            effective_sigma = max(SENSITIVITY_MIN, sigma_mult - 0.5)

        c = detect_slice(img, px_um, effective_sigma, mask_expand_um, shape_params)
        if c:
            cands_by_z[z] = c
    return deduplicate_3d(cands_by_z, shape_params['min_compactness'])


def run_detection_full(stack, px_um, params_by_ch, roi_mask=None, shape_params=None):
    if shape_params is None:
        shape_params = _default_shape_params()
    soma_by_ch = {}
    for ch_idx, (sigma_mult, mask_expand_um) in params_by_ch.items():
        soma_by_ch[ch_idx] = run_detection_channel(
            stack, ch_idx, px_um, sigma_mult, mask_expand_um,
            roi_mask, shape_params)
    return soma_by_ch


# ── Diagnostics helpers ────────────────────────────────────────────────────────

def compute_soma_diagnostics(soma, stack, px_um, sigma_mult, ch_idx):
    mask2d = soma['mask2d']
    z      = soma['z']
    nz     = stack.shape[1]
    img    = stack[ch_idx, z].astype(np.float32)

    props = measure.regionprops(mask2d.astype(np.uint8), intensity_image=img)
    if not props:
        return {}
    rp  = props[0]
    per = float(rp.perimeter) if rp.perimeter > 0 else 1e-6
    comp = 4.0 * np.pi * rp.area / (per * per)
    dist = ndimage.distance_transform_edt(mask2d)

    smoothed = ndimage.gaussian_filter(img, sigma=SMOOTH_SIGMA_PX)
    bg_img   = ndimage.gaussian_filter(smoothed, sigma=BG_SIGMA_PX)
    hp       = smoothed - bg_img
    hp      -= hp.min()
    hp_med   = float(np.median(hp))
    hp_mad   = float(np.median(np.abs(hp - hp_med)))
    if hp_mad < 1e-6:
        hp_mad = max(float(hp.std()) / 1.4826, 1e-6)
    thr = hp_med + sigma_mult * hp_mad * 1.4826

    cy_i = int(round(np.clip(soma['cy'], 0, img.shape[0] - 1)))
    cx_i = int(round(np.clip(soma['cx'], 0, img.shape[1] - 1)))
    hp_val = float(hp[cy_i, cx_i])

    bg_at_soma = float(bg_img[cy_i, cx_i])
    snr_raw    = round(float(img[mask2d].max()) / bg_at_soma, 3) \
                 if bg_at_soma > 0 else 0.0
    z_rel = round(z / max(nz - 1, 1), 3)

    return {
        'compactness':      round(comp, 4),
        'solidity':         round(float(rp.solidity), 4),
        'eccentricity':     round(float(rp.eccentricity), 4),
        'minor_axis_um':    round(float(rp.minor_axis_length) * px_um, 3),
        'major_axis_um':    round(float(rp.major_axis_length) * px_um, 3),
        'inscribed_r_um':   round(float(dist.max()) * px_um, 3),
        'peak_intensity':   round(float(img[mask2d].max()), 2),
        'mean_intensity':   round(float(rp.mean_intensity), 2),
        'bg_at_soma':       round(bg_at_soma, 2),
        'snr_raw':          snr_raw,
        'hp_mad':           round(hp_mad, 4),
        'hp_threshold':     round(thr, 4),
        'hp_val_at_center': round(hp_val, 4),
        'sigma_to_detect':  round(hp_val / (hp_mad * 1.4826) - hp_med / (hp_mad * 1.4826)
                                  if hp_mad > 0 else 0.0, 3),
        'z_rel':            z_rel,
    }


# ── Standard Excel export ──────────────────────────────────────────────────────

def measure_and_export(stack, px_um, czi_fname, soma_by_ch, rejected_ids,
                       ch_names, out_path):
    n_ch, nz, ny, nx = stack.shape

    combined_mask = np.zeros((nz, ny, nx), bool)
    all_cells     = []
    soma_n        = 1

    for ch_idx, soma_list in soma_by_ch.items():
        for si, s in enumerate(soma_list):
            if (ch_idx, si) in rejected_ids:
                continue
            z, mask = s['z'], s['mask2d']
            combined_mask[z] |= mask
            row = {
                'file':        czi_fname,
                'ch_detected': ch_names[ch_idx],
                'soma_id':     soma_n,
                'area_um2':    round(s['area_um2'], 3),
                'slice':       z + 1,
            }
            for ch in range(n_ch):
                row['mean_ch{}'.format(ch + 1)] = round(
                    float(stack[ch, z][mask].mean()), 3)
            all_cells.append(row)
            soma_n += 1

    all_bgs = []
    for z in range(nz):
        not_soma = ~combined_mask[z]
        if not_soma.sum() < 500:
            continue
        row = {'file': czi_fname, 'slice': z + 1}
        for ch in range(n_ch):
            row['bg_ch{}'.format(ch + 1)] = round(
                float(stack[ch, z][not_soma].mean()), 3)
        all_bgs.append(row)

    hdr   = Font(name='Arial', bold=True, color='FFFFFF', size=11)
    sub   = Font(name='Arial', bold=True, size=10)
    dat   = Font(name='Arial', size=10)
    fills = {
        'meta': PatternFill('solid', start_color='4A4A4A'),
        'ch1':  PatternFill('solid', start_color='1F7D1F'),
        'ch2':  PatternFill('solid', start_color='B22222'),
        'ch3':  PatternFill('solid', start_color='1A5276'),
        'sub':  PatternFill('solid', start_color='D9D9D9'),
    }
    ctr  = Alignment(horizontal='center', vertical='center', wrap_text=True)
    thin = Side(style='thin',   color='AAAAAA')
    med  = Side(style='medium', color='555555')
    brd  = Border(left=thin, right=thin, top=thin, bottom=thin)
    brdR = Border(left=thin, right=med,  top=thin, bottom=thin)

    appending = os.path.isfile(out_path)
    if appending:
        wb  = openpyxl.load_workbook(out_path)
        ws  = wb['Cells']
        ws2 = wb['Backgrounds']
        # Remove any existing rows for this file so re-export replaces rather
        # than duplicates them.  Iterate in reverse to keep row indices stable.
        for sheet, hdr_rows in [(ws, 2), (ws2, 1)]:
            to_delete = [r for r in sheet.iter_rows(min_row=hdr_rows + 1)
                         if r[0].value == czi_fname]
            for row in reversed(to_delete):
                sheet.delete_rows(row[0].row)
        data_start = ws.max_row + 1
        bg_start   = ws2.max_row + 1
    else:
        wb  = openpyxl.Workbook()
        ws  = wb.active;  ws.title = 'Cells'
        ws2 = wb.create_sheet('Backgrounds')
        data_start = 3
        bg_start   = 2

        ws.merge_cells('A1:E1'); ws['A1'].value = 'Cell Info'
        ws['A1'].font = hdr; ws['A1'].fill = fills['meta']
        ws['A1'].alignment = ctr
        ch_spans = [('F1:H1', 0), ('I1:K1', 1), ('L1:N1', 2)]
        ch_fkeys = ['ch1', 'ch2', 'ch3']
        for span, ci in ch_spans:
            ws.merge_cells(span)
            c = ws[span.split(':')[0]]
            c.value = 'Ch{} - {}'.format(ci + 1, ch_names[ci])
            c.font = hdr; c.fill = fills[ch_fkeys[ci]]; c.alignment = ctr

        col_hdrs = ['File', 'Channel detected', 'Soma #', 'Area (um2)', 'Slice']
        for n in ch_names:
            col_hdrs += ['Mean {}'.format(n), 'BG {}'.format(n), 'F/F0 {}'.format(n)]
        for ci, lbl in enumerate(col_hdrs, 1):
            c = ws.cell(row=2, column=ci, value=lbl)
            c.font = sub; c.fill = fills['sub']
            c.alignment = ctr; c.border = brd

        for ci, w in enumerate([34, 16, 8, 11, 7, 11, 11, 9, 11, 11, 9, 11, 11, 9], 1):
            ws.column_dimensions[get_column_letter(ci)].width = w
        ws.row_dimensions[1].height = 22
        ws.row_dimensions[2].height = 34
        ws.freeze_panes = 'A3'

        bg_hdrs = ['File', 'Slice'] + ['BG {}'.format(n) for n in ch_names]
        for ci, lbl in enumerate(bg_hdrs, 1):
            c = ws2.cell(row=1, column=ci, value=lbl)
            c.font = sub; c.fill = fills['sub']; c.alignment = ctr
        for ci, w in enumerate([34, 7, 18, 18, 18], 1):
            ws2.column_dimensions[get_column_letter(ci)].width = w
        ws2.freeze_panes = 'A2'

    bg_lut = {(r['file'], r['slice']): r for r in all_bgs}
    for ri, row in enumerate(all_cells, start=data_start):
        bg   = bg_lut.get((row['file'], row['slice']), {})
        vals = [row['file'], row['ch_detected'], row['soma_id'],
                row['area_um2'], row['slice']]
        for ch in range(n_ch):
            m  = row.get('mean_ch{}'.format(ch + 1), '')
            b  = bg.get('bg_ch{}'.format(ch + 1), '')
            ff = m / b if (b and b != 0) else ''
            vals += [m, b, ff]
        for ci, val in enumerate(vals, 1):
            c = ws.cell(row=ri, column=ci, value=val if val != '' else None)
            c.font = dat
            c.alignment = Alignment(horizontal='center', vertical='center')
            c.border = brdR if ci in (5, 8, 11, 14) else brd
            if isinstance(val, float):
                c.number_format = '0.000' if ci not in (8, 11, 14) else '0.00'

    for ri, row in enumerate(all_bgs, start=bg_start):
        ws2.append([row['file'], row['slice']] +
                   [row.get('bg_ch{}'.format(ch + 1), '') for ch in range(n_ch)])

    wb.save(out_path)
    return len(all_cells), len(all_bgs)


# ── Refiner CSV export ─────────────────────────────────────────────────────────

def export_refiner_data(stack, px_um, czi_fname, soma_by_ch, rejected_ids,
                        sens_by_ch, ch_names, out_path):
    n_ch, nz, ny, nx = stack.shape

    bg_by_z = {}
    for z in range(nz):
        row = {}
        for ch in range(n_ch):
            row[ch] = float(stack[ch, z].mean())
        bg_by_z[z] = row

    fieldnames = [
        'file', 'ch_detected', 'soma_id', 'source', 'status', 'slice',
        'area_um2',
        'mean_ch1', 'mean_ch2', 'mean_ch3',
        'bg_ch1',   'bg_ch2',   'bg_ch3',
        'ff0_ch1',  'ff0_ch2',  'ff0_ch3',
        'compactness', 'solidity', 'eccentricity',
        'minor_axis_um', 'major_axis_um', 'inscribed_r_um',
        'peak_intensity', 'mean_intensity', 'bg_at_soma', 'snr_raw',
        'hp_mad', 'hp_threshold', 'hp_val_at_center', 'sigma_to_detect',
        'z_rel',
    ]

    rows   = []
    soma_n = 1
    for ch_idx, soma_list in soma_by_ch.items():
        sigma_mult = sens_by_ch.get(ch_idx, 2.5)
        for si, s in enumerate(soma_list):
            z    = s['z']
            mask = s['mask2d']
            src  = s.get('source', 'auto')
            stat = 'rejected' if (ch_idx, si) in rejected_ids else 'accepted'

            means = [round(float(stack[ch, z][mask].mean()), 3) for ch in range(n_ch)]
            bgs   = [bg_by_z[z][ch] for ch in range(n_ch)]
            ff0s  = [m / b if b > 0 else '' for m, b in zip(means, bgs)]

            diag  = compute_soma_diagnostics(s, stack, px_um, sigma_mult, ch_idx)

            row = {
                'file':        czi_fname,
                'ch_detected': ch_names[ch_idx],
                'soma_id':     soma_n,
                'source':      src,
                'status':      stat,
                'slice':       z + 1,
                'area_um2':    round(s['area_um2'], 3),
            }
            for i in range(n_ch):
                row['mean_ch{}'.format(i + 1)] = means[i]
                row['bg_ch{}'.format(i + 1)]   = round(bgs[i], 3)
                row['ff0_ch{}'.format(i + 1)]  = round(ff0s[i], 4) if ff0s[i] != '' else ''
            row.update(diag)
            rows.append(row)
            soma_n += 1

    append = False
    if os.path.isfile(out_path):
        try:
            with open(out_path, 'r', newline='') as fcheck:
                existing_header = fcheck.readline().strip().split(',')
            append = (existing_header == fieldnames)
        except Exception:
            append = False

    mode = 'a' if append else 'w'
    with open(out_path, mode, newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        if not append:
            writer.writeheader()
        writer.writerows(rows)

    return len(rows)


# ── GUI ────────────────────────────────────────────────────────────────────────

class SomaDetectorGUI:
    def __init__(self, root, czi_path=None):
        self.root = root
        self.root.title('Soma Detector v2.0')
        self.root.protocol('WM_DELETE_WINDOW', self._on_close)

        self.czi_path   = None
        self.stack      = None
        self.px_um      = PIXEL_SIZE_UM_DEFAULT
        self.soma_by_ch = {0: [], 1: []}
        self.rejected   = set()
        self.current_z  = -1
        self.current_ch = 0
        self._detecting = False
        self._patches   = []

        self._drawing_roi = False
        self._roi_verts   = []
        self._roi_polygon = None
        self._roi_mask    = None

        self._edit_mode  = False
        self._edit_key   = None
        self._edit_verts = []
        self._drag_idx   = -1

        self._zoom_xlim = None
        self._zoom_ylim = None

        self._force_detect_mode = False

        self._build_ui()

        if czi_path and os.path.isfile(czi_path):
            self._load_file(czi_path)

    # ── UI ────────────────────────────────────────────────────────────────────

    def _build_ui(self):
        root = self.root

        top = tk.Frame(root, pady=4)
        top.pack(side=tk.TOP, fill=tk.X, padx=8)
        tk.Button(top, text='Open .czi file', command=self._open_file,
                  width=14).pack(side=tk.LEFT)
        self.lbl_file = tk.Label(top, text='No file loaded', anchor='w',
                                 fg='#555', font=('Arial', 9))
        self.lbl_file.pack(side=tk.LEFT, padx=8)
        self.lbl_pxum = tk.Label(top, text='', anchor='w',
                                 fg='#888', font=('Arial', 8))
        self.lbl_pxum.pack(side=tk.LEFT, padx=4)

        left_outer = tk.Frame(root, width=282)
        left_outer.pack(side=tk.LEFT, fill=tk.Y)
        left_outer.pack_propagate(False)

        self._ctrl_canvas = tk.Canvas(left_outer, bg=root.cget('bg'),
                                      highlightthickness=0)
        _ctrl_sb = ttk.Scrollbar(left_outer, orient='vertical',
                                 command=self._ctrl_canvas.yview)
        self._ctrl_canvas.configure(yscrollcommand=_ctrl_sb.set)
        _ctrl_sb.pack(side=tk.RIGHT, fill=tk.Y)
        self._ctrl_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        left = tk.Frame(self._ctrl_canvas, padx=8, pady=8)
        _ctrl_win = self._ctrl_canvas.create_window((0, 0), window=left, anchor='nw')

        def _on_ctrl_resize(event):
            self._ctrl_canvas.itemconfig(_ctrl_win, width=event.width)
        self._ctrl_canvas.bind('<Configure>', _on_ctrl_resize)

        def _on_left_resize(event):
            self._ctrl_canvas.configure(scrollregion=self._ctrl_canvas.bbox('all'))
        left.bind('<Configure>', _on_left_resize)

        def _on_mousewheel(event):
            self._ctrl_canvas.yview_scroll(int(-1 * (event.delta / 120)), 'units')
        def _mw_enter(_): self._ctrl_canvas.bind_all('<MouseWheel>', _on_mousewheel)
        def _mw_leave(_): self._ctrl_canvas.unbind_all('<MouseWheel>')
        self._ctrl_canvas.bind('<Enter>', _mw_enter)
        self._ctrl_canvas.bind('<Leave>', _mw_leave)

        tk.Label(left, text='View channel', font=('Arial', 10, 'bold')).pack(anchor='w')
        self.ch_var = tk.IntVar(value=0)
        fr_ch = tk.Frame(left)
        fr_ch.pack(anchor='w', pady=2)
        self._ch_radios = []
        for val, txt in [(0, 'Ch1 (green)'), (1, 'Ch2 (red)'),
                         (2, 'Ch3 (both outlines)')]:
            rb = tk.Radiobutton(fr_ch, text=txt, variable=self.ch_var,
                                value=val, command=self._redraw)
            rb.pack(anchor='w')
            self._ch_radios.append(rb)

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=6)

        self.sens_var    = [tk.DoubleVar(value=2.5), tk.DoubleVar(value=2.5)]
        self.breadth_var = [tk.DoubleVar(value=0.0), tk.DoubleVar(value=0.0)]
        self.ch_name_var = [tk.StringVar(value='GFP-Cre'),
                            tk.StringVar(value='mCherry')]
        self.ch3_name_var = tk.StringVar(value='pMARCKS')

        self.shape_vars = {
            'min_area_um2':            tk.DoubleVar(value=60.0),
            'max_area_um2':            tk.DoubleVar(value=400.0),
            'min_solidity':            tk.DoubleVar(value=0.75),
            'max_eccentricity':        tk.DoubleVar(value=0.93),
            'min_compactness':         tk.DoubleVar(value=0.40),
            'min_minor_axis_um':       tk.DoubleVar(value=7.0),
            'min_inscribed_radius_um': tk.DoubleVar(value=3.5),
        }

        self.btn_detect_ch  = []
        frame_colors = ['#1a7a1a', '#8b0000']

        for ch_idx, col in enumerate(frame_colors):
            frm = tk.LabelFrame(left, text='Ch{}'.format(ch_idx + 1),
                                fg=col, font=('Arial', 9, 'bold'), padx=4, pady=4)
            frm.pack(fill=tk.X, pady=3)

            nf = tk.Frame(frm); nf.pack(fill=tk.X, pady=(0, 3))
            tk.Label(nf, text='Name:', font=('Arial', 8)).pack(side=tk.LEFT)
            ne = tk.Entry(nf, textvariable=self.ch_name_var[ch_idx],
                          font=('Arial', 8), width=14)
            ne.pack(side=tk.LEFT, padx=3)
            ne.bind('<Button-1>', lambda e, w=ne: w.focus_set())

            def _update_radio(_, i=ch_idx):
                n = self.ch_name_var[i].get()
                col_txt = 'green' if i == 0 else 'red'
                self._ch_radios[i].config(
                    text='Ch{} {} ({})'.format(i + 1, n, col_txt))
            self.ch_name_var[ch_idx].trace_add('write', _update_radio)

            tk.Label(frm, text='Sensitivity σ  (more ←→ fewer)',
                     font=('Arial', 8), fg='#444').pack(anchor='w')
            tk.Scale(frm, from_=SENSITIVITY_MIN, to=SENSITIVITY_MAX,
                     resolution=0.1, orient=tk.HORIZONTAL,
                     variable=self.sens_var[ch_idx], length=200,
                     command=self._on_slider).pack(anchor='w')

            tk.Label(frm, text='Outline breadth  (tighter ←→ broader)',
                     font=('Arial', 8), fg='#444').pack(anchor='w')
            tk.Scale(frm, from_=BREADTH_MIN, to=BREADTH_MAX,
                     resolution=0.25, orient=tk.HORIZONTAL,
                     variable=self.breadth_var[ch_idx], length=200,
                     command=self._on_slider).pack(anchor='w')

            btn = tk.Button(frm, text='Re-detect Ch{}'.format(ch_idx + 1),
                            bg=col, fg='white', font=('Arial', 8, 'bold'),
                            command=lambda i=ch_idx: self._redetect(i))
            btn.pack(pady=3)
            self.btn_detect_ch.append(btn)

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=4)
        nf3 = tk.Frame(left); nf3.pack(fill=tk.X, pady=2)
        tk.Label(nf3, text='Ch3 name:', font=('Arial', 8)).pack(side=tk.LEFT)
        ch3e = tk.Entry(nf3, textvariable=self.ch3_name_var,
                        font=('Arial', 8), width=14)
        ch3e.pack(side=tk.LEFT, padx=3)
        ch3e.bind('<Button-1>', lambda e: ch3e.focus_set())

        self.btn_detect_both = tk.Button(left, text='Re-detect Both',
                                         bg='#1976D2', fg='white',
                                         font=('Arial', 9, 'bold'),
                                         command=lambda: self._redetect(None))
        self.btn_detect_both.pack(pady=4)

        self.lbl_status = tk.Label(left, text='', font=('Arial', 9), fg='#333',
                                   wraplength=240, justify='left')
        self.lbl_status.pack(anchor='w')

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=8)

        tk.Label(left, text='Click outline to reject/restore',
                 font=('Arial', 9, 'italic'), fg='#555').pack(anchor='w')
        self.lbl_rejected = tk.Label(left, text='Rejected: 0',
                                     font=('Arial', 9), fg='#c00')
        self.lbl_rejected.pack(anchor='w', pady=2)

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=6)

        # ── Force-detect tool ──────────────────────────────────────────────
        tk.Label(left, text='Force-detect missed somas',
                 font=('Arial', 10, 'bold')).pack(anchor='w')
        tk.Label(left,
                 text='Toggle mode, then click on a\nmissed soma to force-segment it.',
                 font=('Arial', 8), fg='#555', justify='left').pack(anchor='w')
        self.btn_force = tk.Button(left, text='Force-detect mode: OFF',
                                   width=24, bg='#00838F', fg='white',
                                   font=('Arial', 9, 'bold'),
                                   command=self._toggle_force_detect)
        self.btn_force.pack(pady=(4, 0))
        self.lbl_force = tk.Label(left, text='',
                                  font=('Arial', 8), fg='#00838F', wraplength=240)
        self.lbl_force.pack(anchor='w')
        self.lbl_manual = tk.Label(left, text='Manual: 0',
                                   font=('Arial', 9), fg='#00838F')
        self.lbl_manual.pack(anchor='w', pady=2)

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=6)

        # ── Shape-edit tool ────────────────────────────────────────────────
        self.btn_edit_mode = tk.Button(left, text='Edit ROI shape',
                                       width=16, bg='#4A148C', fg='white',
                                       font=('Arial', 9, 'bold'),
                                       command=self._toggle_edit_mode)
        self.btn_edit_mode.pack(pady=(4, 0))
        self.lbl_edit = tk.Label(left, text='',
                                 font=('Arial', 8), fg='#9C27B0', wraplength=240)
        self.lbl_edit.pack(anchor='w')

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=8)

        # ── ROI polygon tool ───────────────────────────────────────────────
        tk.Label(left, text='Detection region (ROI)',
                 font=('Arial', 10, 'bold')).pack(anchor='w')
        tk.Label(left, text='Click vertices, double-click to close',
                 font=('Arial', 8), fg='#666').pack(anchor='w')
        roi_btn_frame = tk.Frame(left); roi_btn_frame.pack(anchor='w', pady=3)
        self.btn_draw_roi = tk.Button(roi_btn_frame, text='Draw ROI', width=10,
                                      bg='#E65100', fg='white',
                                      font=('Arial', 9, 'bold'),
                                      command=self._toggle_draw_roi)
        self.btn_draw_roi.pack(side=tk.LEFT, padx=(0, 4))
        tk.Button(roi_btn_frame, text='Clear ROI', width=10,
                  command=self._clear_roi).pack(side=tk.LEFT)
        self.lbl_roi = tk.Label(left, text='No ROI set (whole image)',
                                font=('Arial', 8), fg='#555')
        self.lbl_roi.pack(anchor='w')

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=8)

        # ── Shape filters (collapsible) ────────────────────────────────────
        self._shape_filters_visible = False
        self._shape_toggle_frm = tk.Frame(left)
        self._shape_toggle_frm.pack(fill=tk.X)
        self._btn_shape_toggle = tk.Button(
            self._shape_toggle_frm, text='▶ Shape Filters',
            font=('Arial', 9, 'bold'), anchor='w', relief='flat',
            bg=left.cget('bg'), activebackground=left.cget('bg'),
            command=self._toggle_shape_filters)
        self._btn_shape_toggle.pack(fill=tk.X)

        self._shape_frame = tk.Frame(left, padx=4, pady=2)

        for lbl_txt, key, lo, hi, res in [
            ('Min area (µm²)',            'min_area_um2',            10,  150,  5),
            ('Max area (µm²)',            'max_area_um2',           100,  800, 10),
            ('Min solidity',              'min_solidity',           0.3,  1.0, 0.05),
            ('Max eccentricity',          'max_eccentricity',       0.5,  1.0, 0.02),
            ('Min compactness (per sl)',  'min_compactness',        0.1,  0.8, 0.05),
            ('Min minor axis (µm)',       'min_minor_axis_um',      1.0, 15.0,  0.5),
            ('Min inscribed r (µm)',      'min_inscribed_radius_um',1.0, 10.0,  0.5),
        ]:
            tk.Label(self._shape_frame, text=lbl_txt,
                     font=('Arial', 8), fg='#444').pack(anchor='w')
            tk.Scale(self._shape_frame, from_=lo, to=hi, resolution=res,
                     orient=tk.HORIZONTAL, variable=self.shape_vars[key],
                     length=220, command=self._on_slider).pack(anchor='w')

        ttk.Separator(left, orient='horizontal').pack(fill=tk.X, pady=8)

        # ── Export buttons ─────────────────────────────────────────────────
        self.btn_export = tk.Button(left, text='Export measurements',
                                    width=18, bg='#2E7D32', fg='white',
                                    font=('Arial', 10, 'bold'),
                                    command=self._export)
        self.btn_export.pack(pady=4)

        tk.Button(left, text='Export refiner data',
                  width=18, bg='#4527A0', fg='white',
                  font=('Arial', 9, 'bold'),
                  command=self._export_refiner).pack(pady=2)

        tk.Button(left, text='Load ROI Set', width=18,
                  bg='#455A64', fg='white',
                  font=('Arial', 9, 'bold'),
                  command=self._load_rois).pack(pady=2)

        # ── Right panel ────────────────────────────────────────────────────
        right = tk.Frame(root)
        right.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        self.fig, self.ax = plt.subplots(figsize=(7, 7))
        self.fig.patch.set_facecolor('#1a1a1a')
        self.ax.set_facecolor('#1a1a1a')
        self.ax.axis('off')
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect('button_press_event',   self._on_click)
        self.canvas.mpl_connect('motion_notify_event',  self._on_mouse_move)
        self.canvas.mpl_connect('button_release_event', self._on_release)
        self.canvas.mpl_connect('scroll_event',         self._on_scroll)

        bot = tk.Frame(right); bot.pack(fill=tk.X)
        tk.Label(bot, text='Slice:', font=('Arial', 10)).pack(side=tk.LEFT, padx=4)
        self.slice_var = tk.IntVar(value=0)
        self.sl_slice  = tk.Scale(bot, from_=0, to=1, orient=tk.HORIZONTAL,
                                  variable=self.slice_var, length=500,
                                  command=self._on_slice)
        self.sl_slice.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.lbl_slice = tk.Label(bot, text='Z-proj', font=('Arial', 10), width=6)
        self.lbl_slice.pack(side=tk.LEFT, padx=4)

    # ── File loading ──────────────────────────────────────────────────────────

    def _open_file(self):
        path = filedialog.askopenfilename(
            title='Select .czi or .lsm file',
            filetypes=[('All files', '*.*'),
                       ('Zeiss images', '*.czi *.lsm'),
                       ('Zeiss CZI', '*.czi'),
                       ('Zeiss LSM', '*.lsm')])
        if path:
            self._load_file(path)

    def _load_file(self, path):
        self.lbl_status.config(text='Loading...')
        self.root.update()
        try:
            ext = os.path.splitext(path)[1].lower()
            if ext == '.lsm':
                self.stack, self.px_um = load_lsm(path)
            else:
                with czifile.CziFile(path) as czi:
                    self.stack = czi.asarray()
                    self.px_um = get_pixel_size(czi.metadata())
            self.czi_path = path
            nz = self.stack.shape[1]
            self.sl_slice.config(from_=0, to=nz)
            self.slice_var.set(0)
            self.current_z  = -1
            self.soma_by_ch = {0: [], 1: []}
            self.rejected.clear()
            self.lbl_file.config(text=os.path.basename(path))
            self.lbl_pxum.config(text='  |  {:.4f} µm/px'.format(self.px_um))
            self.lbl_status.config(text='Loaded. Click Re-detect.')
            self._redraw()
        except Exception as e:
            messagebox.showerror('Load error', str(e))
            self.lbl_status.config(text='Error loading file.')

    # ── Detection ─────────────────────────────────────────────────────────────

    def _on_slider(self, _=None):
        pass

    def _redetect(self, ch_idx=None):
        if self.stack is None:
            messagebox.showinfo('No file', 'Please open a .czi file first.')
            return
        if self._detecting:
            return
        self._detecting = True
        channels = (0, 1) if ch_idx is None else (ch_idx,)
        label    = 'both channels' if ch_idx is None else 'Ch{}'.format(ch_idx + 1)
        if ch_idx is None and self._force_detect_mode:
            self._toggle_force_detect()
        self.lbl_status.config(text='Detecting {}...'.format(label))
        if ch_idx is None:
            self.btn_detect_both.config(state=tk.DISABLED)
        else:
            self.btn_detect_ch[ch_idx].config(state=tk.DISABLED)
        self.root.update()

        params_by_ch = {ch: (self.sens_var[ch].get(), self.breadth_var[ch].get())
                        for ch in channels}
        stack        = self.stack
        px_um        = self.px_um
        roi_mask     = self._roi_mask
        shape_params = {k: v.get() for k, v in self.shape_vars.items()}

        def worker():
            try:
                result = run_detection_full(stack, px_um, params_by_ch,
                                            roi_mask, shape_params)
                self.root.after(0, lambda: self._detection_done(result, ch_idx))
            except Exception as e:
                self.root.after(0, lambda: self._detection_error(str(e), ch_idx))

        threading.Thread(target=worker, daemon=True).start()

    def _detection_done(self, new_soma, ch_idx=None):
        for ch, soma_list in new_soma.items():
            for s in soma_list:
                s['source'] = 'auto'
            self.soma_by_ch[ch] = soma_list
            self.rejected = {k for k in self.rejected if k[0] != ch}

        self._update_counts()
        self._detecting = False
        self.btn_detect_both.config(state=tk.NORMAL)
        for btn in self.btn_detect_ch:
            btn.config(state=tk.NORMAL)
        self._redraw()

    def _detection_error(self, msg, ch_idx=None):
        self._detecting = False
        self.btn_detect_both.config(state=tk.NORMAL)
        for btn in self.btn_detect_ch:
            btn.config(state=tk.NORMAL)
        messagebox.showerror('Detection error', msg)

    def _update_counts(self):
        n0  = len(self.soma_by_ch.get(0, []))
        n1  = len(self.soma_by_ch.get(1, []))
        nm  = sum(1 for sl in self.soma_by_ch.values()
                  for s in sl if s.get('source') == 'manual')
        rej = len(self.rejected)
        self.lbl_status.config(
            text='Ch1: {}  Ch2: {}  somas'.format(n0, n1))
        self.lbl_rejected.config(text='Rejected: {}'.format(rej))
        self.lbl_manual.config(text='Manual: {}'.format(nm))

    # ── Force-detect ──────────────────────────────────────────────────────────

    def _toggle_force_detect(self):
        self._force_detect_mode = not self._force_detect_mode
        if self._force_detect_mode:
            if self._edit_mode:
                self._toggle_edit_mode()
            if self._drawing_roi:
                self._toggle_draw_roi()
            self.btn_force.config(text='Force-detect mode: ON', bg='#006064')
            self.lbl_force.config(
                text='Click on a missed soma to force-segment it.\n'
                     'Go to the slice where it is most visible first.')
        else:
            self.btn_force.config(text='Force-detect mode: OFF', bg='#00838F')
            self.lbl_force.config(text='')

    def _force_detect_at(self, ex, ey):
        ch_idx = min(self.current_ch, 1)
        nz     = self.stack.shape[1]

        if self.current_z < 0:
            col = int(round(np.clip(ex, 0, self.stack.shape[3] - 1)))
            row = int(round(np.clip(ey, 0, self.stack.shape[2] - 1)))
            z   = int(np.argmax(self.stack[ch_idx, :, row, col]))
        else:
            z = self.current_z

        z   = int(np.clip(z, 1, nz - 2))
        img = self.stack[ch_idx, z].astype(np.float32)
        ny, nx = img.shape
        px = int(round(np.clip(ex, 0, nx - 1)))
        py = int(round(np.clip(ey, 0, ny - 1)))

        shape_p = {k: v.get() for k, v in self.shape_vars.items()}

        for sigma in [1.5, 1.0, 0.5]:
            relaxed = {
                'min_area_um2':            max(15.0, shape_p['min_area_um2'] * 0.5),
                'max_area_um2':            shape_p['max_area_um2'] * 1.5,
                'min_solidity':            max(0.25, shape_p['min_solidity'] * 0.7),
                'max_eccentricity':        min(0.99, shape_p['max_eccentricity'] + 0.05),
                'min_compactness':         0.08,
                'min_minor_axis_um':       max(1.0, shape_p['min_minor_axis_um'] * 0.5),
                'min_inscribed_radius_um': max(0.5, shape_p['min_inscribed_radius_um'] * 0.5),
            }
            cands = detect_slice(img, self.px_um, sigma, 0.0, relaxed)
            for cand in cands:
                if cand['mask2d'][py, px]:
                    cand.update({'source': 'manual', 'z': z, 'z_min': z, 'z_max': z})
                    return ch_idx, cand

        return ch_idx, self._grow_from_point(img, px, py, z)

    def _grow_from_point(self, img, px, py, z):
        ny, nx   = img.shape
        smoothed = ndimage.gaussian_filter(img, sigma=SMOOTH_SIGMA_PX)
        bg       = ndimage.gaussian_filter(smoothed, sigma=BG_SIGMA_PX)
        hp       = smoothed - bg
        hp      -= hp.min()

        click_val = float(hp[py, px])
        if click_val <= 0:
            return None

        bw      = hp > (click_val * 0.20)
        labeled, _ = ndimage.label(bw)
        lbl     = int(labeled[py, px])
        if lbl == 0:
            return None

        mask     = labeled == lbl
        expand_px = max(1, int(round(0.5 / self.px_um)))
        mask      = morphology.binary_dilation(mask, morphology.disk(expand_px))
        mask      = ndimage.binary_fill_holes(mask)

        rp_list  = measure.regionprops(mask.astype(np.uint8), intensity_image=img)
        if not rp_list:
            return None
        rp = rp_list[0]

        area_um2 = float(rp.area) * self.px_um ** 2
        min_area = max(15.0, self.shape_vars['min_area_um2'].get() * 0.5)
        max_area = self.shape_vars['max_area_um2'].get() * 2.0
        if area_um2 < min_area or area_um2 > max_area:
            self.lbl_force.config(
                text='Region found but area {:.0f} µm² out of range.'.format(area_um2))
            return None

        return {
            'z': z, 'z_min': z, 'z_max': z,
            'cy': float(rp.centroid[0]), 'cx': float(rp.centroid[1]),
            'area_um2':       area_um2,
            'cell_mean':      float(rp.mean_intensity),
            'peak_intensity': float(img[mask].max()),
            'mask2d':         mask,
            'source':         'manual',
        }

    def _n_manual(self):
        return sum(1 for sl in self.soma_by_ch.values()
                   for s in sl if s.get('source') == 'manual')

    # ── Drawing ───────────────────────────────────────────────────────────────

    def _on_slice(self, _=None):
        val = self.slice_var.get()
        if val == 0:
            self.current_z = -1
            self.lbl_slice.config(text='Z-proj')
        else:
            self.current_z = val - 1
            self.lbl_slice.config(text='z={}'.format(val))
        self._redraw()

    def _redraw(self, preview_pt=None):
        if self.stack is None:
            return
        self.current_ch = self.ch_var.get()
        z   = self.current_z
        sel = self.current_ch

        self.ax.cla()
        self.ax.axis('off')
        self._patches = []

        display_ch = 2 if sel == 2 else sel
        if z == -1:
            raw = self.stack[display_ch].max(axis=0).astype(np.float32)
        else:
            raw = self.stack[display_ch, z].astype(np.float32)
        vmax = float(np.percentile(raw, 99.5))
        if vmax < 1: vmax = 1.0
        self.ax.imshow(raw, cmap='gray', vmin=0, vmax=vmax,
                       interpolation='nearest', aspect='equal')
        if self._zoom_xlim is not None:
            self.ax.set_xlim(self._zoom_xlim)
            self.ax.set_ylim(self._zoom_ylim)

        if self._roi_polygon is not None:
            self.ax.add_patch(plt.Polygon(
                self._roi_polygon, closed=True,
                facecolor='#FF6600', alpha=0.12,
                edgecolor='#FF6600', linewidth=2.0))
        elif self._drawing_roi and len(self._roi_verts) > 0:
            pts = list(self._roi_verts)
            if preview_pt and preview_pt[0] is not None:
                pts_draw = pts + [preview_pt]
            else:
                pts_draw = pts
            self.ax.plot([p[0] for p in pts_draw], [p[1] for p in pts_draw],
                         color='#FF6600', lw=1.5, alpha=0.9)
            self.ax.scatter([p[0] for p in pts], [p[1] for p in pts],
                            color='#FF6600', s=30, zorder=5)

        draw_channels = [(0, '#00FF00'), (1, '#FF4444')] if sel == 2 \
                        else [(sel, '#00FF00' if sel == 0 else '#FF4444')]

        n_accepted = 0
        for ch, auto_col in draw_channels:
            for si, s in enumerate(self.soma_by_ch.get(ch, [])):
                if z == -1:
                    show    = True
                    is_best = True
                else:
                    z_min = s.get('z_min', s['z'])
                    z_max = s.get('z_max', s['z'])
                    show    = (z_min <= z <= z_max)
                    is_best = (z == s['z'])
                if not show:
                    continue

                rejected = (ch, si) in self.rejected
                src      = s.get('source', 'auto')

                if rejected:
                    col = '#888888'
                elif src == 'manual':
                    col = MANUAL_COLOUR
                else:
                    col = auto_col

                alpha = (0.45 if rejected else 0.85) if is_best else \
                        (0.25 if rejected else 0.45)
                lw    = 1.8 if is_best else 1.0

                cnts = measure.find_contours(s['mask2d'].astype(np.float32), 0.5)
                for cnt in cnts:
                    patch = MplPolygon(cnt[:, ::-1], closed=True,
                                       fill=False, edgecolor=col,
                                       linewidth=lw, alpha=alpha, picker=5)
                    patch._soma_key = (ch, si)
                    self.ax.add_patch(patch)
                    self._patches.append(patch)
                if not rejected:
                    n_accepted += 1

        if self._edit_mode and self._edit_key is not None and self._edit_verts:
            xs = [v[0] for v in self._edit_verts]
            ys = [v[1] for v in self._edit_verts]
            self.ax.plot(xs + [xs[0]], ys + [ys[0]],
                         color='#CE93D8', lw=1.5, alpha=0.9, zorder=6)
            self.ax.scatter(xs, ys, color='#CE93D8', s=10,
                            zorder=7, edgecolors='white', linewidths=0.5)

        ch_labels = {0: 'Ch1 {}'.format(self.ch_name_var[0].get()),
                     1: 'Ch2 {}'.format(self.ch_name_var[1].get()),
                     2: 'Ch3 {}'.format(self.ch3_name_var.get())}

        mode_tag = ''
        if self._edit_mode:
            mode_tag = '  [EDIT]'
        elif self._force_detect_mode:
            mode_tag = '  [FORCE-DETECT — click missed soma]'

        title_col = '#CE93D8' if self._edit_mode else \
                    ('#00E5FF' if self._force_detect_mode else 'white')
        self.ax.set_title(
            '{}  |  {}  |  {} accepted{}'.format(
                'Z-proj' if z == -1 else 'z={}'.format(z + 1),
                ch_labels[sel], n_accepted, mode_tag),
            color=title_col, fontsize=10, pad=4)
        self.fig.patch.set_facecolor('#1a1a1a')
        self.canvas.draw_idle()

    # ── Click handler ─────────────────────────────────────────────────────────

    def _on_click(self, event):
        if event.inaxes != self.ax:
            return

        if event.dblclick and not self._drawing_roi and not self._edit_mode \
                and not self._force_detect_mode:
            self._zoom_xlim = None
            self._zoom_ylim = None
            self._redraw()
            return

        if self._drawing_roi:
            if event.dblclick:
                self._close_roi()
            else:
                self._roi_verts.append((event.xdata, event.ydata))
                self.lbl_roi.config(
                    text='Click to add vertices... ({} so far)'.format(
                        len(self._roi_verts)), fg='#b71c1c')
                self._redraw()
            return

        ex, ey = event.xdata, event.ydata

        if self._edit_mode:
            if self._edit_verts:
                for i, (vx, vy) in enumerate(self._edit_verts):
                    if np.hypot(vx - ex, vy - ey) < 8:
                        self._drag_idx = i
                        return
            for patch in self._patches:
                contains, _ = patch.contains(event)
                if contains:
                    self._select_soma_for_edit(patch._soma_key)
                    return
            self._edit_key   = None
            self._edit_verts = []
            self._drag_idx   = -1
            self.lbl_edit.config(text='Click an outline to select it.')
            self._redraw()
            return

        if self._force_detect_mode:
            self.lbl_force.config(text='Segmenting…')
            self.root.update()
            ch_idx, cand = self._force_detect_at(ex, ey)
            if cand is None:
                self.lbl_force.config(
                    text='No cell found. Try clicking closer to the soma centre.')
                return
            for si, s in enumerate(self.soma_by_ch.get(ch_idx, [])):
                if (s.get('source') == 'manual' and
                        np.hypot(s['cx'] - cand['cx'], s['cy'] - cand['cy']) < NMS_XY_RADIUS):
                    self.lbl_force.config(text='Duplicate of an existing manual soma.')
                    return
            self.soma_by_ch[ch_idx].append(cand)
            nm = self._n_manual()
            self.lbl_force.config(
                text='Added manual soma #{} (Ch{}, z={}).'.format(
                    nm, ch_idx + 1, cand['z'] + 1))
            self._update_counts()
            self._redraw()
            return

        for patch in self._patches:
            contains, _ = patch.contains(event)
            if contains:
                key = patch._soma_key
                if key in self.rejected:
                    self.rejected.discard(key)
                else:
                    self.rejected.add(key)
                self._update_counts()
                self._redraw()
                return

        best_key, best_dist = None, 30.0
        for patch in self._patches:
            ch, si = patch._soma_key
            soma_list = self.soma_by_ch.get(ch, [])
            if si >= len(soma_list):
                continue
            s = soma_list[si]
            d = np.hypot(s['cx'] - ex, s['cy'] - ey)
            if d < best_dist:
                best_dist = d
                best_key  = patch._soma_key
        if best_key is not None:
            if best_key in self.rejected:
                self.rejected.discard(best_key)
            else:
                self.rejected.add(best_key)
            self._update_counts()
            self._redraw()

    # ── Mouse move / release / scroll ─────────────────────────────────────────

    def _on_mouse_move(self, event):
        if event.inaxes != self.ax:
            return
        if self._edit_mode and self._drag_idx >= 0 and event.xdata is not None:
            self._edit_verts[self._drag_idx] = [event.xdata, event.ydata]
            self._redraw()
            return
        if self._drawing_roi and len(self._roi_verts) > 0:
            self._redraw(preview_pt=(event.xdata, event.ydata))

    def _on_release(self, event):
        if self._edit_mode and self._drag_idx >= 0:
            self._drag_idx = -1
            self._apply_edit_to_mask()

    def _on_scroll(self, event):
        if event.inaxes != self.ax or event.xdata is None:
            return
        factor = 0.75 if event.step > 0 else 1.0 / 0.75
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        xcen = (xlim[0] + xlim[1]) / 2
        ycen = (ylim[0] + ylim[1]) / 2
        xhalf = (xlim[1] - xlim[0]) / 2 * factor
        yhalf = (ylim[1] - ylim[0]) / 2 * factor
        self._zoom_xlim = [xcen - xhalf, xcen + xhalf]
        self._zoom_ylim = [ycen - yhalf, ycen + yhalf]
        self.ax.set_xlim(self._zoom_xlim)
        self.ax.set_ylim(self._zoom_ylim)
        self.canvas.draw_idle()

    # ── ROI polygon ───────────────────────────────────────────────────────────

    def _toggle_draw_roi(self):
        if self._drawing_roi:
            self._drawing_roi = False
            self._roi_verts   = []
            self.btn_draw_roi.config(text='Draw ROI', bg='#E65100')
            self._redraw()
        else:
            self._drawing_roi = True
            self._roi_verts   = []
            self._roi_polygon = None
            self._roi_mask    = None
            self.btn_draw_roi.config(text='Cancel ROI', bg='#b71c1c')
            self.lbl_roi.config(text='Click to add vertices...', fg='#b71c1c')
            self._redraw()

    def _clear_roi(self):
        self._drawing_roi = False
        self._roi_verts   = []
        self._roi_polygon = None
        self._roi_mask    = None
        self.btn_draw_roi.config(text='Draw ROI', bg='#E65100')
        self.lbl_roi.config(text='No ROI set (whole image)', fg='#555')
        self._redraw()

    def _close_roi(self):
        if len(self._roi_verts) < 3:
            self.lbl_roi.config(text='Need at least 3 points', fg='#c00')
            return
        verts = np.array(self._roi_verts)
        self._roi_polygon = verts
        if self.stack is not None:
            ny, nx = self.stack.shape[2], self.stack.shape[3]
            rr, cc = sk_polygon(verts[:, 1], verts[:, 0], shape=(ny, nx))
            mask   = np.zeros((ny, nx), bool)
            mask[rr, cc] = True
            self._roi_mask = mask
        self._drawing_roi = False
        self._roi_verts   = []
        self.btn_draw_roi.config(text='Draw ROI', bg='#E65100')
        self.lbl_roi.config(text='ROI set ({} vertices)'.format(len(verts)), fg='#1a7a1a')
        self._redraw()

    # ── Shape-edit helpers ────────────────────────────────────────────────────

    def _toggle_edit_mode(self):
        self._edit_mode = not self._edit_mode
        if self._edit_mode:
            if self._force_detect_mode:
                self._toggle_force_detect()
            self.btn_edit_mode.config(text='Exit edit mode', bg='#6A1B9A')
            self.lbl_edit.config(text='Click an outline to select it, then drag handles.')
        else:
            self._edit_key   = None
            self._edit_verts = []
            self._drag_idx   = -1
            self.btn_edit_mode.config(text='Edit ROI shape', bg='#4A148C')
            self.lbl_edit.config(text='')
        self._redraw()

    def _select_soma_for_edit(self, key):
        ch, si = key
        soma_list = self.soma_by_ch.get(ch, [])
        if si >= len(soma_list):
            return
        mask = soma_list[si]['mask2d']
        cnts = measure.find_contours(mask.astype(np.float32), 0.5)
        if not cnts:
            return
        MIN_HANDLES = 8
        cnt        = max(cnts, key=len)
        simplified = measure.approximate_polygon(cnt, tolerance=max(2.0, len(cnt) / 16))
        pts        = simplified[:-1]
        if len(pts) < MIN_HANDLES:
            indices = np.linspace(0, len(cnt) - 1, MIN_HANDLES, dtype=int)
            pts     = cnt[indices]
        self._edit_key   = key
        self._edit_verts = [[pt[1], pt[0]] for pt in pts]
        self._drag_idx   = -1
        self.lbl_edit.config(
            text='Editing Ch{} soma {}  —  drag handles'.format(ch + 1, si + 1))
        self._redraw()

    def _apply_edit_to_mask(self):
        if self._edit_key is None or len(self._edit_verts) < 3:
            return
        ch, si = self._edit_key
        soma_list = self.soma_by_ch.get(ch, [])
        if si >= len(soma_list):
            return
        ny, nx = self.stack.shape[2], self.stack.shape[3]
        verts  = np.array(self._edit_verts)
        rr, cc = sk_polygon(verts[:, 1], verts[:, 0], shape=(ny, nx))
        new_mask      = np.zeros((ny, nx), bool)
        new_mask[rr, cc] = True
        s             = soma_list[si]
        s['mask2d']   = new_mask
        s['area_um2'] = float(new_mask.sum()) * self.px_um ** 2
        rr2, cc2      = np.where(new_mask)
        if len(rr2):
            s['cy'] = float(rr2.mean())
            s['cx'] = float(cc2.mean())
        self._redraw()

    # ── Shape filters toggle ──────────────────────────────────────────────────

    def _toggle_shape_filters(self):
        if self._shape_filters_visible:
            self._shape_frame.pack_forget()
            self._btn_shape_toggle.config(text='▶ Shape Filters')
            self._shape_filters_visible = False
        else:
            self._shape_frame.pack(fill=tk.X, after=self._shape_toggle_frm)
            self._btn_shape_toggle.config(text='▼ Shape Filters')
            self._shape_filters_visible = True

    # ── Export: standard measurements ────────────────────────────────────────

    def _export(self):
        if self.stack is None:
            messagebox.showinfo('No data', 'Load a file and run detection first.')
            return
        total = sum(len(v) for v in self.soma_by_ch.values())
        if total == 0:
            messagebox.showinfo('No detections', 'Run detection first.')
            return

        out_dir   = os.path.dirname(self.czi_path)
        out_path  = os.path.join(out_dir, 'soma_measurements.xlsx')
        ch_names  = [self.ch_name_var[0].get(), self.ch_name_var[1].get(),
                     self.ch3_name_var.get()]
        czi_fname = os.path.basename(self.czi_path)
        appending = os.path.isfile(out_path)

        try:
            n_cells, n_bg = measure_and_export(
                self.stack, self.px_um, czi_fname,
                self.soma_by_ch, self.rejected,
                ch_names, out_path)
            roi_path = self._save_rois(out_dir)
            action   = 'Appended to' if appending else 'Created'
            messagebox.showinfo(
                'Exported',
                '{} soma_measurements.xlsx\n'
                '{} cells added ({} rejected)\n'
                'ROI set: {}'.format(
                    action, n_cells, len(self.rejected),
                    os.path.basename(roi_path) if roi_path else 'n/a'))
        except Exception as e:
            messagebox.showerror('Export error', str(e))

    # ── Export: refiner training data ─────────────────────────────────────────

    def _export_refiner(self):
        if self.stack is None:
            messagebox.showinfo('No data', 'Load a file and run detection first.')
            return
        total = sum(len(v) for v in self.soma_by_ch.values())
        if total == 0:
            messagebox.showinfo('No detections', 'Run detection first.')
            return

        out_dir   = os.path.dirname(self.czi_path)
        out_path  = os.path.join(out_dir, 'refiner_training_data.csv')
        ch_names  = [self.ch_name_var[0].get(), self.ch_name_var[1].get(),
                     self.ch3_name_var.get()]
        czi_fname = os.path.basename(self.czi_path)
        sens_by_ch = {ch: self.sens_var[ch].get() for ch in [0, 1]}

        try:
            n = export_refiner_data(
                self.stack, self.px_um, czi_fname,
                self.soma_by_ch, self.rejected,
                sens_by_ch, ch_names, out_path)
            messagebox.showinfo(
                'Refiner data exported',
                '{} rows written to\nrefiner_training_data.csv\n'
                '(auto-accepted + auto-rejected + manual)'.format(n))
        except Exception as e:
            messagebox.showerror('Export error', str(e))

    # ── ROI save / load ───────────────────────────────────────────────────────

    def _save_rois(self, out_dir):
        basename = os.path.splitext(os.path.basename(self.czi_path))[0]
        out_path = os.path.join(out_dir, basename + '_ROIs.npz')

        arrays = {
            'czi_fname':   np.array(os.path.basename(self.czi_path)),
            'px_um':       np.array(self.px_um),
            'stack_shape': np.array(self.stack.shape),
        }
        ch_list, z_list, z_min_list, z_max_list = [], [], [], []
        cy_list, cx_list, area_list, mean_list, peak_list, rej_list, src_list = \
            [], [], [], [], [], [], []

        flat_idx = 0
        for ch_idx, soma_list in self.soma_by_ch.items():
            for si, s in enumerate(soma_list):
                arrays['mask_{}'.format(flat_idx)] = s['mask2d']
                ch_list.append(ch_idx)
                z_list.append(s['z'])
                z_min_list.append(s.get('z_min', s['z']))
                z_max_list.append(s.get('z_max', s['z']))
                cy_list.append(s['cy'])
                cx_list.append(s['cx'])
                area_list.append(s['area_um2'])
                mean_list.append(s['cell_mean'])
                peak_list.append(s.get('peak_intensity', 0.0))
                rej_list.append((ch_idx, si) in self.rejected)
                src_list.append(s.get('source', 'auto'))
                flat_idx += 1

        arrays.update({
            'ch_idx':         np.array(ch_list,   dtype=np.int32),
            'z':              np.array(z_list,     dtype=np.int32),
            'z_min':          np.array(z_min_list, dtype=np.int32),
            'z_max':          np.array(z_max_list, dtype=np.int32),
            'cy':             np.array(cy_list),
            'cx':             np.array(cx_list),
            'area_um2':       np.array(area_list),
            'cell_mean':      np.array(mean_list),
            'peak_intensity': np.array(peak_list),
            'rejected':       np.array(rej_list,  dtype=bool),
            'source':         np.array(src_list),
        })
        np.savez_compressed(out_path, **arrays)
        return out_path

    def _load_rois(self):
        path = filedialog.askopenfilename(
            title='Select ROI set file',
            filetypes=[('ROI set', '*_ROIs.npz'), ('All npz', '*.npz')])
        if not path:
            return
        try:
            data = np.load(path, allow_pickle=False)
        except Exception as e:
            messagebox.showerror('Load error', str(e))
            return

        if self.stack is not None and 'stack_shape' in data:
            saved = tuple(data['stack_shape'].tolist())
            if saved != self.stack.shape:
                if not messagebox.askyesno(
                        'Shape mismatch',
                        'Saved shape {} ≠ current {}.\nLoad anyway?'.format(
                            saved, self.stack.shape)):
                    return

        n          = int(data['ch_idx'].shape[0])
        soma_by_ch = {}
        rejected   = set()
        src_arr    = data['source'] if 'source' in data else None

        for flat_idx in range(n):
            ch = int(data['ch_idx'][flat_idx])
            if ch not in soma_by_ch:
                soma_by_ch[ch] = []
            si = len(soma_by_ch[ch])
            soma_by_ch[ch].append({
                'z':              int(data['z'][flat_idx]),
                'z_min':          int(data['z_min'][flat_idx]),
                'z_max':          int(data['z_max'][flat_idx]),
                'cy':             float(data['cy'][flat_idx]),
                'cx':             float(data['cx'][flat_idx]),
                'area_um2':       float(data['area_um2'][flat_idx]),
                'cell_mean':      float(data['cell_mean'][flat_idx]),
                'peak_intensity': float(data['peak_intensity'][flat_idx]),
                'mask2d':         data['mask_{}'.format(flat_idx)].astype(bool),
                'source':         str(src_arr[flat_idx]) if src_arr is not None else 'auto',
            })
            if data['rejected'][flat_idx]:
                rejected.add((ch, si))

        self.soma_by_ch = soma_by_ch
        self.rejected   = rejected
        self._update_counts()
        self._redraw()

    def _on_close(self):
        plt.close('all')
        self.root.destroy()


# ── Entry point ────────────────────────────────────────────────────────────────

def main():
    czi_path = sys.argv[1] if len(sys.argv) > 1 else None
    root = tk.Tk()
    root.geometry('1400x1000')
    app = SomaDetectorGUI(root, czi_path=czi_path)
    root.mainloop()


if __name__ == '__main__':
    main()
