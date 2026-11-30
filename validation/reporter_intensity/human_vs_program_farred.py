r"""Far-red (tAKT / pS6) intensity: the manual quantification of the published study vs the Soma
Detector suite (intensity-scaled classified workbook -> Group Analysis with the
Cre- normalization window set to +-6 sections), for the Brain-paper Fig 1/2 folders.

Per image set: (1) manuscript-style scatter of normalized intensity by condition,
hand-drawn (the published per-cell values) beside the Soma Detector; (2) X/Y of
hand-drawn vs Soma Detector per matched cell (normalized and raw).
Input: ../data/<image set>/ and ../data/published/.  Output: this folder.
Run: python human_vs_program_farred.py, then python farred_mixed_model.py
"""
import os, re, sys, glob, json, zipfile, struct, importlib.util
import numpy as np, pandas as pd, openpyxl
from scipy.optimize import linear_sum_assignment
from skimage.draw import polygon as sk_polygon
import tkinter as tk
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                                   # the validation folder
SUITE = os.path.join(os.path.dirname(ROOT), 'suite')           # the programs of the suite
sys.path.insert(0, ROOT)
import plos_figure_style as pfs; pfs.apply()
FIGS = os.path.join(ROOT, 'data')                              # one folder per image set
OUT  = HERE
ALL = ['Fig 1B ii', 'Fig 1B iv', 'Fig 1C ii', 'Fig 1C iv', 'Fig 2B']
# The per-cell comparison of the manuscript uses, like the soma-size comparison, only images whose ROI
# archive was made with the fine-tuned engine (column 'archive' == 'fine-tuned').  That is every image of
# four sets and the eight quadruple-knockout stacks of Fig 1B iv; the other 19 Fig 1B iv stacks (18
# classical-engine archives, one from the base weights) are scored the same way and reported separately.
MANUAL_FALLBACK = {}
# Manual quantification kept outside the folder's own workbook: the hand-traced quadruple-knockout cells of
# Fig 1B iv (they are not in 'Fig 1B iv manual quantification.xlsx').
MASTER_TAKT = [os.path.join(FIGS, 'published', 'hand_traced_Pten_Akt1_Akt2_Akt3.xlsx')]
MANUAL_EXTRA_SHEETS = {'Fig 1B iv': [(MASTER_TAKT, 'PtenxAkt1xAkt2xAkt3 - Cre', 'PtenAkt1Akt2Akt3')]}
# Published per-cell values (the Stata datasets behind the figures of the published study)
DATASHEET = os.path.join(FIGS, 'published', 'published_datasheets_Fig1-2.xlsx')
DS_SHEETS = {'Fig 1B ii': ('Figure 1c tAKT controls ', {1: 'WT', 2: 'Akt1', 3: 'Akt3', 4: 'Akt1Akt3'}),
             'Fig 1B iv': ('Figure 1e tAKT', {1: 'WT', 2: 'Pten', 4: 'PtenAkt1Akt2Akt3', 5: 'PtenAkt1', 6: 'PtenAkt3', 7: 'PtenAkt1Akt3'}),
             'Fig 1C ii': ('Figure 1g OE controls', {1: 'WT', 2: 'C57 AKT1 OE', 3: 'C57 AKT3 OE'}),
             'Fig 1C iv': ('Figure 1i OE controls', {1: 'WT', 2: 'PtenAkt1 AKT1 OE', 3: 'PtenAkt3 AKT3 OE', 4: 'PtenAkt1Akt3 AKT1OE', 5: 'PtenAkt1Akt3 AKT3OE'}),
             'Fig 2B':    ('Figure 2 pS6', {1: 'WT', 2: 'Pten', 3: 'PtenAkt1', 4: 'PtenAkt3', 5: 'PtenAkt1Akt3', 6: 'PtenAkt1Akt3 AKT1OE', 7: 'PtenAkt1Akt3 AKT3OE'})}
WINDOW = 6
MAX_DIST_UM, MAX_DZ = 6.0, 3
sys.path.insert(0, SUITE)
_spec = importlib.util.spec_from_file_location('ga', os.path.join(SUITE, 'group_analysis_gui.py'))
ga = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(ga)
for _n in ('showinfo', 'showerror', 'showwarning'):
    setattr(ga.messagebox, _n, lambda t, m, **k: print('GA:', t, '|', str(m)[:120]))


def ccc(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    if len(x) < 3:
        return float('nan')
    mx, my = x.mean(), y.mean()
    return 2 * ((x - mx) * (y - my)).mean() / (x.var() + y.var() + (mx - my) ** 2)


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    return np.corrcoef(x[ok], y[ok])[0, 1] if ok.sum() > 2 else float('nan')


def key_of(name):
    base = os.path.basename(str(name)); base = re.sub(r'\.(lsm|czi|tif|tiff)$', '', base, flags=re.I)
    base = re.sub(r'^C\d+-', '', base)                # Fiji's channel prefix of a split hyperstack ('C1-...')
    toks = base.split('_')
    idx = next((t for t in reversed(toks) if re.fullmatch(r'\d{2}', t)), '')
    return '_'.join(toks[:3]) + ('|' + idx if idx else '')


def roi_polys(zip_path):
    out = []
    with zipfile.ZipFile(zip_path) as zf:
        for nm in zf.namelist():
            if not nm.lower().endswith('.roi'):
                continue
            b = zf.read(nm)
            if b[:4] != b'Iout':
                continue
            version = struct.unpack('>h', b[4:6])[0]; rtype = b[6]
            top, left, bottom, right = struct.unpack('>hhhh', b[8:16])
            n = struct.unpack('>h', b[16:18])[0]; options = struct.unpack('>h', b[50:52])[0]
            pos = struct.unpack('>i', b[56:60])[0]
            # ROIs drawn on a multi-channel hyperstack keep position 0 and store the
            # slice as the Z position of header 2 (offset at bytes 60-63; C/Z/T at +4/+8/+12)
            h2 = struct.unpack('>i', b[60:64])[0]
            if h2 > 0 and len(b) >= h2 + 16:
                zpos = struct.unpack('>i', b[h2 + 8:h2 + 12])[0]
                if zpos > 0:
                    pos = zpos
            if rtype not in (0, 7, 8):
                continue
            if (options & 128) and version >= 222 and len(b) >= 64 + 12 * n:
                base = 64 + 4 * n
                xs = np.array(struct.unpack('>%df' % n, b[base:base + 4 * n]))
                ys = np.array(struct.unpack('>%df' % n, b[base + 4 * n:base + 8 * n]))
            else:
                xs = np.array(struct.unpack('>%dh' % n, b[64:64 + 2 * n]), float) + left
                ys = np.array(struct.unpack('>%dh' % n, b[64 + 2 * n:64 + 4 * n]), float) + top
            out.append((xs, ys, pos))
    return out


def sheet_label(title):
    t = re.sub(r'Fig\s*\d\w*\s*(i+v?|iv|ii)?', '', title, flags=re.I).strip()
    t = t.strip('() ').replace('  ', ' ')
    return t or title


# condition order for the plots and the group-means sheet (WT, then single, then combined genotypes)
ORDER = {'Fig 1B ii': ['WT', 'Akt1', 'Akt3', 'Akt1Akt3'],
         'Fig 1B iv': ['WT', 'Pten', 'PtenAkt1', 'PtenAkt3', 'PtenAkt1Akt3', 'PtenAkt1Akt2Akt3'],
         'Fig 1C ii': ['WT', 'C57 AKT1 OE', 'C57 AKT3 OE'],
         'Fig 1C iv': ['WT', 'PtenAkt1 AKT1 OE', 'PtenAkt3 AKT3 OE', 'PtenAkt1Akt3 AKT1OE', 'PtenAkt1Akt3 AKT3OE'],
         'Fig 2B':    ['WT', 'Pten', 'PtenAkt1', 'PtenAkt3', 'PtenAkt1Akt3', 'PtenAkt1Akt3 AKT1OE', 'PtenAkt1Akt3 AKT3OE']}


def cond_order(folder, present):
    want = ORDER.get(folder, [])
    return [c for c in want if c in present] + sorted(c for c in present if c not in want)


def display_label(c):
    """'PtenAkt1Akt3 AKT3OE' -> 'Pten;Akt1;Akt3 AKT3OE' (genes separated in the genotype token)."""
    toks = c.split(' ', 1)
    g = re.sub(r'(?<=[a-z0-9])(?=[A-Z][a-z])', ';', toks[0])
    return g + (' ' + toks[1] if len(toks) > 1 else '')


def stacked_label(c, narrow=False):
    """Axis label as in the Prism panels: one gene per line in italics, the over-expressed construct below
    ('AKT1OE'; on two lines, 'AKT1' / 'OE', when the panel has too many groups for it to fit)."""
    if c == 'WT':
        return 'WT'
    toks = c.split(' ', 1)
    lines = ['C57'] if toks[0] == 'C57' else [r'$\mathit{%s}$' % g for g in re.findall(r'Pten|Akt[123]', toks[0])]
    if len(toks) > 1:
        con = toks[1].replace(' ', '')
        lines += [con[:-2], con[-2:]] if narrow and con.endswith('OE') else [con]
    return '\n'.join(lines)


def measure_name(m):
    return {'takt': 'tAKT', 'ps6': 'pS6'}.get(str(m).strip().lower(), str(m))


# ── hand-drawn side ───────────────────────────────────────────────────────────
def _sheet_rows(ws, folder, lab):
    rows = []
    for r in ws.iter_rows(min_row=2, values_only=True):
        if r[1] in (None, '') or not isinstance(r[2], (int, float)) or not isinstance(r[7], (int, float)):
            continue
        rows.append({'folder': folder, 'sheet': lab, 'key': key_of(r[1]), 'file_name': str(r[1]), 'slice': int(r[0]), 'area_um2': float(r[2]),
                     'green': r[3], 'red': r[4], 'farred_raw': float(r[5]), 'color': str(r[6]).strip().upper(), 'norm': float(r[7])})
    return rows


def human_table(folder):
    fdir = os.path.join(FIGS, folder)
    man = (glob.glob(os.path.join(fdir, '*manual quantification*.xlsx')) or [MANUAL_FALLBACK.get(folder)])[0]
    wb = openpyxl.load_workbook(man, read_only=True, data_only=True)
    rows = []
    for ws in wb.worksheets:
        rows += _sheet_rows(ws, folder, sheet_label(ws.title))
    for cands, sheet, lab in MANUAL_EXTRA_SHEETS.get(folder, []):
        src = next((p for p in cands if os.path.isfile(p)), None)
        if src is None:
            print('   NOTE %s: workbook with sheet %r not found; group %s has no hand-traced cells' % (folder, sheet, lab)); continue
        rows += _sheet_rows(openpyxl.load_workbook(src, read_only=True, data_only=True)[sheet], folder, lab)
    hum = pd.DataFrame(rows)
    hum['condition'] = np.where(hum['color'] == 'R', 'WT', hum['sheet'])
    # pixel size per image from the NPZ sets; polygons from the ROI zips
    px = {}
    for p in glob.glob(os.path.join(fdir, '*_ROIs.npz')):
        try:
            px[key_of(p)] = float(np.load(p, allow_pickle=False)['px_um'])
        except Exception:
            pass
    polys = []
    zips = {}                                          # one ROI set per image: the same zip can sit in two sub-folders
    for sub in ('', 'Manual ROI', 'old ROI', 'old roi'):   # Fig 1B ii: 'Manual ROI' (Oct 2026); Fig 1B iv: 'old roi'
        for zp in sorted(glob.glob(os.path.join(fdir, sub, '*_ROI*.zip'))):
            zips.setdefault(key_of(zp), zp)
    for k, zp in zips.items():
        pxk = px.get(k, 0.621)
        for xs, ys, pos in roi_polys(zp):
            rr, cc = sk_polygon(np.clip(ys - 0.5, 0, 4095), np.clip(xs - 0.5, 0, 4095), shape=(4096, 4096))
            if len(rr) == 0:
                continue
            polys.append({'key': k, 'slice': int(pos or 1), 'area_um2': len(rr) * pxk ** 2, 'cx_um': cc.mean() * pxk, 'cy_um': rr.mean() * pxk})
    polys = pd.DataFrame(polys)
    hum['cx_um'] = np.nan; hum['cy_um'] = np.nan; hum['has_poly'] = False
    used = set()
    for tol in (0.03, 0.06):
        for i, h in hum[~hum['has_poly']].iterrows():
            c = polys[(polys['key'] == h['key']) & (polys['slice'] == h['slice']) & (~polys.index.isin(used))]
            if len(c):
                rel = (c['area_um2'] - h['area_um2']).abs() / h['area_um2']; j = rel.idxmin()
                if rel[j] < tol:
                    hum.loc[i, ['cx_um', 'cy_um', 'has_poly']] = [c.loc[j, 'cx_um'], c.loc[j, 'cy_um'], True]; used.add(j)
    return hum


def published_table():
    """The per-cell values of the published study (one Stata data set per figure panel): value, animal, genotype."""
    wb = openpyxl.load_workbook(DATASHEET, read_only=True, data_only=True)
    rows = []
    for folder, (sh, codes) in DS_SHEETS.items():
        for r in list(wb[sh].iter_rows(values_only=True))[1:]:
            if isinstance(r[0], (int, float)) and isinstance(r[1], (int, float)) and isinstance(r[2], (int, float)) and int(r[2]) in codes:
                rows.append({'folder': folder, 'condition': codes[int(r[2])], 'animal': 'animal %02d' % int(r[1]), 'norm': float(r[0])})
    return pd.DataFrame(rows)


# ── Soma Detector side ────────────────────────────────────────────────────────
def archive_types(folder):
    """Which engine produced each image's ROI archive: 'fine-tuned' (v3.0 as released),
    'base model' (zero-shot Cellpose-SAM, first v3.0 builds) or 'classical' (v2.x)."""
    out = {}
    for p in glob.glob(os.path.join(FIGS, folder, '*_ROIs.npz')):
        try:
            d = np.load(p, allow_pickle=False)
            meta = json.loads(str(d['meta_json'])) if 'meta_json' in d else {}
        except Exception:
            meta = {}
        eng = meta.get('engine', 'classical'); model = (meta.get('engine_params') or {}).get('model', '-')
        out[key_of(p)] = ('fine-tuned' if str(model).startswith('cpsam_luikart') else 'base model') if eng == 'cellpose' else 'classical'
    return out


def program_table(folder, root):
    fdir = os.path.join(FIGS, folder); tag = folder.replace(' ', '')
    cls = os.path.join(fdir, 'classified_%s_intensity_scaled_soma_measurements.xlsx' % tag)
    provisional = False
    if not os.path.isfile(cls):
        cls = os.path.join(fdir, 'provisional classification', 'classified_%s_intensity_scaled_soma_measurements.xlsx' % tag); provisional = True
    raw_p = os.path.join(fdir, '%s_soma_measurements.xlsx' % tag)
    g = ga.GroupAnalysisApp(root); g._cre_window.set(WINDOW); g._load_files([cls])
    df = g.df.copy(); df.columns = [str(c).strip() for c in df.columns]
    mean_cols = [c for c in df.columns if c.startswith('Mean ') and not c.endswith('/ Cre-')]
    m = mean_cols[-1][5:]
    df['key'] = df['File'].map(key_of)
    df['KO'] = ~df['Classification'].astype(str).str.strip().str.lower().isin(ga._WT_PHENOTYPE_VALS)
    df['farred_scaled'] = df['Mean ' + m].astype(float)
    df['norm_win'] = df.get('Mean %s / Cre-' % m, np.nan)
    ref_all = df[~df['KO']].groupby('File')['farred_scaled'].mean()
    df['norm_all'] = df['farred_scaled'] / df['File'].map(ref_all)
    # raw (unscaled) far-red mean of the same cell: the raw and scaled workbooks
    # may come from different batch runs (soma numbers differ), so join on the
    # cell's position (file, slice, centroid) rather than its number
    raw = pd.read_excel(raw_p, sheet_name='Cells', header=1); raw.columns = [str(c).strip() for c in raw.columns]
    rm = [c for c in raw.columns if c.startswith('Mean ')][-1]
    for d_ in (df, raw):
        d_['_cx'] = d_['Centroid X (µm)'].astype(float).round(1); d_['_cy'] = d_['Centroid Y (µm)'].astype(float).round(1)
    raw = raw.drop_duplicates(subset=['File', 'Slice', '_cx', '_cy'])[['File', 'Slice', '_cx', '_cy', rm]].rename(columns={rm: 'farred_raw'})
    df = df.merge(raw, on=['File', 'Slice', '_cx', '_cy'], how='left')
    df['cx_um'] = df['Centroid X (µm)'].astype(float); df['cy_um'] = df['Centroid Y (µm)'].astype(float)
    df['measure'] = m; df['provisional'] = provisional
    df['archive'] = df['key'].map(archive_types(folder)).fillna('?')
    return df[['File', 'key', 'Soma #', 'Slice', 'cx_um', 'cy_um', 'Classification', 'Condition', 'Animal', 'KO',
               'farred_raw', 'farred_scaled', 'norm_win', 'norm_all', 'measure', 'provisional', 'archive']].copy()


# ── match + collect ───────────────────────────────────────────────────────────
root = tk.Tk(); root.withdraw()
hum_all, prog_all, pairs = [], [], []
for folder in ALL:
    hum = human_table(folder); prog = program_table(folder, root)
    hum['archive'] = hum['key'].map(archive_types(folder)).fillna('no archive')
    # Soma Detector groups are Group Analysis's own conditions (genotype typed in the
    # detector + Cre construct), translated to the manual-workbook sheet labels by
    # gene content, so the numbers here are exactly what Group Analysis reports.
    sheet_labels = list(hum['sheet'].unique())

    def paper_label(cond):
        if cond == 'Cre-':
            return 'WT'
        geno = re.sub(r'\s*(GFP-\S+\+|Cre\+)\s*$', '', str(cond))
        genes = [g for g in ('Pten', 'Akt1', 'Akt2', 'Akt3') if re.search(g, geno, re.I)]
        base = ''.join(genes) if genes else ('C57' if re.search('C57', geno, re.I) else geno)
        con = 'AKT1OE' if re.search(r'AKT1-?Cre', cond, re.I) else ('AKT3OE' if re.search(r'AKT3-?Cre', cond, re.I) else '')
        want = re.sub(r'\s+', '', base + con).casefold()
        return next((lab for lab in sheet_labels if re.sub(r'\s+', '', lab).casefold() == want), None)
    prog['sheet'] = prog['Condition'].map(paper_label)
    prog['condition'] = np.where(prog['KO'], prog['sheet'], 'WT')
    unmapped = prog.loc[prog['KO'] & prog['sheet'].isna(), 'Condition'].unique()
    if len(unmapped):
        print('   NOTE %s: Soma Detector conditions without a manual-workbook group (excluded): %s' % (folder, list(unmapped)))
    prog['folder'] = folder
    prog['matched_human'] = False; hum['matched_prog'] = False; hum['prog_index'] = -1
    for k, h in hum[hum['has_poly']].groupby('key'):
        p = prog[prog['key'] == k]
        if not len(p):
            continue
        D = np.hypot(h['cx_um'].values[:, None] - p['cx_um'].values[None, :], h['cy_um'].values[:, None] - p['cy_um'].values[None, :])
        D = D + 1e6 * (np.abs(h['slice'].values[:, None] - p['Slice'].values[None, :]) > MAX_DZ)
        ri, ci = linear_sum_assignment(D)
        for i, j in zip(ri, ci):
            if D[i, j] <= MAX_DIST_UM:
                hi, pj = h.index[i], p.index[j]
                hum.loc[hi, 'matched_prog'] = True; hum.loc[hi, 'prog_index'] = pj; prog.loc[pj, 'matched_human'] = True
                hr, pr = hum.loc[hi], prog.loc[pj]
                pairs.append({'folder': folder, 'key': k, 'file': pr['File'], 'animal': pr['Animal'], 'human_sheet': hr['sheet'], 'human_condition': hr['condition'],
                              'human_slice': hr['slice'], 'program_slice': int(pr['Slice']), 'centroid_dist_um': round(float(D[i, j]), 2),
                              'human_farred_raw': hr['farred_raw'], 'program_farred_raw': pr['farred_raw'], 'program_farred_scaled': pr['farred_scaled'],
                              'human_norm': hr['norm'], 'program_norm_win%d' % WINDOW: pr['norm_win'], 'program_norm_all_slices': pr['norm_all'],
                              'human_KO': hr['color'] == 'G', 'program_KO': bool(pr['KO']), 'program_classification': pr['Classification'],
                              'program_condition': pr['condition'], 'measure': pr['measure'], 'archive': pr['archive']})
    hum_all.append(hum); prog_all.append(prog)
    print('%-10s hand-drawn %4d (%d with polygon) | Soma Detector %5d cells (%s) | matched %4d | archives %s' % (folder, len(hum), int(hum['has_poly'].sum()), len(prog), 'PROVISIONAL classification' if prog['provisional'].iloc[0] else 'classified', int(hum['matched_prog'].sum()), prog.groupby('archive')['key'].nunique().to_dict()), flush=True)
root.destroy()
hum_all = pd.concat(hum_all, ignore_index=True); prog_all = pd.concat(prog_all, ignore_index=True); pairs = pd.DataFrame(pairs)
pairs['in_comparison'] = pairs['archive'] == 'fine-tuned'
hum_all['in_comparison'] = hum_all['archive'] == 'fine-tuned'
pub = published_table()
# ── one correction to the published data set (2026-11-30) ─────────────────────
# Datasheet "Figure 1e tAKT" (Fig 1B iv): animals 17, 18 and 19, coded Pten;Akt1, hold value for value and in the same
# order the cells of the Pten;Akt3 animals 22, 23 and 24 (CC123802_011423_3/_4/_5). The hand-traced cells of the group's
# own three mice (manual workbook, sheet PtenAkt1) take their place: 57 values out (38 knockout, 19 WT), 50 in (38
# knockout, 12 WT), 408 -> 401 cells. The data set exactly as printed is kept in sheet 'Published cells (as printed)',
# and farred_mixed_model.py still validates the model on the datasheet as printed.
PUB_FIX = {'Fig 1B iv': {'copied': ['animal 17', 'animal 18', 'animal 19'], 'sheet': 'PtenAkt1',
                         'own': ['CC130622_112822_3', 'CC130622_112822_4', 'CC130622_112822_5']}}
pub_printed = pub.copy()
pub['source'] = 'published datasheet'
for _f, _fx in PUB_FIX.items():
    _mouse = hum_all['key'].str.split('|').str[0]
    _own = hum_all[(hum_all['folder'] == _f) & (hum_all['sheet'] == _fx['sheet']) & _mouse.isin(_fx['own'])]
    _add = pd.DataFrame({'folder': _f, 'condition': _own['condition'].values, 'animal': _mouse[_own.index].values, 'norm': _own['norm'].values,
                         'source': 'hand-traced workbook (in place of %s)' % ', '.join(_fx['copied'])})
    _drop = (pub['folder'] == _f) & pub['animal'].isin(_fx['copied'])
    print('%-10s published data set corrected: %d values of %s out, %d hand-traced values of %s in; %d -> %d cells' % (
        _f, int(_drop.sum()), ', '.join(_fx['copied']), len(_add), ', '.join(_fx['own']), int((pub['folder'] == _f).sum()), int((pub['folder'] == _f).sum()) - int(_drop.sum()) + len(_add)), flush=True)
    pub = pd.concat([pub[~_drop], _add], ignore_index=True)
PW = 'program_norm_win%d' % WINDOW
os.makedirs(OUT, exist_ok=True)

# ── the reference population: hand-picked WT cells vs the Soma Detector's Cre- cells ──
# Both normalize to "WT cells of the same image"; if the raw intensities agree, any
# difference in the normalized values comes from WHICH cells form that reference.
h_ref = hum_all[hum_all['color'] == 'R'].groupby(['folder', 'key'])['farred_raw'].agg(['mean', 'size']).rename(columns={'mean': 'human WT raw mean', 'size': 'human WT n'})
p_ref = prog_all[~prog_all['KO']].groupby(['folder', 'key'])['farred_raw'].agg(['mean', 'size']).rename(columns={'mean': 'program Cre- raw mean (all slices)', 'size': 'program Cre- n'})
ref = h_ref.join(p_ref, how='outer'); ref['ratio program/human reference'] = ref['program Cre- raw mean (all slices)'] / ref['human WT raw mean']
ref = ref.reset_index()
pairs = pairs.merge(ref[['folder', 'key', 'human WT raw mean']], on=['folder', 'key'], how='left')
pairs['program_norm_humanref'] = pairs['program_farred_raw'] / pairs['human WT raw mean']   # Soma Detector cell, hand-picked reference

# ── summary statistics ────────────────────────────────────────────────────────
def agree(g, a, b):
    x, y = g[a].astype(float), g[b].astype(float); ok = np.isfinite(x) & np.isfinite(y)
    r = (y[ok] / x[ok])
    return {'n': int(ok.sum()), 'r': pearson(x, y), 'CCC': ccc(x, y), 'median ratio prog/human': float(np.median(r)) if ok.any() else np.nan,
            'within 25%': float((np.abs(r - 1) <= 0.25).mean()) if ok.any() else np.nan}


comp = pairs[pairs['in_comparison']]
summ = []
groups = [(f, comp[comp['folder'] == f], int((hum_all['in_comparison'] & (hum_all['folder'] == f)).sum())) for f in ALL if (comp['folder'] == f).any()]
groups.append(('all', comp, int(hum_all['in_comparison'].sum())))
for (f, a), g in pairs[~pairs['in_comparison']].groupby(['folder', 'archive']):
    groups.append(('%s - %s archives (not in the comparison)' % (f, a), g, int(((hum_all['folder'] == f) & (hum_all['archive'] == a)).sum())))
for name, g, nh in groups:
    row = {'folder': name, 'images': g.groupby(['folder', 'key']).ngroups, 'human cells': nh,
           'matched': len(g), 'classification agreement': float((g['human_KO'] == g['program_KO']).mean())}
    for lab, a, b in (('raw', 'human_farred_raw', 'program_farred_raw'), ('norm win%d' % WINDOW, 'human_norm', PW), ('norm all-slices', 'human_norm', 'program_norm_all_slices'),
                      ('norm, program cell / HUMAN WT ref', 'human_norm', 'program_norm_humanref')):
        for k, v in agree(g, a, b).items():
            row['%s: %s' % (lab, k)] = v
    summ.append(row)
summ = pd.DataFrame(summ)

# group means per condition: published values, manual-workbook cells, Soma Detector (all cells, and matched cells)
def gmeans(df, val, who):
    out = df.groupby(['folder', 'condition'])[val].agg(['count', 'mean', 'sem']).reset_index()
    out.columns = ['folder', 'condition', '%s n' % who, '%s mean' % who, '%s SEM' % who]
    return out
gm = gmeans(pub, 'norm', 'published').merge(gmeans(hum_all, 'norm', 'human workbook'), on=['folder', 'condition'], how='outer')
gm = gm.merge(gmeans(prog_all[prog_all['condition'].notna()], 'norm_win', 'program (all cells, win%d)' % WINDOW), on=['folder', 'condition'], how='outer')
gm = gm.merge(gmeans(pairs.rename(columns={'program_condition': 'condition'}), PW, 'program (matched cells)'), on=['folder', 'condition'], how='outer')
gm['_o'] = [(ALL.index(f) if f in ALL else 99, cond_order(f, set(gm.loc[gm['folder'] == f, 'condition'])).index(c)) for f, c in zip(gm['folder'], gm['condition'])]
gm = gm.sort_values('_o').drop(columns='_o').reset_index(drop=True)
# sets with archives from more than one engine: the Soma Detector's group means split by the engine of each image's archive
mixed = [f for f in ALL if prog_all.loc[prog_all['folder'] == f, 'archive'].nunique() > 1]
arch = (prog_all[prog_all['folder'].isin(mixed) & prog_all['condition'].notna()]
        .groupby(['folder', 'condition', 'archive']).agg(images=('key', 'nunique'), animals=('Animal', 'nunique'), cells=('norm_win', 'size'),
                                                         cells_with_value=('norm_win', 'count'), mean=('norm_win', 'mean'), sem=('norm_win', 'sem')).reset_index())
anim = prog_all[prog_all['condition'].notna()].groupby(['folder', 'condition', 'Animal'])['norm_win'].mean().reset_index()
anim_h = hum_all.assign(animal=hum_all['key'].str.split('|').str[0]).groupby(['folder', 'condition', 'animal'])['norm'].mean().reset_index()
anim_p = pub.groupby(['folder', 'condition', 'animal'])['norm'].mean().reset_index()

xlsx = os.path.join(OUT, 'human_vs_program_farred_intensity.xlsx')
with pd.ExcelWriter(xlsx) as xw:
    summ.round(3).to_excel(xw, sheet_name='Summary', index=False)
    gm.round(3).to_excel(xw, sheet_name='Group means', index=False)
    arch.round(3).to_excel(xw, sheet_name='Mixed-engine sets by archive', index=False)
    anim.round(3).to_excel(xw, sheet_name='Program per-animal means', index=False)
    anim_h.round(3).to_excel(xw, sheet_name='Human per-animal means', index=False)
    anim_p.round(3).to_excel(xw, sheet_name='Published per-animal means', index=False)
    ref.round(3).to_excel(xw, sheet_name='Per image reference', index=False)
    pairs.round(4).to_excel(xw, sheet_name='Matched cells', index=False)
    hum_all.round(4).to_excel(xw, sheet_name='Human cells', index=False)
    prog_all.round(4).to_excel(xw, sheet_name='Program cells', index=False)
    pub.round(6).to_excel(xw, sheet_name='Published cells', index=False)
    pub_printed.round(6).to_excel(xw, sheet_name='Published cells (as printed)', index=False)

# Prism-ready columns: per figure the published hand-drawn values and the Soma Detector values (+-6 sections) of every group
pr_path = os.path.join(OUT, 'prism_ready_values_Figs7-11.xlsx')
counts = []
with pd.ExcelWriter(pr_path) as xw:
    for folder in ALL:
        cols = {}
        p = prog_all[(prog_all['folder'] == folder) & prog_all['condition'].notna() & prog_all['norm_win'].notna()]
        h = pub[pub['folder'] == folder]
        for c in cond_order(folder, set(h['condition']) | set(p['condition'])):
            for who, d, acol in (('hand', h, 'animal'), ('auto', p, 'Animal')):
                v = d.loc[d['condition'] == c, 'norm' if who == 'hand' else 'norm_win'].astype(float)
                cols['%s %s' % (display_label(c), who)] = v.reset_index(drop=True)
                counts.append({'figure': pfs.PAPER_FIG[folder], 'published panel': folder, 'group': display_label(c), 'data': 'hand-drawn (published)' if who == 'hand' else 'Soma Detector (±%d sections)' % WINDOW,
                               'cells': len(v), 'animals': d.loc[d['condition'] == c, acol].nunique(), 'mean': v.mean(), 'SEM': v.sem()})
        pd.DataFrame(cols).to_excel(xw, sheet_name=pfs.PAPER_FIG[folder], index=False)
    pd.DataFrame(counts).round(4).to_excel(xw, sheet_name='Counts', index=False)

# ── figures ───────────────────────────────────────────────────────────────────
WT_COLOR, KO_COLOR = '#1f77b4', '#d62728'
PANEL_PX = (2400, 1125)            # pixel size of the panel as embedded in the Photoshop figures (smart object)
PANEL_W_IN = 7.0                   # its width in the 300-dpi figure, so 8-pt text prints at 8 pt
PANEL_META_DPI = 150               # resolution recorded in the file, as in the panels first placed in the figures


def strip_panel(ax, df, val, animal_col, folder, title):
    conds = cond_order(folder, set(df['condition'].dropna().unique()))
    rng = np.random.default_rng(0)
    for i, c in enumerate(conds):
        v = df.loc[df['condition'] == c, val].astype(float).dropna()
        ax.scatter(i + rng.uniform(-0.24, 0.24, len(v)), v, s=5, alpha=0.5, color=WT_COLOR if c == 'WT' else KO_COLOR, linewidths=0, zorder=2)
        if len(v):
            ax.errorbar(i, v.mean(), yerr=v.sem(), fmt='_', color='k', markersize=13, markeredgewidth=1.0, capsize=3.5, lw=1.0, zorder=5)
        a = df[df['condition'] == c].groupby(animal_col)[val].mean().dropna()
        ax.scatter(np.full(len(a), i) + 0.36, a, s=16, facecolors='none', edgecolors='k', linewidths=0.8, zorder=6)
    ax.axhline(1.0, color='0.5', ls='--', lw=0.8, zorder=1)
    ax.set_xlim(-0.6, len(conds) - 0.35)
    labels = [stacked_label(c, narrow=len(conds) > 6) for c in conds]
    ax.set_xticks(range(len(conds))); ax.set_xticklabels(labels, fontsize=pfs.FS, linespacing=1.05)
    ax.set_title(title, fontsize=pfs.FS, pad=4, linespacing=1.15)
    return max(lab.count('\n') + 1 for lab in labels)


panel_n = []
for folder in ALL:
    h = pub[pub['folder'] == folder]
    p = prog_all[(prog_all['folder'] == folder) & prog_all['condition'].notna() & prog_all['norm_win'].notna()]
    meas = measure_name(p['measure'].iloc[0]) if len(p) else 'far-red'
    fig_h = PANEL_W_IN * PANEL_PX[1] / PANEL_PX[0]
    fig, ax = plt.subplots(1, 2, figsize=(PANEL_W_IN, fig_h), sharey=True)
    n1 = strip_panel(ax[0], h, 'norm', 'animal', folder, 'Hand-drawn ROIs: %s cells\n%s / mean of the WT cells of the image' % (format(len(h), ','), meas))
    n2 = strip_panel(ax[1], p, 'norm_win', 'Animal', folder, 'Soma Detector ROIs: %s cells%s\n%s / mean of the Cre− cells within ±%d sections' % (format(len(p), ','), ' [provisional classes]' if p['provisional'].iloc[0] else '', meas, WINDOW))
    top = float(np.nanmax(np.r_[h['norm'].values, p['norm_win'].values]))
    ax[0].set_ylim(0, max(2.0, np.ceil(top * 1.03 * 2) / 2)); ax[0].yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax[0].set_ylabel('Normalized %s intensity' % meas, fontsize=pfs.FS_LABEL)
    fig.subplots_adjust(left=0.07, right=0.995, top=1 - 0.40 / fig_h, bottom=(0.13 + 0.125 * max(n1, n2)) / fig_h, wspace=0.05)
    pfs.save(fig, os.path.join(OUT, 'fig_%s_manuscript_style.png' % folder.replace(' ', '')), dpi=PANEL_PX[0] / PANEL_W_IN, size_px=PANEL_PX, tiff=False, meta_dpi=PANEL_META_DPI); plt.close(fig)
    panel_n.append({'figure': pfs.PAPER_FIG[folder], 'published panel': folder, 'hand-drawn cells (published)': len(h), 'hand-drawn animals': h['animal'].nunique(),
                    'Soma Detector cells plotted (with a Cre- reference within ±%d)' % WINDOW: len(p), 'Soma Detector cells classified': int(((prog_all['folder'] == folder) & prog_all['condition'].notna()).sum()),
                    'Soma Detector animals': p['Animal'].nunique(), 'y max': top})
panel_n = pd.DataFrame(panel_n)


def xy_figure(g0, sets, xcol, ycol, xl, yl, fname, titles, color_by=None, ncols=3):
    nrows = int(np.ceil(len(sets) / ncols))
    left, right, wsp, hsp, top_in, bot_in = 0.085, 0.99, 0.30, 0.34, 0.25, 0.52
    side = (right - left) * pfs.FULL_WIDTH_IN / (ncols + (ncols - 1) * wsp)          # square axes
    fig_h = side * (nrows + (nrows - 1) * hsp) + top_in + bot_in
    fig, axes = plt.subplots(nrows, ncols, figsize=(pfs.FULL_WIDTH_IN, fig_h))
    axes = np.atleast_1d(axes).ravel()
    for ax, s in zip(axes, sets):
        g = g0 if s == 'all' else g0[g0['folder'] == s]
        x, y = g[xcol].astype(float), g[ycol].astype(float); ok = np.isfinite(x) & np.isfinite(y)
        if color_by is not None:
            for a, gg in g.groupby(color_by):
                ax.scatter(gg[xcol].astype(float), gg[ycol].astype(float), s=5, alpha=0.6, color=color_by_map[a], linewidths=0, label='%s (n=%d)' % (a, len(gg)))
            ax.legend(fontsize=pfs.FS, loc='lower right', frameon=False, handletextpad=0.2, borderaxespad=0.2)
        elif s == 'all':
            for f in ALL:
                gg = g[g['folder'] == f]
                ax.scatter(gg[xcol].astype(float), gg[ycol].astype(float), s=5, alpha=0.6, color=pfs.SET_COLORS[f], linewidths=0)
        else:
            ax.scatter(x, y, s=5, alpha=0.6, color=pfs.SET_COLORS[s], linewidths=0)
        lim = [0, float(np.nanmax(np.r_[x[ok].values, y[ok].values])) * 1.05 if ok.any() else 1]
        ax.plot(lim, lim, 'k--', lw=0.8); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal', adjustable='box')
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5)); ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_title(titles[s], fontsize=pfs.FS_LABEL, pad=3)
        ax.text(0.04, 0.97, 'n = %d\nr = %.2f\nCCC = %.2f' % (int(ok.sum()), pearson(x, y), ccc(x, y)), transform=ax.transAxes, va='top', ha='left', fontsize=pfs.FS, linespacing=1.1)
    for ax in axes[len(sets):]:
        ax.set_visible(False)
    fig.subplots_adjust(left=left, right=right, top=1 - top_in / fig_h, bottom=bot_in / fig_h, wspace=wsp, hspace=hsp)
    fig.supxlabel(xl, fontsize=pfs.FS_LABEL, y=0.012); fig.supylabel(yl, fontsize=pfs.FS_LABEL, x=0.008)
    pfs.save(fig, os.path.join(OUT, fname)); plt.close(fig)


n_img = comp.groupby('folder')['key'].nunique().to_dict()
titles = {f: pfs.set_name(f) + (' (%d of %d stacks)' % (n_img.get(f, 0), prog_all.loc[prog_all['folder'] == f, 'key'].nunique()) if f in mixed else '') for f in ALL}
titles['all'] = 'All sets'
xy_figure(comp, ALL + ['all'], 'human_norm', PW, 'Hand-drawn ROI: cell / mean of the WT cells of the image', 'Soma Detector: cell / mean of the Cre− cells within ±%d sections' % WINDOW, 'fig_xy_normalized.png', titles)
xy_figure(comp, ALL + ['all'], 'human_farred_raw', 'program_farred_raw', 'Hand-drawn ROI: raw mean intensity (Fiji, 8-bit)', 'Soma Detector: raw mean intensity', 'fig_xy_raw.png', titles)

# archives that are not in the comparison: normalized and raw, points colored by the engine of the archive
color_by_map = {'fine-tuned': '#2ca02c', 'base model': '#ff7f0e', 'classical': '#7f7f7f'}
for folder in mixed:
    g0 = pairs[(pairs['folder'] == folder) & ~pairs['in_comparison']]
    if not len(g0):
        continue
    fig, axes = plt.subplots(1, 2, figsize=(pfs.FULL_WIDTH_IN, 3.6))
    for ax, (tag, xcol, ycol, xl, yl) in zip(axes, (('normalized', 'human_norm', PW, 'Hand-drawn ROI: cell / mean of the WT cells', 'Soma Detector: cell / mean of the Cre− cells (±%d sections)' % WINDOW),
                                                    ('raw', 'human_farred_raw', 'program_farred_raw', 'Hand-drawn ROI: raw mean intensity (Fiji, 8-bit)', 'Soma Detector: raw mean intensity'))):
        for a, g in g0.groupby('archive'):
            ax.scatter(g[xcol].astype(float), g[ycol].astype(float), s=6, alpha=0.6, color=color_by_map.get(a, 'k'), linewidths=0, label='%s archives (n=%d)' % (a, len(g)))
        x, y = g0[xcol].astype(float), g0[ycol].astype(float); ok = np.isfinite(x) & np.isfinite(y)
        lim = [0, float(np.nanmax(np.r_[x[ok].values, y[ok].values])) * 1.05]
        ax.plot(lim, lim, 'k--', lw=0.8); ax.set_xlim(lim); ax.set_ylim(lim); ax.legend(fontsize=pfs.FS, frameon=False, loc='lower right')
        ax.set_title('%s, %s  (n=%d, r=%.2f, CCC=%.2f)' % (pfs.set_name(folder), tag, int(ok.sum()), pearson(x, y), ccc(x, y)), fontsize=pfs.FS_LABEL)
        ax.set_xlabel(xl); ax.set_ylabel(yl)
    fig.tight_layout()
    pfs.save(fig, os.path.join(OUT, 'fig_xy_%s_not_in_comparison.png' % folder.replace(' ', '')), tiff=False); plt.close(fig)

with pd.ExcelWriter(xlsx, mode='a', if_sheet_exists='replace') as xw:
    panel_n.round(3).to_excel(xw, sheet_name='Cells per figure panel', index=False)

pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print('\n=== SUMMARY (fine-tuned archives = the comparison; other archives listed separately) ===')
print(summ.round(3).to_string(index=False))
print('\n=== GROUP MEANS (normalized) ===')
print(gm.round(3).to_string(index=False))
print('\n=== CELLS PER FIGURE PANEL ===')
print(panel_n.round(3).to_string(index=False))
print('\nwritten:', OUT)
