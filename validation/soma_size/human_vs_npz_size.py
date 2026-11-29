r"""Soma size: the hand-traced Fiji ROI polygons vs the curated Soma Detector v3.0 ROI archives
(*_ROIs.npz), for every image of the published Fig 1/2 image sets that has both.
Cells are paired by centroid (<= 6 um, within 3 planes, one-to-one).  Output:
this folder (workbook and figures).  Input: ../data/<image set>/.  Run with the Python
environment of the suite (see ../../requirements.txt): python human_vs_npz_size.py"""
import os, re, sys, glob, json, zipfile, struct, collections
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
from skimage.draw import polygon as sk_polygon
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import plos_figure_style as pfs; pfs.apply()      # Arial, 8-9 pt at the published size, this paper's figure numbers

def ccc(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3:
        return float('nan')
    mx, my = x.mean(), y.mean()
    cov = ((x - mx) * (y - my)).mean()
    return 2 * cov / (x.var() + y.var() + (mx - my) ** 2)


def roi_polys(zip_path):
    """ImageJ polygon/freehand/traced ROIs -> list of (xs, ys, slice)."""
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


HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(os.path.dirname(HERE), 'data')            # one folder per image set
OUT  = HERE
FOLDERS = ['Fig 1B ii', 'Fig 1B iv', 'Fig 1C ii', 'Fig 1C iv', 'Fig 2B']
MAX_DIST_UM, MAX_DZ = 6.0, 3


def in_comparison(engine, model):
    """The comparison is of hand tracing against the released v3.0 engine: only ROI archives
    produced by the fine-tuned Cellpose-SAM weights count.  Archives from the classical (v2.x)
    engine or from the zero-shot base weights are scored too, but reported separately
    (sheet 'Archives not in comparison') until they are re-curated."""
    return engine == 'cellpose' and str(model).startswith('cpsam_luikart')


def key_of(name):
    """Animal_date_section plus the acquisition index (…_01 / …_02): the human
    zip and the NPZ of one image differ elsewhere in the name (case, 'Cre')."""
    toks = os.path.basename(name).split('_')
    idx = next((t for t in reversed(toks) if re.fullmatch(r'\d{2}', t)), '')
    return '_'.join(toks[:3]) + ('|' + idx if idx else '')


def labels_from_name(name):
    toks = os.path.basename(name).split('_')
    geno = toks[3] if len(toks) > 3 else '?'
    m = re.search(r'pRubiG(AKT1Cre|AKT3Cre|AKT1|AKT3|Cre)', name, re.I)
    con = m.group(1) if m else '?'
    stain = 'pS6' if 'pS6' in name else ('tAKT' if 'tAKT' in name else '?')
    return geno, con, stain


def genotype_plain(meta):
    runs = meta.get('genotype_runs') or []
    try:
        return ''.join(r[0] if isinstance(r, (list, tuple)) else str(r.get('text', '')) for r in runs)
    except Exception:
        return ''


rows, unmatched, per_image = [], [], []
for folder in FOLDERS:
    fdir = os.path.join(FIGS, folder)
    npzs = {key_of(p): p for p in sorted(glob.glob(os.path.join(fdir, '*_ROIs.npz')))}
    zips = {}
    for sub in ('', 'Manual ROI', 'old ROI', 'old roi'):   # Fig 1B ii: 'Manual ROI' (Oct 2026); Fig 1B iv: 'old roi'
        for p in sorted(glob.glob(os.path.join(fdir, sub, '*_ROI*.zip'))):
            zips.setdefault(key_of(p), p)
    for key in sorted(set(npzs) & set(zips)):
        d = np.load(npzs[key], allow_pickle=False)
        px = float(d['px_um']); shape = tuple(int(v) for v in d['stack_shape'])
        nz, ny, nx = shape[-3], shape[-2], shape[-1]
        if px > 1.0:
            per_image.append({'folder': folder, 'key': key, 'note': 'skipped: 10x scan (px %.2f um)' % px}); continue
        meta = json.loads(str(d['meta_json'])) if 'meta_json' in d else {}
        engine = meta.get('engine', 'classical (no meta)'); model = (meta.get('engine_params') or {}).get('model', '-')
        fine = in_comparison(engine, model)
        geno, con, stain = labels_from_name(npzs[key]); animal = meta.get('animal_id') or key
        acc = [k for k in range(len(d['ch_idx'])) if not d['rejected'][k]]
        P = np.array([[float(d['cx'][k]), float(d['cy'][k])] for k in acc]).reshape(-1, 2)
        pz = np.array([int(d['z'][k]) for k in acc]); pa = np.array([float(d['area_um2'][k]) for k in acc])
        psrc = [str(d['source'][k]) for k in acc]; pch = [int(d['ch_idx'][k]) for k in acc]
        polys = roi_polys(zips[key])
        H, hz, hmask = [], [], []
        for xs, ys, pos in polys:
            rr, cc = sk_polygon(np.clip(ys - 0.5, 0, ny - 1), np.clip(xs - 0.5, 0, nx - 1), shape=(ny, nx))
            m = np.zeros((ny, nx), bool); m[rr, cc] = True
            if m.sum() == 0:
                continue
            H.append([cc.mean(), rr.mean()]); hz.append(max(0, min(nz - 1, (pos or 1) - 1))); hmask.append(m)
        H = np.array(H).reshape(-1, 2); hz = np.array(hz)
        matched = {}
        if len(H) and len(P):
            D = np.hypot(H[:, None, 0] - P[None, :, 0], H[:, None, 1] - P[None, :, 1]) * px
            D = D + 1e6 * (np.abs(hz[:, None] - pz[None, :]) > MAX_DZ)
            ri, ci = linear_sum_assignment(D)
            matched = {int(i): int(j) for i, j in zip(ri, ci) if D[i, j] <= MAX_DIST_UM}
        # rejected NPZ cells: an unmatched human cell with one of these nearby was
        # circled in Fiji but rejected during the NPZ curation (the two human
        # passes disagree); with none nearby the detector never offered the cell
        rej = [k for k in range(len(d['ch_idx'])) if d['rejected'][k]]
        R = np.array([[float(d['cx'][k]), float(d['cy'][k])] for k in rej]).reshape(-1, 2)
        rz = np.array([int(d['z'][k]) for k in rej])
        n_manual = 0
        for i in range(len(H)):
            h_area = hmask[i].sum() * px ** 2
            base = {'folder': folder, 'image': key, 'animal': animal, 'genotype': geno, 'construct': con, 'stain': stain,
                    'engine': engine, 'model': model, 'in_comparison': fine,
                    'human_slice': int(hz[i]) + 1, 'human_area_um2': round(h_area, 1)}
            j = matched.get(i)
            if j is None:
                near_rej = False
                if len(R):
                    dr = np.hypot(R[:, 0] - H[i, 0], R[:, 1] - H[i, 1]) * px
                    near_rej = bool(np.any((dr <= MAX_DIST_UM) & (np.abs(rz - hz[i]) <= MAX_DZ)))
                unmatched.append({**base, 'reason': 'rejected in NPZ curation' if near_rej else 'not offered by detector'}); continue
            k = acc[j]; nm = d['mask_%d' % k].astype(bool)
            inter = np.logical_and(nm, hmask[i]).sum(); uni = np.logical_or(nm, hmask[i]).sum()
            n_manual += psrc[j] == 'manual'
            rows.append({**base, 'npz_soma_index': k, 'npz_channel': pch[j] + 1, 'npz_source': psrc[j], 'npz_slice': int(pz[j]) + 1,
                         'npz_area_um2': round(pa[j], 1), 'ratio_npz_over_human': round(pa[j] / h_area, 3),
                         'dz_planes': int(pz[j]) - int(hz[i]), 'centroid_dist_um': round(float(D[i, j]), 2),
                         'IoU_xy': round(inter / uni, 3) if uni else 0.0})
        per_image.append({'folder': folder, 'key': key, 'engine': engine, 'model': model, 'in_comparison': fine, 'human_cells': len(H),
                          'matched': len(matched), 'npz_accepted': len(acc), 'matched_manual': n_manual,
                          'note': '' if fine else 'not in the comparison: %s archive' % ('base-model (zero-shot)' if engine == 'cellpose' else 'classical-engine')})
        print('%-10s %-24s human %3d matched %3d of %3d accepted NPZ cells (%s%s)' % (folder, key, len(H), len(matched), len(acc), engine, '' if fine else '; NOT in comparison'), flush=True)

df_all = pd.DataFrame(rows); un_all = pd.DataFrame(unmatched); pi = pd.DataFrame(per_image)
df = df_all[df_all['in_comparison']].reset_index(drop=True); un = un_all[un_all['in_comparison']].reset_index(drop=True)
dfx = df_all[~df_all['in_comparison']].reset_index(drop=True); unx = un_all[~un_all['in_comparison']].reset_index(drop=True)
os.makedirs(OUT, exist_ok=True)


def summarize(g):
    h, n = g['human_area_um2'].values.astype(float), g['npz_area_um2'].values.astype(float)
    r = n / h; diff = n - h
    return pd.Series({'matched cells': len(g), 'median ratio': np.median(r), 'mean ratio': r.mean(), 'CCC': ccc(h, n) if len(g) > 2 else np.nan,
                      'r': np.corrcoef(h, n)[0, 1] if len(g) > 2 else np.nan, 'bias um2': diff.mean(), 'LoA low': diff.mean() - 1.96 * diff.std(ddof=1) if len(g) > 2 else np.nan,
                      'LoA high': diff.mean() + 1.96 * diff.std(ddof=1) if len(g) > 2 else np.nan,
                      'within 15%': (np.abs(r - 1) <= 0.15).mean(), 'within 25%': (np.abs(r - 1) <= 0.25).mean(),
                      'median IoU': g['IoU_xy'].median(), 'plane within 1': (g['dz_planes'].abs() <= 1).mean(),
                      'human median area': np.median(h), 'npz median area': np.median(n), 'manual NPZ cells': (g['npz_source'] == 'manual').mean()})


tot_h = len(df) + len(un)
summ = {'overall': summarize(df)}
for f, g in df.groupby('folder'):
    summ[f] = summarize(g)
summ = pd.DataFrame(summ).T
# recall per folder
rec = pd.concat([df.assign(m=1), un.assign(m=0)]).groupby('folder')['m'].agg(human_cells='size', matched='sum')
rec['recall'] = rec['matched'] / rec['human_cells']; rec.loc['overall'] = [tot_h, len(df), len(df) / tot_h]
summ = summ.join(rec, how='left')
by_geno = df.groupby(['folder', 'genotype', 'construct']).apply(summarize).reset_index()
by_animal = df.groupby(['folder', 'animal']).apply(summarize).reset_index()
df['size bin'] = pd.cut(df['human_area_um2'], [0, 100, 150, 200, 250, 1e9], labels=['<100', '100-150', '150-200', '200-250', '>=250'])
by_size = df.groupby('size bin', observed=True).apply(summarize).reset_index()
by_engine = df.groupby('engine').apply(summarize).reset_index()
# archives that are scored but kept out of the comparison (classical engine, base weights)
if len(dfx):
    excl = dfx.groupby(['folder', 'engine', 'model']).apply(summarize).reset_index()
    recx = pd.concat([dfx.assign(m=1), unx.assign(m=0)]).groupby(['folder', 'engine', 'model'])['m'].agg(human_cells='size', matched='sum').reset_index()
    recx['recall'] = recx['matched'] / recx['human_cells']
    nimg = pi[~pi['in_comparison'].fillna(True).astype(bool)].groupby(['folder', 'engine', 'model']).size().rename('images').reset_index()
    excl = nimg.merge(recx, on=['folder', 'engine', 'model']).merge(excl, on=['folder', 'engine', 'model'])
else:
    excl = pd.DataFrame()

xlsx = os.path.join(OUT, 'human_vs_npz_soma_size.xlsx')
with pd.ExcelWriter(xlsx) as xw:
    summ.round(3).to_excel(xw, sheet_name='Summary')
    by_geno.round(3).to_excel(xw, sheet_name='By genotype', index=False)
    by_animal.round(3).to_excel(xw, sheet_name='By animal', index=False)
    by_size.round(3).to_excel(xw, sheet_name='By cell size', index=False)
    by_engine.round(3).to_excel(xw, sheet_name='By NPZ engine', index=False)
    pi.to_excel(xw, sheet_name='Per image', index=False)
    df.to_excel(xw, sheet_name='Matched cells', index=False)
    un.to_excel(xw, sheet_name='Unmatched human cells', index=False)
    if len(excl):
        excl.round(3).to_excel(xw, sheet_name='Archives not in comparison', index=False)
        dfx.to_excel(xw, sheet_name='Not in comparison - matched', index=False)
        unx.to_excel(xw, sheet_name='Not in comparison - unmatched', index=False)

# figures (drawn at the published size: 7.5 in wide, 300 dpi; PNG plus a PLOS-ready TIFF)
order = [f for f in FOLDERS if f in set(df['folder'])]
fig, ax = plt.subplots(1, 2, figsize=(pfs.FULL_WIDTH_IN, 3.5))
for f in order:
    g = df[df['folder'] == f]
    ax[0].scatter(g['human_area_um2'], g['npz_area_um2'], s=5, alpha=0.6, linewidths=0, color=pfs.SET_COLORS.get(f, 'k'), label='%s (n = %d)' % (pfs.set_name(f), len(g)))
lim = [0, max(df['human_area_um2'].max(), df['npz_area_um2'].max()) * 1.05]
ax[0].plot(lim, lim, 'k--', lw=0.8); ax[0].set_xlim(lim); ax[0].set_ylim(lim); ax[0].set_aspect('equal', adjustable='box')
ax[0].set_xlabel('Hand-traced area (µm²)'); ax[0].set_ylabel('Soma Detector area (µm²)')
ax[0].legend(loc='lower right', frameon=False, handletextpad=0.1, borderaxespad=0.2, markerscale=1.8)
ax[0].text(0.03, 0.97, 'CCC = %.3f\nmedian ratio = %.3f' % (summ.loc['overall', 'CCC'], summ.loc['overall', 'median ratio']), transform=ax[0].transAxes, va='top', ha='left', fontsize=pfs.FS)
mean_a = (df['human_area_um2'] + df['npz_area_um2']) / 2; diff = df['npz_area_um2'] - df['human_area_um2']
for f in order:
    g = df[df['folder'] == f]
    ax[1].scatter(mean_a[g.index], diff[g.index], s=5, alpha=0.6, linewidths=0, color=pfs.SET_COLORS.get(f, 'k'))
b, s = diff.mean(), diff.std(ddof=1)
for y, ls in ((b, '-'), (b - 1.96 * s, '--'), (b + 1.96 * s, '--')):
    ax[1].axhline(y, color='k', ls=ls, lw=0.8)
ax[1].set_xlabel('Mean of the two areas (µm²)'); ax[1].set_ylabel('Soma Detector − hand-traced (µm²)')
ax[1].text(0.97, 0.97, ('bias = %+.1f µm²\n95%% limits of agreement = %.0f to %+.0f µm²' % (b, b - 1.96 * s, b + 1.96 * s)).replace('-', '−'), transform=ax[1].transAxes, va='top', ha='right', fontsize=pfs.FS)
fig.tight_layout(w_pad=1.5); pfs.save(fig, os.path.join(OUT, 'fig_area_scatter_bland_altman.png')); plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(pfs.FULL_WIDTH_IN, 3.1))
bp = ax[0].boxplot([df.loc[df['folder'] == f, 'ratio_npz_over_human'] for f in order], tick_labels=[pfs.set_name(f) for f in order], showfliers=True, widths=0.55,
                   flierprops=dict(marker='o', markersize=2.5, markeredgewidth=0.6), medianprops=dict(color='#d62728', lw=1.2), boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
ax[0].axhline(1, color='k', ls='--', lw=0.8); ax[0].set_ylabel('Area ratio (Soma Detector / hand-traced)'); ax[0].set_ylim(0.4, 1.8)
ax[1].scatter(df['human_area_um2'], df['ratio_npz_over_human'], s=5, alpha=0.5, linewidths=0, color='#444'); ax[1].axhline(1, color='k', ls='--', lw=0.8)
ax[1].set_xlabel('Hand-traced area (µm²)'); ax[1].set_ylabel('Area ratio (Soma Detector / hand-traced)'); ax[1].set_ylim(0.4, 1.8)
fig.tight_layout(w_pad=1.5); pfs.save(fig, os.path.join(OUT, 'fig_ratio_by_folder_and_size.png')); plt.close(fig)

print('\n=== SUMMARY ===')
print(summ[['human_cells', 'matched', 'recall', 'median ratio', 'CCC', 'bias um2', 'within 15%', 'within 25%', 'median IoU', 'plane within 1', 'manual NPZ cells']].round(3).to_string())
print('\nby cell size:'); print(by_size[['size bin', 'matched cells', 'median ratio', 'CCC', 'within 25%', 'median IoU', 'plane within 1']].round(3).to_string(index=False))
print('\nby engine:'); print(by_engine[['engine', 'matched cells', 'median ratio', 'CCC', 'within 25%', 'median IoU']].round(3).to_string(index=False))
print('\nby genotype/construct:'); print(by_geno[['folder', 'genotype', 'construct', 'matched cells', 'median ratio', 'CCC', 'within 25%']].round(3).to_string(index=False))
print('\nimages in the comparison per folder:', pi[pi['in_comparison'].fillna(False).astype(bool)].groupby('folder').size().to_dict(), '| unmatched reasons:', un['reason'].value_counts().to_dict())
if len(excl):
    print('\nARCHIVES NOT IN THE COMPARISON (classical engine / base weights):')
    print(excl[['folder', 'engine', 'model', 'images', 'human_cells', 'matched', 'recall', 'median ratio', 'CCC', 'within 15%', 'within 25%', 'median IoU', 'plane within 1']].round(3).to_string(index=False))
print('\nwritten:', xlsx)
