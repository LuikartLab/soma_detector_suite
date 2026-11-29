r"""The paper's statistical model applied per figure to: (1) the published datasheet (Stata
output reproduced), (2) the manual-quantification workbook cells, (3) the Soma Detector
values (all cells, ±6-section Cre- window; exactly Group Analysis's output), (4) the Soma
Detector values of the matched cells only and, for sets whose ROI archives come from more than
one engine (Fig 1B iv), (5) the Soma Detector cells of the fine-tuned archives only and (6) the
matched cells of the fine-tuned archives only.
Writes sheet 'Mixed model' into the far-red workbook and prints the table."""
import os, sys, re, glob, openpyxl, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(os.path.dirname(ROOT), 'suite')); import mixed_stats as ms
OUT = HERE
X = os.path.join(OUT, 'human_vs_program_farred_intensity.xlsx')
DS = os.path.join(ROOT, 'data', 'published', 'published_datasheets_Fig1-2.xlsx')
# datasheet sheet per figure and genotype code -> condition label used in our workbook
SHEETS = {'Fig 1B ii': ('Figure 1c tAKT controls ', {1: 'WT', 2: 'Akt1', 3: 'Akt3', 4: 'Akt1Akt3'}),
          'Fig 1B iv': ('Figure 1e tAKT', {1: 'WT', 2: 'Pten', 4: 'PtenAkt1Akt2Akt3', 5: 'PtenAkt1', 6: 'PtenAkt3', 7: 'PtenAkt1Akt3'}),
          'Fig 1C ii': ('Figure 1g OE controls', {1: 'WT', 2: 'C57 AKT1 OE', 3: 'C57 AKT3 OE'}),
          'Fig 1C iv': ('Figure 1i OE controls', {1: 'WT', 2: 'PtenAkt1 AKT1 OE', 3: 'PtenAkt3 AKT3 OE', 4: 'PtenAkt1Akt3 AKT1OE', 5: 'PtenAkt1Akt3 AKT3OE'}),
          'Fig 2B':    ('Figure 2 pS6', {1: 'WT', 2: 'Pten', 3: 'PtenAkt1', 4: 'PtenAkt3', 5: 'PtenAkt1Akt3', 6: 'PtenAkt1Akt3 AKT1OE', 7: 'PtenAkt1Akt3 AKT3OE'})}
wb = openpyxl.load_workbook(DS, read_only=True, data_only=True)
hum = pd.read_excel(X, sheet_name='Human cells'); prog = pd.read_excel(X, sheet_name='Program cells'); pairs = pd.read_excel(X, sheet_name='Matched cells')
hum['animal'] = hum['key'].str.split('|').str[0]


def fit(sets, name, y, a, c):
    """Fit the model when the data hold WT and at least one other condition; never abort the run."""
    d = pd.DataFrame({'y': np.asarray(y, float), 'a': np.asarray(a).astype(str), 'c': np.asarray(c).astype(str)}).dropna()
    d = d[d['c'] != 'nan']
    if 'WT' not in set(d['c']) or d['c'].nunique() < 2:
        return
    try:
        sets[name] = ms.genotype_model(d['y'].values, d['a'].values, d['c'].values, reference='WT')
    except Exception as e:                                    # pragma: no cover
        print('   %s / %s: model not fitted (%s)' % (fig, name, e))


rows = []
for fig, (sh, codes) in SHEETS.items():
    # (1) published datasheet: Stata output + our reproduction
    srows = list(wb[sh].iter_rows(values_only=True))
    data = [(float(r[0]), int(r[1]), int(r[2])) for r in srows[1:] if isinstance(r[0], (int, float)) and isinstance(r[1], (int, float)) and isinstance(r[2], (int, float))]
    y, a, g = (np.array(v) for v in zip(*data))
    stata = {}
    for r in srows:
        line = ' '.join(str(x) for x in r[3:] if x is not None)
        m = re.search(r'(\d+) vs 1\s*\|\s*(-?[.\d]+)\s+([.\d]+)\s+(-?[.\d]+)\s+([.\d]+)', line)
        if m and int(m.group(1)) in codes:
            stata[codes[int(m.group(1))]] = tuple(float(m.group(i)) for i in (2, 3, 4, 5))
    sets = {}
    fit(sets, 'paper datasheet (Stata reproduced)', y, a, [codes[c] for c in g])
    # (2) manual workbook cells
    h = hum[hum.folder == fig]
    if len(h):
        fit(sets, 'human workbook cells', h['norm'], h['animal'], h['condition'])
    # (3) Soma Detector, all cells, +-6 window
    p = prog[(prog.folder == fig) & prog['condition'].notna() & prog['norm_win'].notna()]
    fit(sets, 'program, all cells (±6)', p['norm_win'], p['Animal'], p['condition'])
    # (4) Soma Detector, matched cells only
    q = pairs[(pairs.folder == fig) & pairs['program_norm_win6'].notna() & pairs['program_condition'].notna()]
    if len(q):
        fit(sets, 'program, matched cells (±6)', q['program_norm_win6'], q['animal'], q['program_condition'])
    # (5, 6) where the archives of a set come from more than one engine: fine-tuned archives only
    if 'archive' in p.columns and p['archive'].nunique() > 1:
        pf = p[p['archive'] == 'fine-tuned']
        fit(sets, 'program, fine-tuned archives only (±6)', pf['norm_win'], pf['Animal'], pf['condition'])
        qf = q[q['archive'] == 'fine-tuned']
        fit(sets, 'program, matched cells of fine-tuned archives (±6)', qf['program_norm_win6'], qf['animal'], qf['program_condition'])
        hf = h[h['archive'] == 'fine-tuned']
        fit(sets, 'human workbook cells of the images with fine-tuned archives', hf['norm'], hf['animal'], hf['condition'])
    for name, res in sets.items():
        for c in res['contrasts']:
            s = stata.get(c['group'])
            rows.append({'figure': fig, 'data': name, 'contrast': '%s vs WT' % c['group'], 'n cells': c['n_group'], 'n animals': c['animals_group'],
                         'estimate': c['estimate'], 'robust SE': c['se_robust'], 'z': c['z'], 'p (Scheffe)': c['p_scheffe'], 'sig': ms.stars(c['p_scheffe']),
                         'published estimate': s[0] if s else np.nan, 'published z': s[2] if s else np.nan, 'published p (Scheffe)': s[3] if s else np.nan,
                         'N obs': res['n_obs'], 'N animals': res['n_animals'], 'k conditions': res['k'], 'loglik': res['loglik']})
df = pd.DataFrame(rows)
with pd.ExcelWriter(X, mode='a', if_sheet_exists='replace') as xw:
    df.round(4).to_excel(xw, sheet_name='Mixed model', index=False)
for fig in SHEETS:
    d = df[df.figure == fig]
    kinds = list(dict.fromkeys(d['data']))
    print('\n=== %s   (published: Stata xtmixed + Scheffe; same model below)' % fig)
    for c in list(dict.fromkeys(d['contrast'])):
        cells = []
        for k in kinds:
            r = d[(d['contrast'] == c) & (d['data'] == k)]
            cells.append('%+7.3f (p %6.4f, n %4d/%d) ' % (r['estimate'].iloc[0], r['p (Scheffe)'].iloc[0], r['n cells'].iloc[0], r['n animals'].iloc[0]) if len(r) else '%-32s' % '      -')
        pub = d[d['contrast'] == c]
        print('  %-28s' % c + ''.join(cells) + '| published %+7.3f (p %.3f)' % (pub['published estimate'].iloc[0], pub['published p (Scheffe)'].iloc[0]))
    print('  columns: ' + ' | '.join(kinds))
print('\nsheet "Mixed model" written to', X)

# All pairwise contrasts (Scheffe) for the two data sets plotted in panels A and B of Figs 7-11: the published
# hand-drawn values and the Soma Detector values at +-6 sections; added to the Prism-ready workbook for the brackets.
PAPER_FIG = {'Fig 1B ii': 'Fig 7', 'Fig 1B iv': 'Fig 8', 'Fig 1C ii': 'Fig 9', 'Fig 1C iv': 'Fig 10', 'Fig 2B': 'Fig 11'}
PR = os.path.join(OUT, 'prism_ready_values_Figs7-11.xlsx')
pub = pd.read_excel(X, sheet_name='Published cells')
prow = []
for fig in SHEETS:
    for who, d, yc, ac in (('hand-drawn (published)', pub[pub.folder == fig], 'norm', 'animal'),
                           ('Soma Detector (±6 sections)', prog[(prog.folder == fig) & prog['condition'].notna() & prog['norm_win'].notna()], 'norm_win', 'Animal')):
        res = ms.genotype_model(d[yc].values, d[ac].astype(str).values, d['condition'].astype(str).values, reference='WT', pairwise=True)
        for c in res['contrasts']:
            prow.append({'figure': PAPER_FIG[fig], 'published panel': fig, 'data': who, 'contrast': c['contrast'], 'estimate': c['estimate'], 'robust SE': c['se_robust'], 'z': c['z'],
                         'p (Scheffe)': c['p_scheffe'], 'stars': ms.stars(c['p_scheffe']), 'cells': c['n_group'], 'animals': c['animals_group'], 'cells (other group)': c['n_ref'], 'animals (other group)': c['animals_ref']})
with pd.ExcelWriter(PR, mode='a', if_sheet_exists='replace') as xw:
    pd.DataFrame(prow).round(5).to_excel(xw, sheet_name='Pairwise', index=False)
print('sheet "Pairwise" (%d contrasts) written to %s' % (len(prow), PR))
