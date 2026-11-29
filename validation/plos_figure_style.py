"""Shared style for the manuscript panels made by the validation scripts.

PLOS figure requirements (journals.plos.org/ploscompbiol/s/figures): Arial, Times or Symbol
text of 8-12 pt at the published size; width 2.63-7.5 in, height <= 8.75 in; 300-600 dpi;
RGB, no alpha channel, no layers; TIFF with LZW compression.  Every panel is therefore drawn
at its published size so that the text needs no rescaling.

The image sets are named by the figure of THIS paper that shows them; the folders keep the
panel names of the published study (Prina, Goyette et al., Brain 2026).
"""
import os
import matplotlib
from PIL import Image

# folder (panel of the published study) -> figure of this paper
PAPER_FIG = {'Fig 1B ii': 'Fig 7', 'Fig 1B iv': 'Fig 8', 'Fig 1C ii': 'Fig 9', 'Fig 1C iv': 'Fig 10', 'Fig 2B': 'Fig 11'}
SET_COLORS = {'Fig 1B ii': '#1f77b4', 'Fig 1B iv': '#ff7f0e', 'Fig 1C ii': '#2ca02c', 'Fig 1C iv': '#d62728', 'Fig 2B': '#9467bd'}
FULL_WIDTH_IN = 7.5          # PLOS maximum figure width
DPI = 300
FS = 8                       # smallest text allowed by PLOS
FS_LABEL = 9


def set_name(folder):
    """'Fig 1B ii' -> 'Fig 7 set'."""
    return '%s set' % PAPER_FIG.get(folder, folder)


def apply():
    matplotlib.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': FS, 'axes.labelsize': FS_LABEL, 'axes.titlesize': FS_LABEL, 'xtick.labelsize': FS, 'ytick.labelsize': FS,
        'legend.fontsize': FS, 'figure.titlesize': FS_LABEL,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'axes.linewidth': 0.8, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8, 'xtick.major.size': 3, 'ytick.major.size': 3,
        'lines.linewidth': 1.0, 'axes.spines.top': False, 'axes.spines.right': False,
        'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'pdf.fonttype': 42, 'svg.fonttype': 'none'})


def save(fig, png_path, dpi=DPI, size_px=None, tiff=True, meta_dpi=None):
    """Write the panel as an opaque RGB PNG and, beside it, a PLOS-ready TIFF (RGB, LZW, no alpha).
    size_px forces exact pixel dimensions and meta_dpi the resolution recorded in the file; both are
    used for the panels embedded as Photoshop smart objects, which must keep the pixel size and the
    recorded resolution of the file they replace so that their placement in the figure is unchanged."""
    fig.savefig(png_path, dpi=dpi)
    im = Image.open(png_path).convert('RGBA')
    rgb = Image.new('RGB', im.size, 'white'); rgb.paste(im, mask=im.split()[3])
    if size_px and rgb.size != tuple(size_px):
        rgb = rgb.resize(tuple(size_px), Image.LANCZOS)
    rec = meta_dpi or dpi
    rgb.save(png_path, dpi=(rec, rec))
    if tiff:
        rgb.save(os.path.splitext(png_path)[0] + '.tif', compression='tiff_lzw', dpi=(rec, rec))
    return rgb.size
