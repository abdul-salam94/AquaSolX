"""The article's final Figure 9 print settings."""
from . import plot_style as style
MM, FULL_MM, PT, KEY_PT = style.MM, style.FULL_WIDTH_MM, style.PT, style.KEY_PT
LW, MS, MEW = style.LINE_WIDTH, style.MARKER_SIZE, style.MARKER_EDGE
KEY_MS, KEY_MEW, SYMBOL_COLOURS = style.KEY_MARKER_SIZE, style.KEY_MARKER_EDGE, style.SYMBOL_COLOURS


def setup(description=None):
    style.setup()
    rc = style.rc()
    rc.update({'xtick.major.size':3.,'ytick.major.size':3.,'xtick.minor.size':1.8,'ytick.minor.size':1.8})
    style.plt.rcParams.update(rc)
    return style.plt


def save(fig, path):
    from matplotlib.transforms import Bbox
    path = path.with_suffix('.png')
    tb = fig.get_tightbbox(fig.canvas.get_renderer())
    box = Bbox([[0.,tb.y0-.03],[fig.get_figwidth(),tb.y1+.03]])
    fig.savefig(path, dpi=600, bbox_inches=box, metadata={'Software':None})
    fig.savefig(path.with_suffix('.pdf'), bbox_inches=box, metadata={'CreationDate':None,'ModDate':None})
    return path
