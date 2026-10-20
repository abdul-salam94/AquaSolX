"""
Figure layout: panels, keys inside the panels, keys at the bottom, overlap check
===============================================================================

The layout every figure uses, after the shared style of plot_style.py:

    * panels on an absolute inch grid at the printed width; the saved file is
      the printed width exactly and its height is cropped to what is drawn;
    * one symbol per source for a whole figure, different within every panel
      group (a gas row, a gas panel, or the whole figure);
    * each panel's source key goes inside the panel: its upper-left corner is
      searched over the panel (the four corners first, then a 41 x 41 scan,
      top to bottom, right to left) for a spot that covers no model line,
      data symbol or panel text; when the key's own panel has no clean spot
      the y axis is extended upward (15, 30, 45, 60 % of its range), the long
      names are broken after the year, and then the key may move to, or be
      split with, the row's other panel;
    * the colour key (temperature, gas, NaCl level) once under the panels, and
      a colour bar under it where the figure has one;
    * before saving, no two texts, tick labels, keys or insets may overlap and
      no key may cover a plotted symbol or line point; a figure that breaks
      this, or spills outside the printed width, is not written (an error).
"""

from __future__ import annotations

import numpy as np

from pipeline import plot_style as ps

# =============================================================================
# Configuration
# =============================================================================

#: inch margins of the panel grid
LEFT_IN, GAP_IN, RIGHT_IN, TOP_IN, VGAP_IN = 0.66, 0.86, 0.12, 0.25, 0.62
CANVAS_HEIGHT_IN = 40.0          # tall canvas; save() crops the height to what is drawn
CROP_PAD_IN = 0.03
KEY_HEADROOM = (0.0, 0.15, 0.3, 0.45, 0.6)   # y axis extended upward to make room for a key
KEY_SCAN = 40                    # the key search scans the panel in 1/40 steps
CLASH_BOX = 10 ** 6              # covering a panel text or key outweighs any number of line points


def grid(plt, n_rows: int, n_cols: int, aspect: float, width_mm: float = ps.FULL_WIDTH_MM, left_in: float = LEFT_IN,
         gap_in: float = GAP_IN, right_in: float = RIGHT_IN, top_in: float = TOP_IN, vgap_in: float = VGAP_IN):
    """A figure at the printed width with n_rows x n_cols panels of the given aspect (height / width)."""
    W, H = width_mm * ps.MM, CANVAS_HEIGHT_IN
    fig = plt.figure(figsize=(W, H))
    w = (W - left_in - right_in - (n_cols - 1) * gap_in) / n_cols
    h = w * aspect
    axes = np.empty((n_rows, n_cols), dtype=object)
    for i in range(n_rows):
        top = H - top_in - i * (h + vgap_in)
        for j in range(n_cols):
            axes[i, j] = fig.add_axes([(left_in + j * (w + gap_in)) / W, (top - h) / H, w / W, h / H])
    return fig, axes


def share_labels(axes, x_label: str, y_label: str) -> None:
    """The x-axis title only under the bottom visible panel of each column, the y-axis title only on the left."""
    n_rows, n_cols = axes.shape
    for j in range(n_cols):
        shown = [i for i in range(n_rows) if axes[i, j].get_visible()]
        for i in shown:
            axes[i, j].set_xlabel(x_label if i == shown[-1] else "")
    for i in range(n_rows):
        for j in range(n_cols):
            axes[i, j].set_ylabel(y_label if j == 0 else "")


# =============================================================================
# One symbol per source
# =============================================================================

def figure_symbols(groups, coloured: bool = False) -> tuple[dict, list]:
    """One symbol per source for a whole figure.

    groups = [(tag, {source: points drawn})], one entry per panel group whose
    symbols must differ (tag None: the whole figure). Sources are taken in the
    order of their first group, then by points drawn (largest first), then by
    name; each gets the lowest symbol not used by a source it shares a group
    with. Returns (style, entries): style maps source -> (marker, colour or
    None); entries = [(marker, colour, text)], text = the source plus the tags
    of the groups it appears in, "Name (A, B)".
    """
    first, total, tags = {}, {}, {}
    for k, (tag, counts) in enumerate(groups):
        for src, n in counts.items():
            first.setdefault(src, k)
            total[src] = total.get(src, 0) + n
            tags.setdefault(src, [])
            if tag is not None and tag not in tags[src]:
                tags[src].append(tag)
    order = sorted(first, key=lambda s: (first[s], -total[s], s))
    index: dict = {}
    for s in order:
        taken = {index[o] for o in index if any(s in c and o in c for _t, c in groups)}
        i = 0
        while i in taken:
            i += 1
        if i >= len(ps.MARKERS):
            raise RuntimeError(f"more than {len(ps.MARKERS)} symbols needed in one figure")
        index[s] = i

    def colour(i):
        return ps.SYMBOL_COLOURS[i % len(ps.SYMBOL_COLOURS)] if coloured else None

    style = {s: (ps.MARKERS[index[s]], colour(index[s])) for s in order}
    entries = [(ps.MARKERS[index[s]], colour(index[s]), s + (" (" + ", ".join(tags[s]) + ")" if tags[s] else ""))
               for s in order]
    return style, entries


def group_entries(entries, tag: str) -> list:
    """The entries of one panel group, with the tag list removed from the text."""
    out = []
    for marker, colour, text in entries:
        head, sep, tail = text.rpartition(" (")
        if sep and tail.endswith(")") and tag in tail[:-1].split(", "):
            out.append((marker, colour, head))
    return out


def symbol_handles(plt, entries, colour_default="0.25", filled=False, ms=5.0, mew=None):
    """Key handles and texts for figure_symbols entries."""
    handles, texts = [], []
    for marker, colour, text in entries:
        c = colour or colour_default
        handles.append(plt.Line2D([], [], ls="none", marker=marker, ms=ms, mfc=c if filled else "none",
                                  mec="0.15" if filled else c,
                                  mew=mew if mew is not None else (0.4 if filled else 0.9)))
        texts.append(text)
    return handles, texts


# =============================================================================
# Source keys inside the panels
# =============================================================================

def panel_keys(ax) -> list:
    """Every key on the panel: the axes legend and the keys added as artists."""
    from matplotlib.legend import Legend

    keys = [a for a in ax.artists if isinstance(a, Legend)]
    if ax.get_legend() is not None:
        keys.append(ax.get_legend())
    return keys


def obstacles(ax):
    """Display-space points and boxes a key must not touch: every line vertex (straight segments
    densified), every symbol, insets, keys, texts and patches drawn in panel coordinates."""
    pts = []
    for ln in ax.get_lines():
        x, y = ln.get_xdata(orig=False), ln.get_ydata(orig=False)
        try:
            xy = np.column_stack([np.asarray(x, float), np.asarray(y, float)])
        except (TypeError, ValueError):
            continue
        xy = xy[np.isfinite(xy).all(axis=1)]
        if not len(xy):
            continue
        d = ln.get_transform().transform(xy)
        if ln.get_linestyle() not in ("None", "none", "") and len(d) > 1:
            d = np.vstack([np.linspace(a, b, max(2, int(np.hypot(*(b - a)) / 2.0))) for a, b in zip(d[:-1], d[1:])])
        pts.append(d)
    pts = np.vstack(pts) if pts else np.zeros((0, 2))
    renderer = ax.figure.canvas.get_renderer()
    boxes = [child.get_tightbbox(renderer) for child in ax.child_axes]
    boxes += [k.get_window_extent(renderer) for k in panel_keys(ax) if k.get_visible()]
    boxes += [t.get_window_extent(renderer) for t in ax.texts]
    boxes += [p.get_window_extent(renderer) for p in ax.patches if p.get_transform() == ax.transAxes]
    return pts, boxes


def _clash(bb, pts, boxes, pad: float) -> int:
    x0, y0, x1, y1 = bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad
    n = 0
    if len(pts):
        n += int(((pts[:, 0] >= x0) & (pts[:, 0] <= x1) & (pts[:, 1] >= y0) & (pts[:, 1] <= y1)).sum())
    n += CLASH_BOX * sum(1 for b in boxes if b.x0 < x1 and x0 < b.x1 and b.y0 < y1 and y0 < b.y1)
    return n


def _key_legend(ax, handles, texts, ncols, anchor):
    """A key added as an artist, so one panel can carry two keys (its own and a neighbour's)."""
    from matplotlib.legend import Legend

    leg = Legend(ax, handles, texts, loc="upper left", bbox_to_anchor=anchor, bbox_transform=ax.transAxes,
                 ncols=ncols, frameon=False, fontsize=ps.KEY_PT, labelspacing=0.2, handletextpad=0.3,
                 handlelength=1.0, borderpad=0.0, borderaxespad=0.0, columnspacing=0.8)
    leg.set_zorder(5)
    ax.add_artist(leg)
    return leg


def _place(ax, handles, texts, ncols_options=(1, 2)):
    """The best spot of one key in one panel: (key, covered samples, ncols); the first clean spot wins."""
    from matplotlib.transforms import Bbox

    renderer = ax.figure.canvas.get_renderer()
    dpi = ax.figure.dpi
    pad = ps.KEY_MARKER_SIZE * dpi / 72.0
    inset = 0.4 * ps.KEY_PT * dpi / 72.0
    pts, boxes = obstacles(ax)
    axbb = ax.get_window_extent(renderer)
    best = None
    for ncols in ncols_options:
        if ncols > len(texts):
            continue
        probe = _key_legend(ax, handles, texts, ncols, (0.0, 1.0))
        pbb = probe.get_window_extent(renderer)
        w, h = pbb.width, pbb.height
        probe.remove()
        if w > axbb.width - 2 * inset or h > axbb.height - 2 * inset:
            continue
        x_lo, x_hi = axbb.x0 + inset, axbb.x1 - inset - w
        y_lo, y_hi = axbb.y0 + inset + h, axbb.y1 - inset          # upper edge of the key
        corners = [(x_hi, y_hi), (x_lo, y_hi), (x_hi, y_lo), (x_lo, y_lo)]
        scan = [(x_hi - (x_hi - x_lo) * i / KEY_SCAN, y_hi - (y_hi - y_lo) * j / KEY_SCAN)
                for j in range(KEY_SCAN + 1) for i in range(KEY_SCAN + 1)]
        for x, y in corners + scan:
            n = _clash(Bbox([[x, y - h], [x + w, y]]), pts, boxes, pad)
            if best is None or n < best[0]:
                best = (n, ncols, x, y)
            if n == 0:
                break
        if best and best[0] == 0:
            break
    if best is None:
        return None, 10 ** 12, 0
    n, ncols, x, y = best
    leg = _key_legend(ax, handles, texts, ncols, ((x - axbb.x0) / axbb.width, (y - axbb.y0) / axbb.height))
    return leg, n, ncols


def _search_keys(axes, handles, texts, final: bool):
    """The whole key in one panel of the group first (each in turn), then split in consecutive
    blocks over 2, 3, ... neighbouring panels. Returns (placed, clean); when not clean and not
    final nothing stays on the axes; when final the least covered placement stays."""

    def blocks(n_split):
        size = -(-len(texts) // n_split)
        return [list(range(i * size, min(len(texts), (i + 1) * size))) for i in range(n_split)]

    def put(n_split, start):
        placed, total = [], 0
        for ax, chunk in zip(axes[start:start + n_split], blocks(n_split)):
            if chunk:
                leg, n, _nc = _place(ax, [handles[i] for i in chunk], [texts[i] for i in chunk])
                placed.append((ax, leg))
                total += n
        return placed, total

    best = None
    for n_split in range(1, len(axes) + 1):
        for start in range(len(axes) - n_split + 1):
            placed, total = put(n_split, start)
            if total == 0:
                return placed, True
            if best is None or total < best[0]:
                best = (total, n_split, start)
            for _ax, leg in placed:
                if leg is not None:
                    leg.remove()
    if not final:
        return [], False
    return put(best[1], best[2])[0], False


def inside_key(axes, handles, texts) -> None:
    """The group's source key inside its panels' empty space (no frame, 1 or 2 columns).

    Tries, in order: the names as given, then long names broken after the year; for each, the
    y axis extended upward by each KEY_HEADROOM share of its original range (data untouched);
    the key's own panel (the first) alone first, then the whole group. A key that fits nowhere
    is an error; a key left over a line or symbol is caught by the overlap check at saving."""
    if not texts:
        return
    axes = list(axes)
    original = [ax.get_ylim() for ax in axes]
    wrapped = [t.replace("), ", "),\n", 1) for t in texts]
    variants = [list(texts)] + ([wrapped] if wrapped != list(texts) else [])
    subsets = [axes[:1]] + ([axes] if len(axes) > 1 else [])
    placed = []
    for g, group in enumerate(subsets):
        for v, variant in enumerate(variants):
            for headroom in KEY_HEADROOM:
                for ax, (lo, hi) in zip(axes, original):
                    if ax not in group:
                        ax.set_ylim(lo, hi)
                    elif ax.get_yscale() == "log":
                        ax.set_ylim(lo, hi * (hi / lo) ** headroom)
                    else:
                        ax.set_ylim(lo, hi + (hi - lo) * headroom)
                final = g == len(subsets) - 1 and v == len(variants) - 1 and headroom == KEY_HEADROOM[-1]
                placed, done = _search_keys(group, handles, variant, final=final)
                if done:
                    return
    if any(leg is None for _ax, leg in placed):
        raise RuntimeError("a source key does not fit inside its panels")


# =============================================================================
# Keys and colour bar under the panels
# =============================================================================

def bottom_key(fig, blocks, fontsize=None, gap_in: float = 0.12, **kwargs):
    """Keys stacked under the lowest panel, each spanning the panels' full width.

    blocks = [(handles, texts, ncols, title or None)], top to bottom. Returns the keys."""
    fontsize = ps.PT if fontsize is None else fontsize
    renderer = fig.canvas.get_renderer()
    shown = [ax for ax in fig.axes if ax.get_visible()]
    top = min(ax.get_tightbbox(renderer).y0 for ax in shown) / fig.bbox.height
    x0 = min(ax.get_position().x0 for ax in shown)
    x1 = max(ax.get_position().x1 for ax in shown)
    legends = []
    for handles, texts, ncols, title in blocks:
        y = top - gap_in / fig.get_figheight()
        leg = fig.legend(handles, texts, loc="upper left", bbox_to_anchor=(x0, y, x1 - x0, 0.0), mode="expand",
                         ncols=ncols, fontsize=fontsize, frameon=False, handletextpad=0.4, columnspacing=1.0,
                         labelspacing=0.3, borderaxespad=0.0, title=title, title_fontsize=fontsize,
                         alignment="left", **kwargs)
        legends.append(leg)
        top = leg.get_window_extent(renderer).y0 / fig.bbox.height
    return legends


def bottom_colorbar(fig, above, mappable, label: str, height_in: float = 0.09, gap_in: float = 0.12):
    """A horizontal colour bar once at the bottom, under the key `above`, half the panels' width."""
    renderer = fig.canvas.get_renderer()
    shown = [ax for ax in fig.axes if ax.get_visible() and ax.get_label() != "<colorbar>"]
    x0 = min(ax.get_position().x0 for ax in shown)
    x1 = max(ax.get_position().x1 for ax in shown)
    y_top = above.get_window_extent(renderer).y0 / fig.bbox.height
    h = height_in / fig.get_figheight()
    cax = fig.add_axes((x0 + 0.25 * (x1 - x0), y_top - gap_in / fig.get_figheight() - h, 0.5 * (x1 - x0), h))
    cax.set_label("<colorbar>")
    fig.colorbar(mappable, cax=cax, orientation="horizontal", label=label)
    return cax


# =============================================================================
# Overlap check and saving
# =============================================================================

def _items(fig):
    """[(name, box, kind, panel)] for every visible text, tick label, key and inset."""
    renderer = fig.canvas.get_renderer()
    out = []
    for ax in [a for a in fig.axes if a.get_visible()]:
        name = f"panel {fig.axes.index(ax)} {ax.get_title(loc='left') or ax.get_label()!r}"
        texts = [("title", ax.title), ("left title", ax._left_title), ("right title", ax._right_title),
                 ("x label", ax.xaxis.label), ("y label", ax.yaxis.label),
                 ("x offset", ax.xaxis.get_offset_text()), ("y offset", ax.yaxis.get_offset_text())]
        texts += [(f"text {t.get_text()!r}", t) for t in ax.texts]
        for kind, axis in (("x tick", ax.xaxis), ("y tick", ax.yaxis)):
            lo, hi = sorted(axis.get_view_interval())
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                for lab in (tk.label1, tk.label2):
                    if lab.get_visible() and lab.get_text() and lo - 1e-12 <= tk.get_loc() <= hi + 1e-12:
                        texts.append((f"{kind} {lab.get_text()!r}", lab))
        for label, t in texts:
            if t.get_visible() and t.get_text():
                out.append((f"{name} {label}", t.get_window_extent(renderer), "text", ax))
        for leg in panel_keys(ax):
            if leg.get_visible():
                out.append((f"{name} key", leg.get_window_extent(renderer), "legend", ax))
        for child in ax.child_axes:
            out.append((f"{name} inset", child.get_tightbbox(renderer), "inset", ax))
    for i, leg in enumerate(fig.legends):
        out.append((f"figure key {i}", leg.get_window_extent(renderer), "legend", None))
    return out


def overlaps(fig) -> list[str]:
    """Every pair of rendered items that overlap, and every key or inset covering plotted points."""
    items = [it for it in _items(fig) if it[1].width > 0 and it[1].height > 0]
    hits = [f"{a[0]} <-> {b[0]}" for i, a in enumerate(items) for b in items[i + 1:] if a[1].overlaps(b[1])]
    for name, bb, kind, owner in items:
        if kind in ("legend", "inset") and owner is not None:
            pts, _boxes = obstacles(owner)
            if len(pts):
                inside = (pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)
                if inside.any():
                    hits.append(f"{name} covers {int(inside.sum())} plotted points")
    return hits


def save(fig, path) -> None:
    """Write the PNG at the printed width exactly, height cropped to the drawing; fails (nothing
    written) on an overlap or a drawing that spills outside the width."""
    import matplotlib.pyplot as plt
    from matplotlib.transforms import Bbox

    W = fig.get_figwidth()
    renderer = fig.canvas.get_renderer()
    hits = overlaps(fig)
    if hits:
        plt.close(fig)
        raise RuntimeError(f"{path.name}: overlapping items: " + " | ".join(hits[:20]))
    tb = fig.get_tightbbox(renderer)
    if tb.x0 < -1e-3 or tb.x1 > W + 1e-3:
        plt.close(fig)
        raise RuntimeError(f"{path.name}: drawing spills outside the {W / ps.MM:.0f} mm width "
                           f"({tb.x0:.3f}..{tb.x1:.3f} in)")
    box = Bbox([[0.0, tb.y0 - CROP_PAD_IN], [W, tb.y1 + CROP_PAD_IN]])
    fig.savefig(path, dpi=ps.DPI, bbox_inches=box, metadata={"Software": None})
    plt.close(fig)

