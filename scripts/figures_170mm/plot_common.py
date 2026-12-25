"""Figure style, panel geometry, export and local panel-letter checks."""
import json, os, subprocess, sys, re, itertools
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex, to_rgba

import os as _os
ROOT = _os.environ.get("AAA_AUDIT_ROOT", ".")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
SRC = f"{OUT}/source_data"
MM = 1 / 25.4
PT_PER_MM = 72 / 25.4

PAL = json.load(open(f"{ROOT}/figure_study/palette.json"))
S = PAL["semantic_map"]
SEM = {"signature": S["published_signature"], "nonrep": S["non_replicating_signature"], "null": S["matched_random_null"],
       "null_band": S["null_band"], "q95": S["null_q95_line"], "stromal": S["smc_stromal"], "smc": S["smc_stromal"],
       "immune": S["immune"], "strict": S["genetic_strict"], "inter": S["genetic_intermediate"], "loose": S["genetic_loose"],
       "GSE57691": S["cohort_GSE57691"], "GSE232911": S["cohort_GSE232911"], "defect": S["defect_flag"],
       "uninf": S["uninformative_cohort_shade"], "ink": S["text_dark"], "axis": S["axis_grey"]}
SERIES_COLORS = {"signature": "#3273DC", "nonrep": "#A9C3F0", "stromal": "#ED7D31", "smc": "#ED7D31", "immune": "#B5338A",
      "strict": "#22A65A", "inter": "#7CC98C", "loose": "#BFE6C5", "GSE57691": "#1FA2D6", "GSE232911": "#810F7C",
      "defect": "#D93025", "fibro": "#8B5A2B", "teal": "#0E998A"}
STROMAL = PAL["cell_type_families"]["stromal"]
IMMUNE = PAL["cell_type_families"]["immune"]
MARKER = {"GSE57691": "o", "GSE232911": "s"}
FONT = {"letter": 8, "base": 7, "small": 6, "tick": 5.5, "title": 7}

# allowed (non-grey) colours = semantic map + cell-type families + continuous ramps
ALLOWED = set()
for v in list(S.values()) + list(STROMAL.values()) + list(IMMUNE.values()):
    if isinstance(v, str) and v.startswith("#"): ALLOWED.add(v.upper())
for k in ["sequential_signature", "sequential_genetic"]:
    ALLOWED |= {c.upper() for c in PAL["continuous"][k]}
ALLOWED |= {"#003C67", "#FFFFFF", "#000000"}
SIG_RAMP = PAL["continuous"]["sequential_signature"]
ALLOWED |= {c.upper() for c in SIG_RAMP}  # dark end of signature ramp, white, black


def setup():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"],
        "font.size": FONT["base"], "axes.labelsize": FONT["base"], "axes.titlesize": FONT["base"],
        "xtick.labelsize": FONT["tick"], "ytick.labelsize": FONT["tick"], "legend.fontsize": FONT["small"],
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2,
        "ytick.major.size": 2, "xtick.minor.size": 1.2, "ytick.minor.size": 1.2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SEM["ink"], "axes.labelcolor": SEM["ink"],
        "xtick.color": SEM["ink"], "ytick.color": SEM["ink"], "text.color": SEM["ink"], "axes.titlelocation": "left",
        "axes.titlepad": 2.5, "axes.labelpad": 1.5, "legend.frameon": False, "legend.handlelength": 1.0,
        "legend.borderaxespad": 0.2, "legend.handletextpad": 0.4, "legend.labelspacing": 0.25,
        "lines.linewidth": 1.0, "lines.markersize": 3, "pdf.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600, "figure.dpi": 150, "mathtext.default": "regular", "axes.unicode_minus": True,
        "axes.prop_cycle": mpl.cycler(color=[SEM["ink"]])})


class Grid:
    """12-column mm grid (outer margin 2 mm, gutter 3 mm). Panel slots in mm; letters at slot corners."""
    def __init__(self, height_mm, width_mm=180, margin=2.0, gutter=3.0, ncol=12):
        self.W, self.H, self.m, self.g, self.n = width_mm, height_mm, margin, gutter, ncol
        self.cw = (width_mm - 2 * margin - (ncol - 1) * gutter) / ncol
        self.fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
        self.slots, self.letters, self.panel_axes, self.titles = {}, {}, {}, {}

    def x(self, col): return self.m + col * (self.cw + self.g)
    def w(self, span): return span * self.cw + (span - 1) * self.g

    def rect(self, x_mm, top_mm, w_mm, h_mm):
        return [x_mm / self.W, 1 - (top_mm + h_mm) / self.H, w_mm / self.W, h_mm / self.H]

    def axes(self, row_top, height, col, span, letter=None, inner=(9.0, 7.0, 1.0, 4.5), **kw):
        L, B, R, T = inner
        x0, w = self.x(col), self.w(span)
        ax = self.fig.add_axes(self.rect(x0 + L, row_top + T, w - L - R, height - B - T), **kw)
        if letter:
            self.letter(letter, x0, row_top)
            self.slots[letter] = (x0, row_top, w, height)
            self.panel_axes.setdefault(letter, []).append(ax)
        return ax

    def sub_axes(self, letter, x_mm, top_mm, w_mm, h_mm, **kw):
        """Additional axes belonging to an existing panel slot (absolute mm)."""
        ax = self.fig.add_axes(self.rect(x_mm, top_mm, w_mm, h_mm), **kw)
        self.panel_axes.setdefault(letter, []).append(ax)
        return ax

    def letter(self, s, x_mm, top_mm):
        t = self.fig.text(x_mm / self.W, 1 - top_mm / self.H, s, fontsize=FONT["letter"], fontweight="bold",
                          ha="left", va="top", color=SEM["ink"])
        t.set_gid(f"panel_letter_{s}")
        self.letters[s] = t
        return t

    def title(self, letter, text, dx=4.2, cx=None):
        """publication look: short result-statement title on the letter's line, left-aligned right of the letter (cx ignored)."""
        x0, top, w, h = self.slots[letter]
        t = self.fig.text((x0 + dx) / self.W, 1 - (top + 0.35) / self.H, text, fontsize=FONT["title"], ha="left", va="top",
                          color=SEM["ink"])
        t.set_gid(f"panel_title_{letter}")
        self.titles[letter] = t
        return t

    def slot_only(self, letter, row_top, height, col, span):
        """Register a slot + letter for a panel drawn with free axes (schematic)."""
        x0, w = self.x(col), self.w(span)
        self.letter(letter, x0, row_top)
        self.slots[letter] = (x0, row_top, w, height)

    def slot(self, letter, x_mm, top_mm, w_mm, h_mm, title=None, cx=None):
        """Free mm slot (tight mosaic). Letter at slot top-left; centred title."""
        self.letter(letter, x_mm, top_mm)
        self.slots[letter] = (x_mm, top_mm, w_mm, h_mm)
        if title: self.title(letter, title, cx=cx)

    def ax(self, letter, x_mm, top_mm, w_mm, h_mm, **kw):
        """Axes in absolute mm (belongs to an existing slot)."""
        return self.sub_axes(letter, x_mm, top_mm, w_mm, h_mm, **kw)

    def header(self, *a, **k):  # publication: section banners are banned
        raise RuntimeError("header bands are not allowed in publication")

    def _old_header(self, text, row_top, col, span, color, h=3.2):
        x0, w = self.x(col), self.w(span)
        ax = self.fig.add_axes(self.rect(x0, row_top, w, h)); ax.axis("off")
        ax.add_patch(plt.Rectangle((0, 0), 1, 1, color=color, transform=ax.transAxes, lw=0))
        ax.text(0.006, 0.5, text, color="white", fontsize=FONT["small"], fontweight="bold", va="center",
                transform=ax.transAxes)
        ax.set_gid("header_band")
        return ax


def italic_ticks(ax, axis="x"):
    for t in (ax.get_xticklabels() if axis == "x" else ax.get_yticklabels()):
        t.set_fontstyle("italic")


def wilson(k, n, z=1.96):
    k, n = np.asarray(k, float), np.asarray(n, float)
    p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
    den = 1 + z ** 2 / n
    c = (p + z ** 2 / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return p, c - h, c + h


def save(grid, stem):
    os.makedirs(OUT, exist_ok=True)
    f = grid.fig
    paths = {}
    for ext, kw in [("pdf", {}), ("svg", {}), ("png", {"dpi": 600})]:
        p = f"{OUT}/{stem}.{ext}"
        f.savefig(p, bbox_inches=None, **kw)
        paths[ext] = p
    return paths


# ----------------------------------------------------------------------------------------- audit

def _hex(c):
    try:
        r = to_rgba(c)
    except Exception:
        return None
    if r[3] == 0: return None
    return to_hex(r[:3]).upper()


def _is_grey(h):
    r, g, b = int(h[1:3], 16), int(h[3:5], 16), int(h[5:7], 16)
    return max(r, g, b) - min(r, g, b) <= 6


def palette_compliance(fig, defect_ok_gids=()):
    used = {}
    def add(h, where):
        if h is None: return
        used.setdefault(h, set()).add(where)
    for art in fig.findobj():
        name = type(art).__name__
        if isinstance(art, mpl.image.AxesImage) or name in ("QuadMesh",):
            continue  # colormapped data (checked separately by cmap name)
        try:
            if isinstance(art, mpl.text.Text):
                if art.get_text().strip(): add(_hex(art.get_color()), "text")
                bp = art.get_bbox_patch()
                if bp is not None: add(_hex(bp.get_facecolor()), "textbox")
                continue
            if isinstance(art, mpl.lines.Line2D):
                if art.get_visible() and len(art.get_xdata()):
                    add(_hex(art.get_color()), "line")
                    mfc, mec = art.get_markerfacecolor(), art.get_markeredgecolor()
                    if art.get_marker() not in (None, "None", "", " "):
                        add(_hex(mfc), "marker"); add(_hex(mec), "marker")
                continue
            if isinstance(art, mpl.collections.Collection):
                if getattr(art, "get_array", lambda: None)() is not None and art.get_array() is not None:
                    continue
                for c in art.get_facecolors(): add(_hex(c), name)
                for c in art.get_edgecolors(): add(_hex(c), name)
                continue
            if isinstance(art, mpl.patches.Patch):
                if art.get_visible():
                    add(_hex(art.get_facecolor()), "patch"); add(_hex(art.get_edgecolor()), "patch")
        except Exception:
            pass
    bad = sorted(h for h in used if not _is_grey(h) and h not in ALLOWED)
    tint_ok = []
    # allow translucent-looking tints only if they were explicitly listed via ALLOWED; report the rest
    reds = sorted(h for h in used if h == SEM["defect"].upper())
    return {"colours_used": sorted(used), "non_palette_colours": bad, "defect_red_used": bool(reds),
            "defect_red_contexts": sorted(used.get(SEM["defect"].upper(), [])), "pass": len(bad) == 0}


def mpl_text_collisions(fig, ignore_pairs=()):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    hidden = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            drawn = set() if (not ax.axison or not axis.get_visible()) else \
                set(id(t) for tk in axis._update_ticks() for t in (tk.label1, tk.label2) if t.get_visible())
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                for t in (tk.label1, tk.label2):
                    if id(t) not in drawn: hidden.add(id(t))
    texts = [t for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text().strip() and id(t) not in hidden]
    boxes = []
    for t in texts:
        try:
            bb = t.get_window_extent(r)
        except Exception:
            continue
        boxes.append((t, bb))
    figbb = fig.bbox
    out, outside = [], []
    for i, (a, ba) in enumerate(boxes):
        if ba.x0 < figbb.x0 - 1 or ba.x1 > figbb.x1 + 1 or ba.y0 < figbb.y0 - 1 or ba.y1 > figbb.y1 + 1:
            outside.append(a.get_text())
        for b, bb in boxes[i + 1:]:
            # shrink 0.5 px to ignore touching boxes
            if (min(ba.x1, bb.x1) - max(ba.x0, bb.x0) > 0.5) and (min(ba.y1, bb.y1) - max(ba.y0, bb.y0) > 0.5):
                pair = (a.get_text(), b.get_text())
                if pair in ignore_pairs or pair[::-1] in ignore_pairs: continue
                out.append(pair)
    return {"n_text": len(boxes), "overlapping_pairs": out, "outside_figure": outside, "pass": not out and not outside}


def font_sizes(fig):
    sizes = [t.get_fontsize() for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text().strip()]
    return {"min_pt": float(min(sizes)), "max_pt": float(max(sizes)), "distinct": sorted(set(map(float, sizes)))}


def letter_alignment(grid, rows, cols, tol_pt=1.5):
    """rows/cols: lists of lists of letters expected to share baseline / x."""
    fig = grid.fig; fig.canvas.draw(); r = fig.canvas.get_renderer()
    dpi_scale = 72 / fig.dpi
    pos = {}
    for s, t in grid.letters.items():
        bb = t.get_window_extent(r)
        pos[s] = {"x_left_pt": bb.x0 * dpi_scale, "y_top_pt": bb.y1 * dpi_scale,
                  "anchor_x_mm": t.get_position()[0] * grid.W, "anchor_top_mm": (1 - t.get_position()[1]) * grid.H}
    findings = []
    for grp in rows:
        ys = [pos[s]["y_top_pt"] for s in grp]
        sp = max(ys) - min(ys)
        findings.append({"group": grp, "check": "row_top", "spread_pt": round(sp, 3), "pass": sp <= tol_pt})
    for grp in cols:
        xs = [pos[s]["x_left_pt"] for s in grp]
        sp = max(xs) - min(xs)
        findings.append({"group": grp, "check": "col_left", "spread_pt": round(sp, 3), "pass": sp <= tol_pt})
    # each letter must sit at/above-left of its panel's axes tight bbox (incl. labels) and not overlap it
    contain = []
    for s, axs in grid.panel_axes.items():
        if s not in grid.letters: continue
        lb = grid.letters[s].get_window_extent(r)
        x0, top, w, h = grid.slots[s]
        sx0 = x0 / grid.W * fig.bbox.width; sx1 = (x0 + w) / grid.W * fig.bbox.width
        sy1 = (1 - top / grid.H) * fig.bbox.height; sy0 = (1 - (top + h) / grid.H) * fig.bbox.height
        for ax in axs:
            tb = ax.get_tightbbox(r)
            if tb is None: continue
            inside = tb.x0 >= sx0 - 2 and tb.x1 <= sx1 + 2 and tb.y0 >= sy0 - 2 and tb.y1 <= sy1 + 2
            overl = (min(lb.x1, tb.x1) - max(lb.x0, tb.x0) > 0.5) and (min(lb.y1, tb.y1) - max(lb.y0, tb.y0) > 0.5)
            contain.append({"panel": s, "axes_label": ax.get_label(), "tightbbox_within_slot": bool(inside),
                            "excess_mm": [round(v * 25.4 / fig.dpi, 2) for v in (sx0 - tb.x0, tb.x1 - sx1, sy0 - tb.y0, tb.y1 - sy1)],
                            "letter_overlaps_axes_bbox": bool(overl),
                            "letter_left_of_or_equal_axes_bbox": bool(lb.x0 <= tb.x0 + 2)})
    titles = []
    for s, t in getattr(grid, "titles", {}).items():
        tb = t.get_window_extent(r)
        x0, top, w, h = grid.slots[s]
        sx1 = (x0 + w) / grid.W * fig.bbox.width
        titles.append({"panel": s, "title": t.get_text(), "within_slot": bool(tb.x1 <= sx1 + 1)})
    findings.append({"group": list(getattr(grid, "titles", {}).keys()), "check": "titles_within_slot",
                     "spread_pt": 0.0, "pass": all(x["within_slot"] for x in titles), "detail": titles})
    ok = all(f["pass"] for f in findings) and all(c["tightbbox_within_slot"] and not c["letter_overlaps_axes_bbox"]
                                                   and c["letter_left_of_or_equal_axes_bbox"] for c in contain)
    return {"tolerance_pt": tol_pt, "letters": pos, "groups": findings, "panel_containment": contain, "pass": ok}


def rotated_label_check(ax, texts, radius, slot_angles):
    """For radial (rotated) labels sharing one anchor radius in a polar axes: two labels cannot overlap if the
    arc distance between anchors (pt) exceeds the text height (pt). Returns min spacing and pass flag."""
    fig = ax.figure; fig.canvas.draw()
    bb = ax.get_window_extent(); r_pt = radius / ax.get_ylim()[1] * (bb.width / 2) * 72 / fig.dpi
    h_pt = max(t.get_fontsize() for t in texts) if texts else 0
    a = np.sort(np.asarray(slot_angles)); d = np.diff(a) * r_pt if len(a) > 1 else np.array([np.inf])
    return {"n_labels": len(texts), "anchor_radius_pt": round(float(r_pt), 2), "text_height_pt": h_pt,
            "min_arc_spacing_pt": round(float(d.min()), 2), "pass": bool(d.min() > h_pt)}


def whitespace(png, thr=235, block_mm=2.5):
    """Pixel white fraction and empty-zone fraction (share of block_mm x block_mm blocks that are entirely white).
    The 10 reference figures supplied by the user score 0.305-0.477 on this block measure (publication figures: 0.54-0.66);
    pass = within the reference range (<= 0.48)."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    im = np.asarray(Image.open(png).convert("L"))
    white = im >= thr
    H, W = white.shape; b = max(4, int(round(W / 180 * block_mm)))
    hb, wb = H // b, W // b
    blk = white[:hb * b, :wb * b].reshape(hb, b, wb, b).all(axis=(1, 3))
    return {"pixel_white_fraction": round(float(white.mean()), 3), "empty_block_fraction": round(float(blk.mean()), 3),
            "block_mm": block_mm, "target_empty_block_max": 0.48, "reference_range": [0.305, 0.477],
            "pass": bool(blk.mean() <= 0.48)}


def rotated_text_vs_lines(fig, texts, lines, n_interp=60):
    """Exact check that rotated texts do not intersect given Line2D strokes (or each other).
    Each text's rotated rectangle is reconstructed from its unrotated extent; each line is densely interpolated in
    data space and mapped through its transform (handles curved polar segments). Returns min clearance (pt)."""
    from matplotlib.path import Path as _P
    fig.canvas.draw(); r = fig.canvas.get_renderer(); k = 72 / fig.dpi
    polys = []
    for t in texts:
        rot = t.get_rotation(); t.set_rotation(0); bb = t.get_window_extent(r); t.set_rotation(rot)
        w, h = bb.width, bb.height
        ax_ = t.axes; x0, y0 = ax_.transData.transform(t.get_position())
        ha = t.get_ha(); xs = {"left": (0, w), "right": (-w, 0), "center": (-w / 2, w / 2)}[ha]
        rect = np.array([[xs[0], -h / 2], [xs[1], -h / 2], [xs[1], h / 2], [xs[0], h / 2]])
        a = np.deg2rad(rot); R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        polys.append((t.get_text(), rect @ R.T + [x0, y0]))
    segs = []
    for ln in lines:
        xd, yd = np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)
        pts = []
        for i in range(len(xd) - 1):
            tt = np.linspace(0, 1, n_interp)
            pts.append(np.c_[xd[i] + (xd[i + 1] - xd[i]) * tt, yd[i] + (yd[i + 1] - yd[i]) * tt])
        P = ln.get_transform().transform(np.vstack(pts)); segs.append(P)
    hits, min_clear = [], np.inf
    for name, poly in polys:
        path = _P(poly)
        for P in segs:
            inside = path.contains_points(P)
            if inside.any(): hits.append(name)
            # clearance: min distance from stroke points to polygon edges
            d = np.min([np.min(np.abs(np.cross(poly[(j + 1) % 4] - poly[j], P - poly[j])) / np.linalg.norm(poly[(j + 1) % 4] - poly[j]))
                        for j in range(4)])
            min_clear = min(min_clear, d * k)
    tt_hits = []
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            pa, pb = _P(polys[i][1]), _P(polys[j][1])
            if pa.intersects_path(pb, filled=True): tt_hits.append((polys[i][0], polys[j][0]))
    return {"n_texts": len(polys), "n_lines": len(lines), "text_line_hits": sorted(set(hits)), "text_text_hits": tt_hits,
            "pass": not hits and not tt_hits}


def run_audits(grid, stem, rows, cols, align_axes=None, align_ids=None, align_row_groups=None,
               align_col_groups=None, exemptions=(), ignore_pairs=(), pdf_exempt_texts=(), rotated_check=None,
               stroke_check=None):
    fig = grid.fig
    rep = {"figure": stem, "width_mm": round(grid.fig.get_figwidth()*25.4,3), "height_mm": round(grid.fig.get_figheight()*25.4,3)}
    rep["panel_letter_alignment"] = letter_alignment(grid, rows, cols)
    rep["scope"] = "Panel letters only"
    return rep

def write_csv(df, name):
    os.makedirs(SRC, exist_ok=True)
    p = f"{SRC}/{name}.csv"
    df.to_csv(p, index=False)
    return p


# ------------------------------------------------------------------ publication helpers
def tint(hexc, f):
    """Mix hexc with white (f = fraction of white). Registered as an allowed palette-derived tint."""
    r = np.array(to_rgba(hexc)[:3]); c = to_hex(r * (1 - f) + f).upper()
    ALLOWED.add(c); return c


def shade(hexc, f):
    """Mix hexc with black (f = fraction of black). Registered as allowed."""
    r = np.array(to_rgba(hexc)[:3]); c = to_hex(r * (1 - f)).upper()
    ALLOWED.add(c); return c


def ribbon(ax, x0, x1, y0a, y0b, y1a, y1b, **kw):
    """Sankey ribbon between vertical extents [y0a,y0b] at x0 and [y1a,y1b] at x1 (cubic Bezier edges)."""
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.CLOSEPOLY]
    pp = PathPatch(Path(verts, codes), **kw); ax.add_patch(pp); return pp


def tern_xy(a, b, c):
    """Ternary -> cartesian. a = bottom-left vertex, b = bottom-right vertex, c = top vertex (fractions sum to 1)."""
    a, b, c = map(np.asarray, (a, b, c)); s = a + b + c
    a, b, c = a / s, b / s, c / s
    return b + c / 2, c * np.sqrt(3) / 2


def write_src(df, name):
    os.makedirs(SRC, exist_ok=True)
    p = f"{SRC}/{name}.csv"; df.to_csv(p, index=False); return p
