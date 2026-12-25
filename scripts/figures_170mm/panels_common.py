"""Figure style, panel geometry, export and local panel-letter checks."""
import json, subprocess, sys, colorsys, os, tarfile, glob
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex, LinearSegmentedColormap, to_rgb
from matplotlib.patches import Wedge, PathPatch, Rectangle, Polygon
from matplotlib.path import Path

import os as _os
ROOT = _os.environ.get("AAA_AUDIT_ROOT", ".") + "/"
OUTD = os.path.join(os.path.dirname(os.path.realpath(__file__)), "out") + "/"
SRC = OUTD + "source_data/"
FIG_INPUTS = ROOT + "processed/figure_inputs/"
os.makedirs(SRC, exist_ok=True)
MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
SEM = {"signature": "#0073C2", "signature_nonrep": "#93BDE6", "null": "#9E9E9E", "null_band": "#DADADA", "null_q95": "#3B3B3B",
       "smc": "#F28E2B", "stromal": "#F28E2B", "immune": "#BB4A87",
       "gen_strict": "#20854E", "gen_intermediate": "#4DBB6A", "gen_loose": "#A8DDA0",
       "GSE57691": "#00A1D5", "GSE232911": "#631879", "defect": "#DC0000", "uninformative": "#F0F0F0",
       "ink": "#1B1919", "axis": "#595959"}
STROMAL = {"SMC": "#F28E2B", "Fibroblast": "#B7470B", "Pericyte": "#FAC369", "Endothelial": "#8C5A2B"}
IMMUNE = {"Macrophage/Mono": "#BB4A87", "DC": "#E07BB5", "Neutrophil": "#8E2C6B", "Mast": "#F2A7CF",
          "T": "#7A5195", "NK": "#A98BD1", "B": "#4B2C83", "Plasma": "#D4B9E8"}
CELL = {**STROMAL, **IMMUNE, "Macrophage_Mono": IMMUNE["Macrophage/Mono"]}
FONT = {"letter": 8, "base": 7, "small": 6, "tick": 5.5}
SEQ_SIG = ["#FFFFFF", "#93BDE6", "#0073C2", "#003C67"]
SEQ_GEN = ["#FFFFFF", "#A8DDA0", "#4DBB6A", "#20854E", "#0E4D2B"]
DIV_SI = LinearSegmentedColormap.from_list("stromal_immune_div", [SEM["immune"], "#FFFFFF", SEM["stromal"]])
CMAP_SIG = LinearSegmentedColormap.from_list("sig_ramp", SEQ_SIG)
CMAP_GEN = LinearSegmentedColormap.from_list("gen_ramp", SEQ_GEN)
CMAP_GREY = LinearSegmentedColormap.from_list("grey_ramp", ["#FFFFFF", "#9E9E9E", "#3B3B3B"])
ALLOWED_CMAPS = {"magma_r", "stromal_immune_div", "sig_ramp", "gen_ramp", "grey_ramp"}
_EXTRA = SEQ_SIG + SEQ_GEN + ["#FFFFFF", "#000000"]
ALLOWED = {c.upper() for c in list(SEM.values()) + list(STROMAL.values()) + list(IMMUNE.values()) + _EXTRA}


def setup():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "Nimbus Sans", "DejaVu Sans"],
        "font.size": FONT["base"], "axes.labelsize": FONT["base"], "axes.titlesize": FONT["base"],
        "xtick.labelsize": FONT["tick"], "ytick.labelsize": FONT["tick"], "legend.fontsize": FONT["small"],
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2, "ytick.major.size": 2,
        "xtick.minor.size": 1.2, "ytick.minor.size": 1.2, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SEM["ink"], "axes.labelcolor": SEM["ink"],
        "xtick.color": SEM["ink"], "ytick.color": SEM["ink"], "text.color": SEM["ink"], "axes.titlelocation": "left",
        "axes.titlepad": 3, "axes.titleweight": "regular", "legend.frameon": False, "legend.handlelength": 1.0,
        "legend.borderaxespad": 0.2, "lines.linewidth": 1.0, "lines.markersize": 3, "pdf.fonttype": 42,
        "svg.fonttype": "none", "savefig.dpi": 600, "savefig.bbox": "standard", "figure.dpi": 150,
        "axes.labelpad": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "mathtext.default": "regular",
        "patch.linewidth": 0.5, "hatch.linewidth": 0.5, "axes.facecolor": "none"})


class Canvas:
    """Absolute-mm mosaic. A panel = slot (x, top, w, h); letter at the slot's top-left; one-line takeaway title on the
    same baseline, 3.6 mm to the right of the letter. Axes are placed with rect() in absolute mm."""
    def __init__(self, height_mm, width_mm=180, top_pad=1.2):
        self.W, self.H, self.oy = width_mm, height_mm, top_pad
        self.fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
        self.slots, self.letters, self.titles = {}, {}, {}

    def rect(self, x_mm, top_mm, w_mm, h_mm, **kw):
        top_mm = top_mm + self.oy
        return self.fig.add_axes([x_mm / self.W, 1 - (top_mm + h_mm) / self.H, w_mm / self.W, h_mm / self.H], **kw)

    def panel(self, letter, x, top, w, h, title=None):
        self.slots[letter] = (x, top, w, h); top = top + self.oy
        t = self.fig.text(x / self.W, 1 - top / self.H, letter, fontsize=FONT["letter"], fontweight="bold", ha="left", va="top",
                          color=SEM["ink"])
        self.letters[letter] = t
        if title:
            self.titles[letter] = self.fig.text((x + 3.6) / self.W, 1 - (top + 0.25) / self.H, title, fontsize=FONT["base"],
                                                ha="left", va="top", color=SEM["ink"])
        return x, top, w, h

    def text(self, x_mm, y_mm, s, **kw):
        kw.setdefault("fontsize", FONT["small"])
        return self.fig.text(x_mm / self.W, 1 - (y_mm + self.oy) / self.H, s, **kw)


def text_extent(ax, t):
    """Data-coordinate bbox (x0, x1, y0, y1) of a text artist after a draw."""
    fig = ax.figure; fig.canvas.draw(); bb = t.get_window_extent(fig.canvas.get_renderer())
    inv = ax.transData.inverted(); (x0, y0), (x1, y1) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
    return x0, x1, y0, y1


def italic_ticks(ax, axis="y"):
    for t in (ax.get_yticklabels() if axis == "y" else ax.get_xticklabels()): t.set_fontstyle("italic")


def fmt_p(p, n_perm=None):
    if p < 0.001: return "P < 0.001" if p >= 1e-4 else f"P = {p:.1e}"
    return f"P = {p:.3f}" if p < 0.01 else f"P = {p:.2f}"


def pnum(p):
    """P value digits only (for compact labels)."""
    return fmt_p(p).replace("P = ", "").replace("P ", "")


# ----------------------------------------------------------------------------- circular geometry (compass degrees)
def xy(theta_deg, r):
    """theta: compass degrees (0 = 12 o'clock, clockwise)."""
    t = np.deg2rad(90 - np.asarray(theta_deg, float)); return np.asarray(r) * np.cos(t), np.asarray(r) * np.sin(t)


def circle_axes(ax, R):
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect("equal"); ax.axis("off")


def annulus(ax, t0, t1, r0, r1, **kw):
    """Annular sector from compass t0 to t1 (t1 > t0), radii r0..r1."""
    w = Wedge((0, 0), r1, 90 - t1, 90 - t0, width=r1 - r0, **kw); ax.add_patch(w); return w


def arc_line(ax, t0, t1, r, n=200, **kw):
    th = np.linspace(t0, t1, n); x, y = xy(th, r); return ax.plot(x, y, **kw)[0]


def rot_for(theta):
    """Text rotation (deg) for a radial label at compass theta that reads outward and is never upside down."""
    a = 90 - theta
    a = (a + 180) % 360 - 180
    if a > 90 or a < -90: return a + 180, "right"
    return a, "left"


def tan_rot(theta):
    """Rotation for text tangent to the circle at compass theta (reads left-to-right on top, flipped at bottom)."""
    a = -theta
    if 90 < theta % 360 < 270: a += 180
    return a


def radial_text(ax, theta, r, s, outward=True, **kw):
    rot, ha = rot_for(theta)
    if not outward: ha = "right" if ha == "left" else "left"
    x, y = xy(theta, r)
    return ax.text(x, y, s, rotation=rot, rotation_mode="anchor", ha=ha, va="center", **kw)


def ribbon(ax, a0, a1, b0, b1, r, color, alpha=0.6, lw=0.0, ec="none", z=2, gid=None, n=60):
    """Chord ribbon: arc a0->a1 on radius r, quadratic Bezier to b1 through centre, arc b1->b0, Bezier back."""
    def arcpts(t0, t1): th = np.linspace(t0, t1, n); return np.column_stack(xy(th, r))
    A = arcpts(a0, a1); B = arcpts(b1, b0)
    verts = list(A) + [(0, 0), tuple(B[0])] + list(B[1:]) + [(0, 0), tuple(A[0]), tuple(A[0])]
    codes = [Path.MOVETO] + [Path.LINETO] * (len(A) - 1) + [Path.CURVE3, Path.CURVE3] + [Path.LINETO] * (len(B) - 1) + \
            [Path.CURVE3, Path.CURVE3, Path.CLOSEPOLY]
    p = PathPatch(Path(verts, codes), fc=color, ec=ec, lw=lw, alpha=alpha, zorder=z)
    if gid: p.set_gid(gid)
    ax.add_patch(p); return p


def band(ax, x0, y0a, y0b, x1, y1a, y1b, color, alpha=0.55, ec="none", lw=0, z=2, gid=None, horizontal=True):
    """Sankey band between two vertical stacks (x0 -> x1), cubic Bezier edges; y*a < y*b."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    if not horizontal: verts = [(y, x) for x, y in verts]
    p = PathPatch(Path(verts, codes), fc=color, ec=ec, lw=lw, alpha=alpha, zorder=z)
    if gid: p.set_gid(gid)
    ax.add_patch(p); return p


def kde(x, grid, bw=None):
    from scipy.stats import gaussian_kde
    k = gaussian_kde(x, bw_method=bw); return k(grid)


def gradient_fill(ax, x, y, y0, color, z=1, alpha_top=0.9, alpha_bottom=0.15, gid=None):
    """Area under (x, y) down to baseline y0 filled with a vertical alpha gradient of one colour (no extra hues)."""
    from matplotlib.colors import to_rgba
    poly = ax.fill_between(x, y0, y, color="none", lw=0)
    path = poly.get_paths()[0]
    ymin, ymax = y0, float(np.max(y))
    rgba = np.zeros((64, 1, 4)); rgba[..., :3] = to_rgb(color)
    rgba[:, 0, 3] = np.linspace(alpha_bottom, alpha_top, 64)
    im = ax.imshow(rgba, aspect="auto", origin="lower", extent=[np.min(x), np.max(x), ymin, ymax], zorder=z, interpolation="bicubic")
    im.set_clip_path(path, transform=ax.transData)
    if gid: im.set_gid(gid)
    return im


# ----------------------------------------------------------------------------- QA
def _is_grey(h):
    r, g, b = mpl.colors.to_rgb(h); return max(r, g, b) - min(r, g, b) < 0.02


def _is_reddish(h):
    r, g, b = mpl.colors.to_rgb(h); hh, l, s = colorsys.rgb_to_hls(r, g, b)
    return (hh < 0.03 or hh > 0.97) and s > 0.5 and 0.25 < l < 0.75


def _colours_of(artist):
    out = []
    for gname in ["get_color", "get_facecolor", "get_edgecolor", "get_markerfacecolor", "get_markeredgecolor"]:
        f = getattr(artist, gname, None)
        if f is None: continue
        try: v = f()
        except Exception: continue
        if v is None or (isinstance(v, str) and v in ("none", "None", "auto")): continue
        try:
            arr = np.atleast_2d(mpl.colors.to_rgba_array(v)) if not isinstance(v, str) else np.atleast_2d(mpl.colors.to_rgba(v))
        except Exception: continue
        for c in arr:
            if c[3] == 0: continue
            out.append(to_hex(c[:3]).upper())
    return out


def palette_audit(fig):
    used, bad, red_ok, red_bad = {}, [], [], []
    for ax in fig.axes:
        for a in ax.get_children():
            name = type(a).__name__
            if name == "AxesImage":
                arr = a.get_array()
                if arr is not None and arr.ndim == 3:   # RGBA gradient image: check its single hue
                    c = to_hex(np.asarray(arr)[0, 0, :3]).upper(); used[c] = used.get(c, 0) + 1
                    if c not in ALLOWED and not _is_grey(c): bad.append(f"gradient: {c}")
                    if _is_reddish(c):
                        (red_ok if str(a.get_gid() or "").startswith("defect") else red_bad).append(f"gradient:{c}")
                    continue
            gid0 = str(a.get_gid() or "")
            if gid0.startswith("cmap:"):     # patch coloured through an allowed colormap (e.g. polar heatmap cell)
                if gid0[5:] not in ALLOWED_CMAPS: bad.append(f"{name}: colormap {gid0[5:]}")
                continue
            cm = getattr(a, "get_cmap", None)
            if callable(cm) and getattr(a, "get_array", lambda: None)() is not None:
                if a.get_cmap().name not in ALLOWED_CMAPS: bad.append(f"{name}: colormap {a.get_cmap().name}")
                continue
            if name in ("Spine",): continue
            for c in _colours_of(a):
                if c == "#FFFFFF" and name in ("Rectangle",): continue
                used[c] = used.get(c, 0) + 1
                if c not in ALLOWED and not _is_grey(c): bad.append(f"{name}: {c}")
                if _is_reddish(c):
                    gid = str(a.get_gid() or "")
                    (red_ok if gid.startswith("defect") else red_bad).append(f"{name}:{c}:{gid}")
        for t in ax.texts:
            for c in _colours_of(t):
                if _is_reddish(c) and not str(t.get_gid() or "").startswith("defect"): red_bad.append(f"text:{c}:{t.get_text()[:20]}")
    for t in fig.texts:
        for c in _colours_of(t):
            used[c] = used.get(c, 0) + 1
            if c not in ALLOWED and not _is_grey(c): bad.append(f"fig.text: {c}")
            if _is_reddish(c) and not str(t.get_gid() or "").startswith("defect"): red_bad.append(f"fig.text:{c}")
    return {"colours_used": dict(sorted(used.items(), key=lambda kv: -kv[1])), "off_palette": sorted(set(bad)),
            "red_on_defect_artists": len(red_ok), "red_on_non_defect_artists": sorted(set(red_bad)),
            "pass": not bad and not red_bad}


def banner_audit(fig):
    """publication rule: no section banners / grey background strips. Flags any filled Rectangle patch or axes facecolour that
    spans > 45% of the figure width and is not white/transparent."""
    W = fig.get_figwidth(); hits = []
    for ax in fig.axes:
        bb = ax.get_position()
        fc = mpl.colors.to_rgba(ax.get_facecolor())
        if fc[3] > 0 and to_hex(fc[:3]).upper() != "#FFFFFF" and bb.width > 0.45 and ax.axison:
            hits.append(f"axes facecolor {to_hex(fc[:3])} width {bb.width:.2f}")
        if str(ax.get_gid() or "") == "header": hits.append("header axes present")
        for p in ax.patches:
            if isinstance(p, Rectangle) and p.get_fill():
                c = mpl.colors.to_rgba(p.get_facecolor())
                if c[3] == 0 or to_hex(c[:3]).upper() == "#FFFFFF": continue
                ext = p.get_window_extent(fig.canvas.get_renderer())
                if ext.width / (W * fig.dpi) > 0.45 and ext.height / (fig.get_figheight() * fig.dpi) < 0.05:
                    hits.append(f"wide strip {to_hex(c[:3])} {ext.width / (W * fig.dpi):.2f}W")
    return {"hits": hits, "pass": not hits}


def letter_audit(cv, row_groups, col_groups, tol_pt=1.5):
    fig = cv.fig; fig.canvas.draw(); r = fig.canvas.get_renderer(); k = 72 / fig.dpi
    pos = {}
    for s, t in cv.letters.items():
        bb = t.get_window_extent(r)
        pos[s] = {"x_left_pt": round(bb.x0 * k, 2), "y_top_pt": round(bb.y1 * k, 2)}
    issues = []
    for grp in row_groups:
        ys = [pos[s]["y_top_pt"] for s in grp]
        if max(ys) - min(ys) > tol_pt: issues.append(f"row {grp}: top spread {max(ys)-min(ys):.2f} pt")
    for grp in col_groups:
        xs = [pos[s]["x_left_pt"] for s in grp]
        if max(xs) - min(xs) > tol_pt: issues.append(f"column {grp}: x spread {max(xs)-min(xs):.2f} pt")
    # every letter must lie inside the canvas and not be overdrawn by another panel's axes
    for s, t in cv.letters.items():
        bb = t.get_window_extent(r)
        for ax in fig.axes:
            if not ax.axison: continue
            ab = ax.get_window_extent(r)
            if ab.overlaps(bb) and ab.contains(bb.x0 + 1, bb.y1 - 1): issues.append(f"letter {s} inside an axes frame")
    return {"positions": pos, "row_groups": row_groups, "column_groups": col_groups, "tolerance_pt": tol_pt,
            "issues": sorted(set(issues)), "pass": not issues}


def whitespace_fraction(png, width_mm, thr=235):
    """Fraction of 1-mm cells without ink (grey < 235) after a 1-cell dilation; reported, not gated."""
    from PIL import Image
    from scipy import ndimage
    Image.MAX_IMAGE_PIXELS = None
    a = np.asarray(Image.open(png).convert("L")) < thr; h, w = a.shape; k = w / width_mm
    H, W = int(h / k), int(w / k); cells = np.zeros((H, W), bool)
    for i in range(H):
        rows = a[int(i * k):int((i + 1) * k)]
        for j in range(W): cells[i, j] = rows[:, int(j * k):int((j + 1) * k)].any()
    return round(float(1 - ndimage.binary_dilation(cells, iterations=1).mean()), 3)


def finalize(cv, stem, row_groups, col_groups, comparable=None, legend_md=None, notes=None, extra=None, exemptions=None):
    fig = cv.fig; base = OUTD + stem
    fig.savefig(base + ".pdf"); fig.savefig(base + ".svg"); fig.savefig(base + ".png", dpi=600)
    audit = {"figure": stem, "size_mm": [cv.W, cv.H]}
    audit["panel_letters"] = letter_audit(cv, row_groups, col_groups)
    audit["scope"] = "Panel letters only"
    return audit

def src(df, name):
    p = SRC + name + ".csv"; df.to_csv(p, index=False); return p


def tar_sources(stem, prefix):
    out = OUTD + stem + ".source_data.tar.gz"
    with tarfile.open(out, "w:gz") as tf:
        for f in sorted(glob.glob(SRC + prefix + "*.csv")): tf.add(f, arcname=os.path.basename(f))
    return out


def report(audit):
    print(audit)


def group_label(ax, x0, x1, y, text, color=None, fs=None, lw=0.5, transform=None, **kw):
    """Group label: text over a thin underline rule (no filled banner)."""
    color = color or SEM["ink"]; tr = transform or ax.transData
    ax.plot([x0, x1], [y, y], color=color, lw=lw, transform=tr, clip_on=False, solid_capstyle="butt")
    return ax.text((x0 + x1) / 2, y, text, ha="center", va="bottom", fontsize=fs or FONT["small"], color=color, transform=tr, clip_on=False, **kw)
