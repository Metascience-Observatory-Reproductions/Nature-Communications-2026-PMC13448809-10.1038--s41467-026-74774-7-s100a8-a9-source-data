"""Compare the Source Data values with the published Fig. 5G, 5K and Supplementary Fig. 1E, 1G, 1H, 1I.

Reads the two PDFs in sources/ (see extract_figure_points.py), figure_points.csv,
source_data.csv and compare.csv (run replay.py and extract_figure_points.py first).

* Calibration: the y-axis tick marks of each panel, read from the PDF (extract_figure_points.py).
  Nothing is fitted to the data.
* Pairing: within each group, plotted dots and file values are both sorted by value and paired in
  order. A file value "has a plotted dot" when the pair differs by at most TOL_PT points on the
  page (dot diameters are 1.6-2.3 pt), converted to axis units per panel.
* Bars and error bars: the plotted bar top is compared with the group mean, and the plotted
  error-bar half-length with the group's SD and SEM, all recomputed from the file.
* Counts go to figure_comparison.csv.
* Images:
  - overlays/figure_5_replot.png, overlays/figure_S1_replot.png (committed): each panel replotted
    from the Source Data on the figure's own axis limits, with the dot, bar and error-bar
    positions measured from the PDF. No part of the published figure is reproduced in them.
  - sources/overlays_local/figure_*_overlay.png (not committed: the article's licence,
    CC BY-NC-ND 4.0, does not allow sharing adapted material): the published panels, and the
    same panels with the Source Data values drawn on top.
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymupdf

import extract_figure_points as efp

HERE = Path(__file__).resolve().parent
TOL_PT = 0.3
ZOOM = 6                                  # pixels per PDF point for the local overlays

SHEET = {"Fig. 5": "Fig5", "Supplementary Fig. 1": "Supplementary Fig.1"}
FIGURES = {
    "5": dict(name="Fig. 5", panels=["Fig. 5G", "Fig. 5K"],
              units={"Fig. 5G": "ng/mL", "Fig. 5K": "s"},
              labels={"Fig. 5G": "Plasma S100A8/A9 (ng/mL)", "Fig. 5K": "Tail bleeding time (s)"},
              crop=(330, 258, 530, 478)),
    "S1": dict(name="Supplementary Fig. 1",
               panels=["Supplementary Fig. 1E", "Supplementary Fig. 1G", "Supplementary Fig. 1H",
                       "Supplementary Fig. 1I"],
               units={"Supplementary Fig. 1E": "a.u.", "Supplementary Fig. 1G": "fold",
                      "Supplementary Fig. 1H": "fold", "Supplementary Fig. 1I": "ng/mL"},
               labels={"Supplementary Fig. 1E": "TLR4/β-actin ratio",
                       "Supplementary Fig. 1G": "S100A8 mRNA (fold vs Ctrl)",
                       "Supplementary Fig. 1H": "S100A9 mRNA (fold vs Ctrl)",
                       "Supplementary Fig. 1I": "BM S100A8/A9 (ng/mL)"},
               crop=(100, 495, 500, 600)),
}


def load():
    pts = list(csv.DictReader(open(HERE / "figure_points.csv", encoding="utf-8")))
    src = list(csv.DictReader(open(HERE / "source_data.csv", encoding="utf-8")))
    cmp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    reproduced = {(r["sheet"], r["excel_row"]) for r in cmp}   # replay.py exits 0 only if all match
    return pts, src, reproduced


def calibration(cfg):
    """Tick-based map value -> PDF y, from the same tick marks extract_figure_points.py reads."""
    page = pymupdf.open(cfg["pdf"])[cfg["page"]]
    box = cfg["box"]
    dr = [d for d in page.get_drawings() if efp.inside(d["rect"], box)]
    axis = min((d for d in dr if d["type"] == "s" and d["rect"].width < 0.05
                and d["rect"].height > 40), key=lambda d: d["rect"].x0)
    ax_x = axis["rect"].x0
    ty = sorted((d["rect"].y0 for d in dr if d["type"] == "s" and d["rect"].height < 0.05
                 and 1.0 < d["rect"].width < 2.0 and abs(d["rect"].x1 - ax_x) < 0.2), reverse=True)
    y0, y1, v0, v1 = ty[0], ty[-1], cfg["ticks"][0], cfg["ticks"][-1]
    return (lambda v: y0 + (np.asarray(v) - v0) * (y1 - y0) / (v1 - v0)), (y1 - y0) / (v1 - v0)


def panel_data(pn, pts, src, reproduced):
    fig = "Fig. 5" if pn.startswith("Fig. 5") else "Supplementary Fig. 1"
    letter = pn[-1]
    cfg = next(c for c in efp.PANELS if c["panel"] == pn)
    groups = []
    for g in cfg["groups"]:
        cells = [r for r in src if r["Sheet"] == SHEET[fig] and r["Panel"] == letter
                 and r["Group/Condition"] == g]
        vals = np.array([float(r["Raw_Value"]) for r in cells])
        rep = np.array([(r["Sheet"], r["Excel_row"]) in reproduced for r in cells])
        mine = [p for p in pts if p["panel"] == pn and p["group"] == g]
        dots = [p for p in mine if p["kind"] == "dot"]
        one = {p["kind"]: p for p in mine if p["kind"] != "dot"}
        groups.append(dict(group=g, values=vals, reproduced=rep,
                           dot_x=np.array([float(p["x_pt"]) for p in dots]),
                           dot_y=np.array([float(p["y_pt"]) for p in dots]),
                           dot_v=np.array([float(p["value"]) for p in dots]),
                           bar_x=float(one["bar_top"]["x_pt"]), bar_v=float(one["bar_top"]["value"]),
                           eb_top=float(one["error_bar_top"]["value"]),
                           eb_bot=float(one["error_bar_bottom"]["value"])))
    return cfg, groups


def compare(pn, cfg, groups):
    to_y, pt_per_unit = calibration(cfg)
    tol = TOL_PT / abs(pt_per_unit)
    n_vals = n_with = n_dots = n_unpaired = 0
    max_dot = max_bar = 0.0
    eb_kind = []
    for g in groups:
        v, d = np.sort(g["values"]), np.sort(g["dot_v"])
        n_vals += len(v)
        n_dots += len(d)
        k = min(len(v), len(d))
        diff = np.abs(v[:k] - d[:k])
        n_with += int((diff <= tol).sum())
        n_unpaired += len(d) - int((diff <= tol).sum())
        max_dot = max(max_dot, float(diff.max()))
        m = g["values"].mean()
        sd = g["values"].std(ddof=1)
        sem = sd / np.sqrt(len(g["values"]))
        max_bar = max(max_bar, abs(g["bar_v"] - m))
        half = (g["eb_top"] - g["eb_bot"]) / 2
        eb_kind.append("SD" if abs(half - sd) < abs(half - sem) else "SEM")
        g.update(mean=m, sd=sd, sem=sem, half=half)
    kinds = sorted(set(eb_kind))
    return dict(panel=pn, unit="", tolerance=f"{tol:.3g}", file_values=n_vals,
                reproduced_values=int(sum(g["reproduced"].sum() for g in groups)),
                plotted_dots=n_dots, file_values_with_dot=n_with, dots_without_file_value=n_unpaired,
                max_abs_dot_diff=f"{max_dot:.3g}", max_abs_bar_diff=f"{max_bar:.3g}",
                error_bar_matches="mean ± " + "/".join(kinds) + f" ({eb_kind.count(kinds[0])} of "
                                  f"{len(eb_kind)} groups)" if len(kinds) > 1 else f"mean ± {kinds[0]}",
                error_bar_half_lengths="; ".join(f"{g['group']} {g['half']:.4g} (SD {g['sd']:.4g}, "
                                                  f"SEM {g['sem']:.4g})" for g in groups))


def draw_groups(ax, groups, xs, width, value_to_plot, measured=True):
    for x, g in zip(xs, groups):
        for v, rep in zip(g["values"], g["reproduced"]):
            ax.plot([x - width, x + width], [value_to_plot(v)] * 2, color="red" if rep else "blue",
                    lw=0.9, zorder=3)
        ax.plot([x], [value_to_plot(g["mean"])], marker="D", mfc="none", mec="black", ms=5, zorder=4)
        for s, ls in ((g["sd"], "--"), (g["sem"], "-")):
            for v in (g["mean"] - s, g["mean"] + s):
                ax.plot([x - width * 0.6, x + width * 0.6], [value_to_plot(v)] * 2, color="darkorange",
                        lw=1.2, ls=ls, zorder=4)


def replot(key, fig_cfg, data, rows):
    n = len(fig_cfg["panels"])
    fig, axes = plt.subplots(1, n, figsize=(max(8.0, 3.2 * n), 5.0))
    axes = np.atleast_1d(axes)
    for ax, pn in zip(axes, fig_cfg["panels"]):
        cfg, groups = data[pn]
        xs = np.arange(len(groups))
        for x, g in zip(xs, groups):
            # measured from the PDF: dots (grey circles, jitter kept), bar top, error-bar ends
            jit = (g["dot_x"] - g["bar_x"]) / 8.0
            ax.scatter(x + 0.35 + jit, g["dot_v"], s=14, facecolors="none", edgecolors="grey", lw=0.8,
                       zorder=2)
            ax.plot([x + 0.2, x + 0.5], [g["bar_v"]] * 2, color="grey", lw=2, zorder=2)
            ax.plot([x + 0.35] * 2, [g["eb_bot"], g["eb_top"]], color="grey", lw=1, zorder=2)
        draw_groups(ax, groups, xs - 0.15, 0.14, lambda v: v)
        ax.set_xticks(xs)
        ax.set_xticklabels([g["group"].replace(" + ", "\n+ ") for g in groups], fontsize=7)
        ax.set_ylim(cfg["ticks"][0] - 0.03 * (cfg["ticks"][-1] - cfg["ticks"][0]),
                    cfg["ticks"][-1] * 1.05)
        ax.set_yticks(cfg["ticks"])
        ax.set_ylabel(fig_cfg["labels"][pn], fontsize=8)
        r = next(r for r in rows if r["panel"] == pn)
        ax.set_title(f"{pn}\n{r['file_values_with_dot']} of {r['file_values']} file values have a\n"
                     f"plotted dot within ±{r['tolerance']} {fig_cfg['units'][pn]}", fontsize=8)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color="red", lw=1.5, label="Source Data value reproduced by R set.seed(123)"),
               Line2D([], [], marker="D", mfc="none", mec="black", ls="none", label="mean of the file values"),
               Line2D([], [], color="darkorange", ls="--", label="mean ± SD (file)"),
               Line2D([], [], color="darkorange", ls="-", label="mean ± SEM (file)"),
               Line2D([], [], marker="o", mfc="none", mec="grey", ls="none",
                      label="dot position measured from the published PDF"),
               Line2D([], [], color="grey", lw=2, label="bar top and error bar measured from the PDF")]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=7, frameon=False)
    fig.suptitle(f"{fig_cfg['name']}: replotted from the Source Data (left in each group)\n"
                 "next to the marks measured from the published figure (right, grey)", fontsize=9)
    fig.tight_layout(rect=(0, 0.14, 1, 0.93))
    out = HERE / "overlays" / f"figure_{key}_replot.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"wrote {out.relative_to(HERE)}")


def local_overlay(key, fig_cfg, data, rows):
    cfg0 = data[fig_cfg["panels"][0]][0]
    page = pymupdf.open(cfg0["pdf"])[cfg0["page"]]
    x0, y0, x1, y1 = fig_cfg["crop"]
    pix = page.get_pixmap(matrix=pymupdf.Matrix(ZOOM, ZOOM), clip=pymupdf.Rect(x0, y0, x1, y1))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]
    fig, axes = plt.subplots(1, 2, figsize=(2 * img.shape[1] / 150, img.shape[0] / 150 + 0.8), dpi=150)
    for ax in axes:
        ax.imshow(img, extent=(x0, x1, y1, y0))
        ax.set_axis_off()
    ax = axes[1]
    worst = 0.0
    for pn in fig_cfg["panels"]:
        cfg, groups = data[pn]
        to_y, _ = calibration(cfg)
        for g in groups:
            bw = 3.2
            for v, rep in zip(g["values"], g["reproduced"]):
                ax.plot([g["bar_x"] - bw, g["bar_x"] + bw], [to_y(v)] * 2, color="red" if rep else "blue",
                        lw=0.5)
            ax.plot([g["bar_x"]], [to_y(g["mean"])], marker="D", mfc="none", mec="black", ms=3, mew=0.6)
            for s, ls in ((g["sd"], "--"), (g["sem"], "-")):
                for v in (g["mean"] - s, g["mean"] + s):
                    ax.plot([g["bar_x"] - 1.6, g["bar_x"] + 1.6], [to_y(v)] * 2, color="darkorange", lw=0.7,
                            ls=ls)
        worst = max(worst, float(next(r for r in rows if r["panel"] == pn)["max_abs_dot_diff"]))
    axes[0].set_title(f"{fig_cfg['name']} as published", fontsize=8)
    axes[1].set_title(f"{fig_cfg['name']} with the Source Data values drawn on top (red: reproduced by "
                      "R set.seed(123); diamond: mean; orange: mean ± SD dashed, ± SEM solid)", fontsize=6)
    fig.tight_layout()
    out = HERE / "sources" / "overlays_local" / f"figure_{key}_overlay.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"wrote {out.relative_to(HERE)} (local only, not committed)")


def main():
    pts, src, reproduced = load()
    rows, data = [], {}
    for key, fig_cfg in FIGURES.items():
        for pn in fig_cfg["panels"]:
            cfg, groups = panel_data(pn, pts, src, reproduced)
            r = compare(pn, cfg, groups)
            r["unit"] = fig_cfg["units"][pn]
            rows.append(r)
            data[pn] = (cfg, groups)
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['panel']}: {r['file_values_with_dot']} of {r['file_values']} file values have a plotted dot "
              f"within ±{r['tolerance']} {r['unit']}; bars {r['error_bar_matches']}")
    for key, fig_cfg in FIGURES.items():
        replot(key, fig_cfg, data, rows)
        local_overlay(key, fig_cfg, data, rows)


if __name__ == "__main__":
    main()
