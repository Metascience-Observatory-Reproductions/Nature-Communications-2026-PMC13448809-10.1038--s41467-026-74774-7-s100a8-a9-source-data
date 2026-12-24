"""Read the plotted dots, bar tops and error-bar ends of the six panels whose Source Data cells
the generator reproduces, from the vector figures in the article PDF (Fig. 5G, 5K) and the
Supplementary Information PDF (Supplementary Fig. 1E, 1G, 1H, 1I).

Inputs (not committed; see README):
  sources/10.1038--s41467-026-74774-7.pdf     article PDF (PMC Open Access copy)
  sources/41467_2026_74774_MOESM1_ESM.pdf     Supplementary Information PDF

Axis calibration uses only the figure's own y-axis tick marks: the short horizontal tick lines
on each panel's y axis, read from the PDF, and the labels printed beside them. In the
Supplementary Information PDF the labels are text and the script checks them; in the article
PDF they are drawn as outlines, so their values are written below (read off the figure).
Nothing is fitted to the Source Data values.

Writes figure_points.csv: one row per plotted mark, with its PDF position (points) and its value
in axis units.
"""

import csv
from pathlib import Path

import pymupdf

HERE = Path(__file__).resolve().parent
ARTICLE = HERE / "sources" / "10.1038--s41467-026-74774-7.pdf"
SUPP = HERE / "sources" / "41467_2026_74774_MOESM1_ESM.pdf"

# box = (x0, y0, x1, y1) in PDF points: the panel's plotting area, y axis included.
# ticks = the y-axis tick labels, bottom to top, as printed on the figure.
# groups = the Source Data groups in the order the bars appear, left to right.
PANELS = [
    dict(panel="Fig. 5G", pdf=ARTICLE, page=10, box=(360, 270, 432, 357),
         ticks=[0, 50, 100, 150, 200, 250],          # labels "0" ... "250" (outlined text)
         groups=["Ctrl + DMSO", "Ctrl + Tasquinimod", "ITP + DMSO", "ITP + Tasquinimod"]),
    dict(panel="Fig. 5K", pdf=ARTICLE, page=10, box=(452, 380, 524, 470),
         ticks=[0, 50, 100, 150, 200],               # labels "0" ... "200" (outlined text)
         groups=["Ctrl + DMSO", "Ctrl + Tasquinimod", "ITP + DMSO", "ITP + Tasquinimod"]),
    dict(panel="Supplementary Fig. 1E", pdf=SUPP, page=1, box=(134, 505, 170, 589),
         ticks=[0.00, 0.25, 0.50, 0.75, 1.00], groups=["Ctrl", "ITP"]),
    dict(panel="Supplementary Fig. 1G", pdf=SUPP, page=1, box=(261, 505, 325, 589),
         ticks=[0, 1, 2, 3], groups=["Ctrl", "ITP"]),
    dict(panel="Supplementary Fig. 1H", pdf=SUPP, page=1, box=(345, 505, 410, 589),
         ticks=[0, 1, 2, 3], groups=["Ctrl", "ITP"]),
    dict(panel="Supplementary Fig. 1I", pdf=SUPP, page=1, box=(437, 505, 495, 589),
         ticks=[0, 200, 400, 600], groups=["Ctrl", "ITP"]),
]


def inside(r, box):
    return box[0] <= r.x0 and r.x1 <= box[2] and box[1] <= r.y0 and r.y1 <= box[3]


def read_panel(cfg):
    page = pymupdf.open(cfg["pdf"])[cfg["page"]]
    box = cfg["box"]
    drawings = [d for d in page.get_drawings() if inside(d["rect"], box)]

    # y axis: the long vertical line at the left of the box; ticks: short horizontal lines
    # ending on it.
    axis = min((d for d in drawings if d["type"] == "s" and d["rect"].width < 0.05
                and d["rect"].height > 40), key=lambda d: d["rect"].x0)
    ax_x = axis["rect"].x0
    tick_y = sorted((d["rect"].y0 for d in drawings
                     if d["type"] == "s" and d["rect"].height < 0.05
                     and 1.0 < d["rect"].width < 2.0 and abs(d["rect"].x1 - ax_x) < 0.2),
                    reverse=True)
    assert len(tick_y) == len(cfg["ticks"]), (cfg["panel"], tick_y)
    # Where the labels are text, check them against the values written above.
    words = [w for w in page.get_text("words")
             if w[2] <= ax_x and ax_x - w[2] < 8 and box[1] - 5 < w[1] < box[3] + 5]
    words = [w for w in words if w[4].replace(".", "", 1).isdigit()]
    for w in words:
        yc = (w[1] + w[3]) / 2
        k = min(range(len(tick_y)), key=lambda i: abs(tick_y[i] - yc))
        assert abs(float(w[4]) - cfg["ticks"][k]) < 1e-9, (cfg["panel"], w)
    assert cfg["pdf"] != SUPP or len(words) == len(tick_y), (cfg["panel"], words)
    # Linear calibration through the lowest and highest tick.
    y0, y1 = tick_y[0], tick_y[-1]
    v0, v1 = cfg["ticks"][0], cfg["ticks"][-1]
    to_value = lambda y: v0 + (y - y0) * (v1 - v0) / (y1 - y0)
    tick_check = max(abs(to_value(y) - v) for y, v in zip(tick_y, cfg["ticks"]))

    # Bars: rectangles wider than 5 pt, filled or outlined in a colour (not white).
    bars = []
    for d in drawings:
        r = d["rect"]
        if d["items"][0][0] != "re" or r.width < 5 or r.width > 20:
            continue
        col = d.get("fill") if d["type"] == "f" else d.get("color")
        if col is None or min(col) > 0.95:
            continue
        bars.append(r)
    bars.sort(key=lambda r: r.x0)
    assert len(bars) == len(cfg["groups"]), (cfg["panel"], bars)

    rows = []
    for g, r in zip(cfg["groups"], bars):
        rows.append(("bar_top", g, (r.x0 + r.x1) / 2, r.y0))
        # Error bar: the vertical line inside the bar's x range, away from the axis.
        ebs = [d["rect"] for d in drawings if d["type"] == "s" and d["rect"].width < 0.05
               and 0.3 < d["rect"].height < 40 and r.x0 < d["rect"].x0 < r.x1
               and d["rect"].y0 < tick_y[0]]          # not the x-axis tick below the axis
        assert len(ebs) == 1, (cfg["panel"], g, ebs)
        rows.append(("error_bar_top", g, ebs[0].x0, ebs[0].y0))
        rows.append(("error_bar_bottom", g, ebs[0].x0, ebs[0].y1))

    # Dots: single-path filled shapes, about 1.3-2.6 pt square.
    for d in drawings:
        r = d["rect"]
        if (d["type"] == "f" and len(d["items"]) == 1 and 1.3 < r.width < 2.6
                and 1.3 < r.height < 2.6 and abs(r.width - r.height) < 0.3):
            xc, yc = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            # Group: the bar whose centre is nearest in x.
            g = min(zip(cfg["groups"], bars), key=lambda gb: abs((gb[1].x0 + gb[1].x1) / 2 - xc))[0]
            rows.append(("dot", g, xc, yc))

    return [dict(panel=cfg["panel"], kind=k, group=g, x_pt=round(x, 3), y_pt=round(y, 3),
                 value=repr(round(to_value(y), 6)), tick_check=f"{tick_check:.1e}")
            for k, g, x, y in rows]


def main():
    out = []
    for cfg in PANELS:
        rows = read_panel(cfg)
        n = sum(r["kind"] == "dot" for r in rows)
        print(f"{cfg['panel']}: {n} dots, {len(cfg['groups'])} bars")
        out += rows
    with open(HERE / "figure_points.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
