"""Optional print layout for the seven figures from the v3.7.2 analysis.

Keep this file beside catatonia_two_axes_reproduce.py in the repository.
Install the analysis dependencies and the Liberation Sans font. Run the
full analysis first. From the same directory, use

    python render_journal.py

to load two_axes_results.json and write journal_figures/Fig1 through Fig4 and
FigS1 through FigS3 as matching RGB PNG (600 dpi), EPS and PDF files
(with embedded fonts). Use --out PATH for a different output directory.
This helper reuses all original plotting functions. It changes presentation
only and does not run simulations or write to the input files.
"""
import argparse
import importlib.util
import json
from pathlib import Path
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.ticker as mt
from matplotlib.figure import Figure
from matplotlib.text import Text
from PIL import Image

HEIGHT = {"1": 148, "2": 68, "3": 55, "4": 62, "S1": 55, "S2": 123, "S3": 120}
FONT = "Liberation Sans"


def setup(m):
    fm.findfont(fm.FontProperties(family=FONT), fallback_to_default=False)
    m.BLUE, m.GREEN, m.ORANGE, m.PINK = "#005990", "#006047", "#933B00", "#852F69"
    m.INK, m.MUTED = "#202020", "#424242"
    m.SERIES = [(m.BLUE, "-"), (m.GREEN, "--"), (m.ORANGE, ":"), (m.PINK, "-.")]
    m.plt.rcParams.update({
        "font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT,
        "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold",
        "mathtext.cal": FONT, "font.size": 8, "axes.labelsize": 8,
        "axes.titlesize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "lines.linewidth": 1.2, "axes.linewidth": 0.6,
        "savefig.dpi": 600, "figure.dpi": 130, "ps.fonttype": 42, "pdf.fonttype": 42,
        "savefig.bbox": None, "axes.labelpad": 2, "xtick.major.pad": 2,
        "ytick.major.pad": 2, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "legend.borderaxespad": 0.25, "legend.labelspacing": 0.30,
        "legend.handletextpad": 0.55, "legend.handlelength": 1.9,
    })


def log_ticks(axis):
    if axis.get_scale() != "log":
        return
    lo, hi = axis.get_view_interval()
    ticks = [v * 10.**p for p in range(-14, 6) for v in (1, 2, 5) if lo <= v * 10.**p <= hi]
    if 2 <= len(ticks) <= 7:
        axis.set_major_locator(mt.FixedLocator(ticks))
        axis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(mt.NullFormatter())


def label(ax, prefix, pos=None, text=None):
    item = next(t for t in ax.texts if t.get_text().startswith(prefix))
    if pos is not None:
        item.set_position(pos)
    if text is not None:
        item.set_text(text)
    return item


def row(fig, axes, bottom, top, lefts=(0.070, 0.402, 0.735), width=0.248):
    for ax, x in zip(axes, lefts):
        ax.set_position([x, bottom, width, top-bottom])
        ax.texts[0].set_transform(fig.transFigure)
        ax.texts[0].set_position((x-0.066, top+0.008))


def tanks(a):
    a.set_position([.035, .462, .95, .523])
    a.texts[0].set_position((-.03, 1.02))
    for item in a.texts:
        s = item.get_text()
        x, y = item.get_position()
        if s.startswith("evidence accumulation"):
            item.set_text(r"rate $\propto r_0 r_1 r_2 r_3$")
        elif s.startswith("evidence "):
            item.set_text(r"Fifth domain: evidence $Q$ (slow volatility)")
        elif s.startswith("Below the line"):
            item.set_text("Below the line a tank drains. Above it, it fills.\n"
                          "Pipes cannot raise the maximum level.\n"
                          "Only the tap on the first tank can start recovery.")
        elif s.startswith("The first tank"):
            item.set_text("The first tank is full. At the lowest threshold,\n"
                          "the next tank stays below the line unless\n"
                          r"its pipe is widened ($\kappa > a^2/4$).")
        elif s.startswith("threshold"):
            item.set_position((x-.045, y+.32))
        elif s.startswith("lowest line"):
            item.set_text("lowest line\n" r"($Q$ complete)")
        elif s.startswith("lowers"):
            item.set_position((x+.025, y-.13))
        elif s.startswith("narrow"):
            item.set_position((x, y+.10))
        elif s in ("sensory", "policy", "motiv.", "fast vol."):
            item.set_position((x, y+.07))
        elif s.startswith("$r_"):
            item.set_position((x, y+.08))
            item.set_fontsize(9)


def fig1(fig):
    a, b, c, d = fig.axes
    tanks(a)
    row(fig, [b,c,d], .105, .435, (.078, .424, .748), .236)
    b.get_legend().set_bbox_to_anchor((1.02,.605))
    b.texts[-1].set_position((.985,.085))
    c.legend(loc="upper center", ncol=2, handletextpad=.2, columnspacing=.5, handlelength=1.0)
    c.set_ylabel(r"pulse duration")
    label(d, "root crossed", (.025,.86))
    boundary = label(d, "boundary", (.025,.65))
    boundary.set_text(boundary.get_text().replace(" located", ""))
    label(d, "$r_3$", (.96,.94))
    d.set_ylabel("final state after crossing")


def fig2(fig):
    a,b,c = fig.axes
    row(fig, [a,b,c], .275, .825, (.092,.435,.754), .229)
    a.texts[0].set_x(.004)
    for line in a.lines:
        if line.get_label().startswith("$r_"):
            line.set_linewidth(1.55)
        elif line.get_color() == "0.55":
            line.set_color("0.38")
            line.set_linewidth(.65)
    for t in a.texts:
        if t.get_text().startswith("$r_"):
            t.set_fontsize(8)
    annotation = label(a, "colour", (.50,-.273),
                       "thick: exact equilibrium\nthin: stage-wise closed form")
    annotation.set_ha("center")
    annotation.set_va("top")
    ins = a.child_axes[0]
    ins.set_axes_locator(None)
    ins.set_position([.157,.317,.105,.152])
    ins.tick_params(labelsize=8)
    ins.set_title("% above exact", fontsize=8, pad=2)
    ins.set_ylim(-3.65,8.2)
    label(ins, "$r_1$", (.985,-.01))
    # Keep the fold tick at its actual location. Omit the very close origin label.
    ticks = b.get_yticks()
    vals = [t.get_text() for t in b.get_yticklabels()]
    b.set_yticks(ticks[1:], vals[1:])
    label(b, "propagates", (.50,.875))
    label(b, "stalls", (.05,.625), "stalls, then\ncompletes")
    note = label(b, "confined")
    note.set_visible(False)
    b.annotate(note.get_text(), xy=(.90, ticks[1]/(2*b.get_ylim()[1])),
               xycoords="axes fraction", xytext=(.98,.105), textcoords="axes fraction",
               ha="right", va="center", arrowprops={"arrowstyle":"->","lw":.75})
    label(b, r"$\kappa_c(a)", (.035,.37), "$\\kappa_c(a)=a^2/4$\ntop: $Q^*(\\kappa)$")
    b.child_axes[0].xaxis.set_label_text(r"evidence $Q$",fontsize=8)
    c.set_ylim(.21,1.62)
    label(c, "evaluated", (.50,.98), "evaluated on the\nexact equilibrium").set_ha("center")
    c.set_xlabel("lognormal noise on\nthe stage ratios")
    c.legend(loc="lower left", borderpad=.18, labelspacing=.1, handlelength=1.25)


def fig3(fig):
    a,b,c = fig.axes
    row(fig, [a,b,c], .265,.94)
    a.set_xlabel("highest daily dose\n(mg lorazepam-equivalent)")
    c.set_ylim(-.095,1.04)
    label(c, "fivefold", (.225,-.036))


def fig4(fig):
    a,b,c = fig.axes
    row(fig, [a,b,c], .205,.91)
    for item in a.get_legend().get_texts():
        item.set_text(item.get_text().replace("raised for ", ""))
    a.get_legend().set_loc("upper left")
    a.get_legend().set_bbox_to_anchor((.015,.98))
    b.set_position([.402,.205,.248,.502])
    b.set_yticks([0,.25,.50,.75,1.0])
    for i, line in enumerate(b.lines[::2]):
        line.set_marker(("o","s","^")[i])
    b.legend(loc="upper center", bbox_to_anchor=(.5,1.42), fontsize=8,
             handlelength=1.9, borderpad=.2,labelspacing=.12)


def figS1(fig):
    a,b,c = fig.axes
    row(fig, [a,b,c], .215,.94)
    a.set_xlabel(r"coupling of the second stage  $\kappa_2$")
    a.legend(loc="center left",bbox_to_anchor=(.01,.39), handlelength=1.4, labelspacing=.15)
    label(a, "$a_", (a.texts[1].get_position()[0]*1.055,.50))
    label(a, r"$\kappa_1", (.035,.72))
    label(b, "barrier", (.48,.335)).set_text(
        label(b, "barrier").get_text().replace(" at ", "\nat "))
    b.set_xticks([0, 5000, 10000, 15000, 20000])
    b.legend(loc="center right", bbox_to_anchor=(1.01,.66))
    c.legend(loc="lower right",handlelength=1.3,borderpad=.02, labelspacing=.15)


def grid(fig):
    for ax,x,y in zip(fig.axes,[.089,.585,.089,.585],[.59,.59,.089,.089]):
        ax.set_position([x,y,.385,.353])
        ax.texts[0].set_transform(fig.transFigure)
        ax.texts[0].set_position((x-.083,y+.37))


def figS2(fig):
    a,b,c,d = fig.axes
    grid(fig)
    label(a, "$f", (.325,.84))
    label(b, "below", (.03,.065), "below the line: escape is faster\nthan the average predicts")
    label(b, "diamonds", (.03,.26))
    c.lines[1].set_linestyle("--")  # Half-power reference in the caption
    label(c, "1/2", (c.texts[1].get_position()[0],.508))
    exponent = label(c, "exponent", (.035,.20))
    exponent.set_text(exponent.get_text().replace(" at ", "\nat "))
    ins = c.child_axes[0]
    ins.set_axes_locator(None)
    ins.set_position([.146,.325,.193,.115])
    ins.tick_params(labelsize=8)
    ins.set_title(ins.get_title(), fontsize=8, pad=1)
    ins.set_xlabel(ins.get_xlabel(), fontsize=8)
    ins.set_ylim(.37,.635)
    ins.legend(fontsize=8, loc="upper center", ncol=2, handlelength=1,
               borderpad=.0, columnspacing=.6, handletextpad=.22)
    d.set_ylim(-.04,1.4)
    x = label(d, "$r_1$ and", (.02,.985))
    x.set_fontsize(8)
    y = label(d, "$r_3$ crosses", (.02,.835))
    y.set_fontsize(8)


def figS3(fig):
    a,b,c,d = fig.axes
    grid(fig)
    a.legend(loc="lower center", ncol=2, handlelength=1.6, columnspacing=.8)
    c.legend(loc="center right", bbox_to_anchor=(1.01,.435), handlelength=1.6)
    label(d, "mixed", (.025,.03), "mixed kinetics,\nindividual thresholds,\n3 to 30 units")


ADJUST = {"1":fig1,"2":fig2,"3":fig3,"4":fig4,"S1":figS1,"S2":figS2,"S3":figS3}


def render(m, results, key, directory, draft):
    # Capture the original, fully populated figure without writing the default image.
    with patch.object(Figure, "savefig", autospec=True) as save:
        getattr(m, "fig"+key)(results)
        fig = save.call_args.args[0]
    fig.set_size_inches(174/25.4, HEIGHT[key]/25.4)
    for ax in fig.axes:
        ax.texts[0].set_fontsize(10)
        log_ticks(ax.xaxis)
        log_ticks(ax.yaxis)
    for item in fig.findobj(Text):
        item.set_fontsize(max(8, item.get_fontsize()))
    ADJUST[key](fig)
    m._flatten_alpha(fig)
    if not hasattr(fig.canvas, "get_renderer"):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bb = fig.get_tightbbox(r)
    if bb.xmin < 0 or bb.ymin < 0 or bb.xmax > fig.get_figwidth() or bb.ymax > fig.get_figheight():
        print("Review margins", key, bb.extents, fig.get_size_inches())
    name = directory / ("Fig" + key)
    dpi = 130 if draft else 600
    fig.savefig(name.with_suffix(".png"), dpi=dpi)
    with Image.open(name.with_suffix(".png")) as source:
        rgb = source.convert("RGB")
    rgb.save(name.with_suffix(".png"), dpi=(dpi, dpi))
    if not draft:
        fig.savefig(name.with_suffix(".eps"))
        fig.savefig(name.with_suffix(".pdf"))
    print(name, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--input", type=Path, default=Path("two_axes_results.json"))
    parser.add_argument("--out", type=Path, default=Path("journal_figures"))
    parser.add_argument("--draft", action="store_true", help="Preview PNGs only at reduced resolution")
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location(
        "analysis", args.source_dir / "catatonia_two_axes_reproduce.py")
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    with args.input.open(encoding="utf-8") as handle:
        results = json.load(handle)
    if results["_meta"]["quick"] or not results["_meta"]["all_checks_passed"]:
        raise SystemExit("Use a full analysis with all checks passed.")
    setup(model)
    args.out.mkdir(parents=True, exist_ok=True)
    for key in HEIGHT:
        render(model, results, key, args.out, args.draft)


if __name__ == "__main__":
    main()
