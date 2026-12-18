"""Redraw the letter from Result objects, with no imported figures or fixed data points."""
from string import ascii_lowercase

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, Wedge
from matplotlib.ticker import MaxNLocator
import numpy as np

from .model import CENT, FLAVORS, SYSTEMS, PT, check

C = [v.replace("-", "–")+"%" for v in CENT]
S = ("Pb–Pb", "O–O")
P = ("Both [0, 1)", "Both [1, 2.5)", "Both [2.5, 5)", "High > 5, low > 2.5")
D = ("In-plane", "Out-of-plane")
FN = (r"$p\bar p$", r"$\pi^+\pi^-$", r"$\Lambda\bar\Lambda$", r"$K^+K^-$",
      r"$\Lambda_c^+\bar\Lambda_c^-$", r"$D^0\bar D^0$")
CC = r"Pre-string $c\bar c$"
ANG = r"$|\Delta\varphi|$ (rad)"
F = r"$f$ (rad$^{-1}$)"
R = r"$f_\mathrm{in}/f_\mathrm{out}$"
RC = (.70, 1.095)
RP = (.5, 1.30)
RD = (.6, 1.2)
WIDTH = 178/25.4
NAMES = ("fig1_schematic", "fig2_pt_dependent", "fig3_centrality_dependent", "fig4_mass_dependent",
         "fig5_charm_balance", "DD_system_size_cent", "ccbar_cent", "ccbar_pt", "ccbar_vs_ddbar")


def style(k):
    return dict(color=("#00699e", "#b24a05", "#007e62", "#763c9d")[k],
                marker="os^D"[k], ls=("-", "--", "-.", ":")[k],
                ms=3, lw=1.15, mfc="white", mew=.8)


def legend(fig, cell, labels, prefix=""):
    a = fig.add_subplot(cell)
    a.axis("off")
    items = [Line2D([], [], label=text, **style(i)) for i, text in enumerate(labels)]
    if prefix:
        items.insert(0, Line2D([], [], color="none", label=prefix))
    a.legend(handles=items, loc="center", frameon=False, handlelength=2, ncol=len(items),
             columnspacing=1.5, handletextpad=.45, borderpad=0)


def sheet(title, heights):
    fig = plt.figure(figsize=(WIDTH, sum(heights)+.62))
    grid = fig.add_gridspec(len(heights), 1, left=.098, right=.985, bottom=.08, top=.93,
                            height_ratios=heights, hspace=.08)
    fig.text(.017, .974, r"EPOS4HQ     $\sqrt{s_\mathrm{NN}}=5.02$ TeV      $|\eta|<4$",
             ha="left", va="center", fontsize=9.5)
    fig.text(.985, .974, title, ha="right", va="center", fontsize=9.5)
    fig.text(.54, .013, ANG, ha="center", va="bottom", fontsize=9)
    return fig, grid


def row(fig, slot, names, ylabel, start, *, split=False, xlabels=True, bottom=R):
    """Use one panel label for each density/ratio pair."""
    grid = slot.subgridspec(1, len(names), wspace=.23 if len(names) < 4 else .28)
    for i, name in enumerate(names):
        cell = grid[i]
        if split:
            pair = cell.subgridspec(2, 1, height_ratios=(1.45, 1), hspace=.11)
            cell = pair[0]
        a = fig.add_subplot(cell)
        b = fig.add_subplot(pair[1]) if split else None
        if start is not None:
            a.set_title(f"({ascii_lowercase[start+i]})  {name}", loc="left", pad=3,
                        fontsize=8.2 if len(names) == 4 else 8.8)
        for ax in (a, b) if split else (a,):
            ax.set_xlim(0, np.pi)
            ax.set_xticks([0, np.pi/2, np.pi], ["0", r"$\pi/2$", r"$\pi$"])
            ax.tick_params(top=True, right=True, pad=2, length=3,
                           labelbottom=xlabels and (not split or ax is b))
            ax.yaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
            if i == 0:
                ax.set_ylabel(ylabel if ax is a else bottom, labelpad=3)
        yield a, b


def curves(ax, lines, limits=None, ref=1., *, cap=False):
    """Bands are intervals, not a significance selection. Flag off-scale values."""
    if ref is not None:
        ax.axhline(ref, color=".45", lw=.65, ls=(0, (3, 3)))
    for k, (y, lower, upper) in enumerate(lines):
        x = (np.arange(len(y)) + .5)*np.pi/len(y)
        kw = style(k)
        if len(lines) == 1:
            kw.update(marker="o", color="#273f58", ms=2.6)
        ax.fill_between(x, lower, upper, color=kw["color"], alpha=.18, lw=0)
        ax.plot(x, y, **kw)
        bad = np.isfinite(y) & ~np.isfinite(lower + upper)
        ax.scatter(x[bad], y[bad], s=23, edgecolor=kw["color"], facecolor="white", zorder=4)
        if limits and cap:
            mask = y > limits[1]
            ax.scatter(x[mask], np.full(mask.sum(), .89), transform=ax.get_xaxis_transform(),
                       marker="^", facecolors="white", edgecolors=kw["color"], s=22, zorder=5)
        elif limits:
            check(np.nanmin(lower) >= limits[0] and np.nanmax(upper) <= limits[1],
                  "values beyond manuscript limits; adjust ranges before plotting a new sample")
    if limits:
        ax.set_ylim(*limits)


def densities(a, z, limits):
    curves(a, [z.series(0), z.series(1)], limits, ref=None)


def schematic():
    fig, axes = plt.subplots(1, 2, figsize=(3.42, 2.04))
    fig.subplots_adjust(left=.03, bottom=.21, right=.97, top=.83, wspace=.15)
    for i, a in enumerate(axes):
        a.set(xlim=(-1.12, 1.12), ylim=(-1.12, 1.12), aspect="equal")
        a.axis("off")
        a.set_title(("(a) Geometry", "(b) Momentum sectors")[i], fontsize=8)
        if i:
            for j in range(4):
                a.add_patch(Wedge((0, 0), .94, 90*j-45, 90*j+45, color=style(j%2)["color"],
                                  alpha=.19, hatch="//" if j%2 else None))
        else:
            a.add_patch(Ellipse((0, 0), 1.43, 2.04, fc=".9", ec=".4"))
        a.plot([-1, 1], [0, 0], ls="--", color=".4", lw=.8)
        a.text(.68, -.23, r"$\Psi_2$")
        for j, angle in enumerate(([24, 197] if i else [0, 90])):
            p = np.deg2rad(angle)
            a.annotate("", (.86*np.cos(p), .86*np.sin(p)), (0, 0),
                       arrowprops=dict(arrowstyle="-|>", color=style(0 if i else j)["color"]))
    fig.legend(handles=[Line2D([], [], label=l, **style(i)) for i, l in enumerate(D)],
               ncol=2, frameon=False, loc="lower center")
    return fig


def mesons(results, by_pt):
    keys = [f"dd/PbPb/20-50/{p}" for p in PT[1:]] if by_pt else [f"dd/PbPb/{c}/all" for c in CENT]
    names = P if by_pt else C
    title = FN[-1] + ("    Pb–Pb 20–50%,  GeV/$c$" if by_pt else "    Pb–Pb,  all $p_T$")
    heights = [.32, 2.45, .57, 2.45, .57, 1.48] if by_pt else [.32, 2.65, .56, 1.52]
    fig, grid = sheet(title, heights)
    legend(fig, grid[0], D)
    ymax = density_top(results, by_pt)
    for i in range(2 if by_pt else 1):
        ids = slice(i*2, i*2+2) if by_pt else slice(None)
        panels = row(fig, grid[1+2*i], names[ids], F, i*2, split=True)
        for (a, b), key in zip(panels, keys[ids]):
            densities(a, results[key], (0, ymax))
            curves(b, [results[key].series(2)], RP if by_pt else RD)
    legend(fig, grid[len(heights)-2], names)
    a, _ = next(row(fig, grid[len(heights)-1], [""], R, None))
    curves(a, [results[k].series(2) for k in keys], RP if by_pt else RD)
    return fig


def flavors(t):
    fig, grid = sheet("Pb–Pb 20–50%,  all $p_T$", [.54, 1.5, .4, 1.5, .58, 1.2, .58, 1.15])
    heights = max(t["flavor/"+sp].upper[:2].max() for sp in FLAVORS)
    def limits(family):
        bands = [b for k, z in t.items() if k.startswith(family + "/") for b in z.series(2)[1:]]
        margin = 1.13 * max(.035, np.max(np.abs(np.asarray(bands)-1)))
        return 1-margin, 1+margin
    for i, labels in enumerate((D, (), ("Baryon", "Meson"), D)):
        if labels:
            legend(fig, grid[2*i], labels)
        titles = FN[i::2] if i < 2 else ("Light", "Strange", "Charm")
        y = (F, F, R, r"$f_B/f_M$")[i]
        for j, (a, _) in enumerate(row(fig, grid[2*i+1], titles, y, 3*i, xlabels=i == 3)):
            sp = FLAVORS[2*j]
            if i < 2:
                densities(a, t["flavor/"+FLAVORS[2*j+i]], (0, 1.1*heights))
            elif i == 2:
                curves(a, [t["flavor/"+s].series(2) for s in FLAVORS[2*j:2*j+2]], limits("flavor"))
            else:
                curves(a, [t[f"species/{sp}/{side}"].series(2) for side in ("in", "out")], limits("species"))
    return fig


def balance(t):
    fig, grid = sheet("Pb–Pb,  all $p_T$", [.45, 2.2, .38, 2.2, .38, 2.2])
    legend(fig, grid[0], ("Candidate", "OS−SS"))
    for i, side in enumerate(("in", "out", "global")):
        labels = [f"{c}   {(*D, 'All directions')[i]}" for c in C]
        for j, (a, b) in enumerate(row(fig, grid[1+2*i], labels, F, 3*i, split=True,
                                       bottom="Ratio", xlabels=i == 2)):
            z = t[f"balance/{CENT[j]}/{side}"]
            col = [t[f"balance/{CENT[j]}/{d}"] for d in ("in", "out", "global")]
            densities(a, z, (min(0, min(p.lower[:2].min() for p in col)),
                             1.13*max(p.upper[:2].max() for p in col)))
            curves(b, [z.series(2)], (min(0, min(p.value[2].min() for p in col)), 2.), cap=True)
            b.set_yticks([0., 1., 2.])
    return fig


def systems(t):
    fig, g = sheet(FN[-1]+"    All $p_T$", [.34, 2.4, .55, 1.44, .64, 1.45])
    legend(fig, g[0], S)
    panels = row(fig, g[1], ["No sector cut   "+c for c in C], F, 0,
                 split=True, bottom=r"$f_\mathrm{PbPb}/f_\mathrm{OO}$")
    for (a, b), c in zip(panels, CENT):
        z = t["systems/"+c]
        curves(a, [z.series(0), z.series(1)], (.278, .372), 1/np.pi)
        curves(b, [z.series(2)], (.895, 1.11))
    for (a, _), c in zip(row(fig, g[3], C, R, 3), CENT):
        curves(a, [t[f"dd/{s}/{c}/all"].series(2) for s in SYSTEMS], RC)
    by_class(fig, g[4], g[5], t, "dd")
    return fig


def by_class(fig, header, slot, t, kind):
    legend(fig, header, C)
    for (a, _), s in zip(row(fig, slot, S, R, 6), SYSTEMS):
        curves(a, [t[f"{kind}/{s}/{c}/all"].series(2) for c in CENT], RC)


def by_momentum(fig, slot, t, system, start, show=True):
    names = [S[SYSTEMS.index(system)]+"    "+c for c in C]
    for (a, _), c in zip(row(fig, slot, names, R, start, xlabels=show), CENT):
        curves(a, [t[f"cc/{system}/{c}/{p}"].series(2) for p in PT[1:]], RP)


def charm(t, by_pt):
    heights = [.42, 1.36, .46, 1.36, .69, 1.39, .46, 1.38] if by_pt else [.38, 2.3, .46, 2.3, .7, 1.45]
    title = CC + ("    20–50% (a–h)" if by_pt else "    All $p_T$")
    fig, g = sheet(title, heights)
    legend(fig, g[0], D)
    for i, s in enumerate(SYSTEMS):
        cuts = ("[0, 1)", "[1, 2.5)", "[2.5, 5)", "Asymmetric")
        names = [S[i]+"   "+v for v in (cuts if by_pt else C)]
        panels = row(fig, g[1+2*i], names, F, i*len(names), split=not by_pt, xlabels=i == 1)
        for j, (a, b) in enumerate(panels):
            if by_pt:
                z = t[f"cc/{s}/20-50/{PT[j+1]}"]
                densities(a, z, (0, (density_top(t, True), 1.08)[i]))
            else:
                z = t[f"cc/{s}/{CENT[j]}/all"]
                densities(a, z, (0, density_top(t, False)))
                curves(b, [z.series(2)], RD)
    if by_pt:
        legend(fig, g[4], P, r"$p_T$ (GeV/$c$)")
        for i, s in enumerate(SYSTEMS):
            by_momentum(fig, g[5+2*i], t, s, 8+3*i, i == 1)
    else:
        by_class(fig, g[4], g[5], t, "cc")
    return fig


def density_top(t, pt):
    curves = ([f"dd/PbPb/20-50/{cut}" for cut in PT[1:]] if pt else
              [f"dd/PbPb/{c}/all" for c in CENT])
    return 1.08*max(t[k].upper[:2].max() for k in curves)


def stages(t):
    fig, g = sheet("All same-event pairs", [.36, 1.42, .41, 1.42, .72, 1.4, .42, 1.4])
    legend(fig, g[0], S, "All $p_T$")
    legend(fig, g[4], P, r"$p_T$ (GeV/$c$)")
    for i, (kind, label) in enumerate((("cc", CC), ("dd", "Final "+FN[-1]))):
        for (a, _), c in zip(row(fig, g[1+2*i], [label+"    "+c for c in C], R, 3*i, xlabels=i == 1), CENT):
            curves(a, [t[f"{kind}/{s}/{c}/all"].series(2) for s in SYSTEMS], RC)
        names = [label+"    "+s+"  20–50%" for s in S]
        for (a, _), s in zip(row(fig, g[5+2*i], names, R, 6+2*i, xlabels=i == 1), SYSTEMS):
            curves(a, [t[f"{kind}/{s}/20-50/{p}"].series(2) for p in PT[1:]], RP)
    return fig


def draw(t, out):
    check(all(np.isfinite(z.value).all() and np.isfinite(z.sd[:2]).all() for z in t.values()),
          "insufficient statistics, rerun without --plots to inspect results.csv")
    pages = (schematic, lambda: mesons(t, True), lambda: mesons(t, False), lambda: flavors(t),
             lambda: balance(t), lambda: systems(t), lambda: charm(t, False),
             lambda: charm(t, True), lambda: stages(t))
    with mpl.rc_context({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 8,
                         "axes.linewidth": .65, "xtick.direction": "in", "ytick.direction": "in"}):
        for name, make in zip(NAMES, pages, strict=True):
            f = make()
            f.savefig(out / (name+".pdf"), metadata={"CreationDate": None})
            plt.close(f)
