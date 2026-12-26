# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""Draw the schematic figures of docs/numerics/ into docs/img/numerics/.

The figures show how the methods work. No figure shows output of ARCHE: the curves
are those of small model problems written out in the functions below.

    python3 tools/python/plot_numerics_figures.py [--out DIR] [--png] [NAME ...]

NAME selects figures (e.g. fig1_2); --png writes PNG files as well, for a preview.
"""
from __future__ import annotations

import argparse
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path as FilePath

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle
from matplotlib.path import Path

INK = "#191919"
INK2 = "#666666"
AXIS = "#c2c2c2"
GRID = "#e7e7e7"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"

# (fill, edge) of the boxes
KIND: dict[str, tuple[str, str]] = {
    "plain": ("#f5f5f5", "#8a8a8a"),
    "work": ("#e6f0fc", BLUE),
    "ok": ("#dff6f0", AQUA),
    "bad": ("#fdeae0", ORANGE),
    "test": ("#ffffff", INK2),
}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "mathtext.fontset": "stix",
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "text.color": INK,
        "svg.fonttype": "path",
        "svg.hashsalt": "arche-numerics",
        "savefig.facecolor": "white",
    }
)

Point = tuple[float, float]


# ---------------------------------------------------------------------------
# Drawing helpers.  Flow charts use inches, y downwards.
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Node:
    x: float
    y: float
    w: float
    h: float

    @property
    def top(self) -> Point:
        return (self.x, self.y - self.h / 2)

    @property
    def bottom(self) -> Point:
        return (self.x, self.y + self.h / 2)

    @property
    def left(self) -> Point:
        return (self.x - self.w / 2, self.y)

    @property
    def right(self) -> Point:
        return (self.x + self.w / 2, self.y)


def canvas(w: float, h: float) -> tuple[Figure, Axes]:
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.set_xlim(0.0, w)
    ax.set_ylim(h, 0.0)
    ax.axis("off")
    return fig, ax


def box(ax: Axes, x: float, y: float, w: float, h: float, text: str,
        kind: str = "plain", size: float = 9.5) -> Node:
    fill, edge = KIND[kind]
    if kind == "test":  # a decision: hexagon with points at the left and the right
        c = min(0.22, h / 2)
        ax.add_patch(Polygon(
            [(x - w / 2, y), (x - w / 2 + c, y - h / 2), (x + w / 2 - c, y - h / 2),
             (x + w / 2, y), (x + w / 2 - c, y + h / 2), (x - w / 2 + c, y + h / 2)],
            closed=True, fc=fill, ec=edge, lw=1.3, zorder=2))
    else:
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                    boxstyle="round,pad=0,rounding_size=0.07",
                                    fc=fill, ec=edge, lw=1.2, zorder=2))
    ax.text(x, y, text, ha="center", va="center", fontsize=size, zorder=3, linespacing=1.35)
    return Node(x, y, w, h)


def arrow(ax: Axes, pts: Sequence[Point], label: str = "", at: Point | None = None,
          color: str = INK2, ls: str = "-", ha: str = "center", size: float = 9.0) -> None:
    ax.add_patch(FancyArrowPatch(path=Path(list(pts)), arrowstyle="-|>", mutation_scale=11,
                                 lw=1.3, color=color, ls=ls, zorder=1.5, fill=True,
                                 joinstyle="miter", capstyle="butt"))
    if label and at is not None:
        ax.text(at[0], at[1], label, ha=ha, va="center", fontsize=size, color=INK, zorder=4,
                bbox={"fc": "white", "ec": "none", "pad": 1.2})


def note(ax: Axes, x: float, y: float, text: str, ha: str = "center", va: str = "center",
         size: float = 9.0, color: str = INK2) -> None:
    ax.text(x, y, text, ha=ha, va=va, fontsize=size, color=color, linespacing=1.35, zorder=5)


def dot(ax: Axes, x: float, y: float, color: str = BLUE, full: bool = True, ms: float = 9) -> None:
    ax.plot([x], [y], "o", ms=ms, mfc=color if full else "white", mec=color, mew=1.8, zorder=4,
            clip_on=False)


def plot_axes(ax: Axes, xlabel: str, ylabel: str) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def dim(ax: Axes, a: Point, b: Point, color: str = INK2) -> None:
    """A dimension line with arrow heads at both ends."""
    ax.annotate("", a, b, arrowprops={"arrowstyle": "<->", "color": color, "lw": 1.2,
                                      "shrinkA": 0, "shrinkB": 0})


# ---------------------------------------------------------------------------
# README
# ---------------------------------------------------------------------------
def fig0_1() -> Figure:
    """One call of chem_full_step."""
    fig, ax = canvas(8.0, 7.5)
    x, xr = 2.9, 6.55
    a = box(ax, x, 0.35, 3.7, 0.42, r"input: $y,\ T,\ \Delta t$, parameters")
    b = box(ax, x, 1.05, 3.7, 0.5, "check the input; remove a small net charge (§4.2.4)")
    c = box(ax, x, 1.75, 3.7, 0.42, r"first width $h$ (§3.2.2)")
    d = box(ax, x, 2.62, 3.7, 0.62,
            "attempt: one step of $h$, two steps of $h/2$\n(Chapters 1 and 2)", "work")
    e = box(ax, x, 3.42, 2.6, 0.46, "all three solved?", "test")
    f = box(ax, x, 4.12, 2.6, 0.46, r"error estimate $\epsilon \leq 1$?", "test")
    g = box(ax, x, 4.82, 2.6, 0.46, "projection small enough?", "test")
    i = box(ax, x, 5.55, 3.7, 0.5, "accept: projected $y$, split photoprocesses\n(Chapter 4)",
            "work")
    j = box(ax, x, 6.3, 2.6, 0.46, r"$\Delta t$ covered?", "test")
    k = box(ax, x, 7.05, 3.7, 0.5, r"return $y(\Delta t)$ and the rates averaged over $\Delta t$",
            "ok")
    for p, q in ((a, b), (b, c), (c, d), (d, e)):
        arrow(ax, [p.bottom, q.top])
    for p, q in ((e, f), (f, g), (g, i), (j, k)):
        arrow(ax, [p.bottom, q.top], "yes", (p.x + 0.28, (p.bottom[1] + q.top[1]) / 2))
    arrow(ax, [i.bottom, j.top])
    s1 = box(ax, xr, 3.42, 1.9, 0.46, "$h/4$", "bad")
    s2 = box(ax, xr, 4.12, 1.9, 0.46, r"shorter $h$ from $\epsilon$ (§3.1.2)", "bad", 9)
    s3 = box(ax, xr, 4.82, 1.9, 0.46, "$h/4$", "bad")
    for p, s in ((e, s1), (f, s2), (g, s3)):
        arrow(ax, [p.right, s.left], "no", (4.75, p.y - 0.13))
    xb = 7.75
    for s in (s1, s2, s3):
        arrow(ax, [s.right, (xb, s.y), (xb, 2.62), (d.right[0], 2.62)])
    note(ax, 6.55, 5.42, "too many attempts, or $h$ too small after a\n"
         "failure: the call ends with solver_failed and\nthe cell is restored (§3.2.3)", size=8.5)
    xl = 0.55
    arrow(ax, [j.left, (xl, j.y), (xl, 2.62), d.left], "no: next\nwidth\n(§3.1.2)", (xl, 4.5))
    return fig


# ---------------------------------------------------------------------------
# 1. Implicit step
# ---------------------------------------------------------------------------
def fig1_1() -> Figure:
    """Overshoot of T_rad by the mean of the radiative term."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.0, 3.1))
    t0, s0, s1 = 1.0, 1.0, 0.55  # T_rad = 0; slopes above and below it
    t = np.linspace(-2.3, 1.35, 200)
    lam = np.where(t > 0, s0 * t, s1 * t)
    tm = -s0 / s1 * t0
    ax.axhline(0, color=AXIS, lw=1)
    ax.axvline(0, color=AXIS, lw=1)
    ax.plot(t, lam, color=INK, lw=2)
    for x, y, c in ((t0, s0 * t0, INK), (tm, -s0 * t0, ORANGE)):
        ax.plot([x, x], [0, y], color=c, lw=1, ls=":")
        ax.plot([x, 0], [y, y], color=c, lw=1, ls=":")
        dot(ax, x, y, c)
    dot(ax, 0, 0, BLUE)
    ax.text(t0 - 0.08, s0 * t0 + 0.12, "start", ha="right")
    ax.text(tm - 0.02, -s0 * t0 - 0.22, "end, with the mean", ha="left", va="center")
    ax.text(0.12, -0.22, "end, with $\\Lambda_\\mathrm{rad}$\nat the end state", ha="left",
            va="top", linespacing=1.3)
    ax.text(1.08, 0.5, "slope $s_0$", ha="left")
    ax.text(-0.85, -0.3, "slope $s_1$", ha="right")
    plot_axes(ax, "$T$", "$\\Lambda_\\mathrm{rad}$")
    ax.set_xticks([tm, 0, t0], ["", "$T_\\mathrm{rad}$", "$T_0$"])
    ax.set_yticks([-s0 * t0, 0, s0 * t0],
                  ["$-\\Lambda_\\mathrm{rad}(T_0)$", "0", "$\\Lambda_\\mathrm{rad}(T_0)$"])
    ax.set_xlim(-2.4, 1.95)
    ax.set_ylim(-1.45, 1.45)
    # one step in time, h much longer than the relaxation time
    h, t_relax = 1.0, 0.06
    be = t0 / (1 + h / t_relax)
    tt = np.linspace(0, h, 200)
    bx.axhline(0, color=AXIS, lw=1)
    bx.plot(tt, t0 * np.exp(-tt / t_relax), color=INK, lw=2)
    bx.plot([0, h], [t0, tm], color=ORANGE, lw=1.4, ls="--")
    bx.plot([0, h], [t0, be], color=BLUE, lw=1.4, ls="--")
    dot(bx, 0, t0, INK)
    dot(bx, h, tm, ORANGE)
    dot(bx, h, be, BLUE)
    bx.text(0.03, -0.3, "exact", ha="left")
    bx.text(h, 0.62, "$\\Lambda_\\mathrm{rad}$ at the end state", ha="right")
    bx.text(0.66, -1.35, "mean", ha="right")
    plot_axes(bx, "time", "$T$")
    bx.set_yticks([tm, 0, t0], ["", "$T_\\mathrm{rad}$", "$T_0$"])
    bx.set_xticks([0, h], ["$t$", "$t + h$"])
    bx.set_xlim(-0.04, 1.08)
    bx.set_ylim(-2.1, 1.25)
    fig.tight_layout(w_pad=2.5)
    return fig


def fig1_2() -> Figure:
    """A jump of the right-hand side at T*."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.0, 3.0), gridspec_kw={"width_ratios": [1.25, 1]})
    ga, gb = -0.35, 0.65
    w = ga / (ga - gb)
    lo, hi = np.linspace(-1, 0, 50), np.linspace(0, 1, 50)
    ax.axhline(0, color=AXIS, lw=1)
    ax.plot(lo, ga + 0.35 * lo, color=BLUE, lw=2)
    ax.plot(hi, gb + 0.35 * hi, color=ORANGE, lw=2)
    ax.plot([0, 0], [ga, gb], color=INK2, lw=1.2, ls=":")
    dot(ax, 0, ga, BLUE)
    dot(ax, 0, gb, ORANGE)
    dot(ax, 0, 0, INK, ms=7)
    ax.text(-0.98, -0.2, "below $T_*$: net heating", ha="left", va="center")
    ax.text(1.02, 0.57, "above $T_*$: net cooling", ha="right", va="center")
    ax.text(0.03, ga - 0.15, "$G_a$", va="center")
    ax.text(-0.07, gb, "$G_b$", va="center", ha="right")
    for y0, y1, s in ((ga, 0.0, "$w$"), (0.0, gb, "$1 - w$")):
        dim(ax, (0.16, y0), (0.16, y1))
        ax.text(0.2, 0.45 * (y0 + y1), s, va="center", ha="left")
    plot_axes(ax, "$T$", "$G(T)$")
    ax.set_xticks([0], ["$T_*$"])
    ax.set_yticks([0], ["0"])
    ax.set_ylim(-0.85, 1.15)
    # the step as a mixture of the two right-hand sides
    bx.axis("off")
    bx.set_xlim(0, 1)
    bx.set_ylim(0, 1)
    bx.add_patch(Rectangle((0.03, 0.56), 0.94 * (1 - w) - 0.005, 0.18, fc=KIND["work"][0], ec=BLUE))
    bx.add_patch(Rectangle((0.03 + 0.94 * (1 - w) + 0.005, 0.56), 0.94 * w - 0.005, 0.18,
                           fc=KIND["bad"][0], ec=ORANGE))
    bx.text(0.03 + 0.47 * (1 - w), 0.65, "right-hand side of $a$", ha="center", va="center")
    bx.text(0.03 + 0.94 * (1 - w / 2), 0.65, "of $b$", ha="center", va="center")
    bx.text(0.03 + 0.47 * (1 - w), 0.49, "$(1 - w)\\, h$", ha="center", va="center")
    bx.text(0.03 + 0.94 * (1 - w / 2), 0.49, "$w\\, h$", ha="center", va="center")
    bx.text(0.5, 0.83, "one step at $T = T_*$", ha="center")
    bx.text(0.5, 0.24, "$y = (1 - w)\\, y_a + w\\, y_b$\n$(1 - w)\\, G_a + w\\, G_b = 0$",
            ha="center", va="center", linespacing=1.6, fontsize=11)
    fig.tight_layout(w_pad=1.5)
    return fig


# ---------------------------------------------------------------------------
# 2. Newton iteration and linear systems
# ---------------------------------------------------------------------------
def fig2_1() -> Figure:
    """The monotonicity test on F(x) = arctan x."""
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.2), sharey=True)
    x0 = 1.6
    f0, s = math.atan(x0), 1 / (1 + x0**2)
    d = -f0 / s
    xs = np.linspace(-2.9, 2.4, 300)
    for ax, al, title in zip(axes, (1.0, 0.5),
                             ("$\\alpha = 1$: refused", "$\\alpha = 1/2$: accepted")):
        xt = x0 + al * d
        ft = math.atan(xt)
        db = -ft / s
        ax.axhline(0, color=AXIS, lw=1)
        ax.plot(xs, np.arctan(xs), color=INK, lw=2)
        ax.plot([x0, x0 + d], [f0, 0], color=INK2, lw=1.2, ls="--")
        lo = max(-2.9, min(xt, xt + db))
        hi = min(2.4, max(xt, xt + db))
        ax.plot([lo, hi], [ft + s * (lo - xt), ft + s * (hi - xt)], color=BLUE, lw=1.4, ls="--")
        dot(ax, x0, f0, INK)
        dot(ax, xt, ft, BLUE)
        ax.text(x0 + 0.05, f0 + 0.13, "$x$", ha="center")
        ax.text(xt + (-0.1 if al == 1 else 0.28), ft + (0.2 if al == 1 else -0.3), "$x_\\alpha$",
                ha="center")
        ax.set_title(title, fontsize=10, color=INK)
        ax.annotate("", (x0 + d, 1.62), (x0, 1.62),
                    arrowprops={"arrowstyle": "-|>", "color": INK2, "lw": 1.4, "shrinkA": 0,
                                "shrinkB": 0})
        ax.text(x0 + d / 2, 1.7, "$d$", ha="center", va="bottom")
        end = xt + db
        ax.annotate("", (min(end, 2.4), -1.62), (xt, -1.62),
                    arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 1.4, "shrinkA": 0,
                                "shrinkB": 0})
        ax.text((xt + min(end, 2.4)) / 2, -1.55, "$\\bar d$", ha="center", va="bottom")
        plot_axes(ax, "$x$", "$F(x)$" if al == 1 else "")
        ax.set_xlim(-2.9, 2.4)
        ax.set_ylim(-1.85, 2.05)
        ax.set_yticks([0], ["0"])
    fig.tight_layout(w_pad=2)
    return fig


def fig2_2() -> Figure:
    """A correction across a kink of the surface coverage."""
    fig, ax = plt.subplots(figsize=(8.0, 3.0))
    s1, s2, x0 = 2.0, 0.28, 0.93
    fk = -0.06  # F at the kink

    def f(x: float) -> float:
        return fk + (s1 if x < 1 else s2) * (x - 1)

    root = 1 - fk / s2
    pred = x0 - f(x0) / s1
    ax.axhline(0, color=AXIS, lw=1)
    ax.axvspan(1, 1.32, color="#f5f5f5", lw=0)
    ax.axvline(1, color=INK2, lw=1, ls=":")
    ax.plot([0.86, 1, 1.32], [f(0.86), fk, f(1.32)], color=INK, lw=2)
    ax.plot([x0, pred + 0.008], [f(x0), s1 * 0.008], color=BLUE, lw=1.4, ls="--")
    dot(ax, x0, f(x0), INK)
    dot(ax, pred, 0, BLUE)
    dot(ax, root, 0, AQUA)
    ax.text(x0 + 0.008, f(x0) - 0.03, "iterate $x$", ha="left", va="center")
    ax.annotate("$x + d$ with the matrix\nof the left side", (pred, 0), (1.085, 0.075),
                ha="center", va="bottom", linespacing=1.3,
                arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.8, "shrinkB": 5})
    ax.text(root, 0.025, "root", ha="center")
    dim(ax, (x0, -0.265), (pred, -0.265))
    ax.text((x0 + pred) / 2, -0.29, "$d$: small", ha="center", va="top")
    ax.text(0.865, 0.13, "coverage below 1", ha="left", color=INK2)
    ax.text(1.315, 0.13, "coverage 1 (one monolayer or more)", ha="right", color=INK2)
    plot_axes(ax, "abundance on the grain surface", "$F$")
    ax.set_yticks([0], ["0"])
    ax.set_xlim(0.86, 1.32)
    ax.set_ylim(-0.34, 0.17)
    fig.tight_layout()
    return fig


def fig2_3() -> Figure:
    """The coupled Newton iteration."""
    fig, ax = canvas(8.0, 6.7)
    x = 3.55
    a = box(ax, x, 0.35, 3.5, 0.46, "evaluate $F$ at the starting point")
    b = box(ax, x, 1.12, 3.5, 0.46, "build the matrix $A(x)$ and factorize it", "work")
    c = box(ax, x, 1.89, 3.5, 0.46, "full correction $d$ from $A\\, d = -F(x)$", "work")
    e = box(ax, x, 2.7, 3.0, 0.46, "$\\Vert d \\Vert_w \\leq 0.1$ ? (§2.1.4)", "test")
    f = box(ax, x, 3.65, 3.5, 0.62, "trial $x_\\alpha = x + \\alpha d$, no abundance below 0;\n"
            "$\\bar d$ from $A\\, \\bar d = -F(x_\\alpha)$", "work")
    g = box(ax, x, 4.6, 3.5, 0.5,
            "$\\Vert \\bar d \\Vert_2 \\leq (1 - \\alpha/4)\\, \\Vert d \\Vert_2$ ? (§2.1.2)", "test")
    i = box(ax, x, 5.4, 3.5, 0.42, "$x \\leftarrow x_\\alpha$")
    j = box(ax, x, 6.2, 3.7, 0.5,
            "$\\alpha = 1$ and $\\Vert \\bar d \\Vert_2 \\leq 0.25\\, \\Vert d \\Vert_2$ ? (§2.1.3)",
            "test")
    for p, q in ((a, b), (b, c), (c, e), (f, g), (i, j)):
        arrow(ax, [p.bottom, q.top])
    arrow(ax, [e.bottom, f.top], "no", (x + 0.22, 3.13))
    arrow(ax, [g.bottom, i.top], "yes", (x + 0.25, 5.02))
    xr = 6.85
    k = box(ax, xr, 2.7, 1.95, 0.56, "coverage kink\ncrossed? (§2.1.5)", "test", 8.5)
    ok = box(ax, xr, 3.65, 1.95, 0.42, "converged", "ok")
    arrow(ax, [e.right, k.left], "yes", (5.45, 2.56))
    arrow(ax, [k.bottom, ok.top], "no", (xr + 0.2, 3.2))
    arrow(ax, [k.top, (xr, 1.12), b.right])
    note(ax, xr, 1.75, "yes: $x \\leftarrow x + d$;\nthe second time: failed", size=8.5, color=INK)
    ax.texts[-1].set_bbox({"fc": "white", "ec": "none", "pad": 1.5})
    h2 = box(ax, xr, 4.6, 1.95, 0.62, "$\\alpha \\leftarrow \\alpha/2$; after 30\ntrials: failed", "bad", 9)
    arrow(ax, [g.right, h2.left], "no", (5.58, 4.46))
    arrow(ax, [h2.top, (xr, 4.1), (5.6, 4.1), (5.6, 3.65), f.right])
    arrow(ax, [j.left, (0.95, 6.2), (0.95, 2.7), e.left], "yes: $d \\leftarrow \\bar d$,\nsame matrix",
          (0.95, 4.6), size=8.5)
    arrow(ax, [j.bottom, (x, 6.58), (0.25, 6.58), (0.25, 1.12), b.left], "no: new matrix",
          (0.82, 1.6), size=8.5)
    return fig


# ---------------------------------------------------------------------------
# 3. Error control and step size
# ---------------------------------------------------------------------------
def fig3_1() -> Figure:
    """Step doubling for y' = -y / t_relax."""
    fig, ax = plt.subplots(figsize=(8.0, 3.4))
    z = 0.9  # h / t_relax
    ts = np.linspace(0, 1, 100)
    ax.plot(ts, np.exp(-z * ts), color=INK, lw=2)
    a, m = 1 / (1 + z), 1 / (1 + z / 2)
    b = m * m
    ax.plot([0, 1], [1, a], color=ORANGE, lw=1.5, ls="--")
    ax.plot([0, 0.5, 1], [1, m, b], color=BLUE, lw=1.5, ls="--")
    dot(ax, 0, 1, INK)
    dot(ax, 0.5, m, BLUE, ms=7)
    dot(ax, 1, a, ORANGE)
    dot(ax, 1, b, BLUE)
    ex = math.exp(-z)
    dot(ax, 1, ex, INK, ms=7)
    ax.text(0.62, 0.78, "one step of $h$: $a$", ha="left")
    ax.text(0.245, 0.60, "two steps of $h/2$: $b$", ha="right")
    ax.annotate("", (0.42, 0.728), (0.25, 0.615), arrowprops={"arrowstyle": "-", "color": INK2,
                                                             "lw": 0.8})
    ax.text(0.5, 0.52, "exact", ha="left", va="center")
    for y0, y1, x, s in ((a, b, 1.045, "$a - b$: the estimate"),
                         (b, ex, 1.045, "error of $b$")):
        dim(ax, (x, y0), (x, y1))
        ax.text(x + 0.015, (y0 + y1) / 2, s, ha="left", va="center")
    plot_axes(ax, "time", "$y$")
    ax.set_xticks([0, 0.5, 1], ["$t$", "$t + h/2$", "$t + h$"])
    ax.set_xlim(-0.03, 1.27)
    ax.set_ylim(0.36, 1.05)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# 4. Conservation and operator splitting
# ---------------------------------------------------------------------------
def fig4_1() -> Figure:
    """Projection with and without weights, two species of one element."""
    fig, ax = plt.subplots(figsize=(8.0, 3.3))
    y1, y2, tot = 1.22, 0.075, 1.0
    ex = y1 + y2 - tot
    ax.axhline(0, color=AXIS, lw=1.2)
    ax.axhspan(-0.13, 0, color="#f5f5f5", lw=0)
    xs = np.array([0.78, 1.12])
    ax.plot(xs, tot - xs, color=INK, lw=2)
    ax.text(0.848, 0.172, "required total: $y_1 + y_2 = $ const", ha="left")
    sc = tot / (y1 + y2)
    pw, pe = (y1 * sc, y2 * sc), (y1 - ex / 2, y2 - ex / 2)
    for p, c in ((pw, BLUE), (pe, ORANGE)):
        ax.annotate("", p, (y1, y2), arrowprops={"arrowstyle": "-|>", "color": c, "lw": 1.8,
                                                 "shrinkA": 4, "shrinkB": 5})
        dot(ax, p[0], p[1], c)
    dot(ax, y1, y2, INK)
    ax.text(y1 + 0.01, y2 + 0.012, "solution $y$", ha="left", va="bottom")
    ax.text(1.085, 0.083, "$w_i = y_i$: both change by the same factor", ha="center", va="bottom")
    ax.text(1.15, -0.05, "$w_i = 1$: the same amount for both;\nthe trace species becomes negative",
            ha="left", va="center", linespacing=1.3)
    ax.set_xlabel("main carrier $y_1$")
    ax.set_ylabel("trace species $y_2$")
    ax.set_xticks([])
    ax.set_yticks([0], ["0"])
    ax.set_xlim(0.78, 1.36)
    ax.set_ylim(-0.13, 0.2)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# 5. Optional integrators
# ---------------------------------------------------------------------------
def fig5_1() -> Figure:
    """The steps of the five methods."""
    fig, ax = canvas(8.0, 4.0)
    x0, x1 = 3.35, 5.75
    ax.text(x0, 0.22, "$t$", ha="center")
    ax.text(x1, 0.22, "$t + h$", ha="center")
    ax.text(6.15, 0.22, "error estimate", ha="left", color=INK2)
    names = ("backward Euler\n(default)", "BDF2", "RODAS3", "per-species\nsub-steps",
             "one checked step")
    ests = ("difference of the two\nsolutions", "difference from the\npredictor",
            "embedded solution\nof order 2", "none; $h$ from the\ntime scales",
            "none; the call is\nchecked at its end")
    for n, (nm, es) in enumerate(zip(names, ests)):
        y = 0.68 + 0.71 * n
        if n:
            ax.plot([0.2, 7.8], [y - 0.355] * 2, color=GRID, lw=1)
        ax.text(0.3, y, nm, ha="left", va="center", linespacing=1.3)
        ax.text(6.15, y, es, ha="left", va="center", fontsize=9, linespacing=1.3)
    y = 0.68
    ax.plot([x0, x1], [y - 0.12] * 2, color=ORANGE, lw=2.2)
    ax.plot([x0, x1], [y + 0.12] * 2, color=BLUE, lw=2.2)
    for yy, xs, c in ((y - 0.12, (x1,), ORANGE), (y + 0.12, ((x0 + x1) / 2, x1), BLUE)):
        dot(ax, x0, yy, INK, ms=7)
        for x in xs:
            dot(ax, x, yy, c, ms=7)
    y += 0.71
    xp = x0 - 1.15
    ax.plot([xp, x0], [y, y], color=INK2, lw=1.4, ls="--")
    ax.plot([x0, x1], [y, y], color=BLUE, lw=2.2)
    dot(ax, xp, y, INK, ms=7)
    dot(ax, x0, y, INK, ms=7)
    dot(ax, x1, y, BLUE, ms=7)
    ax.text((xp + x0) / 2, y - 0.14, "last step", ha="center", va="center", fontsize=8.5,
            color=INK2)
    y += 0.71
    ax.plot([x0, x1], [y, y], color=BLUE, lw=2.2)
    dot(ax, x0, y, INK, ms=7)
    dot(ax, x1, y, BLUE, ms=7)
    ax.text((x0 + x1) / 2, y - 0.14, "4 linear systems, 1 matrix", ha="center", va="center",
            fontsize=8.5, color=INK2)
    y += 0.71
    xs = [x0, x0 + 0.35, x0 + 0.75, x0 + 1.2, x0 + 1.75, x1]
    ax.plot([x0, x1], [y, y], color=BLUE, lw=2.2)
    dot(ax, x0, y, INK, ms=7)
    for x in xs[1:]:
        dot(ax, x, y, BLUE, ms=7)
    ax.text((x0 + x1) / 2, y - 0.16, "many short steps", ha="center", va="center", fontsize=8.5,
            color=INK2)
    y += 0.71
    ax.plot([x0, x1], [y, y], color=BLUE, lw=2.2)
    dot(ax, x0, y, INK, ms=7)
    dot(ax, x1, y, BLUE, ms=7)
    ax.text((x0 + x1) / 2, y - 0.14, "$h = \\Delta t$", ha="center", va="center", fontsize=8.5,
            color=INK2)
    return fig


def fig5_2() -> Figure:
    """BDF2 and the estimate of its error, for y' = -y."""
    fig, ax = plt.subplots(figsize=(8.0, 4.0))
    h = 0.8
    t = np.array([-2 * h, -h, 0.0])
    y = np.exp(-t)
    pred = 3 * y[2] - 3 * y[1] + y[0]
    sol = (4 * y[2] - y[1]) / 3 / (1 + 2 / 3 * h)
    ts = np.linspace(-2 * h, h, 200)
    ax.plot(ts, np.exp(-ts), color=INK, lw=2)
    ax.text(-1.62 * h, 3.85, "exact", ha="left")
    cp = np.polyfit(t, y, 2)
    tp = np.linspace(0, h, 50)
    ax.plot(tp, np.polyval(cp, tp), color=ORANGE, lw=1.6, ls="--")
    cs = np.polyfit(np.array([-h, 0.0, h]), np.array([y[1], y[2], sol]), 2)
    tb = np.linspace(-h, 1.12 * h, 80)
    ax.plot(tb, np.polyval(cs, tb), color=BLUE, lw=1.6, ls="--")
    for a, b in zip(t, y):
        dot(ax, float(a), float(b), INK)
    dot(ax, h, float(pred), ORANGE)
    dot(ax, h, float(sol), BLUE)
    ax.text(h + 0.08, pred + 0.12, "predictor $x^\\mathrm{P}$: polynomial through\n"
            "$x_{n-2},\\ x_{n-1},\\ x_n$", ha="left", va="bottom", linespacing=1.3)
    ax.text(h + 0.08, sol, "BDF2: $x_{n+1}$, on the parabola through\n$x_{n-1},\\ x_n,\\ x_{n+1}$ with slope "
            "$f(x_{n+1})$ at the end", ha="left", va="center", linespacing=1.3)
    dim(ax, (h, float(sol) + 0.09), (h, float(pred) - 0.09))
    ax.text(h + 0.08, float(pred) - 0.27, "difference × 2/11 = error estimate", ha="left",
            va="center")
    plot_axes(ax, "time", "$x$")
    ax.set_xticks([-2 * h, -h, 0, h], ["$t_{n-2}$", "$t_{n-1}$", "$t_n$", "$t_{n+1}$"])
    ax.set_xlim(-2.15 * h, 2.9 * h)
    ax.set_ylim(0.0, 5.3)
    fig.tight_layout()
    return fig


FIGURES: dict[str, Callable[[], Figure]] = {
    "fig0_1": fig0_1,
    "fig1_1": fig1_1, "fig1_2": fig1_2,
    "fig2_1": fig2_1, "fig2_2": fig2_2, "fig2_3": fig2_3,
    "fig3_1": fig3_1,
    "fig4_1": fig4_1,
    "fig5_1": fig5_1, "fig5_2": fig5_2,
}


def main() -> None:
    root = FilePath(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Draw the figures of docs/numerics/.")
    ap.add_argument("names", nargs="*", metavar="NAME", help="figures to draw (default: all)")
    ap.add_argument("--out", type=FilePath, default=root / "docs/img/numerics")
    ap.add_argument("--png", action="store_true", help="write PNG files as well")
    args = ap.parse_args()
    names: list[str] = args.names or list(FIGURES)
    unknown = [n for n in names if n not in FIGURES]
    if unknown:
        ap.error(f"unknown figure: {', '.join(unknown)}")
    out: FilePath = args.out
    out.mkdir(parents=True, exist_ok=True)
    for n in names:
        fig = FIGURES[n]()
        fig.savefig(out / f"{n}.svg", metadata={"Date": None})
        if args.png:
            fig.savefig(out / f"{n}.png", dpi=110)
        plt.close(fig)
        print(out / f"{n}.svg")


if __name__ == "__main__":
    main()
