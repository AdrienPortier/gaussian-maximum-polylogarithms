"""Generate the manuscript and README figures for the contour and radial laws."""

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ASSETS = Path(__file__).resolve().parents[1] / "assets"
BLUE = "#1769aa"
ORANGE = "#b24a1f"
TEAL = "#187963"
INK = "#26354a"
GRID = "#dce3eb"

plt.rcParams.update({
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#a7b3c2",
    "pdf.fonttype": 42,
})


def save_figure(fig, stem):
    for extension in ("pdf", "png"):
        fig.savefig(ASSETS / f"{stem}.{extension}", dpi=190, facecolor="white",
                    bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def contour_figure():
    fig, (movement, contour) = plt.subplots(1, 2, figsize=(9.5, 3.4),
                                             layout="constrained")
    x0 = np.linspace(-2, .65, 300)
    pole = np.sqrt((10 - x0) / (10 * (1 - x0)))
    inner_pole = math.sqrt(11 / 20)
    movement.set_title("A pole reaches the endpoint", loc="left")
    movement.plot(x0, pole, color=ORANGE, linewidth=2)
    movement.axhline(1, color=INK, linewidth=1, linestyle="--")
    movement.scatter([-1, 0], [inner_pole, 1], color=ORANGE, s=52, zorder=3,
                     edgecolors="white")
    movement.annotate(r"$x_0=-1$", (-1, inner_pole), (-9, -18), textcoords="offset points")
    movement.annotate(r"$x_0=0$ ($n=10$)", (0, 1), (-78, 28), textcoords="offset points",
                      arrowprops={"arrowstyle": "-", "color": ORANGE, "linewidth": .8})
    movement.set(xlabel=r"Leftmost point $x_0$", ylabel=r"Letter $a=C(H)^{-1/2}$",
                 xlim=(-2.1, .7), ylim=(.54, 1.7), xticks=[-2, -1, 0, .5])
    movement.set_axisbelow(True)
    movement.grid(axis="y", color=GRID, linewidth=.7)
    movement.spines[["left", "bottom"]].set_position(("outward", 4))

    contour.set_title("One contour for both configurations", loc="left")
    contour.axhline(0, lw=1, color="#a7b3c2")
    contour.axvline(0, lw=1, color="#a7b3c2")
    contour.plot([0, .5, 1], [0, .5, 0], color=BLUE, lw=2.2)
    contour.annotate("", xy=(.34, .34), xytext=(.24, .24),
                     arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 2})
    contour.annotate("", xy=(.81, .19), xytext=(.71, .29),
                     arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 2})
    contour.text(.55, .50, r"$\gamma$", color=BLUE, va="bottom", fontsize=13)
    contour.scatter([0], [0], color=BLUE, s=26, zorder=3)
    contour.scatter([inner_pole], [0], color=ORANGE, s=50, zorder=3,
                    edgecolors="white")
    contour.scatter([1], [0], facecolors="white", edgecolors=ORANGE, linewidths=1.6,
                    s=57, zorder=4)
    contour.annotate(r"$a(-1)$", (inner_pole, 0), (-22, -18),
                     textcoords="offset points", color=ORANGE)
    contour.annotate(r"$a(0)=1$", (1, 0), (5, -18),
                     textcoords="offset points", color=ORANGE)
    contour.set(xlabel=r"$\operatorname{Re}t$", ylabel=r"$\operatorname{Im}t$",
                xlim=(-.12, 1.38), ylim=(-.19, .65), xticks=[0, .5, 1],
                yticks=[0, .25, .5], aspect="equal")
    contour.spines[["left", "bottom"]].set_visible(False)
    contour.tick_params(length=0)
    save_figure(fig, "quadrangulation-contour")


def radial_figure():
    n = np.arange(3, 65)
    angle = np.pi / n
    mean_angle = np.sin(angle) / angle
    second_moment = 1 + np.sin(2 * angle) / (2 * angle)
    # Each radius has E[R^2]=2, hence each projected variable has unit variance.
    models = [
        ("Uniform on a circle", math.sqrt(2), TEAL, "-"),
        ("Gaussian", math.sqrt(math.pi / 2), BLUE, "--"),
        ("Student (3 d.f.)", 1, ORANGE, "-."),
    ]
    fig, (mean_ax, var_ax) = plt.subplots(1, 2, figsize=(9.5, 3.7), layout="constrained")
    for name, mean_radius, color, line in models:
        mean = mean_radius * mean_angle
        mean_ax.plot(n, mean, label=name, color=color, linestyle=line, lw=2.2)
        var_ax.plot(n, second_moment - mean**2, color=color, linestyle=line, lw=2.2)
    mean_ax.set_title("Expected maximum", loc="left")
    mean_ax.set(ylabel=r"$\mathrm{E}[M_n]$", ylim=(.76, 1.47))
    var_ax.set_title("Variance of the maximum", loc="left")
    var_ax.set(ylabel=r"$\mathrm{Var}(M_n)$", ylim=(-.025, 1.10))
    for ax in (mean_ax, var_ax):
        ax.set(xlabel="Number of directions", xscale="log", xlim=(3, 64),
               xticks=[3, 4, 8, 16, 32, 64], xticklabels=[3, 4, 8, 16, 32, 64])
        ax.tick_params(which="minor", length=0)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, linewidth=.7)
    mean_ax.legend(loc="center right", frameon=False, fontsize=9.5)
    save_figure(fig, "elliptical-maxima")


if __name__ == "__main__":
    contour_figure()
    radial_figure()
