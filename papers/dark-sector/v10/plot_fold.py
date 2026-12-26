"""Regenerate fold-illustration.pdf from the v10 example; needs Matplotlib."""

from math import exp, expm1
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from check_fold import fold


def h(s):
    """Stationary-radius curve for b=1."""
    return (1 + s) ** 2 * exp(-s) * (-expm1(-s))


def density_crossing(low, high, target):
    """Bisect one bracketed crossing of h(s)=target."""
    below_at_low = h(low) < target
    if (h(high) < target) == below_at_low:
        raise ValueError("The given interval does not bracket the target.")
    for _ in range(64):
        mid = (low + high) / 2
        if (h(mid) < target) == below_at_low:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def main():
    s_fold, h_max = fold(1)
    eta_today = 0.265 / (2 * 0.685)
    inner = density_crossing(0, s_fold, eta_today)
    outer = density_crossing(s_fold, 8, eta_today)
    s = [8 * i / 799 for i in range(800)]
    blue, green, warm = "#365da8", "#2c816b", "#a35639"
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelcolor": "#263348", "text.color": "#263348",
        "xtick.color": "#586579", "ytick.color": "#586579",
    })
    fig, ax = plt.subplots(figsize=(6.2, 2.45), layout="constrained")
    ax.plot(s, [h(v) for v in s], color=blue, lw=2)
    ax.axhline(eta_today, color=green, lw=1, ls="--")
    ax.axhline(h_max, color=warm, lw=0.8, ls=":")
    ax.scatter([inner], [eta_today], s=38, color=green, zorder=3)
    ax.scatter([outer], [eta_today], s=38, edgecolors=green,
               facecolors="white", lw=1.4, zorder=3)
    ax.scatter([s_fold], [h_max], s=28, color=warm, zorder=3)
    for label, point, offset, colour in [
        ("fold", (s_fold, h_max), (16, 3), "#8c482f"),
        ("local minimum", (inner, eta_today), (18, 9), "#1b614e"),
        ("local maximum", (outer, eta_today), (-25, 13), "#1b614e"),
    ]:
        ax.annotate(label, point, xytext=offset, textcoords="offset points",
                    color=colour)
    ax.text(7.95, eta_today + 0.034, r"$\eta_0$", ha="right", color="#1b614e")
    ax.set(xlim=(0, 8), ylim=(0, 1.3), xticks=range(9),
           yticks=[i / 5 for i in range(7)],
           xlabel=r"Radius coordinate $s=\lambda(\chi-\chi_c)/M$",
           ylabel=r"$h_1(s)$")
    ax.grid(axis="y", color="#8c9aa6", alpha=0.14)
    fig.savefig(Path(__file__).with_name("fold-illustration.pdf"),
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
