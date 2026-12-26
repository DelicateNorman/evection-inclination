"""Numerical sweep in strength and a direct test of the limiting trace."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from independent import limit, transfer, asymptotic_trace, np

ink = "#16304a"
ocean = "#007b74"
fire = "#b64619"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.edgecolor": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, (left, right) = plt.subplots(1, 2, figsize=(10.7, 4.1), width_ratios=[1.1, 1])
fig.subplots_adjust(left=0.076, right=0.975, bottom=0.17, top=0.84, wspace=0.34)
left.set_title(
    "A    Instability windows at $a=1$",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
right.set_title(
    "B    Logarithmic density",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
for ax in (left, right):
    ax.grid(axis="y", color="#d3e0e3", lw=0.7)
    ax.set_axisbelow(True)
h = np.linspace(12, 25, 2601)
S = limit(1.0)[1]
tr = np.abs([asymptotic_trace(1.0, v, S) for v in h])
left.fill_between(h, 0, 2.2, where=tr > 2, color="#ffdac5", alpha=0.95)
left.axhline(2, color=fire, lw=1, ls="--")
left.plot(h, tr, color=ink, lw=1.7, label="Limiting form")
hs = np.linspace(12.1, 24.9, 42)
left.scatter(
    hs,
    [abs(np.trace(transfer(1.0, 1, v))) for v in hs],
    s=15,
    facecolor="white",
    edgecolor=ocean,
    label="Direct half-turn",
    zorder=5,
)
left.set(
    xlim=(12, 25),
    ylim=(0, 2.23),
    xlabel=r"Log distance,  $h=-\log\delta$",
    ylabel="Absolute trace",
)
left.legend(ncols=2, loc="lower center", framealpha=0.98, fontsize=9)
a = np.geomspace(1.0e-4, 15, 95)
frac = [2 / np.pi * np.arctan(abs(limit(r)[0])) for r in a]
right.semilogx(a, frac, color=ocean, lw=2.5)
right.scatter([1], [0.099915372], color=fire, s=28, zorder=4)
right.annotate(
    "Certified at $a=1$\n$P$ ≈ 0.09991537",
    (1, 0.099915372),
    xytext=(0.18, 0.41),
    arrowprops=dict(arrowstyle="->", color=fire),
    color=fire,
    fontsize=9,
)
right.set(
    xlim=(1.0e-4, 15),
    ylim=(0, 1.02),
    xlabel="Relativistic strength parameter,  $a$",
    ylabel="Fraction unstable",
)
fig.savefig("windows.png", dpi=190)
