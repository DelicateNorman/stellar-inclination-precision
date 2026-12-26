"""Render the moment-cancelling perturbation and a numerical latitude law."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from independent import solve, wave

n = 4
m, q, q0, _ = solve(n, grid=1500, nodes=180)
t = np.linspace(0, 1, 2500)
navy = "#16304A"
teal = "#00685E"
red = "#B54419"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.titlecolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)
fig, axes = plt.subplots(1, 2, figsize=(9, 2.8), layout="constrained")
for i, ax in enumerate(axes):
    ax.axhline(0, lw=0.7, color=navy, alpha=0.65)
    y = (wave(t, n) if i == 0 else (q(t, 2) - 0.5)) * 1e3
    ax.plot(t, y, color=teal if i == 0 else red, lw=1.65)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    ax.set_xlim(0, 0.3)
    ax.set_title(
        ["Target on the high-speed wing", "Change in latitude-law curvature"][i],
        loc="left",
        fontsize=11.5,
    )
    ax.set_xlabel([r"Squared-speed deficit  $t$", r"Squared-speed deficit  $s$"][i])
    ax.set_ylabel([r"$10^3 R_4(t)$", r"$10^3 [q''(s)-1/2]$"][i])
fig.savefig("edge.png", dpi=220)
