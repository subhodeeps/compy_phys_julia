# Draws bifurcation.png from bifurcation.csv, in the Kitty theme's colours.
# Needs numpy, matplotlib and LaTeX.
# Usage: python plot.py [bifurcation_metal.csv]    (the picture gets the name of the data)
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

here = Path(__file__).parent
bg, fg, line = "#282a2e", "#e4e4e4", "#bfbfbf"

data = here / (sys.argv[1] if len(sys.argv) > 1 else "bifurcation.csv")
counts = np.genfromtxt(data, delimiter=",").T  # empty cell = never visited
density = np.ma.masked_invalid(np.log10(counts / 1000))

plt.rcParams.update({
    "text.usetex": True, "font.family": "serif", "font.size": 15,
    "text.color": fg, "axes.labelcolor": fg, "axes.edgecolor": line,
    "xtick.color": line, "ytick.color": line,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.pad": 7, "ytick.major.pad": 7,
})
cmap = LinearSegmentedColormap.from_list("kitty", [bg, "#5c4c79", "#bb6dc3", "#4e97d6", fg])
fig, ax = plt.subplots(figsize=(8.2, 4.7), dpi=220)
fig.patch.set_facecolor(bg)
ax.set_facecolor(bg)
ax.imshow(density, origin="lower", aspect="auto", extent=(2.8, 4, 0, 1),
          cmap=cmap, vmin=-3.2, vmax=0, interpolation="antialiased")
ax.set_xlabel(r"$\alpha$")
ax.set_ylabel(r"$x_n$")
ax.set_title(r"$x_n=\alpha\,x_{n-1}(1-x_{n-1})$")
fig.savefig(data.with_suffix(".png"), bbox_inches="tight", pad_inches=0.1)
