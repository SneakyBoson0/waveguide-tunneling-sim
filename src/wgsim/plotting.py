"""Shared figure style, so the same quantity has the same look in every figure.

Rules: axis labels with units, a legend whenever there are two or more series, ordered
series (e.g. increasing loss) in one hue from dark to light, vector PDF output.
"""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

# One blue ramp for ordered series (dark = ideal/lossless, light = most lossy).
RAMP = ["#0e3d7e", "#1b64be", "#519ced", "#9dc8f7"]
REFERENCE = "#666666"     # grey for reference curves (empty guide, estimates)
ACCENT = "#f47230"        # orange for the second method in comparisons (e.g. FDFD vs cascade)
MTM_FILL = "#efefef"      # background band marking the metamaterial / slab region

STYLE = {
    "figure.figsize": (6.4, 3.6),
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#e7e7e7",
    "grid.linewidth": 0.6,
    "lines.linewidth": 1.8,
    "legend.frameon": False,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
}


def use_style():
    mpl.rcParams.update(STYLE)


def save(fig, name, folder="figures"):
    """Save fig as folder/name.pdf (creating the folder) and return the path."""
    path = Path(folder) / f"{name}.pdf"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, metadata={"CreationDate": None})   # no timestamp, so reruns give identical files
    plt.close(fig)
    return path
