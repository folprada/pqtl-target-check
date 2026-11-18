"""One look for all figures: colours, fonts, axes.

Rules followed in every figure:
  - the data is the only thing with a strong colour,
  - text is always dark grey or black, never in the colour of the data,
  - grid lines and axes are thin and light,
  - one colour family per figure unless colours must tell groups apart.
"""

import matplotlib

matplotlib.use("Agg")          # draw into files, no window needed
import matplotlib.pyplot as plt

# Colours (hex codes).
SURFACE = "#ffffff"            # background
TEXT = "#0b0b0b"               # titles
TEXT_SECONDARY = "#52514e"     # axis labels, notes
GRID = "#e1e0d9"               # grid lines
AXIS = "#c3c2b7"               # axis lines
BLUE = "#2a78d6"               # the main data colour
BLUE_DARK = "#1c5cab"          # a darker step of the same blue
BLUE_LIGHT = "#6da7ec"         # a lighter step of the same blue

DPI = 200                      # dots per inch of the saved PNG files


def apply_style():
    """Set matplotlib's defaults for all figures made afterwards."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",      # ships with matplotlib, same on every machine
        "font.size": 9,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "text.color": TEXT,
        "axes.labelcolor": TEXT_SECONDARY,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "xtick.color": TEXT_SECONDARY,
        "ytick.color": TEXT_SECONDARY,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
    })


def light_horizontal_grid(ax):
    """Thin horizontal grid lines behind the data, no vertical ones."""
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, width=0.8)
