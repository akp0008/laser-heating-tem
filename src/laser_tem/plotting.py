"""Publication-quality matplotlib styling and figure export helpers (Nature / ACS Nano style)."""
from __future__ import annotations

import os
from typing import Tuple
import matplotlib as mpl
import matplotlib.pyplot as plt


# Colorblind-safe Okabe-Ito / Tol palette suited for Nature / ACS Nano figures
PALETTE = {
    "navy": "#1B365D",
    "teal": "#00798C",
    "vermilion": "#D1495B",
    "amber": "#EDAE49",
    "purple": "#6A4C93",
    "green": "#2E8B57",
    "slate": "#4A5859",
    "light_gray": "#D9E1E5",
    "bg_tint": "#F5F8FA",
    "graphene": "#00798C",      # Teal for Case 1 (Graphene, 10 ms)
    "mose2_10ms": "#D1495B",    # Vermilion for Case 2 (MoSe2, 10 ms)
    "mose2_300us": "#1B365D",   # Navy for Case 3 (MoSe2, 300 us)
    "support": "#6A4C93",       # Purple for SiNx support
    "cw_ref": "#2E8B57",        # Forest green for CW 77 K reference
}


def apply_publication_style() -> None:
    """Configure matplotlib rcParams for crisp publication-ready vector PDF & 300 dpi PNG."""
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.0,
            "axes.titlesize": 10.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.labelweight": "normal",
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.minor.width": 0.5,
            "ytick.minor.width": 0.5,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "legend.fontsize": 8.0,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#CCCCCC",
            "grid.color": "#D8E0E5",
            "grid.linewidth": 0.6,
            "grid.alpha": 0.7,
            "lines.linewidth": 1.8,
            "pdf.fonttype": 42,  # TrueType fonts embedded for Illustrator/journal compliance
            "ps.fonttype": 42,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.08,
        }
    )


def add_panel_label(
    ax: plt.Axes,
    label: str,
    x: float = -0.11,
    y: float = 1.06,
    fontsize: float = 11.5,
) -> None:
    """Place a bold lowercase panel tag (e.g., 'a', 'b', 'c') in the upper-left margin."""
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        va="bottom",
        ha="left",
        color="#111111",
    )


def save_figure(fig: plt.Figure, out_dir: str, stem: str, dpi: int = 300) -> Tuple[str, str]:
    """Save figure as both vector PDF and high-resolution PNG."""
    os.makedirs(out_dir, exist_ok=True)
    pdf_path = os.path.join(out_dir, f"{stem}.pdf")
    png_path = os.path.join(out_dir, f"{stem}.png")
    fig.savefig(pdf_path, format="pdf", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(png_path, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.08)
    return pdf_path, png_path
