"""Shared matplotlib helpers for the OpenFEC-Bench plotting modules.

Importing this module has **no** matplotlib side effects: matplotlib is only
imported (and the non-interactive ``Agg`` backend only selected) when a plotting
function explicitly calls :func:`ensure_agg_backend`.  Install the plotting
dependency with ``pip install "openfec-bench[plot]"``.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

_PUBLICATION_RC: dict[str, Any] = {
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#cbd5e1",
    "legend.framealpha": 0.92,
    "savefig.facecolor": "white",
}


def ensure_agg_backend() -> None:
    """Select the headless ``Agg`` backend lazily, right before figures are drawn.

    The backend is left untouched when the user already chose one via the
    ``MPLBACKEND`` environment variable.  Figures in this package are only
    written to files, so ``Agg`` is always sufficient.
    """
    try:
        import matplotlib
    except ImportError as exc:  # pragma: no cover - depends on install extras
        raise ImportError(
            "matplotlib is required for plotting; install it with "
            "`pip install \"openfec-bench[plot]\"`."
        ) from exc
    if os.environ.get("MPLBACKEND"):
        return
    if str(matplotlib.get_backend()).lower() != "agg":
        matplotlib.use("Agg", force=True)


def apply_publication_style() -> None:
    """Apply the shared publication-grade rcParams (opt-in, mutates global rcParams)."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(_PUBLICATION_RC)


def clean_spines(ax: Any, keep_right: bool = False) -> None:
    """Hide the top (and optionally right) spine and add a light dotted grid."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(keep_right)
    ax.grid(color="#cbd5e1", linestyle=":", linewidth=0.65, alpha=0.75)
    ax.set_axisbelow(True)


def save_figure(fig: Any, path: str | Path, dpi: int = 160) -> Path:
    """Save ``fig`` to ``path`` (creating parent dirs), close it, return the path."""
    import matplotlib.pyplot as plt

    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=dpi)
    plt.close(fig)
    return dest
