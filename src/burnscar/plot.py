"""Quick-look map: post-fire false colour with severity overlay (needs matplotlib)."""
import numpy as np

COLORS = ["#00000000", "#f5e050", "#f2a541", "#d9481c", "#7a0f0f"]


def save_map(nir, swir, cls, path, title="", hotspots=None, extent=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    from .severity import SEVERITY_CLASSES

    def stretch(a):
        lo, hi = np.nanpercentile(a, [2, 98])
        return np.clip((a - lo) / (hi - lo + 1e-6), 0, 1)

    grey = np.nan_to_num(stretch(nir) * 0.6 + stretch(swir) * 0.4)
    fig, ax = plt.subplots(figsize=(8, 8), dpi=110)
    ax.imshow(grey, cmap="gray", extent=extent)
    ov = np.ma.masked_where((cls == 0) | (cls == 255), cls)
    ax.imshow(ov, cmap=ListedColormap(COLORS), vmin=0, vmax=4, interpolation="nearest", extent=extent)
    if hotspots and extent:
        ax.scatter([p[0] for p in hotspots], [p[1] for p in hotspots], s=3, c="cyan", label="hotspots")
    handles = [Patch(color=COLORS[i], label=SEVERITY_CLASSES[i][1]) for i in range(1, 5)]
    ax.legend(handles=handles, loc="lower left", fontsize=8, title="burn severity (dNBR)")
    ax.set_title(title, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
