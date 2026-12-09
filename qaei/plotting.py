"""Offline Cartopy maps for regular fuel grids and cubed-sphere atmospheric fields."""

from pathlib import Path
import os

# Keep the font cache inside this checkout, including restricted Windows sessions.
os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1]/".cache"/"matplotlib"))

import cartopy.crs as ccrs
from cartopy.io import shapereader
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
import numpy as np

import config as C


def coastline_geometries():
    """Return local Natural Earth 110m coastline geometries in geographic degrees; never download."""
    path = Path(__file__).resolve().parents[1]/C.CARTOPY_ASSET_DIR/"ne_110m_coastline.shp"
    if not all(path.with_suffix(suffix).is_file() for suffix in (".shp", ".shx", ".dbf")):
        raise FileNotFoundError("Coastline assets missing. Run: python scripts/setup_maps.py (one-time network setup)")
    reader = shapereader.Reader(path)
    try:
        return tuple(reader.geometries())
    finally:
        reader.close()


def _axes():
    """Create global PlateCarree axes with locally stored coastlines in degrees."""
    fig, ax = plt.subplots(figsize=(12, 6), subplot_kw={"projection": ccrs.PlateCarree()})
    ax.set_global()
    ax.add_geometries(coastline_geometries(), crs=ccrs.PlateCarree(), facecolor="none", edgecolor="0.25", linewidth=0.4)
    gl = ax.gridlines(draw_labels=True, linewidth=0.3, alpha=0.4)
    gl.top_labels = gl.right_labels = False
    return fig, ax


def plot_grid(field_2d, lat_edges, lon_edges, label, fname, log=False):
    """Save regular-grid map; field units stated in label, edges degrees, fname a PNG path."""
    field = np.asarray(field_2d, dtype=float)
    if field.shape != (len(lat_edges)-1, len(lon_edges)-1) or not np.isfinite(field).all():
        raise ValueError("Invalid regular-grid map shape or nonfinite field")
    fig, ax = _axes()
    if log:
        positive = field[field > 0]
        if positive.size == 0:
            plt.close(fig)
            raise ValueError("Logarithmic fuel map requires positive fuel")
        norm = LogNorm(vmin=positive.min(), vmax=max(positive.max(), positive.min()*1.01))
        field = np.ma.masked_less_equal(field, 0)
    else:
        norm = None
    im = ax.pcolormesh(lon_edges, lat_edges, field, norm=norm, cmap="viridis",
                       transform=ccrs.PlateCarree(), shading="flat", rasterized=True)
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.08, shrink=0.8).set_label(label)
    ax.set_title("Annual cruise fuel — BAU")
    fig.savefig(fname, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_sfc_cs(grid_ds, data, label, fname):
    """Save cubed-sphere [6,48,48] change map; grid bounds degrees, data units in label."""
    values = np.asarray(data, dtype=float)
    if values.shape != (6, 48, 48) or not np.isfinite(values).all():
        raise ValueError("Cubed-sphere map must contain finite [6,48,48] values")
    fig, ax = _axes()
    limit = max(float(np.abs(values).max()), np.finfo(float).eps)
    norm = Normalize(-limit, limit)
    # Cell corners and Cartopy's wrap handling prevent spurious strips across the dateline.
    for face in range(6):
        im = ax.pcolormesh(grid_ds["lon_b"].values[face], grid_ds["lat_b"].values[face], values[face],
                           transform=ccrs.PlateCarree(), cmap="RdBu_r", norm=norm,
                           shading="flat", rasterized=True)
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.08, shrink=0.8).set_label(label)
    ax.set_title("Annual-mean atmospheric change — BAU")
    fig.savefig(fname, dpi=180, bbox_inches="tight")
    plt.close(fig)
