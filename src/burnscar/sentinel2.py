"""Read Sentinel-2 L2A bands from the free AWS Open Data COG archive (no account needed).

A scene id like ``S2A_44UMA_20230601_0_L2A`` maps to
``https://sentinel-cogs.s3.us-west-2.amazonaws.com/sentinel-s2-l2a-cogs/44/U/MA/2023/6/<id>/<band>.tif``.
Only the window covering your area is read, thanks to Cloud-Optimized GeoTIFF range requests.
"""
import re

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import reproject, transform_bounds
from rasterio.transform import from_origin

ROOT = "https://sentinel-cogs.s3.us-west-2.amazonaws.com/sentinel-s2-l2a-cogs"
SCENE = re.compile(r"^S2[ABC]_(\d{1,2})([C-X])([A-Z]{2})_(\d{4})(\d{2})(\d{2})_\d+_L2A$")

# Scene classification (SCL) values to drop: no data, saturated, cloud shadow, water,
# cloud medium/high probability, thin cirrus, snow.
SCL_BAD = (0, 1, 3, 6, 8, 9, 10, 11)


def band_url(scene_id: str, band: str, root: str = ROOT) -> str:
    m = SCENE.match(scene_id)
    if not m:
        raise ValueError(f"not a Sentinel-2 L2A COG scene id: {scene_id}")
    zone, lat_band, square, year, month, _ = m.groups()
    return f"{root}/{int(zone)}/{lat_band}/{square}/{year}/{int(month)}/{scene_id}/{band}.tif"


def utm_epsg(scene_id: str) -> int:
    m = SCENE.match(scene_id)
    zone, lat_band = int(m.group(1)), m.group(2)
    return (32600 if lat_band >= "N" else 32700) + zone


class Grid:
    """Target grid: bbox in the given CRS at a fixed resolution."""

    def __init__(self, bounds, crs, res=20.0):
        left, bottom, right, top = bounds
        self.crs, self.res = crs, res
        self.width = int(round((right - left) / res))
        self.height = int(round((top - bottom) / res))
        self.transform = from_origin(left, top, res, res)

    @classmethod
    def from_lonlat(cls, bbox, crs, res=20.0):
        b = transform_bounds("EPSG:4326", crs, *bbox)
        snap = lambda v, f: f(v / res) * res
        import math
        return cls((snap(b[0], math.floor), snap(b[1], math.floor),
                    snap(b[2], math.ceil), snap(b[3], math.ceil)), crs, res)

    @property
    def pixel_area(self):
        return self.res * self.res


def read_to_grid(url: str, grid: Grid, resampling=Resampling.bilinear, dtype="float32"):
    """Reproject a (remote) raster onto ``grid``; pixels it does not cover are NaN / 0."""
    out = np.full((grid.height, grid.width), np.nan if dtype.startswith("float") else 0, dtype)
    with rasterio.open(url) as src:
        reproject(rasterio.band(src, 1), out, dst_transform=grid.transform, dst_crs=grid.crs,
                  resampling=resampling, src_nodata=0,
                  dst_nodata=np.nan if dtype.startswith("float") else 0)
    return out


def composite(scene_ids, grid: Grid, mask_clouds=True, reader=read_to_grid):
    """NIR (B8A) and SWIR2 (B12) for the grid, filled from several scenes (first wins),
    with clouds, shadows, water and snow set to NaN."""
    nir = np.full((grid.height, grid.width), np.nan, "float32")
    swir = nir.copy()
    for sid in scene_ids:
        a = reader(band_url(sid, "B8A"), grid)
        b = reader(band_url(sid, "B12"), grid)
        ok = np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
        if mask_clouds:
            scl = reader(band_url(sid, "SCL"), grid, Resampling.nearest, "uint8")
            ok &= ~np.isin(scl, SCL_BAD)
        fill = ok & np.isnan(nir)
        nir[fill], swir[fill] = a[fill], b[fill]
    return nir, swir
