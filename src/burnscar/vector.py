"""Raster mask -> burned-area polygons in WGS84 GeoJSON."""
import json

import numpy as np
from rasterio import features
from rasterio.warp import transform_geom
from shapely.geometry import mapping, shape
from shapely.ops import unary_union


def polygons(mask, transform, crs, min_area_ha=5.0, simplify_m=None):
    """Polygons of ``mask`` (True = burned) with their area in hectares, largest first.
    Areas are computed in the raster CRS (metres), geometries returned in lon/lat."""
    mask = np.asarray(mask, dtype="uint8")
    geoms = [shape(g) for g, v in features.shapes(mask, mask=mask.astype(bool), transform=transform) if v]
    merged = unary_union(geoms) if geoms else None
    parts = [] if merged is None else getattr(merged, "geoms", [merged])
    out = []
    for g in parts:
        ha = g.area / 1e4
        if ha < min_area_ha:
            continue
        if simplify_m:
            g = g.simplify(simplify_m, preserve_topology=True)
        out.append({"area_ha": round(ha, 2), "geometry": transform_geom(crs, "EPSG:4326", mapping(g))})
    return sorted(out, key=lambda p: -p["area_ha"])


def to_geojson(polys, path, **props):
    fc = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"id": i + 1, "area_ha": p["area_ha"], **props},
         "geometry": p["geometry"]} for i, p in enumerate(polys)]}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(fc, fh)
    return fc
