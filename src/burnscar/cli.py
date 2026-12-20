"""burnscar: map burned area from Sentinel-2 and cross-check with FIRMS hotspots.

  burnscar map --bbox 79.9,50.2,80.9,50.65 --pre S2A_44UMA_20230601_0_L2A --post S2A_44UMA_20230721_0_L2A --out out/
  burnscar hotspots fire_archive_SV-C2.csv --burned out/burned.geojson
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
import rasterio

from .severity import SEVERITY_CLASSES, area_by_class, classify, dnbr


def _map(a):
    from .sentinel2 import Grid, composite, utm_epsg
    from .vector import polygons, to_geojson

    bbox = [float(x) for x in a.bbox.split(",")]
    grid = Grid.from_lonlat(bbox, f"EPSG:{utm_epsg(a.pre[0])}", a.res)
    print(f"grid {grid.width}x{grid.height} px at {a.res:g} m")
    pre = composite(a.pre, grid, not a.no_mask)
    post = composite(a.post, grid, not a.no_mask)
    d = dnbr(*pre, *post)
    cls = classify(d)
    os.makedirs(a.out, exist_ok=True)
    profile = dict(driver="GTiff", width=grid.width, height=grid.height, count=1, crs=grid.crs,
                   transform=grid.transform, compress="deflate", tiled=True)
    with rasterio.open(os.path.join(a.out, "dnbr.tif"), "w", dtype="float32", nodata=np.nan, **profile) as dst:
        dst.write(d, 1)
    with rasterio.open(os.path.join(a.out, "severity.tif"), "w", dtype="uint8", nodata=255, **profile) as dst:
        dst.write(cls, 1)
        dst.write_colormap(1, {0: (255, 255, 255, 0), 1: (245, 224, 80, 255), 2: (242, 165, 65, 255),
                               3: (217, 72, 28, 255), 4: (122, 15, 15, 255)})
    areas = area_by_class(cls, grid.pixel_area)
    burned = (cls >= a.min_class) & (cls != 255)
    polys = polygons(burned, grid.transform, grid.crs, a.min_ha, simplify_m=a.res)
    to_geojson(polys, os.path.join(a.out, "burned.geojson"),
               pre=",".join(a.pre), post=",".join(a.post), min_class=SEVERITY_CLASSES[a.min_class][1])
    with open(os.path.join(a.out, "area_by_class.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["class", "dnbr_upper", "area_ha"])
        for (ub, label) in SEVERITY_CLASSES:
            w.writerow([label, ub, round(areas[label], 1)])
    total = sum(p["area_ha"] for p in polys)
    print(f"burned (>= {SEVERITY_CLASSES[a.min_class][1]}): {total:,.0f} ha in {len(polys)} polygons")
    for label, ha in areas.items():
        print(f"  {label:14s} {ha:12,.0f} ha")
    if a.png:
        from .plot import save_map
        save_map(post[0], post[1], cls, os.path.join(a.out, "map.png"),
                 title=a.title or f"dNBR {a.pre[0][10:18]} -> {a.post[0][10:18]}: {total:,.0f} ha burned")
    return 0


def _hotspots(a):
    from .hotspots import cluster_hotspots, read_firms_csv, share_inside
    pts = read_firms_csv(a.csv, a.min_confidence)
    events = cluster_hotspots(pts, a.eps_km, a.gap_days)
    print(f"{len(pts)} hotspots -> {len(events)} fire events")
    for e in events[:a.top]:
        print(f"  {e['n']:5d} pts  {e['first']:%Y-%m-%d} .. {e['last']:%Y-%m-%d}  "
              f"{e['lat']:.3f}N {e['lon']:.3f}E  FRP {e['frp_sum']}")
    if a.burned:
        feats = json.load(open(a.burned, encoding="utf-8"))["features"]
        print(f"inside burned polygons: {share_inside(pts, feats):.0%}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="burnscar", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("map", help="dNBR burn severity and burned-area polygons")
    m.add_argument("--bbox", required=True, help="min_lon,min_lat,max_lon,max_lat")
    m.add_argument("--pre", nargs="+", required=True, help="pre-fire scene ids (first fills first)")
    m.add_argument("--post", nargs="+", required=True, help="post-fire scene ids")
    m.add_argument("--res", type=float, default=20.0)
    m.add_argument("--min-class", type=int, default=1, help="lowest class counted as burned: 1=low (default) 2=moderate-low 3 4")
    m.add_argument("--min-ha", type=float, default=10.0, help="drop smaller polygons (field noise)")
    m.add_argument("--no-mask", action="store_true", help="do not mask clouds/water with SCL")
    m.add_argument("--png", action="store_true", help="also save map.png (needs matplotlib)")
    m.add_argument("--title", default="")
    m.add_argument("--out", default="burnscar_out")
    h = sub.add_parser("hotspots", help="cluster FIRMS hotspots into fire events")
    h.add_argument("csv")
    h.add_argument("--eps-km", type=float, default=2.0)
    h.add_argument("--gap-days", type=float, default=3)
    h.add_argument("--min-confidence", default=None)
    h.add_argument("--burned", help="burned.geojson to check hotspots against")
    h.add_argument("--top", type=int, default=10)
    a = ap.parse_args(argv)
    return _map(a) if a.cmd == "map" else _hotspots(a)


if __name__ == "__main__":
    sys.exit(main())
