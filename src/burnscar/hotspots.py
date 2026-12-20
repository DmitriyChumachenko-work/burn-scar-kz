"""Fire hotspots from NASA FIRMS (VIIRS/MODIS CSV): read, cluster into fire events,
and check how many fall inside the mapped burn scar."""
import csv
import math
from datetime import datetime

from shapely.geometry import Point, shape
from shapely.prepared import prep

EARTH_R_KM = 6371.0088


def read_firms_csv(path, min_confidence=None):
    """Rows of a FIRMS CSV as dicts with lat, lon, time (UTC) and confidence.
    ``min_confidence``: 'n'/'h' for VIIRS letters or a number for MODIS percentages."""
    order = {"l": 0, "low": 0, "n": 1, "nominal": 1, "h": 2, "high": 2}
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            conf = str(r.get("confidence", "")).strip().lower()
            if min_confidence is not None:
                if conf in order and str(min_confidence) in order:
                    if order[conf] < order[str(min_confidence)]:
                        continue
                elif conf.replace(".", "").isdigit() and float(conf) < float(min_confidence):
                    continue
            hhmm = str(r.get("acq_time", "0")).zfill(4)
            rows.append({"lat": float(r["latitude"]), "lon": float(r["longitude"]),
                         "time": datetime.strptime(f"{r['acq_date']} {hhmm}", "%Y-%m-%d %H%M"),
                         "confidence": conf, "frp": float(r.get("frp") or 0)})
    return rows


def haversine_km(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (a[0], a[1], b[0], b[1]))
    h = math.sin((la2 - la1) / 2) ** 2 + math.cos(la1) * math.cos(la2) * math.sin((lo2 - lo1) / 2) ** 2
    return 2 * EARTH_R_KM * math.asin(math.sqrt(h))


def cluster_hotspots(points, eps_km=2.0, max_gap_days=3):
    """Single-linkage clustering in space and time: two detections belong to one fire
    if they are within ``eps_km`` and ``max_gap_days``. A grid index keeps it fast.
    Returns a list of fire events, largest first."""
    n = len(points)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    cell_deg = eps_km / 111.0
    grid = {}
    for i, p in enumerate(points):
        grid.setdefault((int(p["lat"] // cell_deg), int(p["lon"] // (cell_deg / max(0.2, math.cos(math.radians(p["lat"])))))), []).append(i)
    for (gy, gx), idx in grid.items():
        near = [j for dy in (-1, 0, 1) for dx in (-1, 0, 1) for j in grid.get((gy + dy, gx + dx), [])]
        for i in idx:
            for j in near:
                if j <= i:
                    continue
                a, b = points[i], points[j]
                if (abs((a["time"] - b["time"]).total_seconds()) <= max_gap_days * 86400
                        and haversine_km((a["lat"], a["lon"]), (b["lat"], b["lon"])) <= eps_km):
                    parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(points[i])
    events = []
    for pts in groups.values():
        events.append({
            "n": len(pts),
            "first": min(p["time"] for p in pts), "last": max(p["time"] for p in pts),
            "lat": sum(p["lat"] for p in pts) / len(pts), "lon": sum(p["lon"] for p in pts) / len(pts),
            "frp_sum": round(sum(p["frp"] for p in pts), 1), "points": pts})
    return sorted(events, key=lambda e: -e["n"])


def share_inside(points, geojson_features):
    """Fraction of hotspots that fall inside the burned polygons (0..1)."""
    if not points:
        return 0.0
    polys = [prep(shape(f["geometry"])) for f in geojson_features]
    hit = sum(any(pg.contains(Point(p["lon"], p["lat"])) for pg in polys) for p in points)
    return hit / len(points)
