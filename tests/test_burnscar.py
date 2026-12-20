import json
from datetime import datetime

import numpy as np
import pytest
from rasterio.transform import from_origin

from burnscar import area_by_class, classify, cluster_hotspots, dnbr, nbr, read_firms_csv, share_inside
from burnscar.cli import main
from burnscar.sentinel2 import Grid, band_url, composite, utm_epsg
from burnscar.vector import polygons, to_geojson


def test_nbr_and_dnbr():
    assert nbr([0.4], [0.1])[0] == pytest.approx(0.6)
    assert np.isnan(nbr([0.0], [0.0])[0])
    d = dnbr([0.4], [0.1], [0.15], [0.25])  # healthy forest -> burned
    assert d[0] == pytest.approx(0.6 - (-0.25))


def test_classify_and_area():
    d = np.array([[-0.2, 0.05, 0.2], [0.3, 0.5, 0.9], [np.nan, 0.1, 0.27]], "float32")
    c = classify(d)
    assert c.tolist() == [[0, 0, 1], [2, 3, 4], [255, 1, 2]]
    a = area_by_class(c, 400.0)
    assert a["unburned"] == pytest.approx(0.08) and a["low"] == pytest.approx(0.08)


def test_band_url_and_epsg():
    u = band_url("S2A_44UMA_20230601_0_L2A", "B12")
    assert u.endswith("/44/U/MA/2023/6/S2A_44UMA_20230601_0_L2A/B12.tif")
    assert utm_epsg("S2B_42UXB_20250617_0_L2A") == 32642
    assert utm_epsg("S2B_33HXX_20250617_0_L2A") == 32733
    with pytest.raises(ValueError):
        band_url("LC09_L2SP_155024", "B12")


def test_grid_from_lonlat_snaps():
    g = Grid.from_lonlat((80.5, 50.3, 80.6, 50.4), "EPSG:32644", 20)
    assert g.transform.a == 20 and g.transform.c % 20 == 0 and g.transform.f % 20 == 0
    assert 330 < g.width < 380 and 540 < g.height < 580


def test_composite_masks_and_fills():
    g = Grid((0, 0, 40, 20), "EPSG:32644", 20)  # 2x1 px

    def reader(url, grid, resampling=None, dtype="float32"):
        sid, band = url.split("/")[-2], url.split("/")[-1][:-4]
        first = sid.startswith("S2A")
        if band == "SCL":
            return np.array([[9, 4]] if first else [[4, 4]], "uint8")  # cloud in px 0 of scene A
        v = {"B8A": 0.4, "B12": 0.1}[band] if first else {"B8A": 0.3, "B12": 0.2}[band]
        return np.full((1, 2), v, "float32")

    nir, swir = composite(["S2A_44UMA_20230601_0_L2A", "S2B_44UMA_20230606_0_L2A"], g, reader=reader)
    assert nir.tolist() == [[pytest.approx(0.3), pytest.approx(0.4)]]
    assert swir.tolist() == [[pytest.approx(0.2), pytest.approx(0.1)]]


def test_polygons_area_and_lonlat(tmp_path):
    mask = np.zeros((100, 100), bool)
    mask[10:60, 10:60] = True          # 50x50 px at 20 m = 100 ha
    mask[80:82, 80:82] = True          # 0.16 ha -> dropped
    t = from_origin(500000, 5600000, 20, 20)
    polys = polygons(mask, t, "EPSG:32644", min_area_ha=1)
    assert len(polys) == 1 and polys[0]["area_ha"] == pytest.approx(100)
    lon, lat = polys[0]["geometry"]["coordinates"][0][0]
    assert 80 < lon < 82 and 50 < lat < 51
    to_geojson(polys, tmp_path / "b.geojson", pre="x")
    assert json.load(open(tmp_path / "b.geojson"))["features"][0]["properties"]["pre"] == "x"



FIRMS = """latitude,longitude,bright_ti4,scan,track,acq_date,acq_time,satellite,instrument,confidence,version,bright_ti5,frp,daynight
50.500,80.700,340.1,0.4,0.4,2023-06-08,0745,N,VIIRS,n,2,290,12.5,D
50.505,80.710,350.2,0.4,0.4,2023-06-08,2010,N,VIIRS,h,2,291,30.0,N
50.520,80.730,345.0,0.4,0.4,2023-06-09,0730,N,VIIRS,n,2,290,8.0,D
50.900,79.000,330.0,0.4,0.4,2023-06-09,0730,N,VIIRS,l,2,290,2.0,D
50.501,80.701,330.0,0.4,0.4,2023-07-20,0730,N,VIIRS,n,2,290,2.0,D
"""


def test_firms_read_and_cluster(tmp_path):
    p = tmp_path / "f.csv"
    p.write_text(FIRMS)
    pts = read_firms_csv(p)
    assert len(pts) == 5 and pts[0]["time"] == datetime(2023, 6, 8, 7, 45)
    assert len(read_firms_csv(p, "n")) == 4
    ev = cluster_hotspots(pts, eps_km=3, max_gap_days=3)
    assert [e["n"] for e in ev] == [3, 1, 1]          # far point and the July re-ignition are separate
    assert ev[0]["first"].day == 8 and ev[0]["frp_sum"] == 50.5


def test_share_inside_and_cli(tmp_path, capsys):
    square = {"type": "Polygon", "coordinates": [[[80.6, 50.4], [80.8, 50.4], [80.8, 50.6], [80.6, 50.6], [80.6, 50.4]]]}
    feats = [{"type": "Feature", "properties": {}, "geometry": square}]
    p = tmp_path / "f.csv"
    p.write_text(FIRMS)
    assert share_inside(read_firms_csv(p), feats) == pytest.approx(4 / 5)
    (tmp_path / "b.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    # default eps 2 km splits the 2.6 km jump of 9 June into its own event
    assert main(["hotspots", str(p), "--burned", str(tmp_path / "b.geojson")]) == 0
    out = capsys.readouterr().out
    assert "5 hotspots -> 4 fire events" in out and "80%" in out
