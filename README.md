# burn-scar-kz

**Map a wildfire's burned area and severity from free Sentinel-2 imagery in one command,
then check it against NASA FIRMS hotspots.**

![Semey Ormany fire, June 2023, Sentinel-2 dNBR](docs/semey_ormany_2023.png)

*Semey Ormany pine forest reserve (Abai region, Kazakhstan), fire of 8 June 2023. Pre-fire
scenes 20 May / 1 June, post-fire 19 / 21 July 2023. The four large patches of the scar
cover about **54,500 ha** (the largest one is 46,500 ha);
[Sentinel Asia](https://sentinel-asia.org/EO/2023/article20230608KZ.html) gives ~60,000 ha.
The tool prints 59,400 ha for this window, because it also counts farm fields and dry grass
outside the scar whose dNBR is above 0.10. Check the polygons before you quote a total.
Run time: ~30 s on a laptop, no account, no downloads of full scenes.*

```bash
burnscar map --bbox 80.46,50.26,81.11,50.66 \
  --pre  S2B_44UMB_20230520_0_L2A S2A_44UMA_20230601_0_L2A \
  --post S2B_44UMB_20230719_0_L2A S2A_44UMA_20230721_0_L2A --png
```

| Severity (dNBR) | Area, ha |
|---|---:|
| low (0.10–0.27) | 26,065 |
| moderate-low (0.27–0.44) | 19,192 |
| moderate-high (0.44–0.66) | 15,771 |
| high (> 0.66) | 3,322 |

## What it does
1. **Reads only your window** from the Sentinel-2 L2A Cloud-Optimized GeoTIFFs on
   [AWS Open Data](https://registry.opendata.aws/sentinel-2-l2a-cogs/), from several tiles if the
   fire crosses a tile edge, and reprojects them to one 20 m UTM grid.
2. **Masks** clouds, shadows, water and snow with the scene classification layer (SCL); a second
   pre/post scene fills the gaps.
3. Computes **NBR = (B8A − B12) / (B8A + B12)** before and after, and **dNBR** = pre − post.
4. Classifies severity with the standard Key & Benson thresholds (USGS / UN-SPIDER practice).
5. Writes `dnbr.tif`, `severity.tif` (with a colour table, opens styled in QGIS),
   `burned.geojson` (polygons in WGS84 with area in ha), `area_by_class.csv` and `map.png`.

## Hotspots: when and where it burned
Download active-fire points from [NASA FIRMS](https://firms.modaps.eosdis.nasa.gov/download/)
(VIIRS 375 m or MODIS, CSV; a free map key is needed only for the API). For fires after
2 November 2026 take NOAA-20 or NOAA-21: Suomi NPP
[stopped delivering that day](https://www.earthdata.nasa.gov/news/blog/transitioning-from-suomi-npp-viirs-omps-what-firms-users-need-know),
older data stay in the archive. Then run:
```bash
burnscar hotspots fire_archive_SV-C2.csv --eps-km 2 --gap-days 3 --burned burnscar_out/burned.geojson
```
Points are grouped into fire events (within 2 km and 3 days of each other) with first/last
detection and total fire radiative power. Then it reports the share of hotspots inside the
mapped scar: a quick check of both the map and the hotspots.

## Finding scene ids
Scene ids look like `S2A_44UMA_20230601_0_L2A` (satellite, MGRS tile, date). Pick cloud-free
dates for your tile in the [Copernicus Browser](https://browser.dataspace.copernicus.eu/) or any
STAC client for `https://earth-search.aws.element84.com/v1` (collection `sentinel-2-l2a`).
Use a pre-fire date close to the fire and a post-fire date after the smoke has cleared but
before green-up.

## Install
```bash
pip install "burn-scar-kz[plot] @ git+https://github.com/DmitriyChumachenko-work/burn-scar-kz"
```

## Limits
- dNBR measures change in vegetation, so harvested or ploughed fields between the two dates
  show up as "low" too; `--min-class 2` and `--min-ha` drop most of that.
- Severity thresholds were calibrated on North American forests; for steppe fires treat the
  classes as relative.

## Development
```bash
pip install -e .[test] && pytest -q
```
Tests run offline (synthetic rasters and a fake FIRMS file).

MIT licence. Sentinel-2 data: Copernicus, ESA.
