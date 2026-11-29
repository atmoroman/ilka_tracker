"""CampRadar: find ground that changed and stayed changed, check it against maps, rank it.

Output is candidates for a human analyst, never confirmed camps.

  python3 camp_radar.py              # Tsel, Belarus, summer 2023 (default demo)
  python3 camp_radar.py --selftest
Writes results.json, before.png and after.png to --out; open map.html over http.
"""
import argparse
import json
import math
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
from pathlib import Path

os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")  # faster remote reads

import numpy as np
from scipy import ndimage

HERE = Path(__file__).parent
STAC = "https://earth-search.aws.element84.com/v1/search"
OVERPASS = ("https://overpass-api.de/api/interpreter", "https://overpass.private.coffee/api/interpreter")
WORLDCOVER = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{}_Map.tif"
LAYERS = ("ndvi", "bsi", "red", "green", "blue")

RES = 10                        # metres per pixel
PIXEL_HA = 0.01
CLEAR_SCL = (4, 5, 6)           # vegetation, bare ground, water
CLOUD_SCL = (0, 1, 3, 8, 9, 10)
CLOUD_PAD_PX = 15               # unmasked cloud edges looked like camps in testing
MIN_CLEAR_DAYS = 3
NDVI_DROP = 0.10
BRIGHT_RISE = 0.02
SIZE_HA = (0.2, 20.0)
PERSIST_DAYS = 28               # shorter changes are usually mowing or cloud
CLUSTER_M = 500
WEIGHTS = {"change": 0.3, "remote": 0.2, "unexplained": 0.2, "lasting": 0.2, "cluster": 0.1}
CORRIDOR_M = 60                 # works along a power line or railway; chosen after two such false finds at Tsel
EXPLAINS = ("quarry", "residential", "industrial", "farmland", "farmyard", "construction", "landfill")


# ---------- reading Sentinel-2 ----------

def search(bbox, start, end):
    body = {"collections": ["sentinel-2-c1-l2a"], "bbox": bbox, "limit": 250,
            "datetime": f"{start}T00:00:00Z/{end}T23:59:59Z", "query": {"eo:cloud_cover": {"lt": 60}}}
    req = urllib.request.Request(STAC, json.dumps(body).encode(), {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        found = json.load(r)
    if found.get("numberMatched", 0) > len(found["features"]):
        sys.exit("too many scenes for one search: shorten the period")
    return found["features"]


def make_grid(bbox):
    from rasterio.transform import from_origin
    from rasterio.warp import transform_bounds
    lon, lat = (bbox[0] + bbox[2]) / 2, (bbox[1] + bbox[3]) / 2
    crs = f"EPSG:{(32600 if lat >= 0 else 32700) + int((lon + 180) // 6) + 1}"
    w, s, e, n = transform_bounds("EPSG:4326", crs, *bbox)
    w, n = math.floor(w / RES) * RES, math.ceil(n / RES) * RES
    return {"crs": crs, "transform": from_origin(w, n, RES, RES),
            "width": math.ceil((e - w) / RES), "height": math.ceil((n - s) / RES)}


def read_raster(url, grid):
    import rasterio
    from rasterio.vrt import WarpedVRT
    with rasterio.open(url) as src, WarpedVRT(src, nodata=0, **grid) as vrt:
        return vrt.read(1)


def read_scene(item, grid):
    def band(name):
        asset = item["assets"][name]
        raw = read_raster(asset["href"], grid).astype(np.float32)
        info = asset["raster:bands"][0]
        out = np.clip(raw * info.get("scale", 1) + info.get("offset", 0), 1e-4, None)
        out[raw == 0] = np.nan
        return out

    scl = read_raster(item["assets"]["scl"]["href"], grid)
    red, green, blue, nir, swir = (band(b) for b in ("red", "green", "blue", "nir", "swir16"))
    out = np.stack([(nir - red) / (nir + red), ((swir + red) - (nir + blue)) / (swir + red + nir + blue),
                    red, green, blue])
    cloudy = ndimage.binary_dilation(np.isin(scl, CLOUD_SCL), iterations=CLOUD_PAD_PX)
    out[:, cloudy | ~np.isin(scl, CLEAR_SCL)] = np.nan
    return out.astype(np.float16)  # halves memory; reflectance needs ~3 digits


def load_days(bbox, start, end, grid):
    """(dates, array[day, layer, row, col]); same-day tiles are merged."""
    items = search(bbox, start, end)
    with ThreadPoolExecutor(8) as pool:
        scenes = list(pool.map(lambda it: read_scene(it, grid), items))
    by_day = {}
    for it, sc in zip(items, scenes):
        by_day.setdefault(it["properties"]["datetime"][:10], []).append(sc)
    days = sorted(by_day)
    return days, quiet(lambda: np.stack([np.nanmean(by_day[d], axis=0) for d in days])) if days else None


def quiet(fn):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # never-clear pixels stay NaN
        return fn()


# ---------- detection (arrays only) ----------

def bright(layers):
    return layers[..., 2:5, :, :].astype(np.float32).mean(axis=-3)


def longest_streak(days, changed):
    """First and last day of the longest unbroken run of changed days."""
    best, run = [], []
    for d, c in zip(days, changed):
        run = run + [d] if c else []
        if run and (not best or span(run) > span(best)):
            best = run
    return best


def span(days):
    return (date.fromisoformat(days[-1]) - date.fromisoformat(days[0])).days


def detect(days0, s0, days1, s1, after_end):
    """Candidates that changed between the periods and stayed changed. Returns (labels, list, seen mask)."""
    window = [i for i, d in enumerate(days1) if d <= after_end]
    before = quiet(lambda: np.nanmedian(s0.astype(np.float32), axis=0))
    after = quiet(lambda: np.nanmedian(s1[window].astype(np.float32), axis=0))
    seen = (np.isfinite(s0[:, 0]).sum(0) >= MIN_CLEAR_DAYS) & (np.isfinite(s1[window, 0]).sum(0) >= MIN_CLEAR_DAYS)
    d_ndvi, d_bright = after[0] - before[0], bright(after) - bright(before)
    labels, _ = ndimage.label(seen & (d_ndvi < -NDVI_DROP) & (d_bright > BRIGHT_RISE), np.ones((3, 3)))
    b1 = bright(s1)

    found = []
    for i, box in enumerate(ndimage.find_objects(labels), start=1):
        m = labels[box] == i
        area = m.sum() * PIXEL_HA
        if not SIZE_HA[0] <= area <= SIZE_HA[1]:
            continue
        base_ndvi, base_bright = before[0][box][m].mean(), bright(before)[box][m].mean()
        series = []
        for day, sc, br in zip(days1, s1, b1):
            v = sc[0][box][m].astype(np.float32)
            ok = np.isfinite(v)
            if ok.mean() >= 0.7:
                series.append((day, float(v[ok].mean()), float(br[box][m][ok].mean())))
        streak = longest_streak([x[0] for x in series], [
            n <= base_ndvi - NDVI_DROP and b >= base_bright + BRIGHT_RISE / 2 for _, n, b in series])
        if len(streak) < MIN_CLEAR_DAYS or span(streak) < PERSIST_DAYS:
            continue
        history = [(d, float(np.nanmean(sc[0][box][m].astype(np.float32)))) for d, sc in zip(days0, s0)
                   if np.isfinite(sc[0][box][m]).mean() >= 0.7]
        row, col = ndimage.center_of_mass(m)
        found.append({
            "label": i, "row": row + box[0].start, "col": col + box[1].start, "area_ha": round(float(area), 2),
            "ndvi_drop": round(float(-d_ndvi[box][m].mean()), 2), "bright_rise": round(float(d_bright[box][m].mean()), 3),
            "bsi_rise": round(float((after[1] - before[1])[box][m].mean()), 2),
            "first_seen": streak[0], "last_seen": streak[-1], "lasted_days": span(streak),
            "still_there": streak[-1] == series[-1][0],
            "timeline": [[d, round(n, 2)] for d, n in history] + [[d, round(n, 2)] for d, n, _ in series],
        })
    return labels, found, seen


def drop_explained(found):
    """Remove what maps explain, then count neighbours among what is left (fields must not form clusters)."""
    kept = [c for c in found if not c["explained_by"]]
    for c in kept:
        c["neighbours"] = sum(o is not c and math.hypot(o["row"] - c["row"], o["col"] - c["col"]) * RES <= CLUSTER_M
                              for o in kept)
    return kept


# ---------- other maps ----------

def fetch_osm(bbox, cache_file, tries=4, wait=6):
    """OSM elements around bbox, or None when the service is down (never an empty 'nothing there')."""
    w, s, e, n = bbox
    near, wide = f"({s},{w},{n},{e})", f"({s - .05},{w - .08},{n + .05},{e + .08})"  # nearest village may lie outside
    kinds = "|".join(("military",) + EXPLAINS)
    q = (f'[out:json][timeout:60];(wr["landuse"~"^({kinds})$"]{near};wr["military"]{near};way["power"="line"]{near};way["railway"="rail"]{near};'
         f'node["place"~"^(city|town|village|hamlet)$"]{wide};);out geom tags;')
    cache = json.loads(cache_file.read_text()) if cache_file.exists() else {}
    if q in cache:  # keyed by the query, so a changed query never reuses an old answer
        return cache[q]
    for attempt in range(tries):
        try:
            req = urllib.request.Request(OVERPASS[attempt % len(OVERPASS)],
                                         urllib.parse.urlencode({"data": q}).encode(), {"User-Agent": "osm-check/0.1"})
            with urllib.request.urlopen(req, timeout=90) as r:
                reply = json.load(r)
            if "remark" in reply:  # Overpass reports timeouts as HTTP 200 with partial data
                raise ValueError(reply["remark"])
            cache[q] = reply["elements"]
            cache_file.write_text(json.dumps(cache))
            return cache[q]
        except (urllib.error.URLError, TimeoutError, ValueError) as err:
            print(f"OSM attempt {attempt + 1}/{tries}: {err}", flush=True)
            time.sleep(wait)
    return None


def osm_rings(element):
    parts = [element] if element["type"] == "way" else [m for m in element.get("members", []) if m.get("role") == "outer"]
    for p in parts:
        pts = [(g["lon"], g["lat"]) for g in p.get("geometry", []) if g]
        # shortcut: relations whose outline is split over several ways are skipped, join them if a region needs it
        if len(pts) > 3 and pts[0] == pts[-1]:
            yield pts


def read_worldcover(grid):
    """Land cover classes on the grid (0 = no data), or None if no tile could be read."""
    from rasterio.errors import RasterioIOError
    from rasterio.transform import array_bounds
    from rasterio.warp import transform_bounds
    out = None
    # the metric grid reaches slightly past bbox, sometimes into the next tile
    bbox = transform_bounds(grid["crs"], "EPSG:4326", *array_bounds(grid["height"], grid["width"], grid["transform"]))
    for lat in range(math.floor(bbox[1] / 3) * 3, math.floor(bbox[3] / 3) * 3 + 1, 3):
        for lon in range(math.floor(bbox[0] / 3) * 3, math.floor(bbox[2] / 3) * 3 + 1, 3):
            name = f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}{'E' if lon >= 0 else 'W'}{abs(lon):03d}"
            try:
                tile = read_raster(WORLDCOVER.format(name), grid)
            except RasterioIOError as err:
                print(f"WorldCover {name}: {err}", flush=True)
                continue
            out = tile if out is None else np.where(out == 0, tile, out)
    return out


def add_context(found, labels, grid, osm, cover):
    """Fill in village distance, military territory and ordinary explanations."""
    from rasterio.features import rasterize
    from rasterio.warp import transform
    areas, villages, lines = [], [], {"power line": [], "railway": []}
    for el in osm or []:
        t = el.get("tags", {})
        if el["type"] == "node":
            villages.append((el["lon"], el["lat"]))
            continue
        if t.get("power") == "line" or t.get("railway") == "rail":
            xs, ys = transform("EPSG:4326", grid["crs"], *zip(*((g["lon"], g["lat"]) for g in el["geometry"])))
            lines["power line" if "power" in t else "railway"].append({"type": "LineString", "coordinates": list(zip(xs, ys))})
            continue
        kind = "military" if "military" in t or t.get("landuse") == "military" else t.get("landuse")
        for ring in osm_rings(el):
            xs, ys = transform("EPSG:4326", grid["crs"], *zip(*ring))
            areas.append((kind, t.get("name", ""), {"type": "Polygon", "coordinates": [list(zip(xs, ys))]}))

    def index_map(want_military):
        shapes = [(g, i + 1) for i, (k, _, g) in enumerate(areas) if (k == "military") == want_military]
        size = (grid["height"], grid["width"])
        return rasterize(shapes, size, transform=grid["transform"], dtype="int32") if shapes else np.zeros(size, "int32")

    mil, normal = index_map(True), index_map(False)
    size = (grid["height"], grid["width"])
    corridors = {}
    for name, shapes in lines.items():
        drawn = rasterize(shapes, size, transform=grid["transform"], all_touched=True) if shapes else np.zeros(size)
        if drawn.any():
            corridors[name] = ndimage.distance_transform_edt(drawn == 0) * RES <= CORRIDOR_M
    vx, vy = transform("EPSG:4326", grid["crs"], *zip(*villages)) if villages else ([], [])
    for c in found:
        m = labels == c["label"]
        x, y = grid["transform"] * (c["col"] + 0.5, c["row"] + 0.5)
        c["village_m"] = round(min(math.hypot(x - a, y - b) for a, b in zip(vx, vy))) if villages else None

        def cover_of(raster):
            ids = raster[m][raster[m] > 0]
            return areas[np.bincount(ids).argmax() - 1] if len(ids) >= m.sum() / 2 else None

        on_mil, plain = cover_of(mil), cover_of(normal)
        c["military_area"] = (on_mil[1] or "unnamed") if on_mil else None
        c["explained_by"] = plain[0] if plain else None
        if not c["explained_by"] and cover is not None:
            for code, word in ((40, "cropland"), (50, "built-up")):
                if (cover[m] == code).mean() >= 0.5:
                    c["explained_by"] = word
        for name, near in corridors.items():
            if not c["explained_by"] and near[m].mean() >= 0.5:
                c["explained_by"] = name
        c["maps_checked"] = osm is not None and cover is not None and bool((cover[m] > 0).mean() >= 0.5)
        c["lon"], c["lat"] = (round(v[0], 5) for v in transform(grid["crs"], "EPSG:4326", [x], [y]))


def add_score(c):
    parts = {
        "change": 0.5 * min(c["ndvi_drop"] / 0.3, 1) + 0.5 * min(c["bright_rise"] / 0.08, 1),
        "remote": min(c["village_m"] / 5000, 1) if c["village_m"] is not None else 0,
        # unchecked maps must not count as suspicious
        "unexplained": float(c["maps_checked"]),
        "lasting": min(c["lasted_days"] / 90, 1),
        "cluster": min(c["neighbours"] / 3, 1),
    }
    c["parts"] = {k: round(WEIGHTS[k] * v, 3) for k, v in parts.items()}
    c["score"] = round(sum(c["parts"].values()), 2)


# ---------- output ----------

def write_png(path, layers, grid, scale):
    """True-colour image in web-map projection; returns [[south, west], [north, east]]."""
    import rasterio
    from rasterio.transform import array_bounds
    from rasterio.warp import calculate_default_transform, reproject, transform_bounds
    rgb = layers[2:5].astype(np.float32)
    bounds = array_bounds(grid["height"], grid["width"], grid["transform"])
    t, w, h = calculate_default_transform(grid["crs"], "EPSG:3857", grid["width"], grid["height"], *bounds)
    out = np.full((3, h, w), np.nan, np.float32)
    reproject(rgb, out, src_transform=grid["transform"], src_crs=grid["crs"], dst_transform=t,
              dst_crs="EPSG:3857", src_nodata=np.nan, dst_nodata=np.nan)
    alpha = np.isfinite(out).all(0)
    img = (np.clip(np.nan_to_num(out) / scale, 0, 1) ** 0.7 * 255).astype(np.uint8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # PNG has no georeferencing
        with rasterio.open(path, "w", driver="PNG", width=w, height=h, count=4, dtype="uint8") as dst:
            dst.write(np.concatenate([img, (alpha * 255).astype(np.uint8)[None]]))
    west, south, east, north = transform_bounds("EPSG:3857", "EPSG:4326", *array_bounds(h, w, t))
    return [[south, west], [north, east]]


def to_geojson(found, labels, grid):
    from rasterio.features import shapes
    from rasterio.warp import transform_geom
    keep = np.isin(labels, [c["label"] for c in found])
    geoms = {int(v): transform_geom(grid["crs"], "EPSG:4326", g)
             for g, v in shapes(labels.astype(np.int32), mask=keep, connectivity=8, transform=grid["transform"])}
    return [{"type": "Feature", "geometry": geoms[c["label"]],
             "properties": {k: v for k, v in c.items() if k not in ("label", "row", "col")}} for c in found]


def period(text):
    try:
        a, b = (date.fromisoformat(x) for x in text.split("/"))
    except ValueError:
        raise argparse.ArgumentTypeError("use YYYY-MM-DD/YYYY-MM-DD")
    if a > b:
        raise argparse.ArgumentTypeError("period ends before it starts")
    return str(a), str(b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bbox", type=float, nargs=4, metavar=("W", "S", "E", "N"), default=[28.40, 53.36, 28.54, 53.43])
    ap.add_argument("--before", type=period, default="2023-05-15/2023-06-17")
    ap.add_argument("--after", type=period, default="2023-06-27/2023-08-01")
    ap.add_argument("--track-until", type=date.fromisoformat, default="2023-09-30")
    ap.add_argument("--out", type=Path, default=HERE)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    w, s, e, n = a.bbox
    # shortcut: whole period is held in memory, tile the area before going past ~0.02 square degrees
    if not (-180 <= w < e <= 180 and -80 <= s < n <= 84) or (e - w) * (n - s) > 0.02:
        ap.error("--bbox must be W S E N and at most 0.02 square degrees")
    if not a.before[1] < a.after[0] <= a.after[1] <= str(a.track_until):
        ap.error("need before < after <= track-until")

    grid = make_grid(a.bbox)
    days0, s0 = load_days(a.bbox, *a.before, grid)
    days1, s1 = load_days(a.bbox, a.after[0], str(a.track_until), grid)
    in_window = [d for d in days1 if d <= a.after[1]]
    if min(len(days0), len(in_window)) < MIN_CLEAR_DAYS:
        sys.exit(f"not enough images: {len(days0)} days before, {len(in_window)} after, need {MIN_CLEAR_DAYS} each")
    labels, found, seen = detect(days0, s0, days1, s1, a.after[1])
    a.out.mkdir(parents=True, exist_ok=True)
    osm, cover = fetch_osm(a.bbox, HERE / "osm_cache.json"), read_worldcover(grid)
    add_context(found, labels, grid, osm, cover)
    n_all, found = len(found), drop_explained(found)
    for c in found:
        add_score(c)
    found.sort(key=lambda c: -c["score"])

    medians = [quiet(lambda x=x: np.nanmedian(x.astype(np.float32), axis=0)) for x in (s0, s1[:len(in_window)])]
    bounds = [write_png(a.out / f"{name}.png", m, grid, 0.18) for name, m in zip(("before", "after"), medians)][0]
    meta = {"bbox": a.bbox, "before": a.before, "after": a.after, "track_until": str(a.track_until),
            "days_before": days0, "days_after": days1, "seen_pct": round(float(seen.mean() * 100), 1),
            "area_km2": round(grid["width"] * grid["height"] / 10_000, 1), "image_bounds": bounds,
            "explained_away": n_all - len(found), "osm": osm is not None, "worldcover": cover is not None, "weights": WEIGHTS}
    (a.out / "results.json").write_text(json.dumps(
        {"type": "FeatureCollection", "meta": meta, "features": to_geojson(found, labels, grid)}, ensure_ascii=False))
    print(f"{len(found)} candidates on {meta['area_km2']} km2, {n_all - len(found)} more explained by maps, {meta['seen_pct']}% seen, "
          f"OSM {'ok' if osm is not None else 'NOT CHECKED'}, WorldCover {'ok' if cover is not None else 'NOT CHECKED'}")
    for c in found[:10]:
        print(f"  {c['score']:.2f}  {c['lat']},{c['lon']}  {c['area_ha']} ha  {c['first_seen']}..{c['last_seen']}  "
              f"military={c['military_area']}  neighbours={c['neighbours']}")


# ---------- self-check ----------

def selftest():
    start = date(2023, 6, 1)
    days0 = [str(start - timedelta(days=5 * k)) for k in range(6, 0, -1)]
    days1 = [str(start + timedelta(days=5 * k)) for k in range(20)]
    grass = np.array([0.6, -0.1, 0.06, 0.06, 0.06], np.float16)[:, None, None]
    bare = np.array([0.2, 0.1, 0.12, 0.12, 0.12], np.float16)
    s0, s1 = (np.tile(grass, (len(d), 1, 200, 200)) for d in (days0, days1))

    def put(sel, r, c):
        s1[sel, :, r, c] = bare[None, :, None, None]

    put(slice(0, 14), slice(20, 26), slice(20, 26))      # camp, part 1: 0.36 ha for 65 days, then gone
    put(slice(0, 14), slice(20, 26), slice(40, 46))      # camp, part 2: 200 m away
    put(slice(0, 5), slice(60, 70), slice(60, 70))       # mown meadow: 20 days
    put(slice(1, 3), slice(90, 100), slice(90, 100))     # cloud left on two dates
    put(slice(0, 20), slice(120, 190), slice(120, 190))  # 49 ha field: too big
    put(slice(0, 20), slice(150, 151), slice(20, 21))    # single noisy pixel
    put(slice(0, 20), slice(170, 180), slice(20, 30))    # real change...
    s1[2:8, :, 170:180, 20:30] = np.nan                  # ...but only two clear days in the window
    labels, found, _ = detect(days0, s0, days1, s1, days1[7])
    assert sorted((round(c["row"]), round(c["col"])) for c in found) == [(22, 22), (22, 42)], found
    for c in found:
        assert (c["area_ha"], c["lasted_days"], c["still_there"]) == (0.36, 65, False), c
        c["explained_by"] = None
    assert [c["neighbours"] for c in drop_explained(found)] == [1, 1]
    found[1]["explained_by"] = "quarry"
    assert [c["neighbours"] for c in drop_explained(found)] == [0]    # explained one is gone and not a neighbour

    c = found[0]
    c.update(village_m=None, maps_checked=False)                      # OSM down
    add_score(c)
    assert c["parts"]["unexplained"] == 0 and c["parts"]["remote"] == 0, c
    c.update(village_m=6000, maps_checked=True)
    add_score(c)
    assert c["parts"]["unexplained"] == 0.2 and c["parts"]["remote"] == 0.2, c
    assert abs(sum(WEIGHTS.values()) - 1) < 1e-9

    from rasterio.transform import from_origin
    from rasterio.warp import transform
    grid = {"crs": "EPSG:32635", "transform": from_origin(600_000, 5_920_000, RES, RES), "width": 200, "height": 200}
    xs, ys = transform(grid["crs"], "EPSG:4326", [600_000, 602_000, 602_000, 600_000, 600_000],
                       [5_920_000, 5_920_000, 5_918_000, 5_918_000, 5_920_000])
    base = {"type": "way", "tags": {"military": "range", "name": "X"}, "geometry": [{"lon": x, "lat": y} for x, y in zip(xs, ys)]}
    quarry = dict(base, tags={"landuse": "quarry"})

    def line(tags, south_m):
        lx, ly = transform(grid["crs"], "EPSG:4326", [600_000, 602_000], [5_920_000 - south_m] * 2)
        return {"type": "way", "tags": tags, "geometry": [{"lon": x, "lat": y} for x, y in zip(lx, ly)]}

    for osm, code, checked, why, mil in (([line({"power": "line"}, 225)], 10, True, "power line", None), ([line({"railway": "rail"}, 225)], 10, True, "railway", None),
                                         ([line({"power": "line"}, 500)], 10, True, None, None), ([base], 10, True, None, "X"), ([quarry], 10, True, "quarry", None), ([], 40, True, "cropland", None),
                                         ([], 0, False, None, None), (None, 10, False, None, None)):
        add_context(found, labels, grid, osm, np.full((200, 200), code))
        assert [(c["maps_checked"], c["explained_by"], c["military_area"]) for c in found] == [(checked, why, mil)] * 2, (code, found)

    real_open, urllib.request.urlopen = urllib.request.urlopen, lambda *_, **__: (_ for _ in ()).throw(urllib.error.URLError("down"))
    try:
        missing = HERE / "no-such-cache.json"
        assert fetch_osm([0, 0, 1, 1], missing, tries=1, wait=0) is None and not missing.exists()
    finally:
        urllib.request.urlopen = real_open
    print("selftest ok")


if __name__ == "__main__":
    main()
