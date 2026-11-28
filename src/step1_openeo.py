"""Step 1 / Option A on the Copernicus Data Space Ecosystem (openEO) - the platform
named on the CASSINI Hackathons tools page. Free-tier CDSE account is enough.

1) openEO (server side): Sentinel-2 L2A before/after composites -> dNDVI, dBSI,
   bare-soil + far-from-settlement (ESA WorldCover) + not crop/water -> flag raster (GeoTIFF).
2) local: group flagged pixels into blobs, keep reasonable sizes -> GeoJSON.

Output = candidates for analyst review only.
Run: python src/step1_openeo.py --bbox 30.0 50.0 30.3 50.2 \
       --before 2023-06-01 2023-09-01 --after 2024-06-01 2024-09-01
"""
import argparse, json
import numpy as np
import openeo
import rasterio
from rasterio.features import shapes
from rasterio.warp import transform as warp_transform
from scipy import ndimage
from shapely.geometry import shape, mapping

CDSE = "openeo.dataspace.copernicus.eu"
BANDS = ["B02", "B04", "B08", "B11", "SCL"]


def composite(conn, bbox, period):
    cube = conn.load_collection("SENTINEL2_L2A", spatial_extent=bbox, temporal_extent=period,
                                bands=BANDS, max_cloud_cover=60)
    scl = cube.band("SCL")
    bad = (scl == 1) | (scl == 3) | (scl == 8) | (scl == 9) | (scl == 10) | (scl == 11)
    cube = cube.mask(bad).filter_bands(BANDS[:-1])
    return cube.reduce_dimension(dimension="t", reducer="median")


def indices(c):
    b, r, n, s = c.band("B02"), c.band("B04"), c.band("B08"), c.band("B11")
    ndvi = (n - r) / (n + r)
    bsi = ((s + r) - (n + b)) / ((s + r) + (n + b))
    return ndvi, bsi


def build_flag(conn, bbox, before, after, d_ndvi=0.25, d_bsi=0.10, settle_px100=20):
    nb, bb = indices(composite(conn, bbox, before))
    na, ba = indices(composite(conn, bbox, after))
    flag = ((na - nb) < -d_ndvi) & ((ba - bb) > d_bsi) & (ba > 0)

    wc = conn.load_collection("ESA_WORLDCOVER_10M_2021_V2", spatial_extent=bbox,
                              temporal_extent=["2021-01-01", "2021-12-31"], bands=["MAP"])
    wc = wc.reduce_dimension(dimension="t", reducer="first").band("MAP")
    excluded = (wc == 40) | (wc == 80) | (wc == 50) | (wc == 90) | (wc == 95)
    # "within ~2 km of built-up": max-pool built mask to 100 m, dilate by 20 px (41x41 kernel)
    k = 2 * settle_px100 + 1
    near = (wc == 50).resample_spatial(resolution=100, method="max").apply_kernel([[1] * k] * k) > 0
    near = near.resample_cube_spatial(flag, method="near")
    blocked = excluded.resample_cube_spatial(flag, method="near") | near
    return flag.mask(blocked)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bbox", type=float, nargs=4, required=True, metavar=("W", "S", "E", "N"))
    p.add_argument("--before", nargs=2, required=True)
    p.add_argument("--after", nargs=2, required=True)
    p.add_argument("--tif", default="flag.tif")
    p.add_argument("--out", default="candidates.geojson")
    a = p.parse_args()
    bbox = dict(zip(["west", "south", "east", "north"], a.bbox))
    conn = openeo.connect(CDSE).authenticate_oidc()
    build_flag(conn, bbox, a.before, a.after).save_result("GTiff").execute_batch(outputfile=a.tif)
    to_blobs(a.tif, a.out)


def to_blobs(tif, out, min_ha=0.5, max_ha=20):
    with rasterio.open(tif) as src:
        arr = src.read(1) > 0
        tr, crs = src.transform, src.crs
    arr = ndimage.binary_opening(arr, structure=np.ones((3, 3)))
    lab, n = ndimage.label(arr, structure=np.ones((3, 3)))
    px_ha = abs(tr.a * tr.e) / 1e4
    size = ndimage.sum(arr, lab, range(1, n + 1)) * px_ha
    keep = np.isin(lab, [i + 1 for i, s in enumerate(size) if min_ha <= s <= max_ha])
    feats = []
    for geom, val in shapes(lab.astype("int32"), mask=keep, transform=tr):
        g = shape(geom)
        feats.append({"type": "Feature", "geometry": mapping(g),
                      "properties": {"blob": int(val), "area_ha": round(float(size[int(val) - 1]), 2),
                                     "centroid_lonlat": [round(v[0], 6) for v in warp_transform(crs, "EPSG:4326", [g.centroid.x], [g.centroid.y])],
                                     "crs": str(crs)}})
    json.dump({"type": "FeatureCollection", "features": feats}, open(out, "w"))
    print(f"{len(feats)} candidate blobs -> {out}")
