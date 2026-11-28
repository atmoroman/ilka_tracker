"""Step 1 / Option A: rule-based change candidates from Sentinel-2 (Google Earth Engine).

Rules: vegetation cleared (dNDVI < -T) AND bare soil appeared (dBSI > T)
AND new surface is bare AND far from settlements AND not cropland/water/built-up.
Flagged pixels are grouped into blobs; blobs of reasonable size are kept.

Output = *candidates for human analyst review*, NOT detections of anything.
Run:  python src/step1_rules.py --bbox 30.0 50.0 30.5 50.4 \
        --before 2023-06-01 2023-09-01 --after 2024-06-01 2024-09-01
First time: `earthengine authenticate`, then pass --project <gcp-project>.
"""
import argparse, json
import ee

S2 = "COPERNICUS/S2_SR_HARMONIZED"
WORLDCOVER = "ESA/WorldCover/v200"          # 10 m; 40=crop 50=built 80=water 90/95=wetland/mangrove
SCALE = 10


def mask_s2(img):
    scl = img.select("SCL")
    ok = scl.neq(3).And(scl.neq(8)).And(scl.neq(9)).And(scl.neq(10)).And(scl.neq(11)).And(scl.neq(1))
    return img.updateMask(ok)


def composite(aoi, start, end):
    col = (ee.ImageCollection(S2).filterBounds(aoi).filterDate(start, end)
           .filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", 60)).map(mask_s2))
    return col.median().clip(aoi)


def indices(img):
    ndvi = img.normalizedDifference(["B8", "B4"]).rename("NDVI")
    # Bare Soil Index = ((SWIR1+Red)-(NIR+Blue)) / ((SWIR1+Red)+(NIR+Blue))
    bsi = img.expression(
        "((s + r) - (n + b)) / ((s + r) + (n + b))",
        {"s": img.select("B11"), "r": img.select("B4"), "n": img.select("B8"), "b": img.select("B2")},
    ).rename("BSI")
    return ndvi.addBands(bsi)


def find_candidates(aoi, before, after, d_ndvi=0.25, d_bsi=0.10, bsi_min=0.0,
                    min_settle_m=2000, min_ha=0.5, max_ha=20):
    b = indices(composite(aoi, *before))
    a = indices(composite(aoi, *after))
    dn = a.select("NDVI").subtract(b.select("NDVI")).rename("dNDVI")
    db = a.select("BSI").subtract(b.select("BSI")).rename("dBSI")

    lc = ee.ImageCollection(WORLDCOVER).first().select("Map")
    built = lc.eq(50)
    # distance to nearest built-up pixel (m), capped for speed
    dist = built.fastDistanceTransform(256).sqrt().multiply(ee.Image.pixelArea().sqrt()).rename("dist")
    far = dist.gt(min_settle_m)
    excluded = lc.eq(40).Or(lc.eq(80)).Or(lc.eq(50)).Or(lc.eq(90)).Or(lc.eq(95))

    flag = (dn.lt(-d_ndvi).And(db.gt(d_bsi)).And(a.select("BSI").gt(bsi_min))
            .And(far).And(excluded.Not()))
    flag = flag.focalMode(1.5, "circle", "meters").selfMask()   # remove speckle

    px = flag.connectedPixelCount(1024, True)
    min_px, max_px = int(min_ha * 100), int(max_ha * 100)       # 1 ha = 100 px @10 m
    keep = flag.updateMask(px.gte(min_px).And(px.lte(max_px)))

    labels = keep.int().connectedComponents(ee.Kernel.plus(1), 1024).select("labels")
    stack = ee.Image.cat(dn, db, a.select("NDVI"), a.select("BSI"), dist).updateMask(keep)
    polys = labels.updateMask(keep).addBands(stack).reduceToVectors(
        geometry=aoi, scale=SCALE, geometryType="polygon", eightConnected=True,
        labelProperty="blob", maxPixels=1e10, bestEffort=True,
        reducer=ee.Reducer.mean(), tileScale=4)

    def props(f):
        return f.set({"area_ha": f.geometry().area(1).divide(1e4),
                      "centroid": f.geometry().centroid(1).coordinates()})
    return polys.map(props), dict(before=b, after=a, dn=dn, db=db, flag=keep)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--project", default=None)
    p.add_argument("--bbox", type=float, nargs=4, required=True, metavar=("W", "S", "E", "N"))
    p.add_argument("--before", nargs=2, required=True)
    p.add_argument("--after", nargs=2, required=True)
    p.add_argument("--out", default="candidates.geojson")
    a = p.parse_args()
    ee.Initialize(project=a.project)
    aoi = ee.Geometry.Rectangle(a.bbox)
    cands, _ = find_candidates(aoi, a.before, a.after)
    fc = cands.getInfo()  # keep AOI small (<~50x50 km) or switch to Export.table
    json.dump(fc, open(a.out, "w"))
    print(f"{len(fc['features'])} candidate blobs -> {a.out}")
