# CampRadar

CampRadar finds ground that changed and stayed changed on Copernicus Sentinel-2 images, removes what ordinary maps explain, and ranks the rest for a human analyst.

Built for the 12th CASSINI Hackathon, Challenge #3: *Countering transnational crime and terrorism with space data*.

**The output is a list of candidates, not confirmed camps.** At 10 m per pixel you can see new tracks, cleared ground and large parking areas. You cannot see people, or tell who is there.

## Quick start

Python 3.10 or newer (tested on 3.13). No account or API key is needed.

```bash
pip install numpy scipy rasterio
python3 camp_radar.py --selftest
python3 camp_radar.py
python3 -m http.server 8765 --bind 127.0.0.1
```

The second command should print `selftest ok` (a line about OSM being down is part of the test). The third runs the default demo, Tsel in Belarus in summer 2023, and takes 2 to 3 minutes. Then open <http://localhost:8765/map.html>. The results for all five demo sites are already in this folder, so the map also works without running the detector. The page needs internet for the map library and the background map.

To run another place or period:

```bash
python3 camp_radar.py --bbox 35.88 44.99 36.04 45.07 \
  --before 2021-02-01/2021-03-10 --after 2021-04-01/2021-05-10 \
  --track-until 2021-07-15 --out sites/opuk
```

| Option | Meaning |
|---|---|
| `--bbox W S E N` | Area in degrees, at most 0.02 square degrees (about 100 km²) |
| `--before`, `--after` | Two periods to compare, `YYYY-MM-DD/YYYY-MM-DD` |
| `--track-until` | Follow each change until this date |
| `--out` | Folder for `results.json`, `before.png`, `after.png` |

Comparing with the same season one year earlier removes most farming changes. At Yelnya it cut the list from 116 to 16.

## How it works

1. **Read.** Load every Sentinel-2 scene with less than 60% cloud. Keep only clear pixels and drop 150 m around clouds.
2. **Detect.** Find patches of 0.2 to 20 ha where vegetation fell (NDVI by more than 0.10) and the ground got brighter (by more than 0.02).
3. **Keep what lasts.** The change must hold for at least 28 days. Each pixel needs at least 3 clear days in each period.
4. **Explain.** Remove patches that OpenStreetMap or ESA WorldCover explain: farmland, quarries, housing, industry, construction, landfill, or works within 60 m of a power line or railway. Military areas are labelled, not removed.
5. **Score.** Rank what is left, and show when each change appeared and whether it was still there at the end.

| Part of the score | Weight | Highest when |
|---|---|---|
| Change | 0.30 | the ground changed strongly |
| Remote | 0.20 | the nearest settlement is 5 km away or more |
| Unexplained | 0.20 | both maps were checked and neither explains it |
| Lasting | 0.20 | it lasted 90 days or more |
| Cluster | 0.10 | three or more other candidates lie within 500 m |

The weights are our judgement. They were not fitted to data.

## Results

The thresholds were developed on Tsel, so Tsel shows how the tool works, not how accurate it is. The other four sites were run with the same thresholds. Their expected locations were written down from public reports and maps before the first run.

| Site | Period checked | Seen | Candidates | Near the reported location | Verdict |
|---|---|---|---|---|---|
| Tsel, Belarus | Summer 2023 | 95% | 3 | All 3 inside the military unit | Development site |
| Opuk, occupied Crimea | April to May 2021 | 80% | 18 | 12, against about 3 by chance | Found |
| Yelnya, Russia | Autumn 2021 | 99.5% | 16 | 3, against about 2 by chance | Weak: a visible new vehicle area ranked only 4th |
| Novoozerne, occupied Crimea | April to May 2021 | 99.5% | 1 | 0 | Missed |
| Pogonovo, Russia | April to May 2021 | 0.6% | 0 | – | No data, clouds |

"Near" means within 2 km of the reported point (3 km at Pogonovo). "By chance" is what randomly scattered candidates would give. Candidates cluster, so these counts are not independent and give no accuracy percentage.

The "before" images are from the same season in 2020 for Yelnya, Novoozerne and Pogonovo, and from February to March 2021 for Opuk. The first attempt, with "before" images from 2021, failed at those three sites: at Yelnya the result was no better than chance, and at the other two there were too few clear images.

Controls:

| Control | Result |
|---|---|
| Opuk, same dates in 2020 | 6 candidates, 2 near the point, against about 1 by chance |
| Tsel, same dates in 2025 | 0 candidates, 56% seen |
| Tsel, same dates in 2024 | 4 candidates, 73% seen; 1 in the Tsel unit (only about a quarter of it seen), 2 in another military town, best score 0.67 |
| Tsel, same dates in 2021 | Not usable, 5% seen |
| Rural Poland, 80.7 km², summer 2023, no known camps | 15 false candidates, best score 0.67 |

The best false candidate in Poland scores higher than the second candidate at Tsel (0.66). The score helps an analyst decide what to look at first. It does not separate camps from everything else.

## Known limits

- **Clouds.** Optical images cannot see through them. Sentinel-1 radar would be the next step.
- **Bare or already worn ground.** The rule needs vegetation to disappear, so it can miss vehicles parked on existing hardstanding. This may be why Novoozerne was missed, but we did not confirm it.
- **Remote score.** If there is no settlement in the search area, which reaches about 5.5 km past the box, the remote part is 0 when it should be highest. This lowers every score at Opuk by 0.20. It does not change their order.
- **Map dates.** OpenStreetMap is as it is today and WorldCover is from 2021. A field or building added later can wrongly explain an older change.
- **Power line and railway rule.** It was added after we saw two false candidates at Tsel.
- **Missing year.** This Sentinel-2 collection had no 2022 scenes when we checked.

## Responsible use

- The demo is historical: 2021 and 2023, at sites already described in public reports.
- Positions of Ukrainian forces were not searched for and are not in the demo.
- Candidates need a human analyst and independent sources before anyone acts on them. They are not targets.

## Files

| File | Purpose |
|---|---|
| `camp_radar.py` | The detector and its self-test |
| `map.html` | Map with before and after images, ranking and timelines |
| `results.json`, `before.png`, `after.png` | Tsel results |
| `sites/` | Results for the other four sites |
| `osm_cache.json` | Saved OpenStreetMap answers, so repeat runs do not need the Overpass service |

## Data and licences

- Contains modified Copernicus Sentinel data (2020, 2021, 2023), Sentinel-2 L2A Collection 1, read through the [Element 84 Earth Search](https://earth-search.aws.element84.com/v1) catalogue.
- © ESA WorldCover project 2021, CC BY 4.0. Contains modified Copernicus Sentinel data (2021) processed by the ESA WorldCover consortium.
- © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), ODbL. This covers the background map and `osm_cache.json`.
- [Leaflet](https://leafletjs.com) 1.9.4 for the map page.

Galileo is not used: detection works on images and needs no positioning signal.

## Sources for the demo sites

- [DFRLab, 9 April 2021](https://dfrlab.org/2021/04/09/tracking-the-russian-military-buildup-near-ukraine/): Opuk, Pogonovo
- [DFRLab, 28 April 2021](https://dfrlab.org/2021/04/28/a-closer-look-at-the-recent-russian-build-up-in-crimea/): Crimea
- [DFRLab, 8 December 2021](https://dfrlab.org/2021/12/08/how-russia-is-placing-troops-and-equipment-near-the-ukraine-border/): Yelnya, Opuk, Novoozerne; the Opuk and Novoozerne points come from its map links
- [T-Intelligence, 8 April 2021](https://t-intell.com/2021/04/08/satellite-imagery-shows-russian-military-staging-ground-near-ukraine/): Pogonovo
- [Rochan Consulting](https://rochan-consulting.com/yelnya-barracks-analysing-maxars-image/): Yelnya, Novoozerne
- [Conflict Intelligence Team](https://citeam.org/russian-troops-movements-near-border.html?5): Yelnya

The Yelnya and Pogonovo points are the centres of the barracks and the training area mapped in OpenStreetMap.
