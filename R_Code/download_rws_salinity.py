"""
Download surface-water salinity (Grootheid SALNTT, compartment OW) for Rijkswaterstaat
monitoring stations in the Dutch Wadden Sea and Ems-Dollard, 2009-2022.

Source: Rijkswaterstaat Waterwebservices (DDAPI 2.0), open data.
  https://ddapi20-waterwebservices.rijkswaterstaat.nl/
Output: data/env/rws_salinity_2009_2022.csv  (one row per measurement)
        data/env/rws_salinity_stations.csv   (station list with coordinates)

Run from the project root:  python3 R_Code/download_rws_salinity.py
"""
import csv
import json
import os
import time
import urllib.error
import urllib.request

BASE = "https://ddapi20-waterwebservices.rijkswaterstaat.nl"
YEARS = range(2009, 2023)
BOX = dict(lon_min=4.6, lon_max=7.4, lat_min=52.85, lat_max=53.65)
# Stations outside the Wadden Sea water body: IJsselmeer side of the sluices,
# inner harbours, and open North Sea coast.
EXCLUDE = ["ijsselmeer", "binnen", "uitdekust", "callantsoog", "dekoog", "bornrif",
           "schulpengat", "huisduinen", "jachthaven", "noorderhaven", "terschelling"]
OUT_DIR = "data/env"


def post(path, body, timeout=180, tries=4):
    data = json.dumps(body).encode()
    for i in range(tries):
        try:
            req = urllib.request.Request(BASE + path, data=data,
                                         headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                raw = r.read()
                return json.loads(raw) if raw.strip() else None   # empty body = no data
        except urllib.error.HTTPError as e:
            if e.code in (204, 400, 404):            # no data for this request
                return None
            if i == tries - 1:
                print("   failed:", e)
                return None
            time.sleep(5 * (i + 1))
        except Exception as e:  # network hiccups: wait and retry
            if i == tries - 1:
                print("   failed:", e)
                return None
            time.sleep(5 * (i + 1))


def main():
    cat = post("/METADATASERVICES/OphalenCatalogus",
               {"CatalogusFilter": {"Grootheden": True, "Eenheden": True, "Compartimenten": True}})
    sal_ids = {a["AquoMetadata_MessageID"] for a in cat["AquoMetadataLijst"]
               if a.get("Grootheid", {}).get("Code") == "SALNTT"}
    locs = {l["Locatie_MessageID"]: l for l in cat["LocatieLijst"]}
    stations = {}
    for al in cat["AquoMetadataLocatieLijst"]:
        if al["AquoMetaData_MessageID"] not in sal_ids:
            continue
        l = locs.get(al["Locatie_MessageID"])
        if not l or not (BOX["lon_min"] <= l["Lon"] <= BOX["lon_max"]
                         and BOX["lat_min"] <= l["Lat"] <= BOX["lat_max"]):
            continue
        if any(k in l["Code"].replace(".", "") for k in EXCLUDE):
            continue
        stations[l["Code"]] = l
    print(len(stations), "stations")

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "rws_salinity_stations.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["code", "name", "lat", "lon"])
        for s in stations.values():
            w.writerow([s["Code"], s["Naam"], s["Lat"], s["Lon"]])

    n_total = 0
    with open(os.path.join(OUT_DIR, "rws_salinity_2009_2022.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["code", "time", "salinity", "depth_cm", "quality", "status"])
        for code in stations:
            n_st = 0
            for y in YEARS:
                body = {"Locatie": {"Code": code},
                        "AquoPlusWaarnemingMetadata": {"AquoMetadata": {
                            "Compartiment": {"Code": "OW"}, "Grootheid": {"Code": "SALNTT"}}},
                        "Periode": {"Begindatumtijd": f"{y}-01-01T00:00:00.000+01:00",
                                    "Einddatumtijd": f"{y}-12-31T23:59:00.000+01:00"}}
                res = post("/ONLINEWAARNEMINGENSERVICES/OphalenWaarnemingen", body)
                if not res or not res.get("Succesvol", False):
                    continue
                for obs in res.get("WaarnemingenLijst", []):
                    for m in obs.get("MetingenLijst", []):
                        v = m.get("Meetwaarde", {}).get("Waarde_Numeriek")
                        meta = m.get("WaarnemingMetadata", {})
                        if v is None or v > 1e5:      # 999999999 = missing
                            continue
                        w.writerow([code, m["Tijdstip"], v, meta.get("Bemonsteringshoogte"),
                                    meta.get("Kwaliteitswaardecode"), meta.get("Statuswaarde")])
                        n_st += 1
            n_total += n_st
            print(f"{code:45s} {n_st:7d}")
    print("total measurements:", n_total)


if __name__ == "__main__":
    main()
