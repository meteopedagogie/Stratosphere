"""Retire de la file Copernicus trois demandes ERA5 devenues inutiles, lancées par ce dépôt (17 h 45 et 19 h 50 UTC le 31 décembre, 0 h 54 le 1er janvier)."""
import os
import urllib.request

for i in ("c4b684fd-1903-4011-a904-e085b3972a25", "8f96570b-e259-424a-8adf-67dc7d1c5d22", "5afa81b2-339a-445e-a51b-a6b7f7949fc9"):
    r = urllib.request.Request(f"https://cds.climate.copernicus.eu/api/retrieve/v1/jobs/{i}", method="DELETE", headers={"PRIVATE-TOKEN": os.environ["CDSAPI_KEY"].strip()})
    try:
        print(i, urllib.request.urlopen(r, timeout=60).status)
    except Exception as e:
        print(i, type(e).__name__, str(e)[:200])
