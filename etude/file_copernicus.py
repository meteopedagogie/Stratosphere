"""Ce qui occupe la file Copernicus de la clé : demandes en attente ou en cours, sur ECDS (S2S) et CDS (ERA5). Lecture seule."""
import json
import os
import urllib.request

for base in ("https://ecds.ecmwf.int/api", "https://cds.climate.copernicus.eu/api"):
    for statut in ("accepted", "running", "rejected", "successful", "failed"):
        try:
            r = urllib.request.Request(f"{base}/retrieve/v1/jobs?status={statut}&limit=40&sortby=-created&request=true", headers={"PRIVATE-TOKEN": os.environ["CDSAPI_KEY"].strip()})
            l = json.load(urllib.request.urlopen(r, timeout=60)).get("jobs", [])
        except Exception as e:
            print(base, statut, type(e).__name__, str(e)[:200])
            continue
        print(f"DEBUT {base[8:12]} {statut} : {len(l)}")
        for j in l[: 40 if statut in ("accepted", "running") else 4]:
            q = (j.get("metadata") or {}).get("request", {})
            print(j.get("jobID"), j.get("processID"), j.get("created", "")[:16], j.get("started") and j["started"][:16], json.dumps(q.get("ids", q), ensure_ascii=False)[:420])
