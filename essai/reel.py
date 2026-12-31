import json, os, re, urllib.request, urllib.error
API, cle = "https://ecds.ecmwf.int/api/", os.environ["CDSAPI_KEY"].strip()
def appel(u, corps=None, methode=None):
    r = urllib.request.Request(API + u, method=methode, headers={"PRIVATE-TOKEN": cle, "Content-Type": "application/json"}, data=json.dumps(corps).encode() if corps is not None else None)
    try: return json.load(urllib.request.urlopen(r, timeout=90))
    except urllib.error.HTTPError as e: print("REPONSE", e.code, u[-60:], e.read()[:400].decode("utf8", "replace")); return {}
print("DEBUT")
p = appel("retrieve/v1/processes/s2s-forecasts"); print("ENTREES", {k: (v.get("schema", {}).get("enum") or v.get("schema", {}).get("items", {}).get("enum") or [])[:14] for k, v in (p.get("inputs") or {}).items()})
base = {"level_type": "pressure", "variable": ["u_component_of_wind"], "level_value": ["10_hpa"], "forecast_type": "perturbed_forecast", "time": "00:00"}
def ct(**k): return appel("retrieve/v1/processes/s2s-forecasts/constraints", {"inputs": {**base, **k}}, "POST")
for o in ("ecmwf", "eccc", "ncep", "ukmo", "jma", "cnrm", "kma", "cma", "bom", "hmcr", "cptec", "iap_cas", "cnr_isac"):
    a = ct(origin=o).get("year") or []
    if not a: print(o, "sans 10 hPa"); continue
    y = [max(a)] if isinstance(max(a), str) else max(a); m = max(ct(origin=o, year=y).get("month") or ["?"]); r = ct(origin=o, year=y, month=[m]); 
    l = sorted(int(x) for x in (r.get("leadtime_hour") or []) if x.isdigit()); print(o, "dernier", y, m, (r.get("day") or [])[-4:], "echeance max", l[-1:] )
t = lambda u: urllib.request.urlopen(u, timeout=60).read().decode("utf8", "replace")
for u in ("https://noaa-gefs-pds.s3.amazonaws.com/gefs.20261231/00/atmos/pgrb2ap5/gep01.t00z.pgrb2a.0p50.f840.idx", "https://noaa-gefs-retrospective.s3.amazonaws.com/?list-type=2&prefix=GEFSv12/reforecast/2009/2009010700/&delimiter=/"):
    try: x = t(u); print(u[-45:], [l for l in x.splitlines() if ":UGRD:10 mb:" in l][:1] or re.findall(r"<Prefix>([^<]+)", x)[-3:])
    except Exception as e: print(u[-45:], e)
print("FIN")
