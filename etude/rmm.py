"""Indice RMM de la MJO depuis 1974 (Bureau of Meteorology). Écrit cartes/rmm.txt tel que publié."""
import urllib.request
from pathlib import Path

Path("cartes").mkdir(exist_ok=True)
for u in ("http://www.bom.gov.au/clim_data/IDCKGEM000/rmm.74toRealtime.txt", "http://www.bom.gov.au/climate/mjo/graphics/rmm.74toRealtime.txt", "https://iridl.ldeo.columbia.edu/SOURCES/.BoM/.MJO/.RMM/RMM1/T+exch+table-+text+text+-table+.tsv"):
    try:
        t = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "MeteoPedagogie-Stratosphere/1.0 (github.com/meteopedagogie/Stratosphere)"}), timeout=60).read().decode("utf-8", "replace")
        print(u, len(t), t[:200].replace("\n", " | "))
        if len(t) > 500000:
            Path("cartes/rmm.txt").write_text(t)
            break
    except Exception as e:
        print(u, type(e).__name__, e)
