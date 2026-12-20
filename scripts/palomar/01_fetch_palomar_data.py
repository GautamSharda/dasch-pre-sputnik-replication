#!/usr/bin/env python3
"""
01_fetch_palomar_data.py
Downloads:
  1. Official STScI POSS-I SurveyPlateList.txt (all Palomar plate metadata & timestamps).
  2. Public VASCO Palomar Set R (5,399 cleanest vetted objects) from SVO CAB (vanish-possi).
"""

import os
import urllib.request

REPO_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO_DIR, "data", "palomar")
os.makedirs(OUT_DIR, exist_ok=True)

def fetch(url, out_path, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (PalomarAudit/1.0)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"Saved {os.path.basename(out_path)}: {len(data):,} bytes")
    return data

if __name__ == "__main__":
    # 1. Official STScI SurveyPlateList.txt
    fetch("https://gsss.stsci.edu/skysurveys/SurveyPlateList.txt",
          os.path.join(OUT_DIR, "SurveyPlateList.txt"))

    # 2. Check SVO vanish-possi search page & direct cone-search/CSV download
    html = fetch("http://svocats.cab.inta-csic.es/vanish-possi/index.php?action=search",
                 os.path.join(OUT_DIR, "svo_search.html")).decode("utf-8", errors="replace")
    # Try SVO standard full-sky Cone Search (cs.php?RA=0&DEC=0&SR=180&VERB=3) or csv output
    for name, url in [
        ("setR_cs.xml", "http://svocats.cab.inta-csic.es/vanish-possi/cs.php?RA=0&DEC=0&SR=180&VERB=3"),
        ("setR_csv.csv", "http://svocats.cab.inta-csic.es/vanish-possi/index.php?action=search&format=csv&limit=10000"),
    ]:
        try:
            d = fetch(url, os.path.join(OUT_DIR, name), timeout=60)
            print(f"  Preview {name}:", d[:300].decode("utf-8", errors="replace").replace("\n", " "))
        except Exception as e:
            print(f"  ERR {name}: {e}")
