# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Vivaswan
"""Builds assets/stars/stars.csv from public catalogues (CDS VizieR, via the
CfA mirror) and the IAU WGSN star-name list. Run from the repo root:
    python3 -I tool/build_stars.py .ephe-src/stars

Sources:
  I/311   Hipparcos, the new reduction (van Leeuwen 2007): HIP, RA, Dec
          (ICRS, epoch J1991.25), parallax, proper motions (mas/yr; pmRA
          includes cos δ), Hp magnitude (used only where no V is known).
  IV/27A  HD-DM-GC-HR-HIP-Bayer-Flamsteed cross index (Kostjuk 2002); V magnitudes.
  III/213 General Catalogue of Radial Velocities (Barbier-Brossat & Figon 2000).
  IAU-CSN IAU Catalog of Star Names (WGSN), for proper names.
"""
import sys

src = sys.argv[1]

def tsv(path):
    rows = []
    for line in open(f"{src}/{path}", encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        rows.append(line.rstrip("\n").split("\t"))
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[3:]]  # skip header, units, dashes

GREEK = {"alf": "al", "bet": "be", "gam": "ga", "del": "de", "eps": "ep", "zet": "ze", "eta": "et",
         "the": "th", "iot": "io", "kap": "ka", "lam": "la", "mu.": "mu", "mu": "mu", "nu.": "nu", "nu": "nu",
         "ksi": "xi", "xi.": "xi", "omi": "omi", "pi.": "pi", "pi": "pi", "rho": "rh", "sig": "si", "tau": "ta",
         "ups": "up", "phi": "ph", "chi": "ch", "psi": "ps", "ome": "om", "tet": "th"}

def bayer_code(b, cst):
    b = b.strip()
    if not b or not cst.strip():
        return ""
    letters = b.rstrip("0123456789").rstrip(".")
    digits = b[len(b.rstrip("0123456789")):].lstrip("0")
    g = GREEK.get(letters) or GREEK.get(letters + ".")
    if g is None:
        return ""
    return f"{g}{('-' + digits) if digits else ''}{cst.strip()}"

hip = {r["HIP"].strip(): r for r in tsv("hip2.tsv") if r.get("HIP", "").strip()}
rv = {}
for r in tsv("gcrv.tsv"):
    h, v = r.get("HIC", "").strip(), r.get("RV", "").strip()
    if h and v:
        rv.setdefault(h, float(v))

stars = {}
for r in tsv("xindex.tsv"):
    h = r.get("HIP", "").strip()
    if not h or h not in hip:
        continue
    s = stars.setdefault(h, {"bayer": "", "flam": "", "name": ""})
    s["bayer"] = s["bayer"] or bayer_code(r.get("Bayer", ""), r.get("Cst", ""))
    s["v"] = s.get("v") or r.get("Vmag", "").strip()
    fl = r.get("Fl", "").strip()
    if fl and r.get("Cst", "").strip():
        s["flam"] = s["flam"] or f"{fl}{r['Cst'].strip()}"

for line in open(f"{src}/iau_names.txt", encoding="utf-8"):
    if line.startswith("#") or line.startswith("$") or not line.strip():
        continue
    # Fixed width: the ASCII name in columns 18-35; the remaining fields are
    # read from the end (the designation itself may contain spaces).
    name = line[18:36].strip()
    t = line[36:].split()
    if t and t[-1] == "*":
        t = t[:-1]
    if len(t) < 12:
        continue
    ident, con, h = t[-12], t[-10], t[-5]
    if not h.isdigit() or h not in hip:
        continue
    s = stars.setdefault(h, {"bayer": "", "flam": "", "name": ""})
    s["name"] = s["name"] or name
    try:
        s["v"] = s.get("v") or f"{float(t[-7]):.2f}"
    except ValueError:
        pass
    if not s["bayer"] and ident != "_" and con != "_":
        s["bayer"] = bayer_code(ident, con)

out = ["# hip,name,bayer,flamsteed,ra_deg,dec_deg,pmra_masyr,pmdec_masyr,plx_mas,rv_kms,vmag  (ICRS, epoch J1991.25)"]
for h in sorted(stars, key=int):
    s, r = stars[h], hip[h]
    try:
        ra, de = float(r["RArad"]), float(r["DErad"])
    except ValueError:
        continue
    def num(k):
        v = r.get(k, "").strip()
        return v if v else "0"
    out.append(",".join([h, s["name"], s["bayer"], s["flam"], f"{ra:.8f}", f"{de:.8f}", num("pmRA"), num("pmDE"),
                         num("Plx"), f"{rv.get(h, 0.0):.2f}", s.get("v") or num("Hpmag")]))
open("assets/stars/stars.csv", "w").write("\n".join(out) + "\n")
print(len(out) - 1, "stars")
