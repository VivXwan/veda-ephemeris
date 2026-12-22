# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Vivaswan
"""Writes (or, with --verify, checks) the manifest.json of a directory of .vje packs.
Run from the repo root:
    python3 -I tool/make_manifest.py                        # regenerate packs/
    python3 -I tool/make_manifest.py --verify               # check sizes, ranges and SHA-256
    python3 -I tool/make_manifest.py [--verify] packs/small # the small bodies
"""
import hashlib, json, os, struct, sys

D = next((a for a in sys.argv[1:] if not a.startswith("--")), "packs")

def describe(f):
    b = open(os.path.join(D, f), "rb").read()
    start, end = struct.unpack("<dd", b[8:24])
    src, flags = struct.unpack("<HH", b[32:36])
    year = lambda jd: round((jd - 1721045.0) / 365.25, 1)
    return {"file": f, "startJd": start, "endJd": end, "fromYear": year(start), "toYear": year(end),
            "source": "DE%d" % src + (" blended with DE441" if flags & 1 else ""), "bytes": len(b), "sha256": hashlib.sha256(b).hexdigest()}

packs = sorted((describe(f) for f in os.listdir(D) if f.endswith(".vje")), key=lambda p: (p["startJd"], p["file"]))
manifest = {"format": "VJE1", "packs": packs} if os.path.basename(D) == "small" else {"format": "VJE1", "tolerance": "0.0005 arcsec geocentric", "packs": packs}
if "--verify" in sys.argv:
    want = json.load(open(os.path.join(D, "manifest.json")))
    if want != manifest:
        sys.exit("manifest.json does not match the packs")
    print(f"ok: {len(packs)} packs match manifest.json")
else:
    json.dump(manifest, open(os.path.join(D, "manifest.json"), "w"), indent=1)
    print(f"wrote {len(packs)} packs")
