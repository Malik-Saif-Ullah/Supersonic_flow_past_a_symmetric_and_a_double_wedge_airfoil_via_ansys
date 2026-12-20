"""
Prints node / cell / face counts, domain extent and boundary zones for the two
Fluent .msh files in mesh/.  No Fluent licence needed, it just reads the text.

    python scripts/mesh_stats.py
"""
from pathlib import Path
import re
import numpy as np

MESH_DIR = Path(__file__).resolve().parents[1] / "mesh"
BC = {2: "interior", 3: "wall", 4: "pressure-inlet", 5: "pressure-outlet",
      7: "symmetry", 9: "pressure-far-field", 10: "velocity-inlet"}


def summarize(path):
    txt = path.read_text(errors="ignore").replace("\r", "")
    out = {"file": path.name}
    for tag, key in [(10, "nodes"), (12, "cells"), (13, "faces")]:
        m = re.search(r"\(%d \(0 1 ([0-9a-f]+) 0" % tag, txt)
        out[key] = int(m.group(1), 16)
    xy = []
    for m in re.finditer(r"\(10 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) (\d+) (\d)\)\s*\(\n(.*?)\)\)", txt, re.S):
        if m.group(1) != "0":
            xy.append(np.array(m.group(6).replace(")", "").split(), float).reshape(-1, 2))
    xy = np.vstack(xy)
    out["x_range"] = (xy[:, 0].min(), xy[:, 0].max())
    out["y_range"] = (xy[:, 1].min(), xy[:, 1].max())
    zones = []
    for m in re.finditer(r"\(13 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) (\d+)\)", txt):
        if m.group(1) != "0":
            n = int(m.group(3), 16) - int(m.group(2), 16) + 1
            zones.append((int(m.group(1), 16), BC.get(int(m.group(4), 16), m.group(4)), n))
    out["face_zones"] = zones
    return out


for f in sorted(MESH_DIR.glob("*.msh")):
    s = summarize(f)
    print(f"\n{s['file']}")
    print(f"  nodes {s['nodes']:,}   cells {s['cells']:,}   faces {s['faces']:,}")
    print(f"  x from {s['x_range'][0]:.3f} to {s['x_range'][1]:.3f}   y from {s['y_range'][0]:.3f} to {s['y_range'][1]:.3f}")
    for zid, bc, n in s["face_zones"]:
        print(f"  face zone {zid:>3}: {bc:<20} {n:,} faces")
