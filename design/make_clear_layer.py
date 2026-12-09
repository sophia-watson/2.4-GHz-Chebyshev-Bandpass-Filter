"""
Write an INVERTED top-copper Gerber: the copper to REMOVE (board area minus the filter traces).
Makera Studio's copper operation pockets the inside of closed shapes, so feeding it this file
clears all unwanted copper and leaves the traces.  Usage (same env vars as make_gerbers.py):
  TAG=ro4350b ER=3.66 H_MM=0.762 python make_clear_layer.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_gerbers as m
from shapely.geometry import box
from shapely.ops import unary_union

INSET = float(os.environ.get("CLEAR_INSET", 0.3))   # keep clear area off the outline (avoids "shapes intersect")
traces = unary_union([box(*r[:4]) for r in m.rects]).simplify(1e-7)
area = box(INSET, INSET, m.BW - INSET, m.BH - INSET)
assert area.contains(traces)

lines = m.header("Copper,L1,Top,Signal")
lines.append("G04 INVERTED: dark = copper to remove; holes = filter traces to keep*")
lines += m.polygon_region([(round(x, 6), round(y, 6)) for x, y in area.exterior.coords])
lines.append("%LPC*%")
for g in getattr(traces, "geoms", [traces]):
    lines += m.polygon_region([(round(x, 6), round(y, 6)) for x, y in g.exterior.coords])
lines.append("%LPD*%")
name = f"{m.TAG}-copper-to-remove.gbr"
out_dir = os.path.join(m.REPO, "milling", m.TAG)
os.makedirs(out_dir, exist_ok=True)
out = os.path.join(out_dir, name)
with open(out, "w", newline="\n") as f:
    f.write("\n".join(lines + ["M02*"]) + "\n")
print("wrote", out, "| traces kept:", len(getattr(traces, "geoms", [traces])))
