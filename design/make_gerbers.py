"""
Generate RS-274X Gerbers for the 2.4 GHz edge-coupled (parallel half-wave) microstrip filter.
Uses the dimensions computed by coupled_line_filter.py (imported, so editing that file updates both).

Layers written (all in mm, viewed from the top):
  filter-F_Cu.gtl      top copper: 50-ohm feeds + 4 coupled sections, staggered layout
  filter-B_Cu.gbl      bottom copper: solid ground plane over the whole board
  filter-Edge_Cuts.gm1 board outline
No drill file: the design has no vias or plated holes.
Other board: TAG=fr4 ER=4.4 H_MM=1.6 T_MM=0.035 python make_gerbers.py  (writes into ../gerbers/fr4/;
set OUT_DIR to write somewhere else)

Layout rule used at each width step (to keep corner clearances >= the coupling gap):
  a resonator getting wider is aligned on its BOTTOM edge, one getting narrower on its TOP edge.
  The input feed is top-aligned with line 1, the output feed bottom-aligned with the last line.
"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coupled_line_filter as d

FEED_LEN = 10.0     # mm of 50-ohm line from each board edge to the filter (room for SMA edge launch)
EDGE_GAP = float(os.environ.get("EDGE_GAP", 0.5))  # mm: feeds stop short of the board edge so copper never touches the outline (Makera "shapes intersect")
MARGIN_Y = 6.0      # mm of board above and below the copper
MIN_FEATURE = d.MIN_FEATURE
TAG = os.environ.get("TAG", "ro4350b")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("OUT_DIR", os.path.join(REPO, "gerbers", TAG))
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- dimensions from the design script
W50 = d.bisect(lambda W: d.microstrip(W)[0] - d.Z0, 0.05, 5.0)
secs = []
N = len(d.g) - 2
for n in range(N + 1):
    if n == 0:
        JZ = math.sqrt(math.pi * d.FBW / (2 * d.g[0] * d.g[1]))
    elif n == N:
        JZ = math.sqrt(math.pi * d.FBW / (2 * d.g[N] * d.g[N + 1]))
    else:
        JZ = math.pi * d.FBW / (2 * math.sqrt(d.g[n] * d.g[n + 1]))
    Ze, Zo = d.Z0 * (1 + JZ + JZ ** 2), d.Z0 * (1 - JZ + JZ ** 2)
    W, S = d.synth_coupled(Ze, Zo)
    _, _, ee, eo = d.coupled(W, S)
    sq = 0.5 * (math.sqrt(ee) + math.sqrt(eo))
    L = d.c0 / (4 * d.f0 * sq) * 1e3 - d.open_end_dL(W, sq ** 2)
    secs.append(dict(W=W, S=S, L=L))

# ---------------------------------------------------------------- geometry (rectangles: x0, y0, x1, y1, net)
rects = []
x = 0.0
# line A of section 1 (the input-side line); bottom edge at y = 0
a_bot = 0.0
for k, s in enumerate(secs):
    W, S, L = s['W'], s['S'], s['L']
    if k > 0:
        # A_k is the continuation of B_{k-1}: same resonator, align per width-step rule
        prevW = secs[k - 1]['W']
        if W >= prevW:
            a_bot = b_bot                      # widening: bottom-align
        else:
            a_bot = b_bot + prevW - W          # narrowing: top-align
    rects.append((x, a_bot, x + L, a_bot + W, f"A{k+1}"))
    b_bot = a_bot + W + S
    rects.append((x, b_bot, x + L, b_bot + W, f"B{k+1}"))
    x += L
Lfilt = x

# input feed: top-aligned with A1
A1 = rects[0]
rects.insert(0, (-FEED_LEN + EDGE_GAP, A1[3] - W50, 0.0, A1[3], "FEED_IN"))
# output feed: bottom-aligned with last B
Bn = rects[-1]
rects.append((Lfilt, Bn[1], Lfilt + FEED_LEN - EDGE_GAP, Bn[1] + W50, "FEED_OUT"))

# shift so the board's lower-left corner is the origin
ymin = min(r[1] for r in rects) - MARGIN_Y
ymax = max(r[3] for r in rects) + MARGIN_Y
xmin, xmax = -FEED_LEN, Lfilt + FEED_LEN
rects = [(r[0] - xmin, r[1] - ymin, r[2] - xmin, r[3] - ymin, r[4]) for r in rects]
BW, BH = xmax - xmin, ymax - ymin

# nets: which rectangles are electrically one piece (touching on purpose)
net_of = {"FEED_IN": 0, "A1": 0}
for k in range(1, len(secs)):
    net_of[f"B{k}"] = k
    net_of[f"A{k+1}"] = k
net_of[f"B{len(secs)}"] = len(secs)
net_of["FEED_OUT"] = len(secs)

# ---------------------------------------------------------------- clearance check
def rect_dist(a, b):
    dx = max(b[0] - a[2], a[0] - b[2], 0.0)
    dy = max(b[1] - a[3], a[1] - b[3], 0.0)
    return math.hypot(dx, dy)

min_clear, worst = 1e9, None
for i in range(len(rects)):
    for j in range(i + 1, len(rects)):
        if net_of[rects[i][4]] == net_of[rects[j][4]]:
            continue
        dd = rect_dist(rects[i], rects[j])
        if dd < min_clear:
            min_clear, worst = dd, (rects[i][4], rects[j][4])
min_trace = min(min(r[2] - r[0], r[3] - r[1]) for r in rects)

# ---------------------------------------------------------------- Gerber writer
def fmt(v):
    return f"{int(round(v * 1e6))}"

def header(func, polarity="Positive"):
    return [
        "%TF.GenerationSoftware,ENGR3183,make_gerbers.py,1.0*%",
        f"%TF.FileFunction,{func}*%",
        f"%TF.FilePolarity,{polarity}*%",
        "%FSLAX46Y46*%",
        "%MOMM*%",
        "%LPD*%",
    ]

def region(x0, y0, x1, y1):
    return ["G36*",
            f"X{fmt(x0)}Y{fmt(y0)}D02*", "G01*",
            f"X{fmt(x1)}Y{fmt(y0)}D01*",
            f"X{fmt(x1)}Y{fmt(y1)}D01*",
            f"X{fmt(x0)}Y{fmt(y1)}D01*",
            f"X{fmt(x0)}Y{fmt(y0)}D01*",
            "G37*"]

def write(name, lines):
    p = os.path.join(OUT, name)
    with open(p, "w", newline="\n") as f:
        f.write("\n".join(lines + ["M02*"]) + "\n")
    return p

top = header("Copper,L1,Top,Signal")
top.append(f"G04 Edge-coupled BPF 2.4 GHz, {TAG} er={d.er} h={d.h} mm*")
# Merge the rectangles of each conductor into ONE outline polygon. CAM tools such as
# Makera Studio refuse overlapping/touching shapes ("shapes intersect").
def polygon_region(coords):
    out = ["G36*", f"X{fmt(coords[0][0])}Y{fmt(coords[0][1])}D02*", "G01*"]
    out += [f"X{fmt(x)}Y{fmt(y)}D01*" for x, y in coords[1:]]
    if coords[-1] != coords[0]:
        out.append(f"X{fmt(coords[0][0])}Y{fmt(coords[0][1])}D01*")
    return out + ["G37*"]

try:
    from shapely.geometry import box
    from shapely.ops import unary_union
    nets = {}
    for r in rects:
        nets.setdefault(net_of[r[4]], []).append(box(*r[:4]))
    n_shapes = 0
    for n in sorted(nets):
        u = unary_union(nets[n]).simplify(1e-7)
        assert u.geom_type == "Polygon" and not u.interiors, "conductor did not merge into one polygon"
        top.append(f"G04 conductor {n}*")
        top += polygon_region([(round(x, 6), round(y, 6)) for x, y in u.exterior.coords])
        n_shapes += 1
except ImportError:
    print("shapely not installed: writing separate rectangles (pip install shapely to merge)")
    for r in rects:
        top.append(f"G04 {r[4]}*")
        top += region(*r[:4])
write(f"filter-{TAG}-F_Cu.gtl", top)

bot = header("Copper,L2,Bot,Plane")
bot.append("G04 Solid ground plane*")
bot += region(0, 0, BW, BH)
write(f"filter-{TAG}-B_Cu.gbl", bot)

edge = header("Profile,NP")
edge += ["%ADD10C,0.100000*%", "D10*", "G01*",
         f"X{fmt(0)}Y{fmt(0)}D02*",
         f"X{fmt(BW)}Y{fmt(0)}D01*",
         f"X{fmt(BW)}Y{fmt(BH)}D01*",
         f"X{fmt(0)}Y{fmt(BH)}D01*",
         f"X{fmt(0)}Y{fmt(0)}D01*"]
write(f"filter-{TAG}-Edge_Cuts.gm1", edge)

# ---------------------------------------------------------------- report
if __name__ == "__main__":
    print(f"Board: {BW:.2f} x {BH:.2f} mm   (filter {Lfilt:.2f} mm + 2 x {FEED_LEN} mm feeds)")
    print(f"50-ohm feed width {W50:.3f} mm")
    print(f"{'name':>9} {'x0':>8} {'y0':>8} {'x1':>8} {'y1':>8}  (mm, board origin lower-left)")
    for r in rects:
        print(f"{r[4]:>9} {r[0]:8.3f} {r[1]:8.3f} {r[2]:8.3f} {r[3]:8.3f}")
    print(f"\nNarrowest trace: {min_trace:.3f} mm")
    print(f"Smallest copper-to-copper clearance between separate lines: {min_clear:.3f} mm  ({worst[0]} / {worst[1]})")
    ok = min_trace >= MIN_FEATURE and min_clear >= MIN_FEATURE
    print("Mill check (>= %.2f mm):" % MIN_FEATURE, "PASS" if ok else "FAIL")
