"""
Parallel (edge-coupled) half-wave microstrip bandpass filter synthesis.
ENGR 3183 - 3rd-order Chebyshev, f0 = 2.4 GHz, FBW = 5 %, 0.1 dB ripple, Z0 = 50 ohm
Substrate: Rogers RO4350B, h = 0.762 mm, Dk = 3.66, tan d = 0.0037, t = 17.5 um (1/2 oz)

Pure Python (only the standard 'math' module), so it runs anywhere:  python coupled_line_filter.py
Other board: set env vars, e.g.  ER=4.4 H_MM=1.6 T_MM=0.035 python coupled_line_filter.py

Models
  * J-inverter design equations (Pozar 4th ed. eq. 8.121 / Hong & Lancaster ch. 5)
  * Single microstrip: Hammerstad-Jensen (1980) with thickness correction
  * Coupled microstrip: Kirschning-Jansen (1984) static even/odd eps_eff and Z,
    Kirschning-Jansen even/odd eps_eff dispersion at f0,
    strip thickness via Jansen/Gupta effective-width method
  * Open end: Kirschning-Jansen-Koster (1981) delta-L  (Hammerstad 0.412h form printed for comparison)
"""
import math, os

# ------------------------------------------------------------------ inputs
f0   = 2.4e9        # Hz
FBW  = float(os.environ.get("FBW", 0.05))
Z0   = 50.0
g    = [1.0, 1.0316, 1.1474, 1.0316, 1.0]   # g0..g4, 0.1 dB ripple, N = 3
er   = float(os.environ.get("ER", 3.66))
h    = float(os.environ.get("H_MM", 0.762))        # mm
t    = float(os.environ.get("T_MM", 0.0175))       # mm
MIN_FEATURE = float(os.environ.get("MIN_FEATURE", 0.22))   # mm: 30-deg x 0.2 mm V-bit at ~0.04 mm depth cuts ~0.22 mm

c0   = 299792458.0
eta0 = 376.730313

# ------------------------------------------------------------------ helpers
def bisect(fun, lo, hi, tol=1e-10, it=200):
    flo = fun(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = fun(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)

def coth(x):
    return 1.0 / math.tanh(x)

# ------------------------------------------------------------------ single microstrip (Hammerstad-Jensen)
def hj_Z01(u):
    fu = 6 + (2 * math.pi - 6) * math.exp(-(30.666 / u) ** 0.7528)
    return eta0 / (2 * math.pi) * math.log(fu / u + math.sqrt(1 + 4 / u ** 2))

def hj_ee(u, er):
    a = 1 + math.log((u ** 4 + (u / 52) ** 2) / (u ** 4 + 0.432)) / 49 + math.log(1 + (u / 18.1) ** 3) / 18.7
    b = 0.564 * ((er - 0.9) / (er + 3)) ** 0.053
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / u) ** (-a * b)

def microstrip(W, h=h, t=t, er=er):
    """Quasi-static Z and eps_eff of a single line, HJ with thickness correction."""
    u, th = W / h, t / h
    if th > 0:
        du1 = th / math.pi * math.log(1 + 4 * math.e / (th * coth(math.sqrt(6.517 * u)) ** 2))
        dur = 0.5 * (1 + 1 / math.cosh(math.sqrt(er - 1))) * du1
    else:
        du1 = dur = 0.0
    u1, ur = u + du1, u + dur
    ee = hj_ee(ur, er) * (hj_Z01(u1) / hj_Z01(ur)) ** 2
    Z = hj_Z01(ur) / math.sqrt(hj_ee(ur, er))
    return Z, ee

def kj_single_disp(W, f, h=h, er=er):
    """Kirschning-Jansen eps_eff dispersion for a single line (fn in GHz*mm)."""
    u = W / h
    _, ee0 = microstrip(W)
    fn = f / 1e9 * h
    P1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn) ** 20) * u - 0.065683 * math.exp(-8.7513 * u)
    P2 = 0.33622 * (1 - math.exp(-0.03442 * er))
    P3 = 0.0363 * math.exp(-4.6 * u) * (1 - math.exp(-(fn / 38.7) ** 4.97))
    P4 = 1 + 2.751 * (1 - math.exp(-(er / 15.916) ** 8))
    P = P1 * P2 * ((0.1844 + P3 * P4) * fn) ** 1.5763
    return er - (er - ee0) / (1 + P)

# ------------------------------------------------------------------ coupled microstrip (Kirschning-Jansen)
def _kj_static(u, g_, er):
    """KJ quasi-static even/odd eps_eff and Z for zero-thickness strips at width ratio u."""
    ZL = hj_Z01(u) / math.sqrt(hj_ee(u, er))
    ee = hj_ee(u, er)
    # even-mode eps
    v = u * (20 + g_ ** 2) / (10 + g_ ** 2) + g_ * math.exp(-g_)
    ae = 1 + math.log((v ** 4 + (v / 52) ** 2) / (v ** 4 + 0.432)) / 49 + math.log(1 + (v / 18.1) ** 3) / 18.7
    be = 0.564 * ((er - 0.9) / (er + 3)) ** 0.053
    eee = (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / v) ** (-ae * be)
    # odd-mode eps
    ao = 0.7287 * (ee - (er + 1) / 2) * (1 - math.exp(-0.179 * u))
    bo = 0.747 * er / (0.15 + er)
    co = bo - (bo - 0.207) * math.exp(-0.414 * u)
    do = 0.593 + 0.694 * math.exp(-0.562 * u)
    eeo = ((er + 1) / 2 + ao - ee) * math.exp(-co * g_ ** do) + ee
    # impedances
    Q1 = 0.8695 * u ** 0.194
    Q2 = 1 + 0.7519 * g_ + 0.189 * g_ ** 2.31
    Q3 = 0.1975 + (16.6 + (8.4 / g_) ** 6) ** -0.387 + math.log(g_ ** 10 / (1 + (g_ / 3.4) ** 10)) / 241
    Q4 = 2 * Q1 / Q2 / (math.exp(-g_) * u ** Q3 + (2 - math.exp(-g_)) * u ** -Q3)
    Q5 = 1.794 + 1.14 * math.log(1 + 0.638 / (g_ + 0.517 * g_ ** 2.43))
    Q6 = 0.2305 + math.log(g_ ** 10 / (1 + (g_ / 5.8) ** 10)) / 281.3 + math.log(1 + 0.598 * g_ ** 1.154) / 5.1
    Q7 = (10 + 190 * g_ ** 2) / (1 + 82.3 * g_ ** 3)
    Q8 = math.exp(-6.5 - 0.95 * math.log(g_) - (g_ / 0.15) ** 5)
    Q9 = math.log(Q7) * (Q8 + 1 / 16.5)
    Q10 = Q4 - Q5 / Q2 * math.exp(Q6 * math.log(u) * u ** -Q9)
    Ze = ZL * math.sqrt(ee / eee) / (1 - ZL / eta0 * math.sqrt(ee) * Q4)
    Zo = ZL * math.sqrt(ee / eeo) / (1 - ZL / eta0 * math.sqrt(ee) * Q10)
    return eee, eeo, Ze, Zo

def _thick_widths(W, S):
    """Jansen / Gupta effective widths for even and odd modes with finite strip thickness."""
    if t <= 0:
        return W, W
    if W / h >= 1 / (2 * math.pi):
        dW = t / math.pi * (1 + math.log(2 * h / t))
    else:
        dW = t / math.pi * (1 + math.log(4 * math.pi * W / t))
    dt = t * h / (er * S)          # = t / (er * s/h)
    We = W + dW * (1 - 0.5 * math.exp(-0.69 * dW / dt))
    Wo = We + dt
    return We, Wo

def coupled(W, S, f=f0):
    """Returns Z0e, Z0o (quasi-static, with thickness) and eps_e, eps_o (dispersive at f)."""
    g_ = S / h
    We, Wo = _thick_widths(W, S)
    eee0, _, Ze, _ = _kj_static(We / h, g_, er)
    _, eeo0, _, Zo = _kj_static(Wo / h, g_, er)
    # KJ dispersion of the even/odd effective permittivities
    u = W / h
    fn = f / 1e9 * h
    P1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn) ** 20) * u - 0.065683 * math.exp(-8.7513 * u)
    P2 = 0.33622 * (1 - math.exp(-0.03442 * er))
    P3 = 0.0363 * math.exp(-4.6 * u) * (1 - math.exp(-(fn / 38.7) ** 4.97))
    P4 = 1 + 2.751 * (1 - math.exp(-(er / 15.916) ** 8))
    P5 = 0.334 * math.exp(-3.3 * (er / 15) ** 3) + 0.746
    P6 = P5 * math.exp(-(fn / 18) ** 0.368)
    P7 = 1 + 4.069 * P6 * g_ ** 0.479 * math.exp(-1.347 * g_ ** 0.595 - 0.17 * g_ ** 2.5)
    Fe = P1 * P2 * ((P3 * P4 + 0.1844 * P7) * fn) ** 1.5763
    P8 = 0.7168 * (1 + 1.076 / (1 + 0.0576 * (er - 1)))
    P9 = P8 - 0.7913 * (1 - math.exp(-(fn / 20) ** 1.424)) * math.atan(2.481 * (er / 8) ** 0.946)
    P10 = 0.242 * (er - 1) ** 0.55
    P11 = 0.6366 * (math.exp(-0.3401 * fn) - 1) * math.atan(1.263 * (u / 3) ** 1.629)
    P12 = P9 + (1 - P9) / (1 + 1.183 * u ** 1.376)
    P13 = 1.695 * P10 / (0.414 + 1.605 * P10)
    P14 = 0.8928 + 0.1072 * (1 - math.exp(-0.42 * (fn / 20) ** 3.215))
    P15 = abs(1 - 0.8928 * (1 + P11) * P12 * math.exp(-P13 * g_ ** 1.092) / P14)
    Fo = P1 * P2 * ((P3 * P4 + 0.1844) * fn * P15) ** 1.5763
    ee_f = er - (er - eee0) / (1 + Fe)
    eo_f = er - (er - eeo0) / (1 + Fo)
    return Ze, Zo, ee_f, eo_f

def synth_coupled(Ze_t, Zo_t):
    """Find W, S (mm) giving target Z0e, Z0o. Outer loop on S, inner on W."""
    Zt = math.sqrt(Ze_t * Zo_t)          # geometric mean ~ set mostly by W
    def W_for(S):
        return bisect(lambda W: math.sqrt(coupled(W, S)[0] * coupled(W, S)[1]) - Zt, 0.05, 5.0)
    def ratio_err(S):
        W = W_for(S)
        Ze, Zo, _, _ = coupled(W, S)
        return Ze / Zo - Ze_t / Zo_t     # ratio set mostly by S
    S = bisect(ratio_err, 0.01, 5.0)
    return W_for(S), S

def open_end_dL(W, ee):
    """Kirschning-Jansen-Koster open-end extension (mm)."""
    u = W / h
    x1 = 0.434907 * (ee ** 0.81 + 0.26) / (ee ** 0.81 - 0.189) * (u ** 0.8544 + 0.236) / (u ** 0.8544 + 0.87)
    x2 = 1 + u ** 0.371 / (2.358 * er + 1)
    x3 = 1 + 0.5274 * math.atan(0.084 * u ** (1.9413 / x2)) / ee ** 0.9236
    x4 = 1 + 0.0377 * math.atan(0.067 * u ** 1.456) * (6 - 5 * math.exp(0.036 * (1 - er)))
    x5 = 1 - 0.218 * math.exp(-7.5 * u)
    return h * x1 * x3 * x5 / x4

def hammerstad_dL(W, ee):
    u = W / h
    return 0.412 * h * (ee + 0.3) / (ee - 0.258) * (u + 0.264) / (u + 0.8)

# ------------------------------------------------------------------ design
if __name__ == "__main__":
    N = len(g) - 2
    print(f"f0 = {f0/1e9} GHz, FBW = {FBW}, Z0 = {Z0} ohm, N = {N}")
    print(f"Substrate: er = {er}, h = {h} mm, t = {t*1000:.1f} um\n")

    # 50-ohm feed
    W50 = bisect(lambda W: microstrip(W)[0] - Z0, 0.05, 5.0)
    Z50, ee50 = microstrip(W50)
    ee50f = kj_single_disp(W50, f0)
    lam_g50 = c0 / (f0 * math.sqrt(ee50f)) * 1e3
    print(f"50-ohm feed: W = {W50:.3f} mm  (eps_eff = {ee50f:.3f} at f0, lambda_g = {lam_g50:.2f} mm)\n")

    rows = []
    for n in range(N + 1):
        if n == 0:
            JZ = math.sqrt(math.pi * FBW / (2 * g[0] * g[1]))
        elif n == N:
            JZ = math.sqrt(math.pi * FBW / (2 * g[N] * g[N + 1]))
        else:
            JZ = math.pi * FBW / (2 * math.sqrt(g[n] * g[n + 1]))
        Ze_t = Z0 * (1 + JZ + JZ ** 2)
        Zo_t = Z0 * (1 - JZ + JZ ** 2)
        W, S = synth_coupled(Ze_t, Zo_t)
        Ze, Zo, eef, eof = coupled(W, S)
        # quarter wave at the average phase constant of the two modes
        sq_avg = 0.5 * (math.sqrt(eef) + math.sqrt(eof))
        L = c0 / (4 * f0 * sq_avg) * 1e3
        ee_avg = sq_avg ** 2
        dL = open_end_dL(W, ee_avg)
        dLh = hammerstad_dL(W, ee_avg)
        rows.append(dict(n=n + 1, JZ=JZ, Ze=Ze_t, Zo=Zo_t, Zec=Ze, Zoc=Zo, W=W, S=S,
                         eee=eef, eeo=eof, L=L, dL=dL, dLh=dLh, Lc=L - dL))

    hdr = f"{'Sec':>3} {'J*Z0':>7} {'Z0e':>7} {'Z0o':>7} {'W mm':>7} {'S mm':>7} {'eps_e':>6} {'eps_o':>6} {'L mm':>7} {'dL mm':>6} {'Lcorr':>7}"
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        flag = "  <-- S below mill limit" if r['S'] < MIN_FEATURE else ("  <-- S near mill limit" if r['S'] < 1.25 * MIN_FEATURE else "")
        print(f"{r['n']:>3} {r['JZ']:7.4f} {r['Ze']:7.2f} {r['Zo']:7.2f} {r['W']:7.3f} {r['S']:7.3f} "
              f"{r['eee']:6.3f} {r['eeo']:6.3f} {r['L']:7.3f} {r['dL']:6.3f} {r['Lc']:7.3f}{flag}")
    print("\nCheck (model Z0e/Z0o at the synthesized W, S):",
          ", ".join(f"S{r['n']}: {r['Zec']:.2f}/{r['Zoc']:.2f}" for r in rows))
    print("Hammerstad 0.412h-type dL for comparison (mm):", ", ".join(f"{r['dLh']:.3f}" for r in rows))
    Ltot = sum(r['Lc'] for r in rows)
    print(f"\nTotal coupled-section length (sum of corrected L): {Ltot:.2f} mm  (excluding 50-ohm feeds)")

    # sensitivity: what milling error does to the coupling
    print("\nSensitivity to gap error (+/-0.025 mm on S, W held):")
    for r in rows:
        out = []
        for dS in (-0.025, 0.025):
            Ze, Zo, _, _ = coupled(r['W'], r['S'] + dS)
            out.append(f"S{dS:+.3f}: {Ze:.1f}/{Zo:.1f}")
        print(f"  Sec {r['n']}: " + "   ".join(out))
