"""Flux squeeze explainer: draws every frame from the program's curves (data/*.csv).
  python video.py            render all scenes, mix the sound, write the three deliverables
  python video.py still 4:6  one frame (scene:seconds) to stills/
  python video.py scenes 3 5 re-render only these scenes, then join
"""
import csv, json, math, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
os.chdir(os.path.dirname(os.path.abspath(__file__)))
import cairo, numpy as np
from narration import SCENES
W, H, FPS = 1920, 1080, 30
LEAD, TAIL, HOLD = .15, .20, 1.0
BG, CY, OR, GR = (13, 17, 23), (88, 214, 255), (255, 140, 70), (80, 220, 130)
GY, MU, WH, VI, PAN = (130, 142, 156), (165, 176, 190), (240, 245, 250), (190, 155, 255), (24, 32, 43)
TAU = 2 * math.pi
TIM = json.load(open("audio/timing.json"))
DUR = [LEAD + t["dur"] + TAIL for t in TIM]; DUR[-1] += HOLD
START = [sum(DUR[:i]) for i in range(len(DUR))]
F0 = [round(s * FPS) for s in START] + [round(sum(DUR) * FPS)]

# ---------- data ----------
def load(n, pick=None):
    r = [q for q in csv.DictReader(open(f"data/{n}.csv")) if pick is None or q["run"] == pick]
    return {k: np.array([float(q[k]) if q[k] else np.nan for q in r]) for k in r[0] if k != "run"}
HYD, ARG = load("hydrogen_pinch"), load("argon_pinch")
COIL, LA = load("flux_ship", "dark"), load("la5890")
LA_T, LA_G = LA["time"] * 1e6, LA["i(load)"] / 5e5
at = lambda d, k, t: float(np.interp(t, d["t_us"], d[k]))

# ---------- helpers ----------
def cl(x, a=0., b=1.): return max(a, min(b, x))
def sm(t, a, b):
    x = cl((t - a) / (b - a)); return x * x * (3 - 2 * x)
def mix(a, b, x): return a + (b - a) * x
def rgb(c, col, a=1.): c.set_source_rgba(col[0] / 255, col[1] / 255, col[2] / 255, a)
FACE = {"n": ("Segoe UI", 0), "s": ("Segoe UI", 1), "b": ("Segoe UI", 1), "l": ("Segoe UI Light", 0)}
def font(c, size, w):
    f, b = FACE[w]; c.select_font_face(f, cairo.FONT_SLANT_NORMAL, b); c.set_font_size(size)
def text(c, s, x, y, size, col=WH, al="l", w="n", a=1.):
    if a <= 0: return 0
    font(c, size, w); adv = c.text_extents(s).x_advance
    c.move_to(x - {"l": 0, "c": adv / 2, "r": adv}[al], y); rgb(c, col, a); c.show_text(s); c.new_path(); return adv
def line(c, pts, col, lw=3, a=1., dash=None, off=0):
    c.new_path()
    for i, p in enumerate(pts): (c.line_to if i else c.move_to)(*p)
    c.set_line_width(lw); c.set_line_cap(cairo.LINE_CAP_ROUND); c.set_line_join(cairo.LINE_JOIN_ROUND)
    c.set_dash(dash or [], off); rgb(c, col, a); c.stroke(); c.set_dash([])
def glow(c, pts, col, lw=4, a=1.):
    for k, q in ((5, .07), (3, .12), (1.8, .2)): line(c, pts, col, lw * k, a * q)
    line(c, pts, col, lw, a)
def ell(x, y, rx, ry, a=0, b=TAU, n=90): return [(x + rx * math.cos(q), y + ry * math.sin(q)) for q in np.linspace(a, b, n)]
def disc(c, x, y, r, col, a=1.):
    c.new_path(); c.arc(x, y, r, 0, TAU); rgb(c, col, a); c.fill()
def halo(c, x, y, r, col, a=1.):
    g = cairo.RadialGradient(x, y, 0, x, y, r)
    for s, q in ((0, 1), (.35, .4), (1, 0)): g.add_color_stop_rgba(s, col[0] / 255, col[1] / 255, col[2] / 255, a * q)
    c.new_path(); c.arc(x, y, r, 0, TAU); c.set_source(g); c.fill()
def rrect(c, x, y, w, h, r, fill=None, edge=None, lw=2, a=1., keep=False):
    c.new_path()
    for px, py, q in ((x + w - r, y + r, -.25), (x + w - r, y + h - r, 0), (x + r, y + h - r, .25), (x + r, y + r, .5)): c.arc(px, py, r, q * TAU, (q + .25) * TAU)
    c.close_path()
    if fill: rgb(c, fill, a); c.fill_preserve()
    if edge: rgb(c, edge, a); c.set_line_width(lw); c.stroke_preserve()
    if not keep: c.new_path()
def arrow(c, x0, y0, x1, y1, col, lw=5, a=1., hd=18):
    q = math.atan2(y1 - y0, x1 - x0); ex, ey = x1 - hd * .8 * math.cos(q), y1 - hd * .8 * math.sin(q)
    line(c, [(x0, y0), (ex, ey)], col, lw, a); c.new_path(); c.move_to(x1, y1)
    for s in (-1, 1): c.line_to(x1 - hd * math.cos(q + s * .5) * 1.2, y1 - hd * math.sin(q + s * .5) * 1.2)
    c.close_path(); rgb(c, col, a); c.fill()
def num(v): return f"{v:,.0f}"
def head(c, s, t): text(c, s, 90, 104, 46, WH, w="s", a=sm(t, 0, .4))
def axes(c, x, y, w, h, xt, yt, X, Y, xl, yl, a=1.):
    for v in yt:
        line(c, [(x, Y(v)), (x + w, Y(v))], (60, 72, 86), 1.5, a * .8); text(c, f"{v:g}", x - 16, Y(v) + 9, 26, MU, "r", a=a)
    for v in xt: text(c, f"{v:g}", X(v), y + h + 38, 26, MU, "c", a=a)
    text(c, xl, x + w, y + h + 78, 26, MU, "r", a=a); text(c, yl, x - 50, y - 26, 28, MU, a=a)

SPOKEN = {"nineteen seventy-five": "1975", "fifty-four times": "54 times", "one point three six million": "1.36 million", "thirty microseconds": "30 microseconds",
          "seventy-eight joules": "78 joules", "twenty-four tesla": "24 tesla", "from seven to": "from 7 to", "twenty tesla": "20 tesla", "two tesla": "2 tesla", "two microseconds": "2 microseconds",
          "four million times": "4 million times", "sixteen times": "16 times"}
def caption(c, i, t):
    st = [s + LEAD for s in TIM[i]["starts"]]; k = max([j for j, s in enumerate(st) if t >= s - .08] or [0])
    s = SCENES[i][1][k]
    for q, r in SPOKEN.items(): s = s.replace(q, r)
    a = sm(t, (st[k] if k else 0), (st[k] if k else 0) + .12)
    font(c, 40, "s"); ww = c.text_extents(s).x_advance; ls = [s]
    if ww > 1640:
        ws = s.split(); j = min(range(1, len(ws)), key=lambda j: abs(len(" ".join(ws[:j])) - len(s) / 2)); ls = [" ".join(ws[:j]), " ".join(ws[j:])]
    rgb(c, (6, 9, 13)); c.rectangle(0, 940, W, 140); c.fill()
    for j, l in enumerate(ls): text(c, l, W / 2, 1024 + (j - (len(ls) - 1) / 2) * 52, 40, WH, "c", "s", a)

GOLD = math.pi * (3 - math.sqrt(5))
def endview(c, x, y, s, R, kept, B, B1, t, N=150, wall=55, ripple=0.):
    """Looking down the tube. s px per mm. The dots are the trapped flux: N at the start, kept*N inside now."""
    rad = lambda q, r=R: r * s * (1 + ripple * (math.sin(7 * q + 1) + .6 * math.sin(11 * q + 2.2)))
    pts = [(x + rad(q) * math.cos(q), y + rad(q) * math.sin(q)) for q in np.linspace(0, TAU, 240)]
    c.new_path(); [c.line_to(*p) for p in pts]; c.close_path(); rgb(c, CY, .06 + .6 * (B / B1) ** .5); c.fill()
    r0 = cl(R * s / 45, 2.2, 5)
    for i in range(N):
        u, q = (i + .5) / N, i * GOLD
        if u < kept: r = rad(q) * math.sqrt(u / kept) * .93; disc(c, x + r * math.cos(q), y + r * math.sin(q), r0, (225, 248, 255), .95)
        else:
            k = (u - kept) / .10
            if k < 1: r = R * s + 8 + k * 45; r = min(r, wall * s - 12); disc(c, x + r * math.cos(q), y + r * math.sin(q), 4, CY, .8 * (1 - k))
    glow(c, pts, OR, 7)
    line(c, ell(x, y, wall * s, wall * s, n=200), GY, 9)

# ---------- scenes: f(c, t, st, d); st = caption line starts ----------
def s1(c, t, st, d):
    a0 = 1 - sm(t, 1.35, 1.75); x, y, K = 960, 520, .28
    p = sm(t, st[1] + .2, st[2] + 3.2); R0 = 430; R = R0 * (1 - .68 * p); g = (R0 / R) ** 2
    v = sm(t, 1.75, 2.35)
    if a0 > 0:
        halo(c, x, 470, 700, CY, .10 * a0); text(c, "The flux squeeze", x, 500, 150, WH, "c", "b", a0 * sm(t, 0, .35))
        text(c, "Can a spark squeeze a magnetic field?", x, 590, 46, CY, "c", a=a0 * sm(t, .3, .8))
    if v <= 0: return
    halo(c, x, y, R * 1.15, CY, v * (.10 + .045 * g))
    for h in (0, 1):
        if h == 0: glow(c, ell(x, y, R, R * K, math.pi, TAU), OR, 20, v * .8)
        for f, n in ((.25, 4), (.58, 8), (.88, 12)):
            for j in range(n):
                q = TAU * (j + .5 * (f > .5)) / n
                if (math.sin(q) >= 0) != (h == 1): continue
                pts = []
                for z in np.linspace(-250, 250, 60):
                    r = R + (R0 - R) * (1 - math.exp(-(z / 150) ** 2)); pts.append((x + f * r * math.cos(q), y - z + f * r * K * math.sin(q)))
                line(c, pts, CY, 7, v * .13); line(c, pts, CY, 2.6, v * (.55 if h == 0 else .9))
                line(c, pts, (235, 250, 255), 3.4, v * .9, [16, 74], -t * 90 - j * 31)
        if h == 1: glow(c, ell(x, y, R, R * K, 0, math.pi), OR, 24, v)
    text(c, "Width", 230, 430, 38, MU, "c", a=v); text(c, f"{100 * R / R0:.0f} %", 230, 515, 80, OR, "c", "b", v)
    text(c, "Field", 1690, 430, 38, MU, "c", a=v); text(c, f"× {g:.1f}", 1690, 515, 80, CY, "c", "b", v)
    text(c, "same flux", 1690, 570, 34, MU, "c", a=v); text(c, "Ideal conductor: nothing leaks", 90, 890, 28, MU, a=v)
    text(c, "The flux squeeze", 90, 104, 46, WH, w="s", a=v)

def helix(c, x, y0, y1, r, n, col, lw, a=1.):
    q = np.linspace(0, TAU * n, int(40 * n)); pts = [(x + r * math.cos(k), y0 + (y1 - y0) * k / (TAU * n) + r * .22 * math.sin(k)) for k in q]
    glow(c, pts, col, lw, a)

def s2(c, t, st, d):
    head(c, "The 1975 paper", t); k = sm(t, st[1] - .5, st[1] + .3); x = mix(560, 80, k); w = 800 - 100 * k; y = 170 + 90 * (1 - sm(t, 0, .7)); a = sm(t, 0, .5)
    rrect(c, x, y, w, 700, 18, PAN, (62, 78, 96), 2, a); m = x + 50
    text(c, "Los Alamos report LA-5890-MS", m, y + 80, 34, CY, w="s", a=a)
    for i, l in enumerate(("An Introduction to", "Explosive Magnetic Flux", "Compression Generators")): text(c, l, m, y + 165 + i * 60, 50, WH, w="b", a=a * sm(t, .4 + .25 * i, .9 + .25 * i))
    for i, l in enumerate(("C. M. Fowler", "R. S. Caird", "W. B. Garn")): text(c, l, m, y + 375 + i * 52, 38, WH, a=a * sm(t, 1.8 + .35 * i, 2.2 + .35 * i))
    text(c, "1975", m, y + 620, 84, OR, w="b", a=a * sm(t, .6, 1.2))
    # small ring that keeps squeezing
    q = .5 - .5 * math.cos(t * 1.6); rr = 95 - 60 * q; cx, cy = x + w - 160, y + 550
    for j in range(7): line(c, [(cx + (j - 3) / 3.4 * 95, cy - 110), (cx + (j - 3) / 3.4 * rr * .95, cy), (cx + (j - 3) / 3.4 * 95, cy + 110)], CY, 3, a * .8)
    glow(c, ell(cx, cy, rr, rr * .28), OR, 7, a)
    if k <= 0: return
    T = 10 * cl((t - st[1] - .4) / (st[2] + 1.9 - st[1] - .4)); g = float(np.interp(T, LA_T, LA_G)); L = 1 - T / 10
    X0, X1, Y0, Y1 = 960, 1760, 215, 545; hh = 24 + 150 * L; ym = 380
    line(c, [(X0, ym - hh / 2), (X0, Y0), (X1, Y0), (X1, ym - 60)], GY, 6, k); line(c, [(X0, ym + hh / 2), (X0, Y1), (X1, Y1), (X1, ym + 60)], GY, 6, k)
    helix(c, X0, ym - hh / 2, ym + hh / 2, 30 + 28 * L, 5, OR, 6, k); helix(c, X1, ym - 60, ym + 60, 40, 4, GR, 6, k)
    text(c, "generator coil, shrinking", X0 + 80, ym + 12, 32, OR, a=k); text(c, "load coil", X1 - 60, ym + 12, 32, GR, "r", a=k)
    per = [(X0, Y1), (X0, Y0), (X1, Y0), (X1, Y1)]; tot = 2 * (X1 - X0 + Y1 - Y0); ph = 140 * (t + 1.6 * np.trapezoid(np.log(np.interp(np.linspace(0, T, 60), LA_T, LA_G)), np.linspace(0, T, 60)))
    for i in range(26):
        z = (ph + i * tot / 26) % tot; j = 0; seg = [Y1 - Y0, X1 - X0, Y1 - Y0, X1 - X0]
        while z > seg[j]: z -= seg[j]; j += 1
        if j in (0, 2): continue
        px, py = ((X0 + z, Y0) if j == 1 else (X1 - z, Y1)); disc(c, px, py, 5 + 2.2 * math.log(g + .01) ** 1 if g > 1.01 else 5, WH, k)
    gx, gy, gw, gh = 960, 640, 400, 200; X = lambda v: gx + gw * v / 10; Y = lambda v: gy + gh - gh * v / 60
    axes(c, gx, gy, gw, gh, (0, 5, 10), (0, 20, 40, 60), X, Y, "microseconds", "Current, times the start", k)
    n = LA_T <= T; glow(c, [(X(a_), Y(b_)) for a_, b_ in zip(LA_T[n][::8], LA_G[n][::8])] + [(X(T), Y(g))], GR, 4, k); disc(c, X(T), Y(g), 8, WH, k)
    f = sm(t, st[2] + 1.7, st[2] + 2.2)
    if f < 1: text(c, f"× {g:.1f}", 1640, 760, 110, GR, "c", "b", k * (1 - f))
    text(c, "× 54.12", 1640, 710, 92, GR, "c", "b", f); text(c, "Kronspice", 1640, 752, 34, MU, "c", a=f)
    text(c, "× 54.13", 1640, 850, 68, WH, "c", "b", f); text(c, "their formula", 1640, 890, 34, MU, "c", a=f)

def s3(c, t, st, d):
    head(c, "Could a spark do it?", t); x0, x1, y, R, e = 960, 1560, 505, 195, 52
    b = sm(t, st[2] - .3, st[2] + .5); fire = st[3] - .15; run = cl((t - fire - .25) / 1.25); q = sm(t, fire + 2.3, d - .3); Rs = R * (1 - .62 * q); on = t > fire
    # wiring
    top = [(300, 390), (300, 215), (590, 215)], [(690, 215), (1720, 215), (1720, y), (x1 + 30, y)]; bot = [(300, 640), (300, 800), (840, 800), (840, y), (x0 - 20, y)]
    for w in (*top, bot): line(c, w, GY, 6, b)
    disc(c, 590, 215, 15, MU, b); disc(c, 690, 215, 15, MU, b)
    text(c, "spark gap", 640, 285, 32, MU, "c", a=b)
    charge = 1 - .75 * sm(t, fire, d)
    for i in range(5):
        yy = 395 + i * 60; line(c, [(200, yy), (400, yy)], WH if i % 2 else MU, 12, b)
        if i < 4: c.rectangle(212, yy + 12, 176, 36); rgb(c, OR, b * .55 * charge * sm(t, st[2], st[2] + 1)); c.fill()
    text(c, "Capacitor bank", 340, 700, 36, WH, "l", "s", b); text(c, "20 kJ at 20 kV", 340, 746, 32, MU, "l", a=b)
    rng = np.random.default_rng(int(t * 20))
    def bolt(p, r, n=14, amp=16): return [(p[0] + (r[0] - p[0]) * i / n + rng.normal(0, amp) * (0 < i < n) * .4, p[1] + (r[1] - p[1]) * i / n + rng.normal(0, amp) * (0 < i < n)) for i in range(n + 1)]
    if on:
        halo(c, 640, 215, 120, OR, .8 * b); glow(c, bolt((600, 215), (680, 215), 8, 9), (255, 225, 190), 4)
        for w in (*top, bot): line(c, w, OR, 5, .8, [14, 60], -t * 420)
    # tube and trapped field
    for i, l in enumerate(("No explosive.", "Just a spark?")): text(c, l, 110, 480 + i * 90, 72, (WH, OR)[i], w="b", a=sm(t, st[1] + .2 + 1.1 * (1 - i), st[1] + .7 + 1.1 * (1 - i)) * (1 - sm(t, st[2] - .6, st[2] - .25)))
    line(c, ell(x1, y, e, R + 14, -math.pi / 2, math.pi / 2), GY, 6); line(c, ell(x0, y, e, R + 14), GY, 6); line(c, [(x0, y - R - 14), (x1, y - R - 14)], GY, 6); line(c, [(x0, y + R + 14), (x1, y + R + 14)], GY, 6)
    c.new_path(); [c.line_to(*p) for p in [(x0, y - Rs)] + ell(x1, y, e * Rs / R, Rs, -math.pi / 2, math.pi / 2) + ell(x0, y, e * Rs / R, Rs, math.pi / 2, 1.5 * math.pi)]; c.close_path(); rgb(c, CY, .05 + .22 * q); c.fill()
    fa = sm(t, .1, .8)
    for j in range(9):
        yy = y + (j - 4) / 4.6 * Rs; line(c, [(x0 - 10, yy), (x1 + 20, yy)], CY, 3 + 2 * q, .85 * fa); line(c, [(x0 - 10, yy), (x1 + 20, yy)], (235, 250, 255), 4, .8 * fa, [18, 90], -t * 110 - j * 37)
    # spark along the wall, then a plasma shell
    if run > 0:
        sh = sm(t, fire + 1.2, fire + 1.9); xe = x1 - (x1 - x0) * run
        for s in (-1, 1):
            if sh < 1:
                p = bolt((x1, y + s * R), (xe, y + s * R), 24, 9); glow(c, p, (255, 215, 170), 5, 1 - sh); halo(c, *p[-1], 90, OR, 1 - sh)
            glow(c, [(x0, y + s * Rs), (x1, y + s * Rs)], OR, 10, sh)
        for j in range(7):
            an = -math.pi / 2 + math.pi * (j + .5) / 7; yy = y + Rs * math.sin(an); dx = e * Rs / R * math.cos(an); line(c, [(x0 + dx, yy), (x1 + dx, yy)], OR, 5, .45 * sh, [40, 26], t * 300)
        glow(c, ell(x1, y, e * Rs / R, Rs), OR, 7, sh); glow(c, ell(x0, y, e * Rs / R, Rs), OR, 7, sh)
        fl = sm(t, fire + 1.9, fire + 2.4)
        for xx in (1080, 1260, 1440):
            ry = R + 42; line(c, ell(xx, y, 44, ry, -math.pi / 2, math.pi / 2), WH, 4, .85 * fl, [22, 16], -t * 120)
            for s in (-1, 1): arrow(c, xx + 90, y + s * (Rs + 78 + 8 * math.sin(t * 7)), xx + 90, y + s * (Rs + 14), OR, 6, fl)
        text(c, "white: the spark's own magnetic field", 1260, 868, 32, WH, "c", a=fl)
    text(c, "blue: trapped field", 1260, 806, 32, CY, "c", a=fa)
    text(c, "Gas tube, 10 cm across", 1260, 270, 32, MU, "c", a=fa * (1 - sm(t, fire + 1.6, fire + 2)))
    text(c, "Sketch, not to scale", 90, 890, 28, MU, a=sm(t, .2, .8))

SLOW = 4e6
def s4(c, t, st, d):
    te = HYD["t_us"][-1]; run = te * 1e-6 * SLOW; t0 = d - TAIL - 1.05 - run; T = cl((t - t0) / run) * te
    R, B, I, K = (at(HYD, k, T) for k in ("R_mm", "B_T", "I_kA", "kept"))
    head(c, "Hydrogen, slowed down 4 million times", t); s = 5.9; x, y = 470, 505
    if T >= te: halo(c, x, y, 230 * sm(t, t0 + run, t0 + run + .3), CY, .5)
    endview(c, x, y, s, R, K, B, 20.2, t)
    for q in range(8):
        a = TAU * (q + .5) / 8; r = R * s; A = sm(R, 9, 14) * sm(T, .25, .6) * sm(55 - R, 9, 14)
        arrow(c, x + (r + 74) * math.cos(a), y + (r + 74) * math.sin(a), x + (r + 18) * math.cos(a), y + (r + 18) * math.sin(a), OR, 5, A)
    text(c, "Looking down the tube.  Blue: field.  Orange: plasma.", 90, 890, 28, MU)
    for i, (l, v, u, col) in enumerate((("Time", f"{T:.2f}", "µs", WH), ("Field", f"{B:.1f}", "T", CY), ("Current", f"{I:.0f}", "kA", OR))):
        X = 960 + i * 310; text(c, l, X, 190, 32, MU); w = text(c, v, X, 262, 74, col, w="b"); text(c, u, X + w + 12, 262, 36, MU)
    gx, gy, gw, gh = 980, 360, 830, 440; X = lambda v: gx + gw * v / 2.4; Y = lambda v: gy + gh - gh * v / 22
    axes(c, gx, gy, gw, gh, (0, .5, 1, 1.5, 2), (0, 5, 10, 15, 20), X, Y, "microseconds after the spark", "Trapped field, tesla")
    n = HYD["t_us"] <= T; glow(c, [(X(a), Y(b)) for a, b in zip(HYD["t_us"][n], HYD["B_T"][n])] + [(X(T), Y(B))], CY, 5); disc(c, X(T), Y(B), 10, WH)
    text(c, "Starts at 0.5 T", X(.06), Y(1.5), 32, CY, a=sm(t, st[1], st[1] + .4))
    text(c, "Peak current 359 kA", X(.95), Y(7.2), 32, OR, a=sm(T, 1.70, 1.78))
    f = sm(t, t0 + run, t0 + run + .3); text(c, "20.2 T", X(1.98), Y(15.9), 76, CY, "r", "b", f); text(c, "at 2.15 µs", X(1.98), Y(12.9), 36, MU, "r", a=f)

def s5(c, t, st, d):
    head(c, "The gas matters", t); te = ARG["t_us"][-1]; T = te * cl((t - .3) / (d - 1.3)); R, B, K = (at(ARG, k, T) for k in ("R_mm", "B_T", "kept"))
    endview(c, 400, 480, 5, R, K, B, 20.2, t); text(c, "Argon", 400, 830, 42, VI, "c", "s"); text(c, "dots: the trapped field, slipping out", 400, 876, 30, MU, "c")
    gx, gy, gw, gh = 880, 220, 930, 350; X = lambda v: gx + gw * v / 6.5; Y = lambda v: gy + gh - gh * v / 22
    axes(c, gx, gy, gw, gh, range(7), (0, 5, 10, 15, 20), X, Y, "microseconds", "Trapped field, tesla")
    for D, col in ((HYD, CY), (ARG, VI)):
        n = D["t_us"] <= T; p = [(X(a), Y(b)) for a, b in zip(D["t_us"][n], D["B_T"][n])]
        if T < D["t_us"][-1]: p.append((X(T), Y(at(D, "B_T", T))))
        glow(c, p, col, 5); disc(c, *p[-1], 9, WH)
    text(c, "Hydrogen 20.2 T", X(2.35), Y(16.2), 42, CY, w="b", a=sm(T, 2.15, 2.4)); text(c, "Argon 2.2 T", X(5.5), Y(2.2), 42, VI, "r", "b", sm(T, 5.6, 5.9))
    text(c, "Flux kept", 830, 722, 32, MU)
    for i, (n, k, col, D) in enumerate((("Hydrogen", .40, CY, HYD), ("Argon", .04, VI, ARG))):
        y = 750 + i * 72; v = at(D, "kept", T); text(c, n, 1010, y + 36, 34, WH, "r"); rrect(c, 1035, y, 600, 46, 8, PAN); rrect(c, 1035, y, max(16, 600 * v), 46, 8, col)
        text(c, f"{100 * v:.0f} %", 1660, y + 38, 42, col, w="b")

def s6(c, t, st, d):
    head(c, "Who pays?", t); a = sm(t, 0, .5); g = sm(t, .5, 2.0); X0, X1 = 440, 1130; hb, hf = 470, 470 * .0632; yb = 275
    rrect(c, 90, yb, 350, hb, 18, PAN, OR, 4, a); text(c, "Capacitor bank", 265, yb + 190, 38, WH, "c", "s", a); text(c, "20 kJ", 265, yb + 285, 88, OR, "c", "b", a)
    def band(y0, h, y1, col, al):
        xe = X0 + (X1 - X0) * g; f = lambda z: mix(y0, y1, z * z * (3 - 2 * z)); zs = np.linspace(0, g, 40); c.new_path()
        for z in zs: c.line_to(X0 + (X1 - X0) * z, f(z))
        for z in zs[::-1]: c.line_to(X0 + (X1 - X0) * z, f(z) + h)
        c.close_path(); rgb(c, col, al); c.fill()
        n = max(8, int(h / 5))
        for i in range(n):
            z = (math.sin(i * 311.7 + 1) * 15731.743 % 1 + t * .33) % 1
            if z < g: disc(c, X0 + (X1 - X0) * z, f(z) + h * (math.sin(i * 127.1) * 43758.5453 % 1 * .84 + .08), 3.4, WH, .55)
    band(yb, hf, 205, GR, .9); band(yb + hf, hb - hf, 400, GY, .42)
    u = sm(t, 1.8, 2.5); text(c, "1.26 kJ", 1165, 245, 88, GR, w="b", a=u); text(c, "in the squeezed field: 6.3 %", 1165, 296, 36, WH, a=u)
    text(c, "The rest: about 94 %", 1165, 600, 48, WH, w="s", a=u); text(c, "heat, motion and light,", 1165, 652, 36, MU, a=u); text(c, "or still in the circuit", 1165, 698, 36, MU, a=u)
    v = sm(t, st[1], st[1] + .5); z = sm(t, st[1] + .5, st[1] + 2.2)
    text(c, "Field energy", 1165, 372, 32, MU, a=v); rrect(c, 1165, 392, 36, 34, 5, CY, a=v); text(c, "at the start", 1215, 420, 30, MU, a=v)
    rrect(c, 1165, 440, 36 + (36 * 16.2 - 36) * z, 34, 5, GR, a=v); text(c, "× 16", 1165 + 36 * 16.2, 425, 44, GR, "r", "b", sm(t, st[1] + 1.9, st[1] + 2.3))
    f = sm(t, st[2] + .2, st[2] + .7); rrect(c, 78, yb - 12, 374, hb + 24, 24, None, OR, 5, f * (.6 + .4 * math.sin(t * 6))); text(c, "pays for all of it", 265, yb + hb + 70, 40, OR, "c", "s", f)

ART = None
def s7(c, t, st, d):
    global ART
    if ART is None: ART = cairo.ImageSurface.create_from_png("data/ship_art.png")
    head(c, "A ship around it", t); px, py, pw, ph = 80, 150, 1120, 745; z = sm(t, st[1] - .6, st[1] + 2.4)
    s = mix(745 / 2688, .60, z); fx, fy = mix(1960, 2330, z), mix(1344, 1840, z); s *= 1 + .012 * t / d
    P = lambda u, v: (px + pw / 2 + (u - fx) * s, py + ph / 2 + (v - fy) * s)
    c.save(); rrect(c, px, py, pw, ph, 20, (244, 246, 248), keep=True); c.clip()
    c.translate(*P(0, 0)); c.scale(s, s); c.set_source_surface(ART, 0, 0); c.get_source().set_filter(cairo.FILTER_GOOD); c.paint(); c.restore()
    INKV, INK = (106, 63, 176), (34, 40, 48); v = sm(t, st[1] + 1.2, st[1] + 1.8)
    def tag(s1, x, y, u, w, col, al):
        font(c, 34, "s"); ww = c.text_extents(s1).x_advance; q = P(u, w); line(c, [(x + ww / 2, y), q], col, 4, al); disc(c, *q, 8, col, al)
        rrect(c, x - 16, y - 40, ww + 32, 56, 10, (255, 255, 255), col, 3, al); text(c, s1, x, y, 34, col, w="s", a=al)
    tag("squeeze tube", 640, 850, 2520, 1960, INKV, v); tag("capacitor bank", 925, 850, 2800, 2060, INK, v); tag("Tesla coil", 150, 300, 1945, 1400, (150, 85, 30), v)
    f = sm(t, st[2] - .1, st[2] + .3)
    if f:
        pa = [P(2520, 1760), P(2520, 1646), P(2090, 1646)]; line(c, pa, GR, 12, f * .9, [26, 40], -t * 260)
    a = sm(t, .3, .9); x = 1270
    text(c, "The smaller tube", x, 200, 38, MU, a=a); text(c, "6.5 cm across", x, 262, 52, WH, w="s", a=a); text(c, "25 cm long", x, 326, 52, WH, w="s", a=a)
    text(c, "pickup coil inside", x, 385, 38, MU, a=v)
    text(c, "Spent on each shot", x, 510, 34, MU, a=f); text(c, "1,145 J", x, 590, 84, OR, w="b", a=f)
    g = sm(t, st[2] + .3, st[2] + 1); rrect(c, x, 612, 540 * g + 10, 26, 6, OR, a=f)
    text(c, "To the Tesla coil", x, 720, 34, MU, a=g); text(c, "78 J", x, 800, 84, GR, w="b", a=g); rrect(c, x, 822, 550 * 78 / 1145, 26, 6, GR, a=g)
    text(c, "Concept drawing. Tube drawn 4 times larger than scale.", x, 890, 24, MU, a=a)

def s8(c, t, st, d):
    head(c, "Voltage at the top of the Tesla coil", t); T = 60 * cl((t - .3) / (d - 1.3)); v = at(COIL, "top_kV", T) / 1e3
    x = 330; helix(c, x, 850, 380, 62, 17, OR, 5); A = abs(v) / 1.36
    halo(c, x, 310, 60 + 130 * A, CY if v > 0 else VI, .75 * A); rrect(c, x - 135, 262, 270, 78, 39, (170, 182, 196), WH, 3)
    rng = np.random.default_rng(int(t * 24))
    if A > .45:
        for i in range(int(9 * A)):
            q = rng.uniform(-math.pi, 0); r = 150 + 95 * A * rng.uniform(.5, 1); p = [(x + 100 * math.cos(q), 300 + 38 * math.sin(q))]
            e = (x + r * math.cos(q) * 1.1, 300 + r * math.sin(q) * .62); p += [(mix(p[0][0], e[0], k / 5) + rng.normal(0, 7), mix(p[0][1], e[1], k / 5) + rng.normal(0, 7)) for k in range(1, 6)]
            line(c, p, (225, 240, 255), 2.5, .8)
    gx, gy, gw, gh = 780, 230, 1030, 570; X = lambda q: gx + gw * q / 60; Y = lambda q: gy + gh / 2 - gh / 2 * q / 1.6
    axes(c, gx, gy, gw, gh, range(0, 61, 10), (-1, 0, 1), X, Y, "microseconds", "Million volts"); line(c, [(gx, Y(0)), (gx + gw, Y(0))], GY, 2)
    n = COIL["t_us"] <= T; line(c, [(X(a), Y(b / 1e3)) for a, b in zip(COIL["t_us"][n], COIL["top_kV"][n])] + [(X(T), Y(v))], GR, 4); disc(c, X(T), Y(v), 9, WH)
    f = sm(T, 30.3, 33)
    if f:
        q = (X(30.32), Y(-1.3616)); line(c, ell(*q, 20, 20), WH, 4, f); rrect(c, q[0] - 215, 163, 430, 66, 12, BG, a=f); text(c, "1.36 million volts", q[0], 215, 50, GR, "c", "b", f); line(c, [(q[0], 235), (q[0], q[1] - 20)], WH, 2, .5 * f, [8, 10])
        text(c, "30 µs", q[0] + 32, q[1] + 12, 34, WH, a=f)

def s9(c, t, st, d):
    head(c, "What the model says against it", t); k = 1 - sm(t, st[2] - .35, st[2] - .05); m = sm(t, st[2] - .05, st[2] + .3)
    if k > 0:
        text(c, "Energy to ring the coil to 1.36 million volts", 960, 215, 44, WH, "c", "s", k * sm(t, .2, .7))
        for i, (n, v, col, a, b) in enumerate((("Through the squeeze", 1145, OR, .5, 1.6), ("Charging the coil directly", 78, GR, st[1], st[1] + 1))):
            y = 320 + i * 240; g = sm(t, a, b); text(c, n, 160, y, 42, WH, a=k * sm(t, a, a + .4)); rrect(c, 160, y + 28, max(16, 1330 * v / 1145 * g), 96, 10, col, a=k * sm(t, a, a + .3))
            text(c, f"{num(v)} J", 160 + 1330 * v / 1145 * g + 30, y + 98, 64, col, w="b", a=k * g)
        text(c, "One fifteenth of the energy", 960, 830, 60, GR, "c", "b", k * sm(t, st[1] + 2.6, st[1] + 3.1))
    if m > 0:
        x, y = 960, 490; bob = 0
        c.new_path(); [c.line_to(*p) for p in [(x - 250, y + 90), (x - 150, y - 30)] + ell(x, y - 30, 118, 118, math.pi, TAU, 40) + [(x + 150, y - 30), (x + 250, y + 90)]]; c.close_path(); rgb(c, PAN, m); c.fill_preserve(); rgb(c, MU, m); c.set_line_width(5); c.stroke()
        line(c, [(x - 150, y - 30), (x + 150, y - 30)], MU, 4, m); g = sm(t, st[2] + .2, st[2] + 1)
        arrow(c, x, y + 110, x, y + 110 + 250 * g, OR, 26, m, 60); disc(c, x, y - 175, 4, GR, m * (.6 + .4 * math.sin(t * 9)))
        text(c, "Weight (declared)", 1290, 700, 38, MU, a=m); text(c, "98,000 N", 1290, 785, 84, OR, w="b", a=m)
        text(c, "Push from the squeeze", 1290, 300, 38, MU, a=m); text(c, "0.00000001 N", 1290, 378, 72, GR, w="b", a=m); text(c, "in the Earth's magnetic field", 1290, 425, 32, MU, a=m)
        line(c, [(1265, 350), (x + 22, y - 173)], GR, 3, m * .7)

def s10(c, t, st, d):
    head(c, "What we do not know", t); k = 1 - sm(t, st[2] - .3, st[2]); m = sm(t, st[2], st[2] + .35) * (1 - sm(t, st[3] - .3, st[3])); n = sm(t, st[3], st[3] + .35)
    if k > 0:
        c.push_group(); q = sm(t, 0, st[2]); at_ = 1.2 + .92 * q
        r = at(HYD, "R_mm", min(at_, 2.02)); rip = .16 * sm(t, st[1] - .3, st[2]) ** 1.2
        endview(c, 560, 510, 6, max(r, 11), .6, 3, 20, t, 110, ripple=rip); c.pop_group_to_source(); c.paint_with_alpha(k)
        text(c, "A simulation", 1060, 420, 78, WH, w="b", a=k * sm(t, .2, .7)); text(c, "not a built machine", 1060, 492, 52, MU, a=k * sm(t, .7, 1.2))
        e = k * sm(t, st[1], st[1] + .5); text(c, "Real plasmas ripple", 1060, 620, 52, OR, w="s", a=e); text(c, "and break up", 1060, 686, 52, OR, w="s", a=e); text(c, "Ripples: illustration, not computed", 1060, 760, 30, MU, a=e)
    if m > 0:
        text(c, "Peak field, by when the plasma breaks up", 960, 215, 44, WH, "c", "s", m)
        for i, (r, v, s_) in enumerate((("5 : 1", 6.6, "6.6 T"), ("10 : 1", 20.2, "20.2 T"), ("15 : 1", 24, "24 T"))):
            x = 460 + i * 380; g = sm(t, st[2] + .2 + .5 * i, st[2] + 1.2 + .5 * i); h = 460 * v / 24 * g; yb = 780
            rrect(c, x, yb - h, 240, h + 1, min(10, h / 2 + .1), CY, a=m * (1 if i == 1 else .6)); text(c, s_, x + 120, yb - h - 20, 60, WH, "c", "b", m * g); text(c, r, x + 120, 832, 42, WH, "c", "s", m)
        line(c, [(400, 780), (1520, 780)], GY, 3, m); text(c, "10 : 1 is the one we assumed", 960, 890, 34, MU, "c", a=m)
    if n > 0:
        text(c, "Against a published argon experiment", 960, 215, 44, WH, "c", "s", n); Y = lambda v: 760 - 150 * v
        for i, (r, v, s_, col) in enumerate((("Measured", 2.6, "2.6 ± 0.5 T", GR), ("Our model", 1.5, "1.5 T", CY))):
            x = 560 + i * 460; g = sm(t, st[3] + .2 + .6 * i, st[3] + 1.1 + .6 * i); rrect(c, x, Y(v * g), 280, 760 - Y(v * g) + 1, min(10, v * g * 70 + .1), col, a=n)
            text(c, s_, x + (310 if i == 0 else 140), Y(v) + (12 if i == 0 else -22), 56, col, "l" if i == 0 else "c", "b", n * g) if i else text(c, s_, x - 30, Y(v) + 18, 56, col, "r", "b", n * g)
            text(c, r, x + 140, 812, 42, WH, "c", "s", n)
            if i == 0:
                for v0, v1 in ((2.1, 3.1),): line(c, [(x + 140, Y(v0)), (x + 140, Y(v1))], WH, 5, n * g); [line(c, [(x + 115, Y(q)), (x + 165, Y(q))], WH, 5, n * g) for q in (v0, v1)]
        line(c, [(480, 760), (1360, 760)], GY, 3, n); text(c, "MAIZE, Chen et al. 2024", 1400, 440, 34, MU, a=n)
        text(c, "One-dimensional model. Sizes chosen for the study.", 960, 890, 34, MU, "c", a=n)

def s11(c, t, st, d):
    p = .5 - .5 * math.cos(TAU * t / 2.6); x, y, R0 = 960, 330, 250; R = R0 * (1 - .55 * p); a = sm(t, 0, .4); halo(c, x, y, 330, CY, a * (.12 + .25 * p))
    glow(c, ell(x, y, R, R * .28, math.pi, TAU), OR, 12, a)
    for j in range(9): u = (j - 4) / 4.5; line(c, [(x + u * (R + (R0 - R) * (1 - math.exp(-(z / 80) ** 2))), y + z) for z in np.linspace(-150, 150, 50)], CY, 4, a * .9)
    glow(c, ell(x, y, R, R * .28, 0, math.pi), OR, 14, a)
    text(c, "Kronspice", x, 660, 140, WH, "c", "b", a); text(c, "github.com/fdamador/kronspice", x, 740, 50, CY, "c", "s", sm(t, .3, .8)); text(c, "What should we simulate next?", x, 840, 46, MU, "c", a=sm(t, .5, 1))

FN = [s1, s2, s3, s4, s5, s6, s7, s8, s9, s10, s11]
def frame(i, t):
    surf = cairo.ImageSurface(cairo.FORMAT_RGB24, W, H); c = cairo.Context(surf); rgb(c, BG); c.paint()
    fo = cairo.FontOptions(); fo.set_antialias(cairo.ANTIALIAS_GRAY); fo.set_hint_metrics(cairo.HINT_METRICS_OFF); fo.set_hint_style(cairo.HINT_STYLE_NONE); c.set_font_options(fo)
    d = DUR[i]; st = [s + LEAD for s in TIM[i]["starts"]]; FN[i](c, t, st, d); caption(c, i, t)
    e = .8 if i == len(FN) - 1 else .18
    f = max(1 - sm(t, 0, .18), sm(t, d - e, d - .01)); 
    if f > 0: rgb(c, BG, f); c.paint()
    surf.flush(); return surf
def ff():
    import imageio_ffmpeg; return imageio_ffmpeg.get_ffmpeg_exe()
def part(a):
    i, f0, f1, k = a; p = subprocess.Popen([ff(), "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "bgr0", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-", "-vf", "scale=out_color_matrix=bt709:out_range=tv", "-c:v", "libx264", "-preset", "medium", "-crf", "16", "-threads", "2",
        "-pix_fmt", "yuv420p", "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709", "-g", "60", f"parts/{i + 1:02d}_{k:02d}.mp4"], stdin=subprocess.PIPE)
    for n in range(f0, f1): p.stdin.write(frame(i, (n - F0[i]) / FPS).get_data())
    p.stdin.close(); assert p.wait() == 0; return i, k, f1 - f0
def sound():
    import soundfile as sf
    mixb = None
    for i, (n, _) in enumerate(SCENES):
        a, sr = sf.read(f"audio/{i + 1:02d}_{n}.wav")
        if mixb is None: mixb = np.zeros(int(F0[-1] / FPS * sr))
        k = int((F0[i] / FPS + LEAD) * sr); mixb[k:k + len(a)] += a
    sf.write("audio/mix.wav", mixb, sr, subtype="FLOAT"); pre = "acompressor=threshold=-20dB:ratio=3:attack=5:release=80,"; tgt = "loudnorm=I=-14:TP=-1.5:LRA=11"
    r = subprocess.run([ff(), "-hide_banner", "-i", "audio/mix.wav", "-af", pre + tgt + ":print_format=json", "-f", "null", "-"], capture_output=True, text=True).stderr
    m = json.loads(r[r.rindex("{"):r.rindex("}") + 1]); print("loudness in", m["input_i"], "peak", m["input_tp"])
    subprocess.run([ff(), "-y", "-loglevel", "error", "-i", "audio/mix.wav", "-af", f"{pre}{tgt}:measured_I={m['input_i']}:measured_TP={m['input_tp']}:measured_LRA={m['input_lra']}:measured_thresh={m['input_thresh']}:offset={m['target_offset']}", "-ar", "48000", "audio/final.wav"], check=True)
def join():
    ps = sorted(os.listdir("parts")); open("parts.txt", "w").write("".join(f"file 'parts/{p}'\n" for p in ps if p.endswith(".mp4")))
    run = lambda *a: subprocess.run([ff(), "-y", "-loglevel", "error", *a], check=True)
    run("-f", "concat", "-safe", "0", "-i", "parts.txt", "-c", "copy", "-movflags", "+faststart", "flux_squeeze_no_voice.mp4")
    run("-i", "flux_squeeze_no_voice.mp4", "-i", "audio/final.wav", "-map", "0:v", "-map", "1:a", "-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-movflags", "+faststart", "flux_squeeze.mp4")
    run("-i", "audio/final.wav", "-c:a", "libmp3lame", "-b:a", "192k", "narration_ai_voice.mp3")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "still":
        os.makedirs("stills", exist_ok=True)
        for q in a[1:]:
            i, s = q.split(":"); frame(int(i) - 1, min(float(s), DUR[int(i) - 1] - .25)).write_to_png(f"stills/s{int(i):02d}_{float(s):05.2f}.png")
        sys.exit()
    os.makedirs("parts", exist_ok=True); want = [int(x) - 1 for x in a[1:]] if a else range(len(FN)); jobs = []
    for i in want:
        n = max(1, round((F0[i + 1] - F0[i]) / 140)); e = [round(mix(F0[i], F0[i + 1], k / n)) for k in range(n + 1)]; jobs += [(i, e[k], e[k + 1], k) for k in range(n)]
    with ProcessPoolExecutor(8) as ex: print("frames", sum(r[2] for r in ex.map(part, jobs)), "of", F0[-1])
    sound(); join()
