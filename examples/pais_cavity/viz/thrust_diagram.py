# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""The external E field for a 1 g push up, down, left and right, as an SVG.

    go run ./examples/pais_cavity -thrust > examples/pais_cavity/viz/thrust.json
    python examples/pais_cavity/viz/thrust_diagram.py

Every arrow direction and number is read from thrust.json (thrust.go), where
each one is checked by putting the field back into em.LorentzTensor.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
T = json.load(open(os.path.join(HERE, "thrust.json")))
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
INK, MUTE, EC, FC, HULL = "#1c2430", "#5b6675", "#1f6fd1", "#d1481f", "#c9d0d9"
W, PW, PH, X0, GAP = 1480, 330, 300, 50, 20
o = []


def sci(x, n=1):
    e = math.floor(math.log10(abs(x)))
    return f"{x / 10**e:.{n}f}×10{str(e).translate(SUP)}"


def text(x, y, s, size=17, fill=INK, anchor="start", weight=400):
    o.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}">{s}</text>')


def line(x1, y1, x2, y2, col, w, head):
    o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{col}" stroke-width="{w}" marker-end="url(#{head})"/>')


def unit(v):
    n = math.hypot(v[0], v[1])
    return v[0] / n, -v[1] / n  # screen y points down


def panel(px, py, push, field, both):
    cx, cy = px + PW / 2, py + PH / 2
    o.append(f'<rect x="{px}" y="{py}" width="{PW}" height="{PH}" rx="8" fill="#f7f9fb" stroke="#dde3ea"/>')
    ex, ey = unit(field)
    # External field lines cross the whole panel: their source is elsewhere.
    for k in (-125, -80, 80, 125):
        sx, sy = cx - ey * k, cy + ex * k
        h = 128
        line(sx - ex * h, sy - ey * h, sx + ex * h, sy + ey * h, EC, 2.5, "e")
    # The disc seen edge-on, from the front.
    o.append(f'<ellipse cx="{cx}" cy="{cy}" rx="62" ry="17" fill="{HULL}" stroke="{INK}" stroke-width="2"/>')
    o.append(f'<path d="M{cx-26} {cy-15} Q{cx} {cy-42} {cx+26} {cy-15}" fill="#e6eaef" stroke="{INK}" stroke-width="2"/>')
    fx, fy = unit(push["force_N"])
    r = 64 if fx else (32 if fy < 0 else 19)
    line(cx + fx * r, cy + fy * r, cx + fx * (r + 38), cy + fy * (r + 38), FC, 8, "f")
    if both:
        o.append(f'<circle cx="{cx-24}" cy="{cy}" r="9" fill="#fff" stroke="{INK}" stroke-width="2"/><circle cx="{cx-24}" cy="{cy}" r="3" fill="{INK}"/>')
        text(cx - 10, cy + 6, "v", 16, INK, "start", 600)
        text(cx + 24, cy + 6, "+q<tspan font-size='11' dy='3'>m</tspan>", 16, INK, "middle", 700)
    else:
        text(cx, cy + 6, "+q", 17, INK, "middle", 700)


names = {(0, -1): "up", (0, 1): "down", (-1, 0): "left", (1, 0): "right"}


def way(v):
    x, y = unit(v)
    return names[(round(x), round(y))]


text(X0, 48, "External electric field needed to push the ship at 1 g", 28, weight=700)
text(X0, 80, f"Seen from the front. Ship: {T['Mass']/1e3:.0f} t, {T['Radius']:.0f} m radius disc; 1 g = {T['Force']/1e3:.0f} kN. "
     "The field lines come from a source outside the ship; the ship's own field gives no net push.", 17, MUTE)
line(X0, 111, X0 + 50, 111, EC, 3, "e")
text(X0 + 68, 117, "external E")
line(X0 + 180, 111, X0 + 216, 111, FC, 8, "f")
text(X0 + 250, 117, "push (force on the ship)")
o.append(f'<circle cx="{X0+482}" cy="111" r="9" fill="#fff" stroke="{INK}" stroke-width="2"/><circle cx="{X0+482}" cy="111" r="3" fill="{INK}"/>')
text(X0 + 500, 117, "ship moving toward you")

y = 172
text(X0, y, "1. Force on the electric charge, F = qE", 21, weight=700)
text(X0, y + 27, f"Hull at +{T['Volts']/1e6:.0f} MV, q = {T['Q']*1e6:.0f} µC. E points the way you want to go. "
     f"Needs {sci(T['Force']/T['Q'])} V/m, at any speed.", 17, MUTE)
y2 = y + 45 + PH + 82
text(X0, y2, "2. Force on the moving magnetic charge, F = −ε q<tspan font-size='14' dy='4'>m</tspan>"
     "<tspan dy='-4'> v</tspan><tspan font-size='14' dy='4'>m</tspan><tspan dy='-4'>×E   (hypothetical)</tspan>", 21, weight=700)
e2 = math.hypot(*T["Pushes"][0]["E_for_vxE_V_per_m"][:2])
text(X0, y2 + 27, f"One pole of a 20 T magnet counted alone, {T['QmWb']:.2f} Wb, at {T['Speed']/1e3:.0f} km/s. E points sideways to the push. "
     f"Needs {sci(e2)} V/m. It can only steer: no push forward or back.", 17, MUTE)
for k, p in enumerate(T["Pushes"]):
    px = X0 + k * (PW + GAP)
    panel(px, y + 45, p, p["E_for_qE_V_per_m"], False)
    text(px + PW / 2, y + 45 + PH + 27, f"Push {p['name']}: E {way(p['E_for_qE_V_per_m'])}", 18, anchor="middle", weight=600)
    panel(px, y2 + 45, p, p["E_for_vxE_V_per_m"], True)
    text(px + PW / 2, y2 + 45 + PH + 27, f"Push {p['name']}: E {way(p['E_for_vxE_V_per_m'])}", 18, anchor="middle", weight=600)
H = y2 + 45 + PH + 95
text(X0, H - 28, "A negative q or q<tspan font-size='11' dy='3'>m</tspan><tspan dy='-3'> reverses the E arrow. "
     "No magnetic charge has been observed; a real magnet has two opposite poles, so its net q</tspan>"
     "<tspan font-size='11' dy='3'>m</tspan><tspan dy='-3'> is zero.</tspan>", 16, MUTE)
head = "".join(f'<marker id="{i}" viewBox="0 0 10 10" refX="{r}" refY="5" markerWidth="{m}" markerHeight="{m}" orient="auto">'
               f'<path d="M0 0L10 5L0 10z" fill="{c}"/></marker>' for i, c, m, r in (("e", EC, 6, 8), ("f", FC, 2.8, 2)))
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
       f'font-family="Inter, Segoe UI, Helvetica, Arial, sans-serif"><defs>{head}</defs>'
       f'<rect width="{W}" height="{H}" fill="#fff"/>{"".join(o)}</svg>')
open(os.path.join(HERE, "thrust_diagram.svg"), "w", encoding="utf-8").write(svg)
