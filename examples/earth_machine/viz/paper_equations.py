# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Typeset the paper's display equations as numbered PNG images.

The article is a Claude Doc whose PDF export prints LaTeX blocks as code, so
the display equations are placed as images: one per equation, all on the same
canvas width (the text column at 300 dpi) so every equation prints at the same
size, with its number at the right margin.

Needs ziamath (pure Python, MIT; STIX Two Math font) and pymupdf, neither a
repo dependency:  pip install --target <dir> ziamath ; PYTHONPATH=<dir>.

    python paper_equations.py OUTDIR
"""
import io
import sys

import pymupdf
import ziamath as zm
from PIL import Image

zm.config.svg2 = False  # SVG 1.1 <use xlink:href>, which mupdf renders

DPI = 300
COLUMN_IN = 6.5           # text column width, inches
SIZE = 12.5               # font size handed to ziamath
# A minus right after "=" is written {-}: ziamath would space it as binary.
PAD_Y = 18                # px above and below at 300 dpi

# (number, LaTeX). Numbers follow reading order in the article.
EQS = [
    (1, r"\begin{aligned} & L\frac{dI_1}{dt} = {-}RI_1 + M\omega_1 I_2, &\qquad"
        r" & C\frac{d\omega_1}{dt} = G - MI_1I_2\vphantom{\Bigg|},\\"
        r" & L\frac{dI_2}{dt} = {-}RI_2 + M\omega_2 I_1, &\qquad"
        r" & C\frac{d\omega_2}{dt} = G - MI_1I_2 \end{aligned}"),
    (2, r"\frac{dx}{dt} = {-}\mu x + yz,\qquad \frac{dy}{dt} = {-}\mu y + (z-A)\,x,"
        r"\qquad \frac{dz}{dt} = 1 - xy"),
    (3, r"e_a = R_{ab}\, i^b + L_{ab}\,\frac{di^b}{dt} + \sum_s \omega_s\, G^s_{ab}\, i^b,"
        r"\qquad T_s = J_s\,\frac{d\omega_s}{dt} - i^a G^s_{ab}\, i^b"),
    (4, r"i = C\,i',\qquad C^{\mathsf{T}} = \begin{bmatrix} 1 & 0 & 0 & -1 & 1 & 0\\"
        r" 0 & -1 & 1 & 0 & 0 & 1 \end{bmatrix}"),
    (5, r"L' = \begin{bmatrix} L & 0\\ 0 & L \end{bmatrix},\quad"
        r" R' = \begin{bmatrix} R & 0\\ 0 & R \end{bmatrix},\quad"
        r" G'^{1} = \begin{bmatrix} 0 & -M\\ 0 & 0 \end{bmatrix},\quad"
        r" G'^{2} = \begin{bmatrix} 0 & 0\\ -M & 0 \end{bmatrix}"),
    (6, r"\begin{aligned} & e_\alpha = R_{\alpha\beta}\,\dot x^\beta + g_{\alpha\beta}\,\ddot x^\beta"
        r" + \Gamma_{\beta\gamma,\alpha}\,\dot x^\beta \dot x^\gamma,\\"
        r" & g = \mathrm{diag}(L', C, C),\qquad \Gamma_{sb,a} = G'^{s}_{ab},\qquad"
        r" \Gamma_{ab,s} = {-}G'^{s}_{ab} \end{aligned}"),
    (7, r"\frac{d}{dt}\left(\frac{1}{2}\,\dot x^{\mathsf{T}} g\,\dot x\right)"
        r" = e\cdot\dot x - \dot x^{\mathsf{T}} R\,\dot x"),
    (8, r"\frac{R_{\mathrm{mp}}}{R_E} = \Big(\frac{2B_0^{2}}{\mu_0\, k\, \rho\, v^{2}}\Big)^{1/6},"
        r"\qquad \sin^{2}\theta_c = \frac{R_E}{R_{\mathrm{mp}}}"),
    (9, r"\Phi = \big(10^{-4}\, v^{2} + 11.7\, B \sin^{3}\tfrac{\theta}{2}\big)\ \mathrm{kV},"
        r"\qquad u = \frac{2\Phi}{3\pi}"),
    (10, r"P_J = \frac{\pi}{2}\,\Sigma_P\,\Phi^{2},\qquad"
         r" R_P = \frac{(2u)^{2}}{P_J} = \frac{32}{9\pi^{3}\,\Sigma_P}"),
    (11, r"L' = \frac{\mu_0 h}{2\pi a\sin\theta},\qquad C' = \frac{2\pi\varepsilon_0 a\sin\theta}{h},"
        r"\qquad f_n = \frac{c}{2\pi a}\sqrt{n(n+1)}"),
    (12, r"L\,\dot I_k = {-}RI_k + M\omega_k B_k,\qquad C\,\dot\omega_k = G_k - MI_kB_k,"
        r"\qquad B_k = \sum_j F_{kj}\, I_j"),
    (13, r"\begin{aligned} & \lambda^2 - a\lambda + b = 0,\qquad a = \frac{R(\varphi_m - 1)}{L},\qquad"
         r" b = \frac{M^{2} I^{*2}(1+\varphi_m)}{LC},\\"
         r" & \varphi_m = \begin{cases} e^{-2\pi i m/N} & \text{ring}\\"
         r" {-}\dfrac{1}{N-1} & \text{all-to-all} \end{cases} \end{aligned}"),
    (14, r"\begin{aligned} & L\frac{dI_1}{dt} = {-}RI_1 + M\omega_1 (I_2 + \mathrm{Mag}_1),\qquad"
         r" C\frac{d\omega_1}{dt} = G_1 - MI_1 (I_2 + \mathrm{Mag}_1)\vphantom{\Bigg|},\\"
         r" & L\frac{dI_2}{dt} = {-}RI_2 + M\omega_2 (I_1 + \mathrm{Mag}_2),\qquad"
         r" C\frac{d\omega_2}{dt} = G_2 - MI_2 (I_1 + \mathrm{Mag}_2) \end{aligned}"),
]


def render(tex):
    svg = zm.Latex(tex, size=SIZE).svg()
    page = pymupdf.open(stream=svg.encode(), filetype="svg")[0]
    pix = page.get_pixmap(dpi=DPI, alpha=False)
    return Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")


def main(out):
    width = int(COLUMN_IN * DPI)
    for n, tex in EQS:
        eq, num = render(tex), render(r"(%d)" % n)
        h = max(eq.height, num.height) + 2 * PAD_Y
        if eq.width + 2 * num.width > width:
            raise SystemExit("equation %d too wide: %d px" % (n, eq.width))
        canvas = Image.new("RGB", (width, h), "white")
        canvas.paste(eq, ((width - eq.width) // 2, (h - eq.height) // 2))
        canvas.paste(num, (width - num.width, (h - num.height) // 2))
        canvas.save("%s/eq%02d.png" % (out, n), dpi=(DPI, DPI))
        print("eq%02d %dx%d" % (n, width, h))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
