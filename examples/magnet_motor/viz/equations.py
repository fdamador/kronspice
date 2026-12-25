# SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
# Copyright (C) 2026 Franklin Amador
"""Typeset Kron's equations of the magnet motor (doc/magnet-motor-kron.md)
with matplotlib mathtext: python3 examples/magnet_motor/viz/equations.py"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["mathtext.fontset"] = "cm"
matplotlib.rcParams["font.family"] = "serif"

H = "h"   # heading
E = "e"   # equation
T = "t"   # text
blocks = [
 (H, "1. Metric of the drive motor (Hoffmann 1949, eq. 42, with an auxiliary winding)"),
 (E, r"$L_{11}=L_s,\quad L_{22}=a^2L_s,\quad L_{33}=L_{44}=L_r$"),
 (E, r"$L_{13}=M\cos\theta,\quad L_{14}=-M\sin\theta,\quad L_{23}=aM\sin\theta,\quad L_{24}=aM\cos\theta$"),
 (H, "2. Generator A: 12 magnets, 12 steel teeth, coils k = 6 … 17"),
 (E, r"$L_{5k}=\dfrac{\Psi_A(g_A)}{I_m}\cos 6\theta,\qquad L_{kk}=L_{c0}+L_{c12}\cos 12\theta$"),
 (E, r"$L_{55}=L_{m0}+\dfrac{2W_{\mathrm{cog}}}{I_m^2}\cos 12\theta,\qquad \Psi_A=N_c B_g A_t,\quad B_g=\dfrac{B_r\,t_m}{t_m+\mu_r\,g_A}$"),
 (H, "3. Stage B: two facing magnet rings, like poles together at θ = φB"),
 (E, r"$L_{18,19}=-\dfrac{W_B(g_B)}{I_m^2}\cos 6(\theta-\varphi_B)$"),
 (E, r"$W_B(g)=2\pi R_B L_B\,\dfrac{\mu_0 M_1^2}{2k}\left(1-e^{-k t_B}\right)^2 e^{-k g},\qquad k=\dfrac{6}{R_B},\quad M_1=\dfrac{4}{\pi}\dfrac{B_r}{\mu_0}$"),
 (E, r"$\mathrm{cam:}\quad g(\theta)=g_B+\Delta g\,\cos 6(\theta-\psi),\qquad U_B(\theta)=W_B\!\left(g(\theta)\right)\cos 6(\theta-\varphi_B),\qquad L_{18,19}=-\dfrac{U_B(\theta)}{I_m^2}$"),
 (H, "4. Equations of motion (Kron 1951, Epilogue eqs. 2–4)"),
 (E, r"$\mathbf{v}=\mathbf{R}\,\mathbf{i}+\dfrac{d}{dt}\left[\mathbf{L}(\theta)\,\mathbf{i}\right]$"),
 (E, r"$J\,\dfrac{d\omega}{dt}=T_e-b\,\omega,\qquad \dfrac{d\theta}{dt}=\omega,\qquad T_e=\dfrac{1}{2}\,\mathbf{i}^{\mathsf{T}}\,\dfrac{\partial\mathbf{L}}{\partial\theta}\,\mathbf{i}$"),
 (H, "5. Torque of each stage"),
 (E, r"$T_{\mathrm{motor}}=-M\,i_1\,(i_3\sin\theta+i_4\cos\theta)+aM\,i_2\,(i_3\cos\theta-i_4\sin\theta)$"),
 (E, r"$T_A=-6\,\dfrac{\Psi_A}{I_m}\,i_5\sin 6\theta\,\sum_{k}i_k\;-\;6L_{c12}\sin 12\theta\,\sum_{k}i_k^2\;-\;12\,W_{\mathrm{cog}}\sin 12\theta$"),
 (E, r"$T_B=-\dfrac{\partial U_B}{\partial\theta}=6\,W_B(g_B)\,\sin 6(\theta-\varphi_B)\quad\mathrm{(no\ cam)}$"),
 (H, "6. Meters"),
 (E, r"$P_{\mathrm{in}}=\langle v_s\,i_s\rangle,\quad S=V_{\mathrm{rms}}I_{\mathrm{rms}},\quad \mathrm{PF}=\dfrac{P_{\mathrm{in}}}{S},\quad P_{\mathrm{out}}=\langle v_L\,i_L\rangle$"),
 (H, "7. Energy books and the standard prediction for stage B"),
 (E, r"$P_{\mathrm{in}}+P_{\mathrm{magnets}}=P_{R,\mathrm{motor}}+P_{R,\mathrm{coils}}+P_{\mathrm{load}}+b\,\omega^2+\dfrac{d}{dt}\left(\dfrac{1}{2}\mathbf{i}^{\mathsf{T}}\mathbf{L}\,\mathbf{i}+\dfrac{1}{2}J\omega^2\right)$"),
 (E, r"$\int_{\theta_0}^{\theta_0+2\pi}T_B\,d\theta=-\int_{\theta_0}^{\theta_0+2\pi}\dfrac{\partial U_B}{\partial\theta}\,d\theta=U_B(\theta_0)-U_B(\theta_0+2\pi)=0\quad\mathrm{for\ every}\ g_B,\ \varphi_B,\ \mathrm{size}$"),
]

def main(out):
    hgt = {H: 0.55, E: 0.75, T: 0.45}
    total = sum(hgt[k] for k, _ in blocks) + 1.7
    fig = plt.figure(figsize=(11, total))
    y = total - 0.6
    fig.text(0.04, y / total, "Magnet motor experiment: Kron's equations", fontsize=19, weight="bold", va="center")
    y -= 0.7
    for k, s in blocks:
        h = hgt[k]
        if k == H:
            fig.text(0.04, (y - h / 2) / total, s, fontsize=13, weight="bold", color="#2b5c9e", va="center")
        else:
            fig.text(0.07, (y - h / 2) / total, s, fontsize=16, va="center")
        y -= h
    fig.savefig(out, dpi=170, facecolor="white")
    print("wrote", out)

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "equations.png"))
