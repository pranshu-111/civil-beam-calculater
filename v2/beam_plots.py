"""
Simply Supported Beam SFD & BMD Plotter — v2 (Semester 2 · MOS + AI Fundamentals)

Supports combined loading:
  - Point load P (kN) at distance a (m) from left support A
  - Full-span uniformly distributed load w (kN/m)

Usage:
  python beam_plots.py
  python beam_plots.py --L 6 --b 230 --d 450 --P 30 --a 2 --w 10 --save sfd_bmd.png
"""

from __future__ import annotations

import argparse
import numpy as np
import matplotlib.pyplot as plt


def solve_beam(L: float, b_mm: float, d_mm: float, P: float, a: float, w: float):
    if L <= 0 or b_mm <= 0 or d_mm <= 0:
        raise ValueError("L, b, and d must all be positive.")
    if P < 0 or w < 0:
        raise ValueError("Loads P and w cannot be negative.")
    if not (0 <= a <= L):
        raise ValueError("Point load position 'a' must be between 0 and L.")

    total_load = P + w * L
    ra = P * (L - a) / L + 0.5 * w * L
    rb = total_load - ra

    # Dense grid that captures the exact jump at x = a cleanly
    left = np.linspace(0.0, a, 300, endpoint=False) if a > 0 else np.array([])
    right = np.linspace(a, L, 301) if a < L else np.array([L])
    x = np.concatenate([left, np.array([a]) if P > 0 and 0 < a < L else np.array([]), right])

    V = ra - w * x
    M = ra * x - 0.5 * w * x**2

    # Apply point load strictly after x = a (and at the duplicated right-limit index)
    jump_mask = x > a
    if P > 0 and 0 < a < L:
        a_indices = np.where(np.isclose(x, a))[0]
        if len(a_indices) >= 2:
            jump_mask[a_indices[1]:] = True
    elif P > 0 and a == 0:
        jump_mask[:] = True

    V = np.where(jump_mask, V - P, V)
    M = np.where(x > a, M - P * (x - a), M)

    idx_m = int(np.argmax(np.abs(M)))
    m_max = float(M[idx_m])
    x_m_max = float(x[idx_m])
    v_max = float(ra if abs(ra) >= abs(rb) else -rb)

    Z = (b_mm * d_mm**2) / 6.0  # mm^3
    sigma_max = (abs(m_max) * 1e6) / Z  # MPa

    return {
        "x": x,
        "V": V,
        "M": M,
        "ra": ra,
        "rb": rb,
        "total_load": total_load,
        "v_max": v_max,
        "m_max": m_max,
        "x_m_max": x_m_max,
        "Z": Z,
        "sigma_max": sigma_max,
    }


def plot_diagrams(L: float, P: float, a: float, w: float, res: dict, save_path: str | None):
    x, V, M = res["x"], res["V"], res["M"]

    fig, (ax_v, ax_m) = plt.subplots(2, 1, figsize=(10, 6.8), sharex=True)
    fig.patch.set_facecolor("#091329")

    for ax in (ax_v, ax_m):
        ax.set_facecolor("#0d1c3d")
        ax.grid(color="#7dd3fc", alpha=0.14, linestyle="--", linewidth=0.7)
        ax.axhline(0, color="#f4f0e6", linewidth=1.0, alpha=0.8)
        for spine in ax.spines.values():
            spine.set_color("#e8c468")
            spine.set_alpha(0.35)
        ax.tick_params(colors="#f4f0e6", labelsize=9)

    # Shear Force Diagram (SFD)
    ax_v.plot(x, V, color="#7dd3fc", linewidth=2.2, label="Shear Force V(x)")
    ax_v.fill_between(x, 0, V, where=(V >= 0), color="#7dd3fc", alpha=0.22, interpolate=True)
    ax_v.fill_between(x, 0, V, where=(V < 0), color="#f87171", alpha=0.22, interpolate=True)
    ax_v.set_ylabel("Shear Force V (kN)", color="#f4f0e6", fontsize=10)
    ax_v.set_title(
        f"SFD & BMD — Simply Supported Beam  |  L = {L:g} m, P = {P:g} kN @ {a:g} m, w = {w:g} kN/m",
        color="#f6df9b",
        fontsize=12,
        pad=12,
    )
    ax_v.annotate(
        f"R_A = {res['ra']:.2f} kN",
        xy=(0, res["ra"]),
        xytext=(0.15 * L, res["ra"] * 0.85 if res["ra"] != 0 else 1),
        color="#f6df9b",
        fontsize=9,
    )
    ax_v.annotate(
        f"R_B = {res['rb']:.2f} kN",
        xy=(L, -res["rb"]),
        xytext=(0.76 * L, -res["rb"] * 0.85 if res["rb"] != 0 else -1),
        color="#f6df9b",
        fontsize=9,
    )

    # Bending Moment Diagram (BMD)
    ax_m.plot(x, M, color="#e8c468", linewidth=2.4, label="Bending Moment M(x)")
    ax_m.fill_between(x, 0, M, color="#e8c468", alpha=0.24)
    ax_m.scatter([res["x_m_max"]], [res["m_max"]], color="#fff6d6", zorder=5, s=48)
    ax_m.annotate(
        f"M_max = {res['m_max']:.2f} kN·m @ x = {res['x_m_max']:.2f} m\n"
        f"σ_max = {res['sigma_max']:.2f} MPa",
        xy=(res["x_m_max"], res["m_max"]),
        xytext=(
            min(0.62 * L, max(0.05 * L, res["x_m_max"] + 0.05 * L)),
            res["m_max"] * 0.62 if res["m_max"] != 0 else 1,
        ),
        color="#fff6d6",
        fontsize=9,
        arrowprops={"arrowstyle": "->", "color": "#f6df9b", "lw": 1.0},
    )
    ax_m.set_xlabel("Position along span x (m)", color="#f4f0e6", fontsize=10)
    ax_m.set_ylabel("Bending Moment M (kN·m)", color="#f4f0e6", fontsize=10)

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=180, facecolor=fig.get_facecolor())
        print(f"Saved SFD & BMD figure to: {save_path}")
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description="Simply Supported Beam SFD & BMD Plotter")
    parser.add_argument("--L", type=float, default=6.0, help="Span length L (m)")
    parser.add_argument("--b", type=float, default=230.0, help="Section width b (mm)")
    parser.add_argument("--d", type=float, default=450.0, help="Section depth d (mm)")
    parser.add_argument("--P", type=float, default=30.0, help="Point load P (kN)")
    parser.add_argument("--a", type=float, default=2.0, help="Point load position a from support A (m)")
    parser.add_argument("--w", type=float, default=10.0, help="Full-span UDL w (kN/m)")
    parser.add_argument("--save", type=str, default=None, help="Optional PNG path (e.g. sfd_bmd.png)")
    args = parser.parse_args()

    res = solve_beam(args.L, args.b, args.d, args.P, args.a, args.w)
    print(f"R_A = {res['ra']:.2f} kN | R_B = {res['rb']:.2f} kN")
    print(f"|V_max| = {abs(res['v_max']):.2f} kN | M_max = {res['m_max']:.2f} kN·m @ x = {res['x_m_max']:.2f} m")
    print(f"Z = {res['Z']:,.2f} mm^3 | σ_max = {res['sigma_max']:.2f} MPa")

    plot_diagrams(args.L, args.P, args.a, args.w, res, args.save)


if __name__ == "__main__":
    main()
