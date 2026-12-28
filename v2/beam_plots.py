"""
Beam Stress, SFD, BMD & Deflection Plotter — v2 (Semester 2 · MOS + AI Fundamentals)

Supports:
  - Simply Supported Beam (`--type ss`)
  - Cantilever Beam fixed at x = 0 (`--type cantilever`)
  - Point load P (kN) at distance a (m) from left end A
  - Full-span uniformly distributed load w (kN/m)
  - Optional flexural rigidity EI (kN·m²) for elastic deflection δ(x)
  - Optional CSV export (`--csv stations.csv`)

Usage examples:
  python v2/beam_plots.py --type ss --L 6 --b 230 --d 450 --P 30 --a 2 --w 10 --EI 25000 --save sfd_bmd.png
  python v2/beam_plots.py --type cantilever --L 4 --b 250 --d 450 --P 20 --a 3 --w 8 --EI 25000 --csv cant.csv
"""

from __future__ import annotations

import argparse
import csv
import numpy as np


def solve_beam(
    L: float,
    b_mm: float,
    d_mm: float,
    P: float,
    a: float,
    w: float,
    beam_type: str = "ss",
    EI: float = 0.0,
    m0: float = 0.0,
) -> dict:
    if beam_type not in ("ss", "cantilever"):
        raise ValueError("beam_type must be 'ss' or 'cantilever'.")
    if L <= 0 or b_mm <= 0 or d_mm <= 0:
        raise ValueError("L, b, and d must all be positive.")
    if P < 0 or w < 0:
        raise ValueError("Loads P and w cannot be negative.")
    if EI < 0:
        raise ValueError("EI cannot be negative.")
    if not (0 <= a <= L):
        raise ValueError("Point load position 'a' must be between 0 and L.")

    total_load = P + w * L
    if beam_type == "ss":
        ra = P * (L - a) / L + 0.5 * w * L - m0
        rb = total_load - ra
        ma = 0.0
    else:
        ra = total_load
        rb = 0.0
        ma = -(P * a + 0.5 * w * L**2 + m0 * L)

    # Dense grid capturing exact shear jump at x = a
    left = np.linspace(0.0, a, 300, endpoint=False) if a > 0 else np.array([])
    right = np.linspace(a, L, 301) if a < L else np.array([L])
    x = np.concatenate([left, np.array([a]) if P > 0 and 0 < a < L else np.array([]), right])

    V = ra - w * x
    # Equilibrium: dM/dx = V(x) + m0
    M = ma + (ra + m0) * x - 0.5 * w * x**2

    jump_mask = x > a
    if P > 0 and 0 < a < L:
        a_indices = np.where(np.isclose(x, a))[0]
        if len(a_indices) >= 2:
            jump_mask[a_indices[1]:] = True
    elif P > 0 and a == 0:
        jump_mask[:] = True

    V = np.where(jump_mask, V - P, V)
    M = np.where(x > a, M - P * (x - a), M)

    # Optional elastic deflection (downward positive, converted m -> mm)
    delta_mm = np.zeros_like(x)
    d_max_mm = 0.0
    x_d_max = 0.0
    if EI > 0:
        if beam_type == "ss":
            d_w = (w * x / (24.0 * EI)) * (L**3 - 2.0 * L * x**2 + x**3)
            d_p = np.zeros_like(x)
            if P > 0 and 0 < a < L:
                b_dist = L - a
                m_left = x <= a
                rx = L - x
                d_p = np.where(
                    m_left,
                    (P * b_dist * x / (6.0 * L * EI)) * (L**2 - b_dist**2 - x**2),
                    (P * a * rx / (6.0 * L * EI)) * (L**2 - a**2 - rx**2),
                )
            d_m = np.zeros_like(x)
        else:
            d_w = (w * x**2 / (24.0 * EI)) * (6.0 * L**2 - 4.0 * L * x + x**2)
            d_p = np.zeros_like(x)
            if P > 0 and a > 0:
                m_left = x <= a
                d_p = np.where(
                    m_left,
                    (P * x**2 / (6.0 * EI)) * (3.0 * a - x),
                    (P * a**2 / (6.0 * EI)) * (3.0 * x - a),
                )
            d_m = (m0 * x**2 / (6.0 * EI)) * (3.0 * L - x)
        delta_mm = (d_w + d_p + d_m) * 1000.0
        idx_d = int(np.argmax(np.abs(delta_mm)))
        d_max_mm = float(delta_mm[idx_d])
        x_d_max = float(x[idx_d])

    idx_m = int(np.argmax(np.abs(M)))
    m_max = float(M[idx_m])
    x_m_max = float(x[idx_m])
    v_max = float(ra if beam_type == "cantilever" or abs(ra) >= abs(rb) else -rb)

    Z = (b_mm * d_mm**2) / 6.0  # mm^3
    sigma_max = (abs(m_max) * 1e6) / Z  # MPa

    return {
        "beam_type": beam_type,
        "x": x,
        "V": V,
        "M": M,
        "delta_mm": delta_mm,
        "ra": ra,
        "rb": rb,
        "ma": ma,
        "total_load": total_load,
        "v_max": v_max,
        "m_max": m_max,
        "x_m_max": x_m_max,
        "d_max_mm": d_max_mm,
        "x_d_max": x_d_max,
        "Z": Z,
        "sigma_max": sigma_max,
    }


def export_csv(path: str, res: dict, steps: int = 20) -> None:
    x, V, M, d = res["x"], res["V"], res["M"], res["delta_mm"]
    indices = np.linspace(0, len(x) - 1, steps + 1, dtype=int)
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["x_m", "V_kN", "M_kNm", "deflection_mm"])
        for i in indices:
            writer.writerow([f"{x[i]:.4f}", f"{V[i]:.4f}", f"{M[i]:.4f}", f"{d[i]:.5f}"])
    print(f"Exported CSV station table to: {path}")


def plot_diagrams(L: float, P: float, a: float, w: float, EI: float, res: dict, save_path: str | None):
    import matplotlib.pyplot as plt

    x, V, M, d = res["x"], res["V"], res["M"], res["delta_mm"]
    label_type = "Simply Supported" if res["beam_type"] == "ss" else "Cantilever"
    nrows = 3 if EI > 0 else 2
    fig, axes = plt.subplots(nrows, 1, figsize=(10, 8.6 if nrows == 3 else 6.8), sharex=True)
    if nrows == 2:
        ax_v, ax_m = axes
        ax_d = None
    else:
        ax_v, ax_m, ax_d = axes

    fig.patch.set_facecolor("#091329")
    for ax in axes:
        ax.set_facecolor("#0d1c3d")
        ax.grid(color="#7dd3fc", alpha=0.14, linestyle="--", linewidth=0.7)
        ax.axhline(0, color="#f4f0e6", linewidth=1.0, alpha=0.8)
        for spine in ax.spines.values():
            spine.set_color("#e8c468")
            spine.set_alpha(0.35)
        ax.tick_params(colors="#f4f0e6", labelsize=9)

    ax_v.plot(x, V, color="#7dd3fc", linewidth=2.2)
    ax_v.fill_between(x, 0, V, where=(V >= 0), color="#7dd3fc", alpha=0.22, interpolate=True)
    ax_v.fill_between(x, 0, V, where=(V < 0), color="#f87171", alpha=0.22, interpolate=True)
    ax_v.set_ylabel("Shear Force V (kN)", color="#f4f0e6", fontsize=10)
    ax_v.set_title(
        f"SFD & BMD — {label_type} Beam  |  L = {L:g} m, P = {P:g} kN @ {a:g} m, w = {w:g} kN/m",
        color="#f6df9b",
        fontsize=12,
        pad=12,
    )

    ax_m.plot(x, M, color="#e8c468", linewidth=2.4)
    ax_m.fill_between(x, 0, M, color="#e8c468", alpha=0.24)
    ax_m.scatter([res["x_m_max"]], [res["m_max"]], color="#fff6d6", zorder=5, s=48)
    ax_m.annotate(
        f"M_max = {res['m_max']:.2f} kN·m @ x = {res['x_m_max']:.2f} m\n"
        f"σ_max = {res['sigma_max']:.2f} MPa",
        xy=(res["x_m_max"], res["m_max"]),
        xytext=(
            min(0.60 * L, max(0.05 * L, res["x_m_max"] + 0.06 * L)),
            res["m_max"] * 0.62 if res["m_max"] != 0 else 1,
        ),
        color="#fff6d6",
        fontsize=9,
        arrowprops={"arrowstyle": "->", "color": "#f6df9b", "lw": 1.0},
    )
    ax_m.set_ylabel("Bending Moment M (kN·m)", color="#f4f0e6", fontsize=10)

    if ax_d is not None:
        ax_d.plot(x, -d, color="#6ee7b7", linewidth=2.2)
        ax_d.fill_between(x, 0, -d, color="#6ee7b7", alpha=0.2)
        ax_d.scatter([res["x_d_max"]], [-res["d_max_mm"]], color="#d1fae5", zorder=5, s=44)
        ax_d.annotate(
            f"δ_max = {res['d_max_mm']:.2f} mm @ x = {res['x_d_max']:.2f} m",
            xy=(res["x_d_max"], -res["d_max_mm"]),
            xytext=(0.45 * L, -res["d_max_mm"] * 0.45 if res["d_max_mm"] != 0 else -0.1),
            color="#d1fae5",
            fontsize=9,
        )
        ax_d.set_ylabel("Deflection (mm)", color="#f4f0e6", fontsize=10)
        ax_d.set_xlabel("Position along span x (m)", color="#f4f0e6", fontsize=10)
    else:
        ax_m.set_xlabel("Position along span x (m)", color="#f4f0e6", fontsize=10)

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=180, facecolor=fig.get_facecolor())
        print(f"Saved SFD & BMD figure to: {save_path}")
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description="Beam SFD, BMD & Deflection Plotter (v2)")
    parser.add_argument("--type", dest="beam_type", choices=["ss", "cantilever"], default="ss")
    parser.add_argument("--L", type=float, default=6.0, help="Span length L (m)")
    parser.add_argument("--b", type=float, default=230.0, help="Section width b (mm)")
    parser.add_argument("--d", type=float, default=450.0, help="Section depth d (mm)")
    parser.add_argument("--P", type=float, default=30.0, help="Point load P (kN)")
    parser.add_argument("--a", type=float, default=2.0, help="Point load position a from left end A (m)")
    parser.add_argument("--w", type=float, default=10.0, help="Full-span UDL w (kN/m)")
    parser.add_argument("--m0", type=float, default=0.0, help="Full-span distributed external moment m0 (kN·m/m, CW +)")
    parser.add_argument("--EI", type=float, default=0.0, help="Optional flexural rigidity EI (kN·m²)")
    parser.add_argument("--csv", type=str, default=None, help="Optional CSV output path")
    parser.add_argument("--save", type=str, default=None, help="Optional PNG output path")
    parser.add_argument("--no-plot", action="store_true", help="Print numeric results without opening a plot")
    args = parser.parse_args()

    res = solve_beam(args.L, args.b, args.d, args.P, args.a, args.w, args.beam_type, args.EI, args.m0)
    print(f"Type = {args.beam_type} | R_A = {res['ra']:.2f} kN | R_B = {res['rb']:.2f} kN | M_A = {res['ma']:.2f} kN·m")
    print(f"|V_max| = {abs(res['v_max']):.2f} kN | M_max = {res['m_max']:.2f} kN·m @ x = {res['x_m_max']:.2f} m")
    print(f"Z = {res['Z']:,.2f} mm^3 | σ_max = {res['sigma_max']:.2f} MPa")
    if args.EI > 0:
        print(f"δ_max = {res['d_max_mm']:.3f} mm @ x = {res['x_d_max']:.2f} m")

    if args.csv:
        export_csv(args.csv, res)
    if not args.no_plot:
        plot_diagrams(args.L, args.P, args.a, args.w, args.EI, res, args.save)


if __name__ == "__main__":
    main()
