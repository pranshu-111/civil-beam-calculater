# Beam Stress, SFD/BMD & Deflection Toolkit

[![Beam Toolkit CI](https://github.com/pranshu-111/civil-beam-calculater/actions/workflows/ci.yml/badge.svg)](https://github.com/pranshu-111/civil-beam-calculater/actions/workflows/ci.yml)
[![Live Web App](https://img.shields.io/badge/Live%20Web%20App-beam--analyzer.pages.dev-e8c468?style=flat)](https://beam-analyzer.pages.dev)

**Try it live in your browser (no install needed):** https://beam-analyzer.pages.dev

A civil engineering CLI, plotter & **interactive web app** built across **Semester 1 & Semester 2 (Mechanics of Solids)** at **GEC Modasa (GTU)**.

- **Web App (`web/index.html`)** — Live interactive Simply Supported & Cantilever beam calculator with real-time sliders, **distributed external moment `m₀`**, free-body schematic, hover-probe SFD/BMD/deflection diagrams, 7 textbook presets, CSV export, and shareable links.

- **v1 (`main.c`)** — Lightweight C CLI for a simply supported rectangular beam with a central point load (`M = PL/4`, `Z = bd²/6`, `σ = M/Z`).
- **v2 (`v2/beam_v2.c`)** — Full **Simply Supported & Cantilever** analyzer in C supporting eccentric point load (`P` at `a`), full-span UDL (`w`), combined loading (`P + w`), exact `M_max`, bending stress, **elastic deflection `δ(x)`** (optional `EI`), 10-segment station table, and **CSV export (`beam_stations.csv`)**.
- **v2 Plotter (`v2/beam_plots.py`)** — Python (`numpy` + `matplotlib`) script that plots **Shear Force (SFD)**, **Bending Moment (BMD)**, and **Deflection** diagrams, with optional PNG & CSV export.
- **Verification (`v2/test_beam_v2.py` + GitHub Actions CI)** — Automatically compiles both C programs with `-Wall -Wextra -Werror`, smoke-tests the binaries, and validates **5 closed-form textbook beam cases** on every push.

---

## Visual Examples (Verified v2 Outputs)

### Simply Supported Beam (`L = 6 m`, `P = 30 kN @ 2 m`, `w = 10 kN/m`, `EI = 25,000 kN·m²`)
![Simply Supported Beam SFD, BMD and Deflection](v2/example_ss_sfd_bmd.svg)

### Cantilever Beam (`L = 4 m`, `P = 20 kN @ 3 m`, `w = 8 kN/m`, `EI = 25,000 kN·m²`)
![Cantilever Beam SFD, BMD and Deflection](v2/example_cantilever_sfd_bmd.svg)

---

## Core Formulas & Sign Convention

- **Shear Force `V(x)`** *(positive upward on left)* · **Bending Moment `M(x)`** *(positive sagging)* · **Distributed External Moment `m₀`** *(positive clockwise, `kN·m/m`)* · **Deflection `δ(x)`** *(positive downward)*
- **Equilibrium:** `dV/dx = −w`, **`dM/dx = V(x) + m₀`** *(shear is NOT the sole derivative of moment when `m₀ ≠ 0`!)*
- **Simply Supported:**
  - `R_A = P(L − a)/L + wL/2 − m₀`, `R_B = P·a/L + wL/2 + m₀`
  - Uniform `m₀` along full span gives **constant shear `V = −m₀`, identically zero bending moment `M(x) ≡ 0`, and zero deflection `δ(x) ≡ 0`** (pure reaction couple balances `m₀L`!)
  - `δ_w(x) = (wx / 24EI)(L³ − 2Lx² + x³)` + eccentric point-load superposition
- **Cantilever (fixed at `x = 0`):**
  - `R_A = P + wL`, `M_A = −(P·a + wL²/2 + m₀L)`
  - Uniform `m₀` along full span gives **zero shear `V(x) ≡ 0`, linear hogging moment `M(x) = −m₀(L − x)`, and `δ_m0(x) = (m₀x² / 6EI)(3L − x)`** (`δ_tip = m₀L³ / 3EI`)
  - `δ_w(x) = (wx² / 24EI)(6L² − 4Lx + x²)` + point-load superposition
- **Section Modulus & Bending Stress:**
  - `Z = (b × d²) / 6` (`mm³`), `σ_max = (|M_max| × 10⁶) / Z` (`MPa`)

*Assumptions: Uniform rectangular cross-section, linear elastic homogeneous material, small deflections, self-weight neglected.*

---

## Getting Started

### 1. Clone the repository
```bash
git clone https://github.com/pranshu-111/civil-beam-calculater.git
cd civil-beam-calculater
```

### 2. Run v1 (Central Point Load — C)
```bash
gcc -Wall -Wextra -o beam_v1 main.c
./beam_v1
```

### 3. Run v2 (Simply Supported & Cantilever | P + UDL + Deflection + CSV — C)
```bash
gcc -Wall -Wextra -o beam_v2 v2/beam_v2.c -lm
./beam_v2
```
*(On Windows PowerShell / CMD, run `.\beam_v2.exe`.)*

### 4. Generate SFD, BMD & Deflection Plots (Python)
```bash
pip install numpy matplotlib

# Simply supported example (PNG + CSV)
python v2/beam_plots.py --type ss --L 6 --b 230 --d 450 --P 30 --a 2 --w 10 --EI 25000 --csv ss_stations.csv --save ss_sfd_bmd.png

# Cantilever example
python v2/beam_plots.py --type cantilever --L 4 --b 250 --d 450 --P 20 --a 3 --w 8 --EI 25000 --save cant_sfd_bmd.png
```

### 5. Run Verification Tests
```bash
PYTHONPATH=v2 python v2/test_beam_v2.py
```

---

## Worked Verification Examples

| Case | Inputs | Key Results |
| :--- | :--- | :--- |
| **Simply Supported** | `L=6 m`, `b=230 mm`, `d=450 mm`, `P=30 kN @ 2 m`, `w=10 kN/m`, `EI=25,000 kN·m²` | `R_A = 50.00 kN`, `R_B = 40.00 kN`, `M_max = 80.00 kN·m @ 2.00 m`, `σ_max = 10.31 MPa`, `δ_max = 11.37 mm @ 2.88 m` |
| **Cantilever** | `L=4 m`, `b=250 mm`, `d=450 mm`, `P=20 kN @ 3 m`, `w=8 kN/m`, `EI=25,000 kN·m²` | `R_A = 52.00 kN`, `M_A = −124.00 kN·m`, `σ_max = 14.70 MPa`, `δ_max = 21.04 mm @ 4.00 m` |

---

## Roadmap

- [x] v1: Central point load bending stress CLI (`main.c`)
- [x] v2: Simply supported eccentric point load, UDL, combined loads & reactions
- [x] v2: Cantilever beam mode (fixed at `x = 0`)
- [x] v2: Elastic deflection (`EI` input) & CSV station export for Excel
- [x] v2: Python SFD, BMD & deflection plotter + SVG sample outputs
- [x] v2: Textbook verification tests & GitHub Actions CI
- [ ] v3: Overhanging & propped cantilever beams + I-section / T-section properties
