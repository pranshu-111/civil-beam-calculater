# Simply Supported Beam Stress & SFD/BMD Toolkit

A civil engineering CLI & plotting toolkit built across **Semester 1 & Semester 2 (Mechanics of Solids)** at GEC Modasa (GTU).

- **v1 (`main.c`)** — Lightweight C CLI for a simply supported rectangular beam with a central point load (`M = PL/4`, `Z = bd²/6`, `σ = M/Z`).
- **v2 (`v2/beam_v2.c`)** — Upgraded C analyzer supporting **eccentric point loads (`P` at `a`)**, **full-span UDL (`w`)**, and **combined loading (`P + w`)**, with support reactions, equilibrium check, exact `M_max`, bending stress, and a 10-segment `V(x)` / `M(x)` station table.
- **v2 Plotter (`v2/beam_plots.py`)** — Python (`numpy` + `matplotlib`) script that generates clean, dark-themed **Shear Force (SFD)** & **Bending Moment (BMD)** diagrams ready for lab reports or LinkedIn posts.

---

## Core Formulas & Sign Convention

- **Support Reactions:**
  - `R_A = P × (L − a) / L + (w × L) / 2`
  - `R_B = P × a / L + (w × L) / 2`
- **Shear Force `V(x)`** *(positive upward on left)*:
  - `0 ≤ x < a`: `V(x) = R_A − w × x`
  - `a ≤ x ≤ L`: `V(x) = R_A − w × x − P`
- **Bending Moment `M(x)`** *(positive sagging)*:
  - `0 ≤ x ≤ a`: `M(x) = R_A × x − ½ w x²`
  - `a < x ≤ L`: `M(x) = R_A × x − ½ w x² − P × (x − a)`
- **Section Modulus & Bending Stress:**
  - `Z = (b × d²) / 6` (`mm³`), `σ_max = (|M_max| × 10⁶) / Z` (`MPa`)

*Assumptions: Simply supported beam, uniform rectangular cross-section, linear elastic homogeneous material, self-weight neglected.*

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

### 3. Run v2 (Combined Point Load + UDL — C)
```bash
gcc -Wall -Wextra -o beam_v2 v2/beam_v2.c -lm
./beam_v2
```
*(On Windows PowerShell / CMD, run `.\beam_v2.exe`.)*

### 4. Generate SFD & BMD Plots (Python)
```bash
pip install numpy matplotlib
python v2/beam_plots.py --L 6 --b 230 --d 450 --P 30 --a 2 --w 10 --save sfd_bmd.png
```

---

## Worked Verification Example (v2)

**Inputs:** `L = 6.0 m`, `b = 230 mm`, `d = 450 mm`, `P = 30 kN` at `a = 2.0 m`, `w = 10 kN/m`

**Hand Calculation vs. Code:**
- `R_A = 30 × (4 / 6) + (10 × 6) / 2 = 20 + 30 = 50.00 kN`
- `R_B = 30 × (2 / 6) + (10 × 6) / 2 = 10 + 30 = 40.00 kN` (`R_A + R_B = 90.00 kN` ✓)
- At `x = 2.0 m`: `V(2⁻) = +30.00 kN`, `V(2⁺) = 0.00 kN` → shear crosses zero at `x = 2.0 m`
- `M_max = 50 × 2 − 0.5 × 10 × 2² = 80.00 kN·m`
- `Z = (230 × 450²) / 6 = 7,762,500.00 mm³`
- `σ_max = 80,000,000 / 7,762,500 = 10.31 MPa (N/mm²)`

---

## Roadmap

- [x] v1: Central point load bending stress CLI (`main.c`)
- [x] v2: Eccentric point load, UDL, combined loads & reactions (`v2/beam_v2.c`)
- [x] v2: Python SFD & BMD diagram plotter (`v2/beam_plots.py`)
- [ ] Add cantilever & overhanging beam modes
- [ ] Add deflection calculation (`EI` input) & CSV station export
