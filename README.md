# Simply Supported Beam Stress Calculator

A lightweight command-line tool written in **C** to calculate the maximum bending moment, section modulus, and maximum bending stress for a simply supported rectangular beam subjected to a central point load.

---

## Formulas Used

| Quantity | Formula | Units |
| :--- | :--- | :--- |
| **Maximum Bending Moment (`M`)** | `M = (P × L) / 4` | `kN·m` (converted to `N·mm` via `× 10⁶`) |
| **Section Modulus (`Z`)** | `Z = (b × d²) / 6` | `mm³` |
| **Maximum Bending Stress (`σ`)** | `σ = M / Z` | `MPa` (`N/mm²`) |

*Assumptions: Simply supported beam, uniform rectangular cross-section, central point load, linear elastic homogeneous material, self-weight neglected.*

---

## Getting Started

### Prerequisites

You need a C compiler such as `gcc` installed on your system.

### Clone, Compile & Run

1. Clone the repository:
   ```bash
   git clone https://github.com/pranshu-111/civil-beam-calculater.git
   cd civil-beam-calculater
   ```

2. Compile `main.c`:
   ```bash
   gcc -Wall -Wextra -o beam_calc main.c
   ```

3. Run the program:
   ```bash
   ./beam_calc
   ```
   *(On Windows PowerShell / CMD, run `.\beam_calc.exe`.)*

---

## Worked Example (Hand Verification)

**Inputs:**
- Span length `L` = `4.0 m`
- Width `b` = `200 mm`
- Depth `d` = `400 mm`
- Central point load `P` = `40 kN`

**Expected Results:**
- `M = (40 × 4.0) / 4 = 40.00 kN·m` (`40,000,000 N·mm`)
- `Z = (200 × 400²) / 6 = 5,333,333.33 mm³`
- `σ = 40,000,000 / 5,333,333.33 = 7.50 MPa (N/mm²)`

---

## Roadmap — v2 (Semester 2 · Mechanics of Solids)

- [ ] Support **eccentric point load** (at distance `a` from left support)
- [ ] Support **uniformly distributed load (UDL)** and combined loads
- [ ] Add **support reactions** (`R_A`, `R_B`) and **maximum shear force** (`V_max`)
- [ ] Pair with a **Python (`matplotlib`) script** to plot SFD & BMD diagrams
- [ ] Add unit checks and CSV export for lab/assignment reports
