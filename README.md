# Simply Supported Beam Stress Calculator

A lightweight command-line tool written in **C** to calculate the maximum bending moment, section modulus, and bending stress for a simply supported rectangular beam subjected to a central point load.

## Formulas Used
* **Maximum Bending Moment ($M$):** $\frac{P \times L}{4}$
* **Section Modulus ($Z$):** $\frac{b \times d^2}{6}$
* **Maximum Bending Stress ($\sigma$):** $\frac{M}{Z}$

## Getting Started

### Prerequisites
You need a C compiler like `gcc` installed on your system.

### Compilation & Execution
1. Clone the repository:
   ```bash
   git clone [https://github.com/YOUR_USERNAME/civil-beam-calculator.git](https://github.com/YOUR_USERNAME/civil-beam-calculator.git)
   cd civil-beam-calculator
