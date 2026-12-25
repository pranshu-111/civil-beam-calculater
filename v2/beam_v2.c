#include <math.h>
#include <stdio.h>

/*
 * Simply Supported Beam Analyzer — v2 (Semester 2 · Mechanics of Solids)
 * Supports:
 *   - Point load P (kN) at any position a (m) from Left Support A (0 <= a <= L)
 *   - Full-span Uniformly Distributed Load w (kN/m)
 *   - Combined loading (P + w)
 *
 * Sign Convention:
 *   - Shear Force V(x): positive upward to the left of the section
 *   - Bending Moment M(x): positive sagging (compression on top fiber)
 */

typedef struct {
    double length;      /* Span L (m) */
    double width;       /* Cross-section width b (mm) */
    double depth;       /* Cross-section depth d (mm) */
    double point_load;  /* Point load P (kN) */
    double load_pos;    /* Distance a from support A (m) */
    double udl;         /* Uniformly distributed load w (kN/m) */
} BeamV2;

static double shear_at(const BeamV2 *b, double ra, double x, int include_jump) {
    double v = ra - b->udl * x;
    if (b->point_load > 0.0) {
        if (include_jump ? (x >= b->load_pos) : (x > b->load_pos)) {
            v -= b->point_load;
        }
    }
    return v;
}

static double moment_at(const BeamV2 *b, double ra, double x) {
    double m = ra * x - 0.5 * b->udl * x * x;
    if (b->point_load > 0.0 && x > b->load_pos) {
        m -= b->point_load * (x - b->load_pos);
    }
    return m;
}

static void check_moment_candidate(const BeamV2 *b, double ra, double x,
                                   double *m_max, double *x_m_max) {
    if (x < 0.0 || x > b->length) return;
    double m = moment_at(b, ra, x);
    if (fabs(m) > fabs(*m_max)) {
        *m_max = m;
        *x_m_max = x;
    }
}

static void analyze_beam(const BeamV2 *b) {
    double total_load = b->point_load + b->udl * b->length;
    double ra = b->point_load * (b->length - b->load_pos) / b->length + 0.5 * b->udl * b->length;
    double rb = total_load - ra;

    /* Exact maximum bending moment via critical points */
    double m_max = 0.0;
    double x_m_max = 0.0;
    check_moment_candidate(b, ra, 0.0, &m_max, &x_m_max);
    check_moment_candidate(b, ra, b->length, &m_max, &x_m_max);
    check_moment_candidate(b, ra, b->load_pos, &m_max, &x_m_max);

    if (b->udl > 1e-12) {
        double x1 = ra / b->udl;
        double x2 = (ra - b->point_load) / b->udl;
        if (x1 >= 0.0 && x1 <= b->load_pos) {
            check_moment_candidate(b, ra, x1, &m_max, &x_m_max);
        }
        if (x2 >= b->load_pos && x2 <= b->length) {
            check_moment_candidate(b, ra, x2, &m_max, &x_m_max);
        }
    }

    double v_max = fabs(ra) > fabs(rb) ? ra : -rb;
    double section_modulus = (b->width * b->depth * b->depth) / 6.0;
    double bending_stress = (fabs(m_max) * 1e6) / section_modulus;

    printf("\n============================================================\n");
    printf("          BEAM ANALYSIS RESULTS (v2 — MOS EDITION)          \n");
    printf("============================================================\n");
    printf("Total Applied Load   : %.2f kN\n", total_load);
    printf("Support Reaction R_A : %.2f kN\n", ra);
    printf("Support Reaction R_B : %.2f kN\n", rb);
    printf("Equilibrium Check    : R_A + R_B = %.2f kN\n", ra + rb);
    printf("------------------------------------------------------------\n");
    printf("Max Shear Force |V|  : %.2f kN\n", fabs(v_max));
    printf("Max Bending Moment M : %.2f kN-m (at x = %.2f m)\n", m_max, x_m_max);
    printf("Section Modulus Z    : %.2f mm^3\n", section_modulus);
    printf("Max Bending Stress   : %.2f MPa (N/mm^2)\n", bending_stress);
    printf("============================================================\n");

    printf("\nStation Table (10 equal segments):\n");
    printf("------------------------------------------------------------\n");
    printf("   x (m)  |  V(x) left (kN) | V(x) right (kN) |  M(x) (kN-m)\n");
    printf("------------------------------------------------------------\n");
    const int steps = 10;
    for (int i = 0; i <= steps; i++) {
        double x = (b->length * i) / steps;
        double vl = shear_at(b, ra, x, 0);
        double vr = shear_at(b, ra, x, 1);
        double mx = moment_at(b, ra, x);
        printf("  %6.2f  |     %9.2f   |     %9.2f   |   %9.2f\n", x, vl, vr, mx);
    }
    printf("------------------------------------------------------------\n\n");
}

int main(void) {
    BeamV2 beam = {0};

    printf("--- Simply Supported Beam Analyzer v2 (Point Load + UDL) ---\n\n");

    printf("Enter beam span length L (m): ");
    if (scanf("%lf", &beam.length) != 1 || beam.length <= 0.0) {
        printf("Invalid input. Span length must be positive.\n");
        return 1;
    }

    printf("Enter cross-section width b (mm): ");
    if (scanf("%lf", &beam.width) != 1 || beam.width <= 0.0) {
        printf("Invalid input. Width must be positive.\n");
        return 1;
    }

    printf("Enter cross-section depth d (mm): ");
    if (scanf("%lf", &beam.depth) != 1 || beam.depth <= 0.0) {
        printf("Invalid input. Depth must be positive.\n");
        return 1;
    }

    printf("Enter point load P (kN, 0 if none): ");
    if (scanf("%lf", &beam.point_load) != 1 || beam.point_load < 0.0) {
        printf("Invalid input. Point load cannot be negative.\n");
        return 1;
    }

    if (beam.point_load > 0.0) {
        printf("Enter point load distance a from left support A (0 to %.2f m): ", beam.length);
        if (scanf("%lf", &beam.load_pos) != 1 || beam.load_pos < 0.0 || beam.load_pos > beam.length) {
            printf("Invalid input. Load position must lie between 0 and L.\n");
            return 1;
        }
    } else {
        beam.load_pos = 0.0;
    }

    printf("Enter full-span UDL w (kN/m, 0 if none): ");
    if (scanf("%lf", &beam.udl) != 1 || beam.udl < 0.0) {
        printf("Invalid input. UDL cannot be negative.\n");
        return 1;
    }

    analyze_beam(&beam);
    return 0;
}
