#include <math.h>
#include <stdio.h>

/*
 * Beam Stress, SFD/BMD & Deflection Analyzer — v2 (Semester 2 · MOS)
 *
 * Supported Beam Types:
 *   1 = Simply Supported Beam (supports at x = 0 and x = L)
 *   2 = Cantilever Beam (fixed at x = 0, free at x = L)
 *
 * Supported Loading (combinable):
 *   - Point load P (kN) at distance a (m) from Left End A (0 <= a <= L)
 *   - Full-span Uniformly Distributed Load w (kN/m)
 *   - Full-span Uniformly Distributed External Moment m0 (kN-m/m, CW positive)
 *
 * Equilibrium:
 *   - dV/dx = -w
 *   - dM/dx = V(x) + m0   (Note: dM/dx != V when m0 != 0!)
 *
 * Optional:
 *   - Flexural rigidity EI (kN-m^2) for exact elastic deflection (mm)
 *   - CSV export of station table (x, V_left, V_right, M, deflection_mm)
 *
 * Sign Convention:
 *   - Shear Force V(x): positive upward to the left of the section
 *   - Bending Moment M(x): positive sagging (negative hogging)
 *   - Deflection delta(x): positive downward
 */

typedef struct {
    int beam_type;      /* 1 = simply supported, 2 = cantilever */
    double length;      /* Span L (m) */
    double width;       /* Cross-section width b (mm) */
    double depth;       /* Cross-section depth d (mm) */
    double point_load;  /* Point load P (kN) */
    double load_pos;    /* Distance a from left end A (m) */
    double udl;         /* Full-span UDL w (kN/m) */
    double dist_moment; /* Full-span external moment m0 (kN-m/m, CW positive) */
    double ei;          /* Optional flexural rigidity EI (kN-m^2), 0 to skip */
} BeamV2;

typedef struct {
    double ra;
    double rb;
    double ma;          /* Fixed-end moment at A (0 for simply supported) */
    double total_load;
} Reactions;

static Reactions compute_reactions(const BeamV2 *b) {
    Reactions r = {0};
    r.total_load = b->point_load + b->udl * b->length;
    if (b->beam_type == 1) {
        r.ra = b->point_load * (b->length - b->load_pos) / b->length +
               0.5 * b->udl * b->length - b->dist_moment;
        r.rb = r.total_load - r.ra;
        r.ma = 0.0;
    } else {
        r.ra = r.total_load;
        r.rb = 0.0;
        r.ma = -(b->point_load * b->load_pos + 0.5 * b->udl * b->length * b->length +
                 b->dist_moment * b->length);
    }
    return r;
}

static double shear_at(const BeamV2 *b, const Reactions *r, double x, int include_jump) {
    double v = r->ra - b->udl * x;
    if (b->point_load > 0.0) {
        if (include_jump ? (x >= b->load_pos) : (x > b->load_pos)) {
            v -= b->point_load;
        }
    }
    return v;
}

static double moment_at(const BeamV2 *b, const Reactions *r, double x) {
    /* Equilibrium: dM/dx = V(x) + m0 */
    double m = r->ma + (r->ra + b->dist_moment) * x - 0.5 * b->udl * x * x;
    if (b->point_load > 0.0 && x > b->load_pos) {
        m -= b->point_load * (x - b->load_pos);
    }
    return m;
}

static double deflection_mm_at(const BeamV2 *b, double x) {
    if (b->ei <= 0.0) return 0.0;
    double L = b->length;
    double a = b->load_pos;
    double d_w = 0.0;
    double d_p = 0.0;
    double d_m = 0.0;

    if (b->beam_type == 1) {
        /* Simply supported superposition */
        d_w = (b->udl * x / (24.0 * b->ei)) * (L * L * L - 2.0 * L * x * x + x * x * x);
        if (b->point_load > 0.0 && a > 0.0 && a < L) {
            double b_dist = L - a;
            if (x <= a) {
                d_p = (b->point_load * b_dist * x / (6.0 * L * b->ei)) *
                      (L * L - b_dist * b_dist - x * x);
            } else {
                double rx = L - x;
                d_p = (b->point_load * a * rx / (6.0 * L * b->ei)) *
                      (L * L - a * a - rx * rx);
            }
        }
        /* Uniform external moment on SS beam yields M_m0(x) = 0 => delta_m0 = 0 */
        d_m = 0.0;
    } else {
        /* Cantilever fixed at x = 0 */
        d_w = (b->udl * x * x / (24.0 * b->ei)) * (6.0 * L * L - 4.0 * L * x + x * x);
        if (b->point_load > 0.0 && a > 0.0) {
            if (x <= a) {
                d_p = (b->point_load * x * x / (6.0 * b->ei)) * (3.0 * a - x);
            } else {
                d_p = (b->point_load * a * a / (6.0 * b->ei)) * (3.0 * x - a);
            }
        }
        /* Cantilever under CW m0: M = -m0(L-x), delta = m0*x^2*(3L-x)/(6*EI) */
        d_m = (b->dist_moment * x * x / (6.0 * b->ei)) * (3.0 * L - x);
    }
    return (d_w + d_p + d_m) * 1000.0;
}

static void check_moment_candidate(const BeamV2 *b, const Reactions *r, double x,
                                   double *m_max, double *x_m_max) {
    if (x < 0.0 || x > b->length) return;
    double m = moment_at(b, r, x);
    if (fabs(m) > fabs(*m_max)) {
        *m_max = m;
        *x_m_max = x;
    }
}

static void analyze_beam(const BeamV2 *b, int export_csv) {
    Reactions r = compute_reactions(b);

    /* Exact maximum |M| via critical stations */
    double m_max = 0.0;
    double x_m_max = 0.0;
    check_moment_candidate(b, &r, 0.0, &m_max, &x_m_max);
    check_moment_candidate(b, &r, b->length, &m_max, &x_m_max);
    check_moment_candidate(b, &r, b->load_pos, &m_max, &x_m_max);

    if (b->beam_type == 1 && b->udl > 1e-12) {
        double ra_eff = r.ra + b->dist_moment;
        double x1 = ra_eff / b->udl;
        double x2 = (ra_eff - b->point_load) / b->udl;
        if (x1 >= 0.0 && x1 <= b->load_pos) check_moment_candidate(b, &r, x1, &m_max, &x_m_max);
        if (x2 >= b->load_pos && x2 <= b->length) check_moment_candidate(b, &r, x2, &m_max, &x_m_max);
    }

    double v_max = (b->beam_type == 1)
        ? (fabs(r.ra) >= fabs(r.rb) ? r.ra : -r.rb)
        : r.ra;

    double section_modulus = (b->width * b->depth * b->depth) / 6.0;
    double bending_stress = (fabs(m_max) * 1e6) / section_modulus;

    /* Max deflection over fine grid when EI is provided */
    double d_max_mm = 0.0;
    double x_d_max = 0.0;
    if (b->ei > 0.0) {
        const int n = 400;
        for (int i = 0; i <= n; i++) {
            double x = (b->length * i) / n;
            double dm = deflection_mm_at(b, x);
            if (fabs(dm) > fabs(d_max_mm)) {
                d_max_mm = dm;
                x_d_max = x;
            }
        }
    }

    printf("\n====================================================================\n");
    printf("     BEAM ANALYSIS RESULTS — v2 (%s)\n",
           b->beam_type == 1 ? "SIMPLY SUPPORTED" : "CANTILEVER");
    printf("====================================================================\n");
    printf("Total Applied Load   : %.2f kN\n", r.total_load);
    printf("Support Reaction R_A : %.2f kN\n", r.ra);
    if (b->beam_type == 1) {
        printf("Support Reaction R_B : %.2f kN\n", r.rb);
        printf("Equilibrium Check    : R_A + R_B = %.2f kN\n", r.ra + r.rb);
    } else {
        printf("Fixed-End Moment M_A : %.2f kN-m (hogging)\n", r.ma);
    }
    printf("--------------------------------------------------------------------\n");
    printf("Max Shear Force |V|  : %.2f kN\n", fabs(v_max));
    printf("Max Bending Moment M : %.2f kN-m (at x = %.2f m)\n", m_max, x_m_max);
    printf("Section Modulus Z    : %.2f mm^3\n", section_modulus);
    printf("Max Bending Stress   : %.2f MPa (N/mm^2)\n", bending_stress);
    if (b->ei > 0.0) {
        printf("Max Deflection delta : %.3f mm (at x = %.2f m)\n", d_max_mm, x_d_max);
    }
    printf("====================================================================\n");

    printf("\nStation Table (10 equal segments):\n");
    printf("--------------------------------------------------------------------\n");
    if (b->ei > 0.0) {
        printf("  x (m) | V left (kN) | V right (kN) | M (kN-m) | delta (mm)\n");
    } else {
        printf("  x (m) | V left (kN) | V right (kN) | M (kN-m)\n");
    }
    printf("--------------------------------------------------------------------\n");

    FILE *csv = NULL;
    if (export_csv) {
        csv = fopen("beam_stations.csv", "w");
        if (csv != NULL) {
            fprintf(csv, "x_m,V_left_kN,V_right_kN,M_kNm,deflection_mm\n");
        } else {
            printf("Warning: could not open beam_stations.csv for writing.\n");
        }
    }

    const int steps = 10;
    for (int i = 0; i <= steps; i++) {
        double x = (b->length * i) / steps;
        double vl = shear_at(b, &r, x, 0);
        double vr = shear_at(b, &r, x, 1);
        double mx = moment_at(b, &r, x);
        double dm = deflection_mm_at(b, x);

        if (b->ei > 0.0) {
            printf(" %6.2f |  %9.2f  |   %9.2f  | %8.2f | %9.3f\n", x, vl, vr, mx, dm);
        } else {
            printf(" %6.2f |  %9.2f  |   %9.2f  | %8.2f\n", x, vl, vr, mx);
        }
        if (csv != NULL) {
            fprintf(csv, "%.4f,%.4f,%.4f,%.4f,%.5f\n", x, vl, vr, mx, dm);
        }
    }
    printf("--------------------------------------------------------------------\n");

    if (csv != NULL) {
        fclose(csv);
        printf("Exported station table to: beam_stations.csv\n");
    }
    printf("\n");
}

int main(void) {
    BeamV2 beam = {0};
    int export_csv = 0;

    printf("--- Beam Analyzer v2 (Simply Supported & Cantilever | P + UDL) ---\n\n");

    printf("Select beam type (1 = Simply Supported, 2 = Cantilever): ");
    if (scanf("%d", &beam.beam_type) != 1 || (beam.beam_type != 1 && beam.beam_type != 2)) {
        printf("Invalid input. Choose 1 or 2.\n");
        return 1;
    }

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
        printf("Enter point load distance a from left end A (0 to %.2f m): ", beam.length);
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

    printf("Enter full-span distributed moment m0 (kN-m/m, CW +, 0 if none): ");
    if (scanf("%lf", &beam.dist_moment) != 1) {
        beam.dist_moment = 0.0;
    }

    printf("Enter flexural rigidity EI (kN-m^2, 0 to skip deflection): ");
    if (scanf("%lf", &beam.ei) != 1 || beam.ei < 0.0) {
        printf("Invalid input. EI cannot be negative.\n");
        return 1;
    }

    printf("Export station table to beam_stations.csv? (1 = Yes, 0 = No): ");
    if (scanf("%d", &export_csv) != 1) {
        export_csv = 0;
    }

    analyze_beam(&beam, export_csv == 1);
    return 0;
}
