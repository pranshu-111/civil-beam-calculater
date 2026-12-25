#include <stdio.h>
#include <stdlib.h>


typedef struct {
    double length;      /* Span length L (meters) */
    double width;       /* Cross-section width b (mm) */
    double depth;       /* Cross-section depth d (mm) */
    double point_load;  /* Central point load P (kN) */
} Beam;

void calculate_beam_stress(Beam b) {
    
    double max_moment_kNm = (b.point_load * b.length) / 4.0;
    
    
    double max_moment_Nmm = max_moment_kNm * 1e6;

    
    double section_modulus = (b.width * b.depth * b.depth) / 6.0;

    
    double bending_stress = max_moment_Nmm / section_modulus;

    printf("\n========================================\n");
    printf("       BEAM ANALYSIS RESULTS            \n");
    printf("========================================\n");
    printf("Max Bending Moment : %.2f kN-m\n", max_moment_kNm);
    printf("Section Modulus    : %.2f mm^3\n", section_modulus);
    printf("Max Bending Stress : %.2f MPa (N/mm^2)\n", bending_stress);
    printf("========================================\n\n");
}

int main() {
    Beam my_beam;

    printf("--- Simply Supported Beam Stress Calculator ---\n\n");

    printf("Enter beam span length (meters): ");
    if (scanf("%lf", &my_beam.length) != 1 || my_beam.length <= 0) {
        printf("Invalid input. Length must be positive.\n");
        return 1;
    }

    printf("Enter cross-section width b (mm): ");
    if (scanf("%lf", &my_beam.width) != 1 || my_beam.width <= 0) {
        printf("Invalid input. Width must be positive.\n");
        return 1;
    }

    printf("Enter cross-section depth d (mm): ");
    if (scanf("%lf", &my_beam.depth) != 1 || my_beam.depth <= 0) {
        printf("Invalid input. Depth must be positive.\n");
        return 1;
    }

    printf("Enter central point load P (kN): ");
    if (scanf("%lf", &my_beam.point_load) != 1 || my_beam.point_load < 0) {
        printf("Invalid input. Load cannot be negative.\n");
        return 1;
    }

    calculate_beam_stress(my_beam);

    return 0;
}
