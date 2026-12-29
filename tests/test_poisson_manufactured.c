/* test_poisson_manufactured.c -- method of manufactured solutions for the Laplacian stencil.
 *
 * A central-difference second derivative is *exact* (zero truncation error) for any
 * quadratic function, for any grid spacing. So for f(x,y,z) = x^2 + y^2 + z^2, the discrete
 * Laplacian the library computes should equal exactly 6.0 at any interior cell far enough
 * from a boundary that the Neumann mirror never kicks in -- a strong, independent check of
 * ns3d__laplacian_at that needs no reference to the library's own CG solver or anything else
 * it does, only the one stencil. White-box test: reaches into src/ for the internal header,
 * since this checks an internal function, not the public API.
 */
#include <math.h>
#include <stdio.h>

#include "../src/ns3d_internal.h"

static int approx(double a, double b, double tol) { return fabs(a - b) <= tol; }

int main(void) {
    NS3D_Grid *g = ns3d_create(9, 9, 9, 0.37, 0.37, 0.37, 1e-3, 1.0);   /* odd spacing on purpose */
    if (!g) { fprintf(stderr, "ns3d_create failed\n"); return 1; }

    for (int k = 0; k <= g->nz + 1; k++)
        for (int j = 0; j <= g->ny + 1; j++)
            for (int i = 0; i <= g->nx + 1; i++) {
                double x = NS3D_CX(g, i), y = NS3D_CY(g, j), z = NS3D_CZ(g, k);
                g->p[NS3D_IDX(g, i, j, k)] = x * x + y * y + z * z;
            }

    int fails = 0;
    /* interior cells away from the domain boundary (i,j,k in [3, n-2]) never touch the
     * Neumann mirror, so the exact-for-quadratics property should hold to float rounding. */
    for (int k = 3; k <= g->nz - 2; k++)
        for (int j = 3; j <= g->ny - 2; j++)
            for (int i = 3; i <= g->nx - 2; i++) {
                double lap = ns3d__laplacian_at(g, g->p, i, j, k);
                if (!approx(lap, 6.0, 1e-9)) {
                    fprintf(stderr, "FAIL at (%d,%d,%d): lap=%.12g, expected 6.0\n", i, j, k, lap);
                    fails++;
                }
            }

    /* a linear field's Laplacian should be exactly zero everywhere, including right at the
     * domain boundary where the Neumann mirror is active (mirroring a linear field's center
     * value in place of a missing neighbor still gives the correct zero-flux condition). */
    for (int k = 0; k <= g->nz + 1; k++)
        for (int j = 0; j <= g->ny + 1; j++)
            for (int i = 0; i <= g->nx + 1; i++) {
                double x = NS3D_CX(g, i), y = NS3D_CY(g, j), z = NS3D_CZ(g, k);
                g->p[NS3D_IDX(g, i, j, k)] = 2.0 * x - 3.0 * y + 0.5 * z + 7.0;
            }
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                double lap = ns3d__laplacian_at(g, g->p, i, j, k);
                if (!approx(lap, 0.0, 1e-9)) {
                    fprintf(stderr, "FAIL (linear field) at (%d,%d,%d): lap=%.12g, expected 0\n",
                            i, j, k, lap);
                    fails++;
                }
            }

    ns3d_destroy(g);
    if (fails) { fprintf(stderr, "%d failures\n", fails); return 1; }
    printf("ok: laplacian stencil exact for quadratic/linear manufactured fields\n");
    return 0;
}
