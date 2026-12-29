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

    /* a linear field's Laplacian should be exactly zero at interior cells away from any
     * boundary. NOT at a boundary cell itself: the Neumann mirror only forces the one-sided
     * "ghost" difference to zero (f(0):=f(1) makes (f(1)-f(0))/dx = 0 by construction) -- it
     * does not make the full central-difference *second* derivative, which combines that
     * ghost with the real far neighbor, zero for a field with nonzero normal derivative at
     * the wall. Concretely, at i=1 the stencil picks up (f(2)-f(1))/dx^2 = slope/dx, an O(1/dx)
     * term, not zero. (Confirmed numerically via CI: e.g. for slopes (2, -3, 0.5) and
     * dx=dy=dz=0.37, cell (1,1,1) touches all three lower boundaries and the stencil gives
     * exactly 2/0.37 - 3/0.37... i.e. sum of per-axis slope/spacing terms, matching observed
     * -1.351351351.) This is expected, first-order behavior of a Neumann-mirror boundary for
     * a non-constant-derivative field, not a library bug -- so this check, like the quadratic
     * one above, is restricted to cells that never touch the mirror. */
    for (int k = 0; k <= g->nz + 1; k++)
        for (int j = 0; j <= g->ny + 1; j++)
            for (int i = 0; i <= g->nx + 1; i++) {
                double x = NS3D_CX(g, i), y = NS3D_CY(g, j), z = NS3D_CZ(g, k);
                g->p[NS3D_IDX(g, i, j, k)] = 2.0 * x - 3.0 * y + 0.5 * z + 7.0;
            }
    for (int k = 2; k <= g->nz - 1; k++)
        for (int j = 2; j <= g->ny - 1; j++)
            for (int i = 2; i <= g->nx - 1; i++) {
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
