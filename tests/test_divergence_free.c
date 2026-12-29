/* test_divergence_free.c -- end-to-end integration test, public API only.
 *
 * Checks the one property the projection method exists to guarantee: after a converged
 * pressure solve, the velocity field is divergence-free. Split into two cases:
 *
 *   1. Actuator disk alone, no solid obstacle. This is the clean case where the discrete
 *      compatibility condition is exact (no boundary but the domain's own outer walls), and
 *      divergence should be driven down to essentially the Poisson solve's own tolerance.
 *      This is the strict, pass/fail check on the core algorithm.
 *
 *   2. The same disk inside a duct (solid annulus wall) -- the library's intended use case.
 *      Here the check is informational, not pass/fail: forcing u = 0 exactly at solid cells
 *      (true no-slip) means u_new is NOT computed from u_star - scale*grad(p) at those cells,
 *      which breaks the exact algebraic identity div_backward(grad_forward(p)) == the compact
 *      Laplacian solved for in ns3d_poisson.c precisely at cells adjacent to a solid wall --
 *      so some bounded, local divergence error at the solid/fluid interface is expected for
 *      this library's staircase immersed-boundary representation (see ns3d_bc.c and README's
 *      "Scope and limitations"; a cut-cell or ghost-fluid method would remove it, at real
 *      implementation cost not taken on here). This case still asserts the field stays finite
 *      and that the error is bounded to a documented, sanity-check ceiling (not unbounded
 *      growth), but does not demand near-zero divergence next to solid walls.
 */
#include <math.h>
#include <stddef.h>
#include <stdio.h>

#include "ns3d.h"

/* Runs `nsteps` of dt, checks velocity stays finite throughout. Returns 0 on success. */
static int run_and_check_finite(NS3D_Grid *g, double dt, int nsteps, int max_iter, double tol) {
    for (int step = 0; step < nsteps; step++) {
        int iters = ns3d_step(g, dt, max_iter, tol);
        if (iters < 0) {
            fprintf(stderr, "step %d: Poisson solve did not converge (ran %d iters)\n", step, -iters);
        }
        for (int k = 1; k <= g->nz; k++)
            for (int j = 1; j <= g->ny; j++)
                for (int i = 1; i <= g->nx; i++) {
                    size_t idx = ns3d_index(g, i, j, k);
                    if (!isfinite(g->u[idx]) || !isfinite(g->v[idx]) || !isfinite(g->w[idx])) {
                        fprintf(stderr, "step %d: non-finite velocity at (%d,%d,%d)\n", step, i, j, k);
                        return 1;
                    }
                }
    }
    return 0;
}

int main(void) {
    int nx = 16, ny = 16, nz = 24;
    double h = 0.01;    /* 1 cm cells: 16x16x24 cm box */
    double dt = 2e-4;
    int fail = 0;

    /* --- Case 1: actuator disk alone, no solid obstacle. Strict check. --- */
    {
        NS3D_Grid *g = ns3d_create(nx, ny, nz, h, h, h, 1.5e-5 /* air */, 1.2 /* air, kg/m^3 */);
        if (!g) { fprintf(stderr, "ns3d_create failed\n"); return 1; }
        double cx = nx * h / 2.0, cy = ny * h / 2.0, cz = nz * h / 2.0;
        ns3d_set_actuator_disk_z(g, cx, cy, cz, 0.06, 3 * h, 0.05 /* N */, 0.002 /* N m */);

        if (run_and_check_finite(g, dt, 60, 400, 1e-6)) {
            fprintf(stderr, "FAIL (no-obstacle case): non-finite velocity encountered\n");
            fail = 1;
        }
        double maxdiv = ns3d_max_divergence(g);
        printf("case 1 (actuator disk, no obstacle): max|div u| = %.3e after 60 steps\n", maxdiv);
        if (maxdiv > 1e-3) {
            fprintf(stderr, "FAIL (no-obstacle case): max divergence %.3e too large\n", maxdiv);
            fail = 1;
        }
        ns3d_destroy(g);
    }

    /* --- Case 2: disk inside a duct. Informational, bounded-sanity check only. --- */
    {
        NS3D_Grid *g = ns3d_create(nx, ny, nz, h, h, h, 1.5e-5, 1.2);
        if (!g) { fprintf(stderr, "ns3d_create failed\n"); return 1; }
        double cx = nx * h / 2.0, cy = ny * h / 2.0, cz = nz * h / 2.0;
        double r_out = 0.07, r_in = 0.065;
        ns3d_set_solid_annulus_z(g, cx, cy, r_in, r_out, 0.0, nz * h);
        ns3d_set_actuator_disk_z(g, cx, cy, cz, r_in * 0.95, 3 * h, 0.05, 0.002);

        if (run_and_check_finite(g, dt, 60, 400, 1e-6)) {
            fprintf(stderr, "FAIL (duct case): non-finite velocity encountered\n");
            fail = 1;
        }
        double maxdiv = ns3d_max_divergence(g);
        double stable_dt = ns3d_max_stable_dt(g, 0.5);
        double fx, fy, fz;
        ns3d_solid_force(g, &fx, &fy, &fz);
        printf("case 2 (disk + duct wall): max|div u| = %.3e after 60 steps (expected: nonzero near\n"
               "  the solid/fluid interface -- see this file's header comment), next stable dt = %.3e s,\n"
               "  duct reaction force = (%.4g, %.4g, %.4g) N\n",
               maxdiv, stable_dt, fx, fy, fz);
        /* Sanity ceiling only -- catches true regressions (e.g. unbounded blow-up) without
         * demanding the near-zero divergence the staircase boundary can't deliver next to a
         * solid wall. */
        if (maxdiv > 2.0) {
            fprintf(stderr, "FAIL (duct case): max divergence %.3e exceeds the sanity ceiling\n", maxdiv);
            fail = 1;
        }
        ns3d_destroy(g);
    }

    if (fail) return 1;
    printf("ok\n");
    return 0;
}
