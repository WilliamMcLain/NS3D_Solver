/* ns3d_poisson.c -- the pressure equation that couples momentum to incompressibility.
 *
 * Chorin's method needs p solving  lap(p) = (rho/dt) * div(u*)  over the fluid domain, with
 * a zero-gradient (Neumann) condition at every solid/domain wall (ns3d_laplacian.c). The
 * discrete Laplacian `lap` is negative semi-definite (its null space is the constant field
 * -- pressure is only ever defined up to an additive constant for an all-Neumann problem).
 * Conjugate Gradient needs a symmetric *positive* (semi-)definite operator, so this solves
 * the equivalent system
 *
 *     A p = c,      A := -lap   (SPD, mod constants),      c := -b,   b := (rho/dt) div(u*)
 *
 * which is textbook CG applied to (A, c) with no further sign games below -- every line
 * matches Shewchuk's "Introduction to Conjugate Gradient" reference algorithm directly, to
 * keep this auditable without a compiler on hand to check it empirically.
 *
 * Two standard fixes make that well-posed:
 *   1. Compatibility: an all-Neumann Poisson problem only has a solution if its RHS sums to
 *      zero over the fluid cells (the divergence theorem's statement that net volume flux
 *      through a closed, wall-bounded domain must be zero). b, built from a finite and
 *      generally non-zero div(u*), is made compatible by subtracting its own mean first.
 *   2. Gauge: p is warm-started from the previous step's pressure, so CG never has to invent
 *      a constant from nothing -- but across many steps that constant is otherwise free to
 *      drift (any p + const solves the same equation equally well), and once it drifts far
 *      from zero, the compact Laplacian stencil's cancellation in large, nearly-equal doubles
 *      starts costing real precision. So every solve ends by subtracting p's own fluid-mean
 *      (last few lines of ns3d__poisson_solve), pinning the level at ~0 without touching
 *      grad(p) -- the only thing that's ever physically used -- at all. Found and added after
 *      a larger example (examples/duct_rotor_demo.c) converged fine at step 0 but never again
 *      from step 1 onward, independent of forcing magnitude: the one thing every failing step
 *      had in common was a nonzero warm start.
 */
#include <math.h>
#include "ns3d_internal.h"

static double dot_fluid(const NS3D_Grid *g, const double *a, const double *b) {
    double s = 0.0;
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                s += a[idx] * b[idx];
            }
    return s;
}

static int n_fluid_cells(const NS3D_Grid *g) {
    int n = 0;
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++)
                if (!NS3D_SOLID(g, i, j, k)) n++;
    return n;
}

/* A*x := -lap(x), the SPD operator CG actually runs against. Writes into `out`. */
static void apply_A(const NS3D_Grid *g, const double *x, double *out) {
    ns3d__apply_laplacian(g, x, out);
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                out[idx] = -out[idx];
            }
}

int ns3d__poisson_solve(NS3D_Grid *g, double dt, int max_iter, double tol) {
    /* b = (rho/dt) * div(u*), made compatible (zero mean over fluid cells). c = -b.
     *
     * div(u*) here uses a BACKWARD one-sided difference per axis, not the symmetric central
     * (i+1,i-1) difference. This is deliberate: composing a backward difference with the
     * forward difference used for grad(p) in ns3d_project.c reproduces, exactly, the compact
     * 3-point Laplacian stencil solved for below (D-(D+f) = (f[i+1]-2f[i]+f[i-1])/h^2). Using
     * the symmetric central difference for both div and grad instead would make the Poisson
     * equation actually solved (compact Laplacian) inconsistent with the divergence it is
     * meant to cancel (which would then be the *wide*, 2h-spaced composition) -- the pressure
     * correction would converge, by CG's own tolerance, to a p that does not zero out the
     * velocity field's actual divergence. (Caught via the CI-run `test_divergence_free`
     * failing with max|div| ~ 5.8 even though CG itself reported converging every step.) */
    double invdx = 1.0 / g->dx, invdy = 1.0 / g->dy, invdz = 1.0 / g->dz;
    double *c = g->div;   /* reuse the div scratch buffer to hold c = -b */
    double mean = 0.0;
    int nfluid = n_fluid_cells(g);
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                size_t idx = NS3D_IDX(g, i, j, k);
                if (NS3D_SOLID(g, i, j, k)) { c[idx] = 0.0; continue; }
                double div = (g->u_star[idx] - g->u_star[NS3D_IDX(g, i - 1, j, k)]) * invdx
                           + (g->v_star[idx] - g->v_star[NS3D_IDX(g, i, j - 1, k)]) * invdy
                           + (g->w_star[idx] - g->w_star[NS3D_IDX(g, i, j, k - 1)]) * invdz;
                double b = (g->rho / dt) * div;
                c[idx] = -b;
                mean += b;
            }
    if (nfluid > 0) {
        mean /= nfluid;
        for (int k = 1; k <= g->nz; k++)
            for (int j = 1; j <= g->ny; j++)
                for (int i = 1; i <= g->nx; i++) {
                    if (NS3D_SOLID(g, i, j, k)) continue;
                    c[NS3D_IDX(g, i, j, k)] += mean;    /* c = -(b - mean) = -b + mean */
                }
    }

    /* Textbook CG for A p = c (Shewchuk sec. B2), A SPD, p warm-started from g->p. */
    double *p = g->p, *r = g->cg_r, *d = g->cg_d, *q = g->cg_q;
    apply_A(g, p, q);                                   /* q := A p0 */
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                r[idx] = c[idx] - q[idx];
                d[idx] = r[idx];
            }
    double delta_new = dot_fluid(g, r, r);
    double c_norm2 = dot_fluid(g, c, c);
    if (c_norm2 < 1e-30) return 0;                      /* b already ~0: u* already divergence-free */
    double thresh2 = tol * tol * c_norm2;
    if (delta_new <= thresh2) return 0;

    int iter;
    for (iter = 1; iter <= max_iter; iter++) {
        apply_A(g, d, q);                               /* q := A d */
        double dq = dot_fluid(g, d, q);
        if (dq <= 1e-300) break;                         /* A should be PSD; guard div-by-~0 */
        double alpha = delta_new / dq;
        for (int k = 1; k <= g->nz; k++)
            for (int j = 1; j <= g->ny; j++)
                for (int i = 1; i <= g->nx; i++) {
                    if (NS3D_SOLID(g, i, j, k)) continue;
                    size_t idx = NS3D_IDX(g, i, j, k);
                    p[idx] += alpha * d[idx];
                    r[idx] -= alpha * q[idx];
                }
        double delta_old = delta_new;
        delta_new = dot_fluid(g, r, r);
        if (delta_new <= thresh2) break;
        double beta = delta_new / delta_old;
        for (int k = 1; k <= g->nz; k++)
            for (int j = 1; j <= g->ny; j++)
                for (int i = 1; i <= g->nx; i++) {
                    if (NS3D_SOLID(g, i, j, k)) continue;
                    size_t idx = NS3D_IDX(g, i, j, k);
                    d[idx] = r[idx] + beta * d[idx];
                }
    }
    int converged = delta_new <= thresh2;

    /* Pin the pressure gauge: only grad(p) is ever used (ns3d_project.c), so p's overall
     * additive level is physically meaningless and nothing above fixes it -- CG just warm-
     * starts from whatever g->p already holds. Left alone, that level is free to drift
     * step to step (each step's solution is one of infinitely many p + constant), and once it
     * drifts far from zero, the compact Laplacian stencil in ns3d_laplacian.c -- a difference
     * of nearly-equal large numbers -- loses precision to floating-point cancellation, which
     * degrades CG's own convergence. Confirmed via CI: examples/duct_rotor_demo.c's larger
     * grid converged fine at step 0 (p starts at the all-zero default) and then never
     * converged again from step 1 onward, independent of the actuator disk's forcing
     * magnitude -- the one thing in common across every failing step is a nonzero warm-start
     * carried over from the previous step. Subtracting p's own fluid-mean after every solve
     * keeps its level at (approximately) zero without changing grad(p) at all (a uniform shift
     * has zero gradient), so this cannot change any physical result -- only drift that was never
     * physically meaningful is removed. */
    {
        double mean_p = 0.0;
        int n = 0;
        for (int k = 1; k <= g->nz; k++)
            for (int j = 1; j <= g->ny; j++)
                for (int i = 1; i <= g->nx; i++) {
                    if (NS3D_SOLID(g, i, j, k)) continue;
                    mean_p += p[NS3D_IDX(g, i, j, k)];
                    n++;
                }
        if (n > 0) {
            mean_p /= n;
            for (int k = 1; k <= g->nz; k++)
                for (int j = 1; j <= g->ny; j++)
                    for (int i = 1; i <= g->nx; i++) {
                        if (NS3D_SOLID(g, i, j, k)) continue;
                        p[NS3D_IDX(g, i, j, k)] -= mean_p;
                    }
        }
    }

    return converged ? iter : -iter;
}
