/* ns3d_advect_diffuse.c -- the momentum equation's explicit part: first-order upwind
 * advection, central-difference diffusion, and the body force, giving the tentative
 * (not yet divergence-free) velocity u*, v*, w* that ns3d_poisson.c / ns3d_project.c then
 * correct. This is step 1 of Chorin's projection method:
 *
 *   u* = u^n + dt * ( -(u.grad)u + nu*lap(u) + f/rho )
 *
 * Upwind advection: for each velocity component's own transport term, the one-sided
 * difference is taken from the upstream direction (the sign of the local velocity picks
 * which neighbor to difference against). First-order and numerically diffusive, but
 * unconditionally stable for any CFL <= 1 and simple enough to get right without a flux
 * limiter -- a deliberate simplicity-over-accuracy tradeoff, see ns3d.h.
 */
#include "ns3d_internal.h"

static double upwind_d(double val_m, double val_c, double val_p, double vel, double h) {
    return (vel >= 0.0) ? (val_c - val_m) / h : (val_p - val_c) / h;
}

void ns3d__advect_diffuse(NS3D_Grid *g, double dt) {
    ns3d__enforce_velocity_bc(g, g->u, g->v, g->w);
    double inv_rho = 1.0 / g->rho;

    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                size_t c = NS3D_IDX(g, i, j, k);
                size_t xm = NS3D_IDX(g, i - 1, j, k), xp = NS3D_IDX(g, i + 1, j, k);
                size_t ym = NS3D_IDX(g, i, j - 1, k), yp = NS3D_IDX(g, i, j + 1, k);
                size_t zm = NS3D_IDX(g, i, j, k - 1), zp = NS3D_IDX(g, i, j, k + 1);

                if (NS3D_SOLID(g, i, j, k)) {
                    g->u_star[c] = 0.0; g->v_star[c] = 0.0; g->w_star[c] = 0.0;
                    continue;
                }

                double uc = g->u[c], vc = g->v[c], wc = g->w[c];

                /* advection: component by component, each against its own gradient */
                double du_adv = uc * upwind_d(g->u[xm], uc, g->u[xp], uc, g->dx)
                               + vc * upwind_d(g->u[ym], uc, g->u[yp], vc, g->dy)
                               + wc * upwind_d(g->u[zm], uc, g->u[zp], wc, g->dz);
                double dv_adv = uc * upwind_d(g->v[xm], vc, g->v[xp], uc, g->dx)
                               + vc * upwind_d(g->v[ym], vc, g->v[yp], vc, g->dy)
                               + wc * upwind_d(g->v[zm], vc, g->v[zp], wc, g->dz);
                double dw_adv = uc * upwind_d(g->w[xm], wc, g->w[xp], uc, g->dx)
                               + vc * upwind_d(g->w[ym], wc, g->w[yp], vc, g->dy)
                               + wc * upwind_d(g->w[zm], wc, g->w[zp], wc, g->dz);

                /* diffusion: plain central second difference (Dirichlet-0 at solid cells
                 * is already baked in -- they hold u=v=w=0 from the BC pass above) */
                double dx2 = g->dx * g->dx, dy2 = g->dy * g->dy, dz2 = g->dz * g->dz;
                double lap_u = (g->u[xp] - 2 * uc + g->u[xm]) / dx2
                             + (g->u[yp] - 2 * uc + g->u[ym]) / dy2
                             + (g->u[zp] - 2 * uc + g->u[zm]) / dz2;
                double lap_v = (g->v[xp] - 2 * vc + g->v[xm]) / dx2
                             + (g->v[yp] - 2 * vc + g->v[ym]) / dy2
                             + (g->v[zp] - 2 * vc + g->v[zm]) / dz2;
                double lap_w = (g->w[xp] - 2 * wc + g->w[xm]) / dx2
                             + (g->w[yp] - 2 * wc + g->w[ym]) / dy2
                             + (g->w[zp] - 2 * wc + g->w[zm]) / dz2;

                g->u_star[c] = uc + dt * (-du_adv + g->nu * lap_u + g->fx[c] * inv_rho);
                g->v_star[c] = vc + dt * (-dv_adv + g->nu * lap_v + g->fy[c] * inv_rho);
                g->w_star[c] = wc + dt * (-dw_adv + g->nu * lap_w + g->fz[c] * inv_rho);
            }

    ns3d__enforce_velocity_bc(g, g->u_star, g->v_star, g->w_star);
}
