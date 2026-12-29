/* ns3d_project.c -- the Helmholtz-decomposition step.
 *
 * The Helmholtz decomposition theorem says any sufficiently smooth vector field splits
 * uniquely into a solenoidal (divergence-free) part and an irrotational (a scalar
 * potential's gradient) part. The tentative velocity u* from ns3d_advect_diffuse.c is not
 * divergence-free in general; this step finds the irrotational part of u* -- which the
 * pressure Poisson solve in ns3d_poisson.c computes as grad(p) -- and subtracts it:
 *
 *     u^{n+1} = u* - (dt/rho) * grad(p)
 *
 * leaving exactly the solenoidal part, i.e. a divergence-free velocity field. This is the
 * whole content of "the projection method": project u* onto the space of divergence-free
 * fields by removing its Helmholtz-decomposed gradient component.
 */
#include "ns3d_internal.h"

void ns3d__project(NS3D_Grid *g, double dt) {
    double scale = dt / g->rho;
    double invdx = 1.0 / g->dx, invdy = 1.0 / g->dy, invdz = 1.0 / g->dz;

    /* grad(p) uses a FORWARD one-sided difference per axis, matching the backward difference
     * ns3d_poisson.c uses for div(u*) -- see the comment there for why the two must pair this
     * way (so their composition is exactly the compact Laplacian actually solved for). */
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                size_t idx = NS3D_IDX(g, i, j, k);
                if (NS3D_SOLID(g, i, j, k)) { g->u[idx] = 0.0; g->v[idx] = 0.0; g->w[idx] = 0.0; continue; }
                double pc = g->p[idx];
                double pxp = ns3d__scalar_neighbor_or_mirror(g, g->p, i + 1, j, k, pc);
                double pyp = ns3d__scalar_neighbor_or_mirror(g, g->p, i, j + 1, k, pc);
                double pzp = ns3d__scalar_neighbor_or_mirror(g, g->p, i, j, k + 1, pc);
                double dpdx = (pxp - pc) * invdx;
                double dpdy = (pyp - pc) * invdy;
                double dpdz = (pzp - pc) * invdz;
                g->u[idx] = g->u_star[idx] - scale * dpdx;
                g->v[idx] = g->v_star[idx] - scale * dpdy;
                g->w[idx] = g->w_star[idx] - scale * dpdz;
            }

    ns3d__enforce_velocity_bc(g, g->u, g->v, g->w);
}
