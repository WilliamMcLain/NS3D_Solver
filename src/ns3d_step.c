/* ns3d_step.c -- ns3d_step(): one full Chorin projection-method timestep. */
#include "ns3d_internal.h"

int ns3d_step(NS3D_Grid *g, double dt, int poisson_max_iter, double poisson_tol) {
    ns3d__advect_diffuse(g, dt);                                    /* 1: tentative velocity */
    int iters = ns3d__poisson_solve(g, dt, poisson_max_iter, poisson_tol);  /* 2: pressure */
    ns3d__project(g, dt);                                           /* 3: Helmholtz projection */
    return iters;
}
