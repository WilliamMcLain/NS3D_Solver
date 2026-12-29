/* ns3d_bc.c -- velocity boundary conditions: solid cells (duct walls, the actuator disk's
 * own blockage, if any) and the domain's own outer walls.
 *
 * Solid cells are simply held at zero velocity -- a first-order ("staircase") immersed
 * boundary: no-slip is enforced at the solid cell's center rather than exactly at the true
 * geometric surface. This is the same order of accuracy as the collocated-grid choice
 * elsewhere in this library (see ns3d.h's "Scope and limitations"); a cut-cell or ghost-cell
 * interpolation scheme would place the wall more precisely, at real implementation cost.
 *
 * The outer domain boundary is treated as a closed box (no-slip walls on all six faces),
 * via the classic ghost-cell mirroring: the ghost cell just outside the domain is set to the
 * negative of its interior neighbor, so linear interpolation gives exactly zero velocity at
 * the face between them.
 */
#include "ns3d_internal.h"

void ns3d__enforce_velocity_bc(NS3D_Grid *g, double *u, double *v, double *w) {
    int nx = g->nx, ny = g->ny, nz = g->nz;

    for (int k = 1; k <= nz; k++)
        for (int j = 1; j <= ny; j++)
            for (int i = 1; i <= nx; i++) {
                if (!NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                u[idx] = 0.0; v[idx] = 0.0; w[idx] = 0.0;
            }

    /* Closed-box outer walls: mirror the ghost layer (no-slip at the six domain faces). */
    for (int k = 0; k <= nz + 1; k++)
        for (int j = 0; j <= ny + 1; j++) {
            u[NS3D_IDX(g, 0, j, k)] = -u[NS3D_IDX(g, 1, j, k)];
            v[NS3D_IDX(g, 0, j, k)] = -v[NS3D_IDX(g, 1, j, k)];
            w[NS3D_IDX(g, 0, j, k)] = -w[NS3D_IDX(g, 1, j, k)];
            u[NS3D_IDX(g, nx + 1, j, k)] = -u[NS3D_IDX(g, nx, j, k)];
            v[NS3D_IDX(g, nx + 1, j, k)] = -v[NS3D_IDX(g, nx, j, k)];
            w[NS3D_IDX(g, nx + 1, j, k)] = -w[NS3D_IDX(g, nx, j, k)];
        }
    for (int k = 0; k <= nz + 1; k++)
        for (int i = 0; i <= nx + 1; i++) {
            u[NS3D_IDX(g, i, 0, k)] = -u[NS3D_IDX(g, i, 1, k)];
            v[NS3D_IDX(g, i, 0, k)] = -v[NS3D_IDX(g, i, 1, k)];
            w[NS3D_IDX(g, i, 0, k)] = -w[NS3D_IDX(g, i, 1, k)];
            u[NS3D_IDX(g, i, ny + 1, k)] = -u[NS3D_IDX(g, i, ny, k)];
            v[NS3D_IDX(g, i, ny + 1, k)] = -v[NS3D_IDX(g, i, ny, k)];
            w[NS3D_IDX(g, i, ny + 1, k)] = -w[NS3D_IDX(g, i, ny, k)];
        }
    for (int j = 0; j <= ny + 1; j++)
        for (int i = 0; i <= nx + 1; i++) {
            u[NS3D_IDX(g, i, j, 0)] = -u[NS3D_IDX(g, i, j, 1)];
            v[NS3D_IDX(g, i, j, 0)] = -v[NS3D_IDX(g, i, j, 1)];
            w[NS3D_IDX(g, i, j, 0)] = -w[NS3D_IDX(g, i, j, 1)];
            u[NS3D_IDX(g, i, j, nz + 1)] = -u[NS3D_IDX(g, i, j, nz)];
            v[NS3D_IDX(g, i, j, nz + 1)] = -v[NS3D_IDX(g, i, j, nz)];
            w[NS3D_IDX(g, i, j, nz + 1)] = -w[NS3D_IDX(g, i, j, nz)];
        }
}
