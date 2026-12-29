/* ns3d_laplacian.c -- the discrete Poisson operator A, applied matrix-free.
 *
 * A is never assembled as a dense or even sparse matrix: for an n = nx*ny*nz grid, A is
 * n x n, and even a modest 64^3 grid has n = 262144, an 8 GB dense matrix in doubles. Every
 * production 3D solver (and every textbook one past toy grid sizes) applies A as a stencil
 * operator instead -- this *is* the matrix-vector product A*x, just computed without storing
 * A, which is the only way a Conjugate-Gradient Poisson solve (see ns3d_poisson.c) is
 * tractable in 3D. tests/test_dense_small.c validates this stencil against an explicitly
 * assembled dense matrix on a small grid, where storing A is still cheap, so the matrix-free
 * path is checked against literal matrix math rather than just asserted equivalent.
 *
 * Neumann (zero-gradient) boundary: at the outer domain walls and at solid cells, the
 * operator mirrors the center value in place of the missing/solid neighbor, which is the
 * standard discretization of dp/dn = 0 at a closed boundary.
 */
#include "ns3d_internal.h"

double ns3d__scalar_neighbor_or_mirror(const NS3D_Grid *g, const double *field,
                                        int i, int j, int k, double center) {
    if (i < 1 || i > g->nx || j < 1 || j > g->ny || k < 1 || k > g->nz) return center;
    if (NS3D_SOLID(g, i, j, k)) return center;
    return field[NS3D_IDX(g, i, j, k)];
}

double ns3d__laplacian_at(const NS3D_Grid *g, const double *field, int i, int j, int k) {
    double c = field[NS3D_IDX(g, i, j, k)];
    double xm = ns3d__scalar_neighbor_or_mirror(g, field, i - 1, j, k, c);
    double xp = ns3d__scalar_neighbor_or_mirror(g, field, i + 1, j, k, c);
    double ym = ns3d__scalar_neighbor_or_mirror(g, field, i, j - 1, k, c);
    double yp = ns3d__scalar_neighbor_or_mirror(g, field, i, j + 1, k, c);
    double zm = ns3d__scalar_neighbor_or_mirror(g, field, i, j, k - 1, c);
    double zp = ns3d__scalar_neighbor_or_mirror(g, field, i, j, k + 1, c);
    double dx2 = g->dx * g->dx, dy2 = g->dy * g->dy, dz2 = g->dz * g->dz;
    return (xp - 2.0 * c + xm) / dx2 + (yp - 2.0 * c + ym) / dy2 + (zp - 2.0 * c + zm) / dz2;
}

void ns3d__apply_laplacian(const NS3D_Grid *g, const double *in, double *out) {
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                size_t idx = NS3D_IDX(g, i, j, k);
                out[idx] = NS3D_SOLID(g, i, j, k) ? 0.0 : ns3d__laplacian_at(g, in, i, j, k);
            }
}
