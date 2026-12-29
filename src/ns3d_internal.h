/* ns3d_internal.h -- layout shared by the .c files. Not part of the public API (ns3d.h). */
#ifndef NS3D_INTERNAL_H
#define NS3D_INTERNAL_H

#include "ns3d.h"

/* Every field array is (nx+2) x (ny+2) x (nz+2): a 1-cell ghost layer all around the
 * nx*ny*nz interior, so a 7-point stencil never needs a bounds check. Index order is
 * x-fastest, matching how ns3d_export_vtk and ns3d_sample_velocity read it back. */
#define NS3D_NXG(g) ((g)->nx + 2)
#define NS3D_NYG(g) ((g)->ny + 2)
#define NS3D_NZG(g) ((g)->nz + 2)

/* i,j,k in [0, nx+1] x [0, ny+1] x [0, nz+1]; i=0/nx+1 etc. are ghost cells. Same formula as
 * the public ns3d_index() (ns3d_grid.c) -- defined once there, used as a macro here only to
 * avoid a function-call per stencil access in hot loops. */
#define NS3D_IDX(g, i, j, k) \
    (((size_t)(k)) * NS3D_NYG(g) * NS3D_NXG(g) + ((size_t)(j)) * NS3D_NXG(g) + ((size_t)(i)))

#define NS3D_NCELLS(g) (((size_t)NS3D_NXG(g)) * NS3D_NYG(g) * NS3D_NZG(g))

/* Interior-cell (i,j,k) -> its center coordinate, in the (0,0,0)-corner frame ns3d.h
 * documents on the geometry setters. i here is the *interior* index, 1..nx. */
#define NS3D_CX(g, i) (((i) - 0.5) * (g)->dx)
#define NS3D_CY(g, j) (((j) - 0.5) * (g)->dy)
#define NS3D_CZ(g, k) (((k) - 0.5) * (g)->dz)

#define NS3D_SOLID(g, i, j, k) ((g)->solid[NS3D_IDX(g, i, j, k)])

#define NS3D_MIN(a, b) ((a) < (b) ? (a) : (b))
#define NS3D_MAX(a, b) ((a) > (b) ? (a) : (b))
#define NS3D_CLAMP(x, lo, hi) NS3D_MAX(lo, NS3D_MIN(hi, x))

/* Zero velocity in every solid cell and in the ghost layer's outward-facing walls (closed
 * domain: no inflow/outflow boundary, the grid edges act like solid walls too). Shared by
 * the advection/diffusion step and the projection step, both of which must re-enforce it
 * after modifying u/v/w. */
void ns3d__enforce_velocity_bc(NS3D_Grid *g, double *u, double *v, double *w);

/* Discrete Laplacian of a cell-centered scalar field at the ghost-inclusive index (i,j,k),
 * central difference, Neumann (zero-gradient) at solid/domain faces -- i.e. the matrix-free
 * application of the Poisson operator A used by the Conjugate Gradient solve in
 * ns3d_poisson.c. Exposed here (not static) so tests can check it directly. */
double ns3d__laplacian_at(const NS3D_Grid *g, const double *field, int i, int j, int k);

/* Same Neumann "mirror the center instead of a missing/solid neighbor" rule the Laplacian
 * uses, exposed so ns3d_project.c's pressure-gradient correction stays consistent with it. */
double ns3d__scalar_neighbor_or_mirror(const NS3D_Grid *g, const double *field,
                                        int i, int j, int k, double center);

/* Apply A (the same discrete Laplacian operator, Neumann at solid/domain boundary) to every
 * fluid cell of `in`, writing into `out` (ghost layer left untouched by the caller's own
 * boundary pass, done inside this function for Neumann consistency). */
void ns3d__apply_laplacian(const NS3D_Grid *g, const double *in, double *out);

/* advection + diffusion: in ns3d_advect_diffuse.c */
void ns3d__advect_diffuse(NS3D_Grid *g, double dt);

/* pressure Poisson solve (Conjugate Gradient): in ns3d_poisson.c. Returns iterations used,
 * or -iterations if it did not converge to `tol` (relative residual) within `max_iter`. */
int ns3d__poisson_solve(NS3D_Grid *g, double dt, int max_iter, double tol);

/* projection: in ns3d_project.c */
void ns3d__project(NS3D_Grid *g, double dt);

#endif /* NS3D_INTERNAL_H */
