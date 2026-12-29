/* ns3d.h -- a small C library for 3D incompressible Navier-Stokes on a fixed Cartesian grid.
 *
 * Method: Chorin's projection method on a collocated grid.
 *   1. Tentative velocity from momentum: advection (upwind) + diffusion (central) + body force.
 *   2. Pressure Poisson equation, solved with matrix-free Conjugate Gradient against the
 *      discrete Laplacian operator (the "coupling" between momentum and incompressibility).
 *   3. Projection: subtract the pressure gradient so the field becomes divergence-free --
 *      this step is the discrete Helmholtz decomposition theorem: any vector field splits
 *      into a solenoidal (divergence-free) part and an irrotational (gradient) part; the
 *      tentative velocity's irrotational part is exactly what the pressure removes.
 *
 * Scope, by design (see README.md "Scope and limitations"):
 *   - Fixed/prescribed geometry only: solid cells (duct walls, a rotor's swept disk) are
 *     given as a static mask. There is no two-way fluid-structure interaction -- the rotor
 *     is represented as a momentum source (an actuator disk), not a moving mesh boundary.
 *   - Collocated grid (not a staggered MAC grid). Simpler and easier to get right, at the
 *     cost of needing an explicit pressure-gradient averaging step to avoid checkerboard
 *     pressure modes (see ns3d_project.c). A staggered-grid rewrite is a natural next step
 *     if this needs production-grade accuracy.
 *   - Explicit (forward Euler) time stepping for advection/diffusion: simple and correct to
 *     reason about, at the cost of a CFL/diffusion stability limit the caller must respect
 *     (ns3d_max_stable_dt() computes it).
 */
#ifndef NS3D_H
#define NS3D_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int nx, ny, nz;              /* interior cell counts (ghost layer is implicit, see src) */
    double dx, dy, dz;           /* cell size, m */
    double nu;                   /* kinematic viscosity, m^2/s */
    double rho;                  /* density, kg/m^3 */

    /* Cell-centered fields, flattened (nx+2)*(ny+2)*(nz+2) with a 1-cell ghost layer on
     * every side (index with NS3D_IDX, see ns3d_internal.h). All owned by the grid. */
    double *u, *v, *w;           /* velocity components */
    double *p;                   /* pressure */
    double *fx, *fy, *fz;        /* body force per unit volume (e.g. the actuator disk) */
    unsigned char *solid;        /* 1 = solid (no-slip, zero velocity), 0 = fluid */

    /* scratch buffers, owned by the grid, reused every step */
    double *u_star, *v_star, *w_star;
    double *div;
    double *cg_r, *cg_d, *cg_q;
} NS3D_Grid;

/* --- raw field access ----------------------------------------------------------------------
 * u/v/w/p/fx/fy/fz/solid are flat (nx+2)*(ny+2)*(nz+2) arrays with a 1-cell ghost layer on
 * every side (so i,j,k run 0..nx+1, 0..ny+1, 0..nz+1; the interior is 1..nx, 1..ny, 1..nz).
 * ns3d_index() is the one place that layout is defined for callers who want direct access
 * instead of ns3d_sample_velocity()'s interpolation. */
size_t ns3d_index(const NS3D_Grid *g, int i, int j, int k);

/* --- lifecycle --------------------------------------------------------------------------- */
NS3D_Grid *ns3d_create(int nx, int ny, int nz, double dx, double dy, double dz,
                        double nu, double rho);
void ns3d_destroy(NS3D_Grid *g);
void ns3d_reset(NS3D_Grid *g);                 /* zero velocity/pressure/force, keep geometry */

/* --- geometry: fixed, prescribed solid boundaries ---------------------------------------- */
/* All coordinates are in the same units as dx/dy/dz, measured from the grid's (0,0,0) corner
 * (i.e. cell (i,j,k)'s center is at ((i+0.5)*dx, (j+0.5)*dy, (k+0.5)*dz)). */
void ns3d_set_solid_box(NS3D_Grid *g, double x0, double y0, double z0,
                         double x1, double y1, double z1);
void ns3d_set_solid_cylinder_z(NS3D_Grid *g, double cx, double cy, double r,
                                double z0, double z1);
/* A hollow tube: solid between r_in and r_out (the duct wall), open bore inside r_in. */
void ns3d_set_solid_annulus_z(NS3D_Grid *g, double cx, double cy, double r_in, double r_out,
                               double z0, double z1);

/* --- the rotor, as a fixed-geometry actuator disk -----------------------------------------
 * A thin disk of radius `radius`, centered at (cx,cy,cz), normal along +z, spanning
 * `thickness` in z. Adds a uniform axial body force (thrust_n / disk_volume) and a swirling
 * tangential body force (torque_nm / disk_volume, about the z axis) to fx/fy/fz inside the
 * disk. This is the standard "actuator disk" substitute for a spinning blade in a fixed-grid
 * solver -- see README.md "Coupling the rotor" for the derivation and its limits. */
void ns3d_set_actuator_disk_z(NS3D_Grid *g, double cx, double cy, double cz,
                               double radius, double thickness,
                               double thrust_n, double torque_nm);

/* --- stepping ------------------------------------------------------------------------------ */
/* Largest dt that keeps the explicit advection/diffusion step stable (CFL and diffusion
 * number both <= 1), given the current velocity field's peak speed. Call before ns3d_step. */
double ns3d_max_stable_dt(const NS3D_Grid *g, double cfl_safety);

/* Advance one step. poisson_max_iter/poisson_tol bound the Conjugate Gradient pressure
 * solve. Returns the number of CG iterations actually used (negative if it did not converge
 * within poisson_max_iter -- the velocity field is still updated, just not exactly
 * divergence-free; check ns3d_max_divergence afterward if that matters to the caller). */
int ns3d_step(NS3D_Grid *g, double dt, int poisson_max_iter, double poisson_tol);

/* Diagnostics */
double ns3d_max_divergence(const NS3D_Grid *g);     /* should be ~0 after a converged step */
double ns3d_kinetic_energy(const NS3D_Grid *g);      /* sum over fluid cells, for monitoring */

/* Trilinear-interpolated velocity at an arbitrary point (clamped to the grid interior). */
void ns3d_sample_velocity(const NS3D_Grid *g, double x, double y, double z,
                           double *u_out, double *v_out, double *w_out);

/* Net force the fluid exerts on all solid cells (pressure + viscous shear on solid faces),
 * useful for reading back duct-wall loads. */
void ns3d_solid_force(const NS3D_Grid *g, double *fx_out, double *fy_out, double *fz_out);

/* Write the current fields to a legacy VTK structured-points file for visualization
 * (ParaView, VisIt, ...). Returns 0 on success. */
int ns3d_export_vtk(const NS3D_Grid *g, const char *path);

#ifdef __cplusplus
}
#endif
#endif /* NS3D_H */
