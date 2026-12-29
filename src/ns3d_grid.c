/* ns3d_grid.c -- lifecycle, geometry setup, and diagnostics. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ns3d_internal.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

size_t ns3d_index(const NS3D_Grid *g, int i, int j, int k) {
    return NS3D_IDX(g, i, j, k);
}

static double *ns3d__alloc_field(const NS3D_Grid *g) {
    size_t n = NS3D_NCELLS(g);
    double *p = (double *)calloc(n, sizeof(double));
    return p;
}

NS3D_Grid *ns3d_create(int nx, int ny, int nz, double dx, double dy, double dz,
                        double nu, double rho) {
    if (nx <= 0 || ny <= 0 || nz <= 0 || dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return NULL;
    NS3D_Grid *g = (NS3D_Grid *)calloc(1, sizeof(NS3D_Grid));
    if (!g) return NULL;
    g->nx = nx; g->ny = ny; g->nz = nz;
    g->dx = dx; g->dy = dy; g->dz = dz;
    g->nu = nu; g->rho = rho;

    size_t n = NS3D_NCELLS(g);
    g->u = ns3d__alloc_field(g); g->v = ns3d__alloc_field(g); g->w = ns3d__alloc_field(g);
    g->p = ns3d__alloc_field(g);
    g->fx = ns3d__alloc_field(g); g->fy = ns3d__alloc_field(g); g->fz = ns3d__alloc_field(g);
    g->u_star = ns3d__alloc_field(g); g->v_star = ns3d__alloc_field(g); g->w_star = ns3d__alloc_field(g);
    g->div = ns3d__alloc_field(g);
    g->cg_r = ns3d__alloc_field(g); g->cg_d = ns3d__alloc_field(g); g->cg_q = ns3d__alloc_field(g);
    g->solid = (unsigned char *)calloc(n, sizeof(unsigned char));

    if (!g->u || !g->v || !g->w || !g->p || !g->fx || !g->fy || !g->fz ||
        !g->u_star || !g->v_star || !g->w_star || !g->div ||
        !g->cg_r || !g->cg_d || !g->cg_q || !g->solid) {
        ns3d_destroy(g);
        return NULL;
    }
    return g;
}

void ns3d_destroy(NS3D_Grid *g) {
    if (!g) return;
    free(g->u); free(g->v); free(g->w); free(g->p);
    free(g->fx); free(g->fy); free(g->fz);
    free(g->u_star); free(g->v_star); free(g->w_star);
    free(g->div); free(g->cg_r); free(g->cg_d); free(g->cg_q);
    free(g->solid);
    free(g);
}

void ns3d_reset(NS3D_Grid *g) {
    size_t n = NS3D_NCELLS(g);
    memset(g->u, 0, n * sizeof(double));
    memset(g->v, 0, n * sizeof(double));
    memset(g->w, 0, n * sizeof(double));
    memset(g->p, 0, n * sizeof(double));
    memset(g->fx, 0, n * sizeof(double));
    memset(g->fy, 0, n * sizeof(double));
    memset(g->fz, 0, n * sizeof(double));
}

/* ---------------------------------------------------------------------- geometry setters */
void ns3d_set_solid_box(NS3D_Grid *g, double x0, double y0, double z0,
                         double x1, double y1, double z1) {
    for (int k = 1; k <= g->nz; k++) {
        double z = NS3D_CZ(g, k);
        if (z < z0 || z > z1) continue;
        for (int j = 1; j <= g->ny; j++) {
            double y = NS3D_CY(g, j);
            if (y < y0 || y > y1) continue;
            for (int i = 1; i <= g->nx; i++) {
                double x = NS3D_CX(g, i);
                if (x < x0 || x > x1) continue;
                NS3D_SOLID(g, i, j, k) = 1;
            }
        }
    }
}

void ns3d_set_solid_cylinder_z(NS3D_Grid *g, double cx, double cy, double r,
                                double z0, double z1) {
    double r2 = r * r;
    for (int k = 1; k <= g->nz; k++) {
        double z = NS3D_CZ(g, k);
        if (z < z0 || z > z1) continue;
        for (int j = 1; j <= g->ny; j++) {
            double dy = NS3D_CY(g, j) - cy;
            for (int i = 1; i <= g->nx; i++) {
                double dx = NS3D_CX(g, i) - cx;
                if (dx * dx + dy * dy <= r2) NS3D_SOLID(g, i, j, k) = 1;
            }
        }
    }
}

void ns3d_set_solid_annulus_z(NS3D_Grid *g, double cx, double cy, double r_in, double r_out,
                               double z0, double z1) {
    double ri2 = r_in * r_in, ro2 = r_out * r_out;
    for (int k = 1; k <= g->nz; k++) {
        double z = NS3D_CZ(g, k);
        if (z < z0 || z > z1) continue;
        for (int j = 1; j <= g->ny; j++) {
            double dy = NS3D_CY(g, j) - cy;
            for (int i = 1; i <= g->nx; i++) {
                double dx = NS3D_CX(g, i) - cx;
                double r2 = dx * dx + dy * dy;
                if (r2 >= ri2 && r2 <= ro2) NS3D_SOLID(g, i, j, k) = 1;
            }
        }
    }
}

/* Actuator disk: a uniform axial pressure jump (thrust) and a swirling tangential force
 * (torque), spread as a body force (N/m^3) over the disk's volume. This is the standard
 * substitute for a spinning blade on a grid that does not move with it: the real rotor
 * exchanges momentum with the flow over one revolution much faster than the flow itself
 * changes, so time-averaging it into a steady body force over the swept disk is a common,
 * well-established approximation (the same "actuator disk" idea behind classical momentum
 * theory, which monosim/aero.py already uses in reduced-order form -- see README.md). It is
 * not a model of the unsteady blade-passing loads; see README's "Coupling the rotor" and
 * "Scope and limitations" for what this does and does not capture. */
void ns3d_set_actuator_disk_z(NS3D_Grid *g, double cx, double cy, double cz,
                               double radius, double thickness,
                               double thrust_n, double torque_nm) {
    double z0 = cz - thickness / 2.0, z1 = cz + thickness / 2.0;
    double vol = M_PI * radius * radius * thickness;
    if (vol <= 0.0) return;
    double fz_density = thrust_n / vol;                  /* N/m^3, along +z */
    double r2max = radius * radius;
    for (int k = 1; k <= g->nz; k++) {
        double z = NS3D_CZ(g, k);
        if (z < z0 || z > z1) continue;
        for (int j = 1; j <= g->ny; j++) {
            double dy = NS3D_CY(g, j) - cy;
            for (int i = 1; i <= g->nx; i++) {
                double dx = NS3D_CX(g, i) - cx;
                double r2 = dx * dx + dy * dy;
                if (r2 > r2max || NS3D_SOLID(g, i, j, k)) continue;
                double r = sqrt(r2);
                size_t idx = NS3D_IDX(g, i, j, k);
                g->fz[idx] += fz_density;
                if (r > 1e-9 && torque_nm != 0.0) {
                    /* Tangential force density at radius r that integrates (over the disk)
                     * to the commanded torque: dF_t(r) = torque * r / Ipolar_density, with
                     * the disk's polar second moment Ipolar = integral r^2 dA over the disk
                     * (area), so per-unit-volume force density is torque*r / (Ipolar*thickness). */
                    double area_polar = M_PI * r2max * r2max / 2.0;   /* integral r^2 dA, disk */
                    double ft = torque_nm * r / (area_polar * thickness);
                    g->fx[idx] += -ft * (dy / r);
                    g->fy[idx] += ft * (dx / r);
                }
            }
        }
    }
}

/* ---------------------------------------------------------------------- diagnostics */
double ns3d_max_stable_dt(const NS3D_Grid *g, double cfl_safety) {
    double umax = 1e-12, vmax = 1e-12, wmax = 1e-12;
    size_t n = NS3D_NCELLS(g);
    for (size_t idx = 0; idx < n; idx++) {
        double au = fabs(g->u[idx]), av = fabs(g->v[idx]), aw = fabs(g->w[idx]);
        if (au > umax) umax = au;
        if (av > vmax) vmax = av;
        if (aw > wmax) wmax = aw;
    }
    double dt_cfl = NS3D_MIN(g->dx / umax, NS3D_MIN(g->dy / vmax, g->dz / wmax));
    double h2min = NS3D_MIN(g->dx * g->dx, NS3D_MIN(g->dy * g->dy, g->dz * g->dz));
    double dt_diff = (g->nu > 0.0) ? (h2min / (6.0 * g->nu)) : 1e18;   /* explicit diffusion limit */
    double dt = NS3D_MIN(dt_cfl, dt_diff);
    return cfl_safety * dt;
}

double ns3d_max_divergence(const NS3D_Grid *g) {
    /* Backward difference per axis, matching the divergence operator ns3d_poisson.c actually
     * drives toward zero (see the comment there) -- not the symmetric central difference,
     * which measures a different, wider-stencil quantity the projection step never targets. */
    double maxd = 0.0;
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                double dudx = (g->u[idx] - g->u[NS3D_IDX(g, i - 1, j, k)]) / g->dx;
                double dvdy = (g->v[idx] - g->v[NS3D_IDX(g, i, j - 1, k)]) / g->dy;
                double dwdz = (g->w[idx] - g->w[NS3D_IDX(g, i, j, k - 1)]) / g->dz;
                double d = fabs(dudx + dvdy + dwdz);
                if (d > maxd) maxd = d;
            }
    return maxd;
}

double ns3d_kinetic_energy(const NS3D_Grid *g) {
    double cell_vol = g->dx * g->dy * g->dz;
    double e = 0.0;
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t idx = NS3D_IDX(g, i, j, k);
                double u = g->u[idx], v = g->v[idx], w = g->w[idx];
                e += 0.5 * g->rho * (u * u + v * v + w * w) * cell_vol;
            }
    return e;
}

void ns3d_sample_velocity(const NS3D_Grid *g, double x, double y, double z,
                           double *u_out, double *v_out, double *w_out) {
    /* trilinear interpolation in the ghost-inclusive index space; interior cell i has its
     * center at NS3D_CX(g,i), so fractional index fi solves NS3D_CX(g,fi) == x. */
    double fi = x / g->dx + 0.5;
    double fj = y / g->dy + 0.5;
    double fk = z / g->dz + 0.5;
    fi = NS3D_CLAMP(fi, 0.5, g->nx + 0.5);
    fj = NS3D_CLAMP(fj, 0.5, g->ny + 0.5);
    fk = NS3D_CLAMP(fk, 0.5, g->nz + 0.5);
    int i0 = (int)floor(fi), j0 = (int)floor(fj), k0 = (int)floor(fk);
    int i1 = NS3D_MIN(i0 + 1, g->nx + 1), j1 = NS3D_MIN(j0 + 1, g->ny + 1), k1 = NS3D_MIN(k0 + 1, g->nz + 1);
    double tx = fi - i0, ty = fj - j0, tz = fk - k0;

    const double *fields[3] = {g->u, g->v, g->w};
    double *outs[3] = {u_out, v_out, w_out};
    for (int c = 0; c < 3; c++) {
        const double *f = fields[c];
        double c00 = f[NS3D_IDX(g, i0, j0, k0)] * (1 - tx) + f[NS3D_IDX(g, i1, j0, k0)] * tx;
        double c10 = f[NS3D_IDX(g, i0, j1, k0)] * (1 - tx) + f[NS3D_IDX(g, i1, j1, k0)] * tx;
        double c01 = f[NS3D_IDX(g, i0, j0, k1)] * (1 - tx) + f[NS3D_IDX(g, i1, j0, k1)] * tx;
        double c11 = f[NS3D_IDX(g, i0, j1, k1)] * (1 - tx) + f[NS3D_IDX(g, i1, j1, k1)] * tx;
        double c0 = c00 * (1 - ty) + c10 * ty;
        double c1 = c01 * (1 - ty) + c11 * ty;
        *(outs[c]) = c0 * (1 - tz) + c1 * tz;
    }
}

void ns3d_solid_force(const NS3D_Grid *g, double *fx_out, double *fy_out, double *fz_out) {
    /* Sum, over every fluid cell face adjacent to a solid cell, the pressure force on that
     * face plus the viscous shear implied by the no-slip velocity gradient across it. The
     * reaction on the solid is the negative of the force the solid exerts on the fluid. */
    double Fx = 0.0, Fy = 0.0, Fz = 0.0;
    double Ax = g->dy * g->dz, Ay = g->dx * g->dz, Az = g->dx * g->dy;
    for (int k = 1; k <= g->nz; k++)
        for (int j = 1; j <= g->ny; j++)
            for (int i = 1; i <= g->nx; i++) {
                if (NS3D_SOLID(g, i, j, k)) continue;
                size_t c = NS3D_IDX(g, i, j, k);
                double pc = g->p[c];
                /* -x neighbor solid: fluid pressure pushes in +x on the solid face. */
                if (NS3D_SOLID(g, i - 1, j, k)) {
                    Fx += pc * Ax;
                    Fx += g->rho * g->nu * (g->u[c] - g->u[NS3D_IDX(g, i - 1, j, k)]) / g->dx * Ax;
                }
                if (NS3D_SOLID(g, i + 1, j, k)) {
                    Fx -= pc * Ax;
                    Fx -= g->rho * g->nu * (g->u[NS3D_IDX(g, i + 1, j, k)] - g->u[c]) / g->dx * Ax;
                }
                if (NS3D_SOLID(g, i, j - 1, k)) {
                    Fy += pc * Ay;
                    Fy += g->rho * g->nu * (g->v[c] - g->v[NS3D_IDX(g, i, j - 1, k)]) / g->dy * Ay;
                }
                if (NS3D_SOLID(g, i, j + 1, k)) {
                    Fy -= pc * Ay;
                    Fy -= g->rho * g->nu * (g->v[NS3D_IDX(g, i, j + 1, k)] - g->v[c]) / g->dy * Ay;
                }
                if (NS3D_SOLID(g, i, j, k - 1)) {
                    Fz += pc * Az;
                    Fz += g->rho * g->nu * (g->w[c] - g->w[NS3D_IDX(g, i, j, k - 1)]) / g->dz * Az;
                }
                if (NS3D_SOLID(g, i, j, k + 1)) {
                    Fz -= pc * Az;
                    Fz -= g->rho * g->nu * (g->w[NS3D_IDX(g, i, j, k + 1)] - g->w[c]) / g->dz * Az;
                }
            }
    *fx_out = -Fx; *fy_out = -Fy; *fz_out = -Fz;   /* reaction on the solid */
}

int ns3d_export_vtk(const NS3D_Grid *g, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    int nx = g->nx, ny = g->ny, nz = g->nz;
    fprintf(f, "# vtk DataFile Version 3.0\nns3d output\nASCII\nDATASET STRUCTURED_POINTS\n");
    fprintf(f, "DIMENSIONS %d %d %d\n", nx, ny, nz);
    fprintf(f, "ORIGIN %.6g %.6g %.6g\n", g->dx * 0.5, g->dy * 0.5, g->dz * 0.5);
    fprintf(f, "SPACING %.6g %.6g %.6g\n", g->dx, g->dy, g->dz);
    fprintf(f, "POINT_DATA %d\n", nx * ny * nz);
    fprintf(f, "SCALARS pressure double 1\nLOOKUP_TABLE default\n");
    for (int k = 1; k <= nz; k++)
        for (int j = 1; j <= ny; j++)
            for (int i = 1; i <= nx; i++)
                fprintf(f, "%.6g\n", g->p[NS3D_IDX(g, i, j, k)]);
    fprintf(f, "SCALARS solid double 1\nLOOKUP_TABLE default\n");
    for (int k = 1; k <= nz; k++)
        for (int j = 1; j <= ny; j++)
            for (int i = 1; i <= nx; i++)
                fprintf(f, "%.6g\n", (double)NS3D_SOLID(g, i, j, k));
    fprintf(f, "VECTORS velocity double\n");
    for (int k = 1; k <= nz; k++)
        for (int j = 1; j <= ny; j++)
            for (int i = 1; i <= nx; i++) {
                size_t idx = NS3D_IDX(g, i, j, k);
                fprintf(f, "%.6g %.6g %.6g\n", g->u[idx], g->v[idx], g->w[idx]);
            }
    fclose(f);
    return 0;
}
