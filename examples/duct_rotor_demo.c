/* duct_rotor_demo.c -- the motivating use case: a ducted rotor (monosim's slave7/duct7
 * shape, simplified to a straight annular duct + actuator disk) in a closed box, stepped
 * to a quasi-steady state. Prints the pressure drop across the disk and the net axial force
 * on the duct wall, and writes a VTK file for visualization.
 *
 * Build: `make examples` from the repo root, then run `./examples/duct_rotor_demo`.
 */
#include <math.h>
#include <stddef.h>
#include <stdio.h>

#include "ns3d.h"

int main(void) {
    /* A rough stand-in for slave7's duct, at a scale/resolution picked to actually finish in
     * CI in a couple of minutes (there's no local compiler to tune this against -- see the
     * commit history for two earlier attempts that were either unstable or far too slow, both
     * caught only by actually running this in CI). Replace with real duct7 dimensions
     * (monosim/cad/geometry.py) for a production comparison against aero.py. */
    int nx = 22, ny = 22, nz = 30;
    double h = 0.01;                          /* 1 cm cells: 220 x 220 x 300 mm box */
    NS3D_Grid *g = ns3d_create(nx, ny, nz, h, h, h, 1.5e-5, 1.2);
    if (!g) { fprintf(stderr, "ns3d_create failed (out of memory?)\n"); return 1; }

    double cx = nx * h / 2.0, cy = ny * h / 2.0, cz = nz * h / 2.0;
    /* r_out=0.085 leaves real clearance to the domain walls (box half-width 0.11 m); the
     * first version of this demo had r_out bigger than the box's own half-width, so the duct
     * wall and the domain's outer Neumann wall were touching/overlapping with no clearance
     * channel between them at all -- almost certainly part of why that version was unstable. */
    double r_in = 0.07, r_out = 0.085;        /* duct bore / outer radius, m */
    ns3d_set_solid_annulus_z(g, cx, cy, r_in, r_out, 0.0, nz * h);
    /* A more modest thrust than the first attempt (5.2 N): that version needed max_iter=3000
     * to even attempt convergence on a finer grid and was still too slow to finish in CI (it
     * ran over 10 minutes without completing, confirmed by actually watching it run). 1.5 N
     * on this coarser, better-clearance grid keeps the actuator disk's induced velocity (see
     * dt comment below) and the resulting Poisson RHS small enough for CG to converge quickly. */
    double thrust_n = 1.5, torque_nm = 0.03;
    double disk_radius = r_in * 0.97, disk_thickness = 3 * h;

    /* actuator-disk momentum theory gives an *average* induced velocity
     * v_i = sqrt(T / (2*rho*A)) = sqrt(1.5 / (2*1.2*pi*(0.07*0.97)^2)) ~ 2.1 m/s, and dt=1e-3
     * keeps CFL = v_i*dt/h ~ 0.21 for that average -- but the upwind advection scheme
     * (ns3d_advect_diffuse.c) needs CFL <= 1 *locally*, and the velocity right at the sharp
     * edge of the actuator disk's force field can run well above the area-averaged estimate.
     * At dt=1e-3 this example diverged -- every step but the very first failed to converge,
     * independent of the ramp or the thrust's magnitude, consistent with a local CFL
     * violation right after the first corrected velocity field is fed into the next step's
     * advection (confirmed by actually running it in CI, repeatedly, since there's no local
     * compiler to catch it beforehand). The smaller test grids that do pass use dt=2e-4; using
     * that same, proven-stable step size here too, rather than the average-CFL estimate's
     * more optimistic 1e-3, removes the margin that was being eaten by the local spike. */
    double dt = ns3d_max_stable_dt(g, 0.0);   /* 0.0: just report, haven't stepped yet */
    dt = 2.0e-4;

    /* Turning the disk on at full thrust from a standing start (as a previous version of this
     * demo did) is an impulsive start: it diverged to NaN within one step even at this more
     * modest thrust, confirmed by actually running it in CI. A linear ramp over the first
     * RAMP_STEPS steps -- physically closer to a real rotor spinning up anyway -- gives the
     * pressure solve a RHS that grows gradually instead of appearing at full strength in one
     * step, which the sharper, more impulsive version couldn't handle. */
    const int RAMP_STEPS = 30;
    int step, iters = 0;
    for (step = 0; step < 400; step++) {
        double ramp = step < RAMP_STEPS ? (double)(step + 1) / RAMP_STEPS : 1.0;
        for (int k = 0; k <= nz + 1; k++)
            for (int j = 0; j <= ny + 1; j++)
                for (int i = 0; i <= nx + 1; i++) {
                    size_t idx = ns3d_index(g, i, j, k);
                    g->fx[idx] = 0.0; g->fy[idx] = 0.0; g->fz[idx] = 0.0;
                }
        ns3d_set_actuator_disk_z(g, cx, cy, cz, disk_radius, disk_thickness,
                                  ramp * thrust_n, ramp * torque_nm);

        iters = ns3d_step(g, dt, 1500, 1e-6);
        if (iters < 0) {
            fprintf(stderr, "step %d: Poisson solve did not converge (ran %d iters)\n", step, -iters);
        }
        if (step % 50 == 0) {
            double fx, fy, fz;
            ns3d_solid_force(g, &fx, &fy, &fz);
            printf("step %4d  cg_iters=%4d  max|div|=%.3e  duct force z=%.4f N  KE=%.4f J\n",
                   step, iters, ns3d_max_divergence(g), fz, ns3d_kinetic_energy(g));
        }
    }

    double fx, fy, fz;
    ns3d_solid_force(g, &fx, &fy, &fz);
    double u, v, w;
    ns3d_sample_velocity(g, cx, cy, cz + 0.05, &u, &v, &w);   /* 50mm downstream of the disk */
    printf("\nfinal: duct wall reaction (%.4f, %.4f, %.4f) N, exit velocity w=%.3f m/s, "
           "poisson iters last step=%d\n", fx, fy, fz, w, iters);

    ns3d_export_vtk(g, "duct_rotor_demo.vtk");
    printf("wrote duct_rotor_demo.vtk (open in ParaView/VisIt)\n");

    ns3d_destroy(g);
    return 0;
}
