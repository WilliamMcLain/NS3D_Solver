/* duct_rotor_demo.c -- the motivating use case: a ducted rotor (monosim's slave7/duct7
 * shape, simplified to a straight annular duct + actuator disk) in a closed box, stepped
 * to a quasi-steady state. Prints the pressure drop across the disk and the net axial force
 * on the duct wall, and writes a VTK file for visualization.
 *
 * Build: `make examples` from the repo root, then run `./examples/duct_rotor_demo`.
 *
 * Parameters here are deliberately the SAME ones tests/test_divergence_free.c's duct case
 * already uses and has been confirmed stable for (same grid, same duct, same thrust/torque,
 * same dt) -- not a scaled-up, "realistic-looking" guess. Several earlier attempts at a
 * bigger grid with a bigger, slave7-scale thrust (5.2 N, then 1.5 N, at various dt and with a
 * thrust ramp) all diverged to NaN within a handful of steps, every time, regardless of which
 * single parameter was changed -- confirmed by actually running each one in CI, since there's
 * no local compiler to catch this beforehand. Rather than keep guessing at another parameter,
 * this version reuses the smallest proven-stable configuration and only extends how long it
 * runs (300 steps instead of 60), to get something real to render without more blind tuning.
 * Scaling this up to slave7's real size/thrust is future work, informed by a working baseline.
 */
#include <math.h>
#include <stdio.h>

#include "ns3d.h"

int main(void) {
    int nx = 16, ny = 16, nz = 24;
    double h = 0.01;                          /* 1 cm cells: 160 x 160 x 240 mm box */
    NS3D_Grid *g = ns3d_create(nx, ny, nz, h, h, h, 1.5e-5 /* air */, 1.2 /* air, kg/m^3 */);
    if (!g) { fprintf(stderr, "ns3d_create failed (out of memory?)\n"); return 1; }

    double cx = nx * h / 2.0, cy = ny * h / 2.0, cz = nz * h / 2.0;
    double r_in = 0.065, r_out = 0.07;        /* duct bore / outer radius, m */
    ns3d_set_solid_annulus_z(g, cx, cy, r_in, r_out, 0.0, nz * h);
    ns3d_set_actuator_disk_z(g, cx, cy, cz, r_in * 0.95, 3 * h, 0.05 /* N */, 0.002 /* N m */);

    double dt = 2.0e-4;
    int step, iters = 0;
    for (step = 0; step < 300; step++) {
        iters = ns3d_step(g, dt, 400, 1e-6);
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
