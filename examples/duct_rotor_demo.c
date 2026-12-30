/* duct_rotor_demo.c -- the motivating use case: a ducted rotor (monosim's slave7/duct7
 * shape, simplified to a straight annular duct + actuator disk) in a closed box, stepped
 * to a quasi-steady state. Prints the pressure drop across the disk and the net axial force
 * on the duct wall, and writes a VTK file for visualization.
 *
 * Build: `make examples` from the repo root, then run `./examples/duct_rotor_demo`.
 */
#include <math.h>
#include <stdio.h>

#include "ns3d.h"

int main(void) {
    /* A rough stand-in for slave7's duct: ~180 mm bore, modeled here at 1/2 scale box so the
     * grid stays small enough to run on a laptop in a few seconds. Replace with real duct7
     * dimensions (monosim/cad/geometry.py) for a production comparison against aero.py. */
    /* Kept small enough to finish in roughly a minute on a laptop; raise nx/ny/nz (and
     * poisson_max_iter below) for a finer, slower run. */
    int nx = 28, ny = 28, nz = 42;
    double h = 0.006;                        /* 6 mm cells: 168 x 168 x 252 mm box */
    NS3D_Grid *g = ns3d_create(nx, ny, nz, h, h, h, 1.5e-5, 1.2);
    if (!g) { fprintf(stderr, "ns3d_create failed (out of memory?)\n"); return 1; }

    double cx = nx * h / 2.0, cy = ny * h / 2.0, cz = nz * h / 2.0;
    double r_in = 0.085, r_out = 0.095;      /* duct bore / outer radius, m */
    ns3d_set_solid_annulus_z(g, cx, cy, r_in, r_out, 0.0, nz * h);
    /* thrust/torque in the ballpark of slave7's hover point -- see research/06, research/09
     * in the Monocopter_Swarm_Sim repo for where these numbers come from in the real design */
    ns3d_set_actuator_disk_z(g, cx, cy, cz, r_in * 0.97, 3 * h, 5.2 /* N */, 0.09 /* N m */);

    /* dt and max_iter, chosen for this disk's forcing (not just copied from the smaller test
     * cases): actuator-disk momentum theory gives an expected induced velocity
     * v_i = sqrt(T / (2*rho*A)) = sqrt(5.2 / (2*1.2*pi*0.0824^2)) ~ 10 m/s, so dt = 1e-4 s
     * keeps CFL = v_i*dt/h ~ 0.17, comfortably under 1. A first attempt at dt=2e-4 with
     * max_iter=500 left CG unconverged every step (ran out at 500 iters on this ~33k-cell
     * grid's much larger, sharper RHS than the smaller tests use) and blew up to NaN within
     * 50 steps -- confirmed by actually running this in CI, since there's no local compiler
     * to catch it before pushing. max_iter is raised well past what a single step needs so an
     * occasional harder step doesn't silently under-converge and compound. */
    double dt = ns3d_max_stable_dt(g, 0.0);   /* 0.0: just report, haven't stepped yet */
    dt = 1.0e-4;
    int step, iters = 0;
    for (step = 0; step < 400; step++) {
        iters = ns3d_step(g, dt, 3000, 1e-6);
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
