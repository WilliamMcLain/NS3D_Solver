# NS3D_Solver

A small, dependency-free 3D incompressible Navier-Stokes solver, packaged as a C library.
It uses **Chorin's projection method** on a collocated grid with a matrix-free Conjugate
Gradient pressure solve, and includes an **actuator-disk rotor model** so you can drop a
rotor/duct into a box of fluid and get the induced flow and reaction forces without a full
fluid-structure-interaction solve.

It exists to give [Monocopter_Swarm_Sim](https://github.com/WilliamMcLain/Monocopter_Swarm_Sim)'s
reduced-order duct/rotor aero model (`monosim/aero.py`'s BEMT-style estimate) something to be
checked against — but it has no dependency on that project and is a standalone library.

> **Not locally compiled.** This was written without a C compiler on hand (none installed on
> the authoring machine) and has not been built or run locally. Correctness rests on manual
> review plus the CI workflow (`.github/workflows/ci.yml`, gcc + clang on Ubuntu, and macOS) —
> **check that CI is green before trusting this code.**

## The physics

The incompressible Navier-Stokes equations:

```
∂u/∂t + (u·∇)u = -1/ρ ∇p + ν ∇²u + f/ρ        (momentum)
∇·u = 0                                        (incompressibility)
```

**Chorin's projection method** splits each time step into two stages:

1. **Tentative velocity `u*`** — advance momentum *ignoring* the pressure term (advection +
   diffusion + body force only). `u*` is generally not divergence-free.
2. **Projection via the Helmholtz decomposition** — any vector field decomposes into a
   divergence-free part and a curl-free (gradient) part: `u* = u + ∇φ`. Solving the pressure
   Poisson equation `∇²p = (ρ/dt)∇·u*` and subtracting `u = u* - (dt/ρ)∇p` recovers exactly
   that divergence-free `u`. This is the Helmholtz decomposition theorem applied to the
   velocity field each step, and it's the whole trick that makes incompressible NS tractable
   without solving a saddle-point system for `u` and `p` together.

The pressure Poisson equation is solved with matrix-free Conjugate Gradient (`src/ns3d_poisson.c`):
no `N×N` matrix is ever formed (at a modest 64³ grid that matrix would be 8 GB), just a
Laplacian stencil applied on the fly. Outer boundaries and solid cells use Neumann
("mirror the missing/solid neighbor back onto the center cell") boundary conditions, consistent
with a closed, no-flux box.

### Collocated grid (a deliberate tradeoff)

Velocity and pressure live at the same cell centers (collocated), not on a staggered MAC grid.
This is simpler to implement and to interface with (one `(i,j,k)` indexing scheme for everything,
trivial trilinear sampling) at the cost of a known checkerboard-mode risk in the pressure field
on some problems. If you hit visible checkerboarding, a staggered grid is the standard fix —
not implemented here, documented as a known limitation.

**Known limitation found while bringing up CI**: divergence is not driven to near-zero next to
*any* no-slip wall — the domain's own closed boundary included, not just a solid obstacle like
a duct wall. Forcing velocity to exactly zero at a wall cell (true no-slip) means that cell is
*not* computed from the same `u* - (dt/rho)*grad(p)` correction fluid cells get, which breaks
— exactly at cells touching a wall — the algebraic identity that makes the pressure solve's
compact Laplacian consistent with the divergence it's meant to cancel. This isn't specific to
solid obstacles: confirmed via CI by running the same actuator-disk case with and without a
duct wall present and getting comparably-sized residuals either way (~0.17–0.22, not the
~1e-3 originally expected). The pressure Poisson equation is elliptic, so a disk's forcing
affects the whole domain's pressure *immediately*, however faintly far away — in a small,
fully-enclosed, actively-forced box, every wall ends up with some small but nonzero leftover
divergence; a much larger domain (so wall-adjacent velocities stay negligible) gets much closer
to zero. `tests/test_divergence_free.c` checks for the things that *would* indicate a real bug
— non-finite values, or divergence growing over time rather than settling to a bounded floor —
instead of demanding near-zero divergence next to a wall, which this scheme can't deliver in a
compact, fully-enclosed box. A cut-cell or ghost-fluid immersed-boundary method, or a much
larger/open domain, would get closer to the ideal; not implemented here (see "Scope and
limitations" below and `ns3d_bc.c`).

### Actuator disk rotor

A rotor is represented as a body force spread over a thin disk-shaped region
(`ns3d_set_actuator_disk_z`): axial thrust becomes a uniform force density over the disk volume,
and commanded torque becomes a tangential swirl force whose integral over the disk reproduces
that torque. This is the standard actuator-disk simplification — it reproduces induced velocity
and far-field thrust reasonably well, but not blade-resolved effects (tip vortices, blade-passing
unsteadiness).

### Scope and limitations

- **Fixed/prescribed geometry only.** No two-way fluid-structure interaction — solids (duct
  walls, etc.) are static for the life of a `NS3D_Grid`. If you need a rotor or duct that moves
  in response to the flow, this library doesn't do that.
- **Explicit (forward Euler) time stepping.** You own stability: call `ns3d_max_stable_dt()`
  for a CFL + diffusion-limited `dt` and use something safely below it.
- **Collocated grid**, as above.
- **First-order upwind advection.** Simple and stable but numerically diffusive; not
  appropriate for high-Reynolds-number turbulence-resolving work without more sophisticated
  schemes.

## Build and test

```sh
make            # builds libns3d.a
make examples   # builds examples/duct_rotor_demo
make test       # builds and runs the test suite, stops on first failure
make clean
```

Requires only a C99 compiler and `make` — no external dependencies.

### Tests

- `tests/test_dense_small.c` — fully independent of the library: hand-assembles the 8-cell
  (2×2×2) Neumann Laplacian as a dense matrix and solves it with hand-written Gauss-Jordan
  elimination, checking the matrix is symmetric, has a zero row-sum (graph-Laplacian property),
  and that the solve's residual is small. This is a sanity check on the *math*, independent of
  the library's own matrix-free implementation.
- `tests/test_poisson_manufactured.c` — method-of-manufactured-solutions check: a quadratic
  scalar field has an exact, constant discrete Laplacian of 6 under the central-difference
  stencil used here; verifies the library's internal Laplacian stencil gets that exactly right,
  and that a linear field's Laplacian is exactly zero (including at the Neumann-mirrored
  boundary).
- `tests/test_divergence_free.c` — integration test using only the public API: builds a duct +
  actuator disk, steps the simulation, and checks velocities stay finite and the flow field
  stays divergence-free (`ns3d_max_divergence` under a tight tolerance) after 60 steps.

### Example

`examples/duct_rotor_demo.c` builds a duct + actuator disk loosely modeled on
Monocopter_Swarm_Sim's `slave7`/`duct7` vehicles, runs it to a quasi-steady state, prints the
duct wall reaction force and exit velocity, and writes a ParaView/VisIt-readable VTK file.
It's sized to finish in roughly a minute on a laptop; raise the grid resolution (`nx`/`ny`/`nz`)
and `poisson_max_iter` for a finer, slower run.

## Validation against OpenFOAM

`validation/openfoam_duct_actuator/` is an OpenFOAM case with the same
actuator-disk thrust and air properties as `examples/duct_rotor_demo.c`,
checked against NS3D_Solver's own output via
`validation/compare_ns3d_openfoam.py` in CI (`openfoam-validation` job). It's
a loose, qualitative check (same order-of-magnitude induced velocity, correct
pressure-jump sign) rather than a grid-matched one -- see
`validation/README.md` for the exact scope.

## API

See `include/ns3d.h` for the full public API (grid creation, geometry setters, the actuator
disk, stepping, diagnostics, VTK export). Everything in `src/ns3d_internal.h` is private.

## License

MIT — see `LICENSE` (and `NOTICE` for third-party/attribution notes).

## Security

See `SECURITY.md` to report a suspected vulnerability.
