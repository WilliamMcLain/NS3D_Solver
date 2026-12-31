# Coupled-physics validation against OpenFOAM

`openfoam_duct_actuator/` is an OpenFOAM (`simpleFoam`) case with the same air
properties, same actuator-disk geometry, and same 0.05 N total axial thrust
as `examples/duct_rotor_demo.c`, imposed the same way NS3D_Solver imposes it
(a uniform force per unit volume over the disk's cellZone/cells, not
OpenFOAM's own `Ct`/`Cp` actuator-disk model, which needs an upstream
reference velocity that doesn't exist in a closed, initially-still box).

**Scope, honestly**: this checks the actuator-disk physics the two solvers
share (induced axial velocity, pressure jump across the disk), not an exact
match. The OpenFOAM case does *not* mesh the duct wall `duct_rotor_demo.c`
has -- building a matching annular-duct blockMesh was out of scope for a
first pass -- so it is a free-field actuator disk in a closed box, while
NS3D's case has a duct wall nearby. Expect the same order-of-magnitude
induced velocity and the same-sign pressure jump, not bit-for-bit agreement.
A duct-wall-matched case is natural follow-up work.

Like the rest of this repo, **this case has not been run locally** (no C
compiler *or* OpenFOAM install on the authoring machine) -- it is built,
meshed and solved only in CI (`openfoam-validation` job in
`.github/workflows/ci.yml`), which installs OpenFOAM from openfoam.org's
Ubuntu package. Check that job is green before trusting this case.

## Running it yourself

```sh
# with an OpenFOAM environment sourced, e.g. `. /opt/openfoam10/etc/bashrc`
cd validation/openfoam_duct_actuator
./Allrun

cd ../..
make all examples && ./examples/duct_rotor_demo   # writes duct_rotor_demo.vtk
python3 validation/compare_ns3d_openfoam.py \
    duct_rotor_demo.vtk validation/openfoam_duct_actuator
```
