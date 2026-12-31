#!/usr/bin/env python3
"""Coupled-physics check: NS3D_Solver vs. OpenFOAM on the same actuator disk.

Compares NS3D_Solver's examples/duct_rotor_demo.c output against OpenFOAM's
validation/openfoam_duct_actuator case -- same disk geometry, same air
properties, same 0.05 N total axial thrust, both run to a steady/quasi-steady
state in a closed box. Neither domain has the other's duct wall meshed in
(NS3D's case has the duct; OpenFOAM's free-field case does not, see
validation/README.md), so this is deliberately a loose, qualitative check on
the actuator disk's induced-flow physics shared by both solvers, not a
grid-matched, bit-for-bit comparison:

  1. Both report a finite exit velocity of the same order of magnitude
     (actuator-disk momentum theory: v_i = sqrt(T / (2 rho A)) ~ a few m/s
     for this thrust/disk-area combination).
  2. Both report a pressure jump across the disk with the physically correct
     sign: lower (more negative, relative) pressure upstream/intake side,
     higher pressure downstream/exhaust side.

A real quantitative CFD-vs-CFD validation would mesh the same duct wall in
both tools and match boundary conditions exactly -- flagged as further future
work, not attempted here.

Usage:
    python3 validation/compare_ns3d_openfoam.py \
        <ns3d_vtk_path> <openfoam_case_dir>
"""
import sys
import pathlib
import re


def read_ns3d_vtk(path):
    text = pathlib.Path(path).read_text()
    dims = tuple(int(x) for x in re.search(r"DIMENSIONS (\d+) (\d+) (\d+)", text).group(1, 2, 3))
    nx, ny, nz = dims
    n = nx * ny * nz

    def grab(block_start_pat, ncomp):
        m = re.search(block_start_pat, text)
        start = text.index("\n", m.end()) + 1
        toks = text[start:].split()
        return [float(toks[i]) for i in range(n * ncomp)]

    pressure = grab(r"SCALARS pressure .*\nLOOKUP_TABLE default", 1)
    velocity = grab(r"VECTORS velocity .*", 3)
    return nx, ny, nz, pressure, velocity


def ns3d_centerline(path):
    nx, ny, nz, pressure, velocity = read_ns3d_vtk(path)
    ci, cj = nx // 2, ny // 2
    rows = []
    for k in range(nz):
        idx = (k * ny + cj) * nx + ci
        rows.append((k, pressure[idx], velocity[3 * idx + 2]))
    return rows


def openfoam_centerline(case_dir):
    case_dir = pathlib.Path(case_dir)
    post = case_dir / "postProcessing" / "sample"
    if not post.is_dir():
        raise FileNotFoundError(f"no postProcessing/sample under {case_dir} -- run Allrun first")
    latest = sorted(post.iterdir(), key=lambda p: float(p.name))[-1]
    data_file = latest / "centerline_U_p.xy"
    rows = []
    for line in data_file.read_text().splitlines():
        if not line.strip():
            continue
        z, ux, uy, uz, p = (float(x) for x in line.split())
        rows.append((z, p, uz))
    return rows


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 1
    ns3d_vtk, of_case = sys.argv[1], sys.argv[2]

    ns3d_rows = ns3d_centerline(ns3d_vtk)
    of_rows = openfoam_centerline(of_case)

    ns3d_vmax = max(abs(vz) for _, _, vz in ns3d_rows)
    of_vmax = max(abs(vz) for _, _, vz in of_rows)

    ns3d_p = [p for _, p, _ in ns3d_rows]
    of_p = [p for _, p, _ in of_rows]
    ns3d_jump = ns3d_p[-1] - ns3d_p[0]
    of_jump = of_p[-1] - of_p[0]

    print(f"NS3D_Solver:  max|v_z| on centerline = {ns3d_vmax:.4f} m/s, "
          f"pressure outlet-inlet = {ns3d_jump:+.4f} Pa")
    print(f"OpenFOAM:     max|v_z| on centerline = {of_vmax:.4f} m/s, "
          f"pressure outlet-inlet = {of_jump:+.4f} Pa")

    ok = True
    for name, v in (("NS3D_Solver", ns3d_vmax), ("OpenFOAM", of_vmax)):
        if not (0.1 < v < 50.0):
            print(f"FAIL: {name} centerline velocity {v:.4f} m/s is not in the "
                  f"sane few-m/s-scale range expected for this thrust/disk size")
            ok = False

    if ns3d_jump <= 0 or of_jump <= 0:
        print("FAIL: expected a positive (exhaust higher than intake) pressure "
              "jump across the disk from both solvers")
        ok = False

    ratio = ns3d_vmax / of_vmax if of_vmax else float("inf")
    if not (0.2 < ratio < 5.0):
        print(f"WARNING: centerline velocity magnitudes differ by {ratio:.2f}x "
              f"-- expected within the same order of magnitude for a loose, "
              f"non-grid-matched check, but not necessarily closer than this")

    if ok:
        print("PASS: both solvers agree on the qualitative actuator-disk physics "
              "(finite induced velocity, correct-sign pressure jump).")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
