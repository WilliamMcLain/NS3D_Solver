# Security policy

NS3D_Solver is a small, dependency-free numerical library: it has no network
I/O, no deserialization of untrusted formats beyond the VTK files it itself
writes, and no privilege boundary of its own. The main risk surface is
**memory safety in C** when the library is handed attacker-influenced grid
dimensions, geometry, or step parameters (e.g. embedding this in a service
that takes those as untrusted input).

## Supported versions

This is a young, single-maintainer project with no tagged releases yet.
Only the `master` branch is supported; please update to the latest commit
before reporting an issue.

## Reporting a vulnerability

Please report suspected security issues (memory-safety bugs reachable with
attacker-controlled inputs, integer-overflow-driven out-of-bounds access,
etc.) privately via GitHub's "Report a vulnerability" button under this
repository's Security tab, rather than opening a public issue. Include a
minimal reproducing input (grid size, geometry calls, step parameters) where
possible.

## Known, non-security limitations

These are documented correctness/robustness caveats, not vulnerabilities:

- No input validation on `ns3d_create`'s grid dimensions or physical
  parameters -- pass untrusted values at your own risk until this is added.
- `ns3d_create` can fail (returns `NULL`) on allocation failure for large
  grids; callers must check the return value (the examples and tests do).
- Divergence near solid/domain walls does not reach the same tight tolerance
  as the interior (see README's "Known limitation" section) -- a numerical
  accuracy caveat, not a security one.
