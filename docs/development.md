# Development

## Structure

All crates are in the directory `crates`.

| Crate | Purpose |
|---|---|
| `weakform-symbolic` | Expressions, differentiation, compiled evaluation |
| `weakform-kernels` | Threads and vector instructions |
| `weakform-linalg` | Sparse matrices and linear solvers |
| `weakform-geometry` | Boundary representation of solids |
| `weakform-solids` | Boolean operations and imprinting of adjacent solids |
| `weakform-step` | STEP import |
| `weakform-stl` | STL import |
| `weakform-dxf` | DXF import |
| `weakform-msh` | MSH import |
| `weakform-foam` | Import of polyhedral meshes from OpenFOAM |
| `weakform-mesh` | Meshes and mesh generation |
| `weakform-fem` | Discretization, assembly, nonlinear solution, output |
| `weakform-physics` | Weak forms of the individual physics |
| `weakform-render` | Rendering of results |
| `weakform-optimize` | Derivative-free optimization of expensive functions |
| `weakform-model` | Model files and studies |
| `weakform-ui` | Platform-independent graphical interface |
| `weakform-window` | Window system backends for Wayland and X11 |
| `weakform-cli` | Command-line program `weakform` |

## Tests

`cargo test` runs the unit and verification tests. The verification tests compare results with
analytic solutions and check convergence rates with manufactured solutions.

`scripts/test.py` runs the same tests in parallel, one processor per test, and skips tests whose
code and data have not changed since they last passed. `--all` runs every test; names select
individual tests. The script also removes outdated builds from `target` with
`scripts/prune.py`, which keeps the current and the previous build.

`scripts/validate.py` compares larger models with published results. It is not part of the
tests. A full run takes more than 30 minutes, a single case such as
`scripts/validate.py bubble` a few minutes. The models are in `validation` and `examples`.
