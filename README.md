# weakform
A multiplatform &amp; -physics suite

Weakform is developed by Tim Teichmann with use of AI coding tools based on large language
models.

Weakform is written from scratch in Rust and has no third-party dependencies.

## Status
Early development. Implemented so far:

- Tetrahedral meshes of boxes
- Linear and quadratic Lagrange elements
- Physics in weak form, with exact Jacobians derived automatically, including
  those of couplings
- Heat conduction, linear elasticity and thermal expansion
- Newton's method with a preconditioned GMRES linear solver
- Output in VTK format, e.g. for ParaView

## Usage
```
cargo run --release -- thermal-stress --output result.vtu
cargo run --release -- --help
```

## Structure

| Crate | Purpose |
|---|---|
| `weakform-symbolic` | Expressions, differentiation, compiled evaluation |
| `weakform-linalg` | Sparse matrices and linear solvers |
| `weakform-mesh` | Meshes and mesh generation |
| `weakform-fem` | Discretization, assembly, nonlinear solution, output |
| `weakform-physics` | Weak forms of the individual physics |
| `weakform-cli` | The `weakform` command |

## Tests
`cargo test` includes a verification suite that compares results with analytic
solutions and checks convergence rates using manufactured solutions.
