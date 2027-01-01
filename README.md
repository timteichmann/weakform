# Weakform
Weakform is a multiphysics simulation suite based on finite element, finite volume and boundary
element methods. It covers geometry import, meshing, solution and postprocessing. It is
written in Rust without third-party dependencies.

Weakform is developed by Tim Teichmann with use of AI coding tools based on large language
models.

Status: early development. The graphical interface is available for Linux (Wayland and X11).

## Getting started
Requirement: a [Rust](https://www.rust-lang.org/tools/install) toolchain.

```
cargo run --release -- open                          # graphical interface
cargo run --release -- open examples/bracket.model
cargo run --release -- run examples/fuse.model       # command line
cargo run --release -- --help
```

Models are defined in text files; see `examples`. The graphical interface includes two
tutorials.

## Features
Models are 1D, 2D, 2D axisymmetric or 3D. Studies are stationary, time-dependent, cyclic,
frequency-domain, modal or linear buckling. Couplings between physics are solved with exact
Jacobians from symbolic differentiation.

| Physics | Scope |
|---|---|
| Heat transfer | Conduction, convection, surface-to-surface radiation, participating media, phase change |
| Structural mechanics | Linear and finite strain, hyperelasticity, plasticity, creep, viscoelasticity, contact with friction, orthotropic materials, plates, beams, shells |
| Fluid flow | Incompressible and compressible flow, turbulence (Spalart-Allmaras, k-epsilon, SST), two-phase flow with phase change, porous media, moving meshes |
| Electromagnetics | Electrostatics, electric currents, magnetic fields, eddy currents, circuits, full-wave problems, ray optics |
| Coupled devices | Piezoelectric, thermoelectric, electrochemical, semiconductor |
| Acoustics | Time and frequency domain, vibroacoustic coupling |
| Species and particles | Diffusion, convection, reactions, combustion, charged particles, droplets and dust |
| User-defined | Partial and ordinary differential equations, constitutive laws and state variables given by formulas |

| Component | Scope |
|---|---|
| Geometry | Sketches, extrusion, revolution, Boolean operations; import of STEP, STL and DXF |
| Meshing | Triangles and tetrahedra, second-order curved cells, boundary layers, adaptive refinement; import of MSH and OpenFOAM meshes |
| Solvers | Damped Newton method, sparse direct solver, preconditioned GMRES, adaptive time integration |
| Parameter studies | Sweeps, optimization, parameter estimation |
| Output | PNG images, graphs, CSV tables, VTK files |

## Documentation
- [Model files](docs/model-files.md): reference of the model file format
- [Methods](docs/methods.md): numerical methods, verification and data sources
- [Development](docs/development.md): crate structure and tests

## Desktop integration
With `weakform` in the search path, the following commands install the menu entry and the icon:

```
install -Dm644 desktop/weakform.desktop -t ~/.local/share/applications
install -Dm644 desktop/weakform.svg -t ~/.local/share/icons/hicolor/scalable/apps
```

## Contributing
Pull requests are not accepted for now, see [CONTRIBUTING.md](CONTRIBUTING.md).

## License
Copyright (C) 2026 Tim Teichmann

Weakform is free software: you can redistribute it and/or modify it under the terms of the
GNU Affero General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version. It comes without any
warranty. See [LICENSE](LICENSE).

Results are not intended for safety-critical decisions without independent verification.

The license does not apply to models created with Weakform or to their results.

Weakform is not affiliated with or endorsed by the owner of the OpenFOAM trademark.
