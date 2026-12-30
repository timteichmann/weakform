# weakform
A multiplatform &amp; -physics suite

Weakform is developed by Tim Teichmann with use of AI coding tools based on large language
models.

Weakform is written from scratch in Rust and has no third-party dependencies.

## Status
Early development. Implemented so far:

- Models in one, two and three dimensions and with axial symmetry
- Physics that can be coupled freely, stationary, changing in time or oscillating
  with a given frequency, also by small amounts around an operating point:
  - Heat conduction, convection and radiation, also between surfaces that see each other and
    in media such as flames, foams and glass;
    melting and solidification
  - Linear elasticity, thermal expansion and vibrations with damping, on springs
  - Large deformations of rubber and other solids, natural frequencies and buckling
  - Bending, vibration and buckling of plates and beams, also with large deflections
  - Shells of any shape in space with junctions, such as tanks, pipes and frames
  - Composites, wood and other materials that depend on the direction
  - Piezoelectric sensors, actuators and resonators
  - Metals that yield and harden, and the stresses that remain afterwards
  - Creep of hot parts and relaxation of plastics
  - Materials with a memory whose laws are formulas of the user, such as damage and hysteresis
  - Contact with friction, press fits and gaps, with sliding and rolling over any distance
  - Induction heating
  - Electrostatics, electric currents and Joule heating, with electrodes in circuits
  - Thermocouples and Peltier coolers
  - Electrodes and electrolytes: lithium-ion cells, plating and corrosion
  - Semiconductors: diodes, transistors and solar cells, also while they become warm
  - Beams of electrons and ions with their own field, drops and dust in flows
  - Light as rays through lenses, at mirrors and in absorbing bodies that it heats
  - Magnetic fields and eddy currents
  - Forces and torques of electric and magnetic fields, also on deformable solids
  - Microwaves, antennas and light, with ports of waveguides, radiation patterns,
    absorbing layers and heating, and pulses of any shape in time
  - Sound, also coupled to vibrating solids
  - Incompressible flow, also turning around an axis, carrying heat and moving solids
  - Regions that change their shape: valves, pumps, electrostatic switches
  - Turbulence with three models, with wall functions or resolved down to the wall
  - Two fluids with surface tension: drops, bubbles and contact angles,
    boiling, evaporation and condensation
  - Flow through porous materials and settling ground
  - Diffusion, transport and reactions of substances, also of ions
  - Equations written by the user, for fields and for single numbers such as those of
    controllers and electric circuits, also along coordinates besides those in space: the
    radius of particles, sizes, energies or directions of radiation
  - Compressible flow with shocks and friction, also pushing at solids and heating them,
    carrying substances that react and burn
- Thin films on surfaces that conduct heat and currents or carry loads
- Structures that repeat periodically
- Optimization of parameters and fits to measured values
- A library of common materials, tables of measured properties and functions of the user
- Import of STEP files with solids and assemblies, including spline surfaces
- Import of STL files
- Import of meshes from MSH files, and of polyhedral ones in the format of OpenFOAM
- Import of DXF drawings, whose enclosed regions are found automatically
- Solids made of simple shapes and imported parts by union, difference and intersection,
  such as the air around a part
- Sketches of planar geometry with several domains, and solids that are extruded in
  layers or turned from them
- Triangular and tetrahedral meshing, graded towards small features, with thin layers at
  walls and curved cells along round surfaces
- Sizes of cells and layers at walls that follow from the geometry and the physics by themselves
- Refinement until a chosen result is as accurate as wanted
- Refinement of the mesh where the estimated error is large, also in time: the mesh
  follows fronts, shocks and moving sources
- Physics in weak form, with exact Jacobians derived automatically, including
  those of couplings
- Finite elements, and finite volumes for gases, liquids and the heat and substances they
  carry. They are chosen automatically for fast gases and suggested for liquids where they
  are likely to be better
- Boundary elements for the space without end around magnets, electrodes, hot bodies and sources
  of sound, which
  needs no mesh
- Newton's method with a direct sparse solver and preconditioned GMRES
- Time integration with steps that adapt to the error, and flows with a time scale of their own next
  to solids that warm up slowly
- Studies of periodic loads that find the settled cycle directly, or follow slow heating and wear over
  many cycles while computing only few of them
- Images of the results as PNG files, graphs over time, along lines and over
  parameters, output in VTK format, e.g. for ParaView
- A graphical interface for Linux in which models are edited, solved and looked at, with
  light and dark colors and the fonts of the desktop. New models begin with a CAD file,
  a shape or an example, and two tutorials lead through typical simulations

## Methods
[docs/methods.md](docs/methods.md) describes the methods
and tests, and where the data come from.

## Usage
Simulations are described in text files, see
[docs/model-files.md](docs/model-files.md) and the directory `examples`, whose
folder `parts` has CAD files with many details:

```
cargo run --release -- open
cargo run --release -- open examples/bracket.model
cargo run --release -- run examples/fuse.model
cargo run --release -- run examples/electromagnet.model --set current=40
cargo run --release -- mesh part.step --output part.png
cargo run --release -- --help
```

The directory `desktop` has an icon and an entry for the menus of Linux desktops. With
`weakform` in the search path, they belong here:

```
install -Dm644 desktop/weakform.desktop -t ~/.local/share/applications
install -Dm644 desktop/weakform.svg -t ~/.local/share/icons/hicolor/scalable/apps
```

## Structure

| Crate | Purpose |
|---|---|
| `weakform-symbolic` | Expressions, differentiation, compiled evaluation |
| `weakform-kernels` | Threads and vector instructions |
| `weakform-linalg` | Sparse matrices and linear solvers |
| `weakform-geometry` | Boundary representation of solids |
| `weakform-solids` | Combination of solids and connection of touching ones |
| `weakform-step` | STEP import |
| `weakform-stl` | STL import |
| `weakform-dxf` | DXF import |
| `weakform-msh` | MSH import |
| `weakform-foam` | Import of polyhedral meshes from OpenFOAM |
| `weakform-mesh` | Meshes and mesh generation |
| `weakform-fem` | Discretization, assembly, nonlinear solution, output |
| `weakform-physics` | Weak forms of the individual physics |
| `weakform-render` | Images of results |
| `weakform-optimize` | Optimization of functions that are expensive to evaluate |
| `weakform-model` | Simulations described by text files |
| `weakform-ui` | The graphical interface, independent of the platform |
| `weakform-window` | Its window, for Wayland and the X Window System |
| `weakform-cli` | The `weakform` command |

## Tests
`cargo test` includes a verification suite that compares results with analytic
solutions and checks convergence rates using manufactured solutions.

`scripts/test.py` runs the same tests in much less time: each on one processor, many at
once, and only those whose code or data has changed since they passed (`--all` runs every
test, and names select some of them).
It also deletes old builds from `target` with `scripts/prune.py`, which keeps the current
build and the one before.

`scripts/validate.py` solves larger models and compares them with published results. It
takes more than half an hour, or a few minutes for a single case like `scripts/validate.py bubble`, and is
not part of the tests. Their models are in `validation` and `examples`.

## License
Copyright (C) 2026 Tim Teichmann

Weakform is free software: you can redistribute it and/or modify it under the terms of the
GNU Affero General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version. It comes without any
warranty. See [LICENSE](LICENSE).

The license does not extend to your own models and results.

## Contributing
Pull requests are not accepted for now, see [CONTRIBUTING.md](CONTRIBUTING.md).
