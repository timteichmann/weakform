# Model files

A model file is a plain-text definition of a simulation. `weakform run FILE` solves it.
Complete models are in `examples`.

A file consists of sections with entries, one per line. `#` starts a comment.
File names that contain it need quotes: `step = "part #2.step"`.

```
[parameters]
power = 1e5

[geometry]
rectangle = 0, 0, 0.1, 0.02

[mesh]
divisions = 50, 10

[material.steel]
conductivity = 50

[heat]
source = power

[heat.x_min]
temperature = 293.15

[results]
hottest = max: T
```

All quantities are in SI units. Unknown entries and entries without effect are errors, except
for unused material properties.

## Formulas

Numerical values may be formulas with `+ - * / ^`, parentheses, `pi` and the functions
`sin cos tan tanh exp log sqrt abs min max`. `derivative(f, x)` is the symbolic derivative of
a formula of the coordinates and `t` with respect to one of them. `step(a, w)` is a smoothed
step from 0 to 1 at `a = 0` with a transition width of about `w`.

Formulas may refer to

- parameters
- the coordinates `x`, `y`, `z`, or `r`, `z` with axial symmetry
- the time `t`
- unknowns and derived quantities, listed with each physics below, in sources, loads, material
  properties and results. These dependencies couple the physics and enter the Jacobian
  exactly. Derivatives of an unknown `T` are named `T_x`, `T_y`, ...
- the outward normal `nx`, `ny`, `nz` (`nr`, `nz`) on boundaries

Prescribed and initial values may only depend on parameters, position and time.

Vectors are lists with one component per space dimension.

### Functions and tables

`[functions]` defines functions of any number of arguments. They may use parameters,
coordinates and previously defined functions; unknowns must be passed as arguments:

```
[functions]
arrhenius(T, E) = exp(-E/(8.314*T))
```

`[table.NAME]` defines a function of one variable by interpolation of tabulated data:

```
[table.k]
file = conductivity.csv

[material.sample]
conductivity = k(T)
```

| Entry | Meaning |
|---|---|
| `file` | Text file with columns separated by commas, semicolons, tabs or spaces. Lines that do not start with a number are skipped |
| `columns = 1, 2` | Columns of the abscissae and the ordinates |
| `x`, `y` | Abscissae and ordinates as lists instead of a file |
| `interpolation` | `smooth` (default), which preserves monotonicity, or `linear` |
| `outside` | Extrapolation: `constant` (default) or `linear` with the slope at the end |

Example: with a table `h` of the magnetic field strength over the flux density
(`outside = linear` recommended), the permeability of iron is
`relative_permeability = (B + 1e-6)/(4e-7*pi*h(B + 1e-6))`.

## Parameters

Entries of `[parameters]` define named constants. `weakform run FILE --set NAME=VALUE`
overrides them for one run.

## Geometry and mesh

`[geometry]` contains one of

| Entry | Meaning |
|---|---|
| `interval = x0, x1` | One dimension |
| `rectangle = x0, y0, x1, y1` | Two dimensions |
| `box = x0, y0, z0, x1, y1, z1` | Three dimensions |
| `step = part.step` | Solids from a STEP file, relative to the model file |
| `stl = part.stl` | Solids from an STL file, with `unit = 0.001` for millimeters |
| `dxf = part.dxf` | A planar drawing from a DXF file |
| `msh = part.msh` | A mesh from an MSH file, with `unit = 0.001` for millimeters |
| `foam = case` | A polyhedral mesh in the format of OpenFOAM, see below |
| `shapes = part, air` | Solids described by sections `[shape.NAME]` |

or is followed by a `[sketch]`. Sketches and drawings can be extruded or revolved.
`axisymmetric` interprets a rectangle, sketch or drawing as the meridional plane of a body
with the axis `x = 0`; formulas then use `r` and `z`.

**Polyhedral meshes** in the format of OpenFOAM are directories. `foam` can name the case, its
directory `constant/polyMesh`, or the file `points` in it. The files must be uncompressed text
in the ASCII format, and their lengths are in meters unless `unit` is given. Patches become
boundaries, and zones of cells domains. The remaining cells are the domain `rest`. A mesh with
patches of the type `empty` must consist of a single layer of cells and is imported as
two-dimensional. If the layer lies in the `x`-`z` plane, `z` is renamed to `y`. Cells are
subdivided into tetrahedra or triangles; all physics are supported. Gases and flows with
`method = volumes` use dual polyhedral control volumes around the mesh vertices. Quadrilaterals,
hexahedra, prisms and pyramids in MSH files are subdivided in the same way.

**Surfaces.** Thin-walled parts can be modeled by surface meshes. `surfaces = wall, lid`
reduces the geometry to the listed boundaries and interfaces, `surfaces = all` to all of them.
Each surface becomes a domain with its name. Edges between two surfaces, or between a surface
and an omitted boundary, become boundaries such as `wall/lid`. Any number of surfaces can meet
at an edge. Interfaces between parts are internal walls, for example the web of a beam between
two blocks of `[domains]`.

On surfaces, `[shell]` describes thin solids, and `[heat]`, `[electric]`, `[species]`,
`[sound]`, `[porous]` and `[equation.NAME]` are solved in the tangential directions; all other
physics require a volume. Exchange through the two faces is specified as a volumetric source,
for example `source = 25*(300 - T)/0.002` for convection at a sheet 2 mm thick. Derivatives
such as `T_x` are tangential, and `nx`, `ny`, `nz` is the normal pointing out of the solid.

**STEP files** keep the names of their faces; `weakform mesh part.step` lists them. Each solid
of an assembly becomes a domain with its name, and the contact of two solids is a boundary
like `plate/pin`, across which temperature, displacement and other fields are continuous
unless a condition below says otherwise. Face names then refer to the remaining exposed part.
Solids must not overlap, and gaps between them are not closed.

Gaps between adjacent faces are healed with a tolerance of up to 1/1000 of the size of the
solid. Edges and faces smaller than the gaps are removed, and remaining openings are closed by
plane faces named `closed_1`, ... All repairs are reported with the mesh. Files that contain
only surfaces are accepted if these enclose a volume.

`wrap = 0.002` generates a closed surface around the content of STEP and STL files that cannot
be repaired because of holes, overlaps or intersecting faces. The value is the resolution of
the wrapped surface. Gaps up to twice this width are closed; elsewhere the surface follows the
original faces, with deviations of about the width at sharp edges. Smaller details are lost,
narrow gaps between parts are filled, and the result is a single domain `domain_1`. Boundary
names of STEP files are preserved. The enclosed volume, which should be checked, and the lost
faces are reported; parts thinner than three times the width can be lost where they have
holes. Computing time increases with decreasing width. A recommended initial value is 1/100 of
the part size.

**STL files** contain triangulated surfaces. Coplanar triangles are merged into faces, and
faces that meet at less than 30 degrees into boundaries. Boundaries are named `face_1`, ...,
and multiple bodies `body_1`, ... Curved surfaces retain the faceting of the file, and narrow
triangles lead to local mesh refinement. STEP files are preferable where available.

**DXF files** may contain lines, arcs, ellipses, splines, polylines and blocks in any order.
Curves are split at their intersections, and each enclosed region becomes a domain, numbered
by decreasing area from `domain_1`. Closed outlines inside a region are holes. Curves are
named after their layers, with `_` instead of spaces. Texts, dimensions and hatches are
ignored. The unit is read from the file unless `unit = 0.001` is given.

```
[geometry]
dxf = link.dxf

[drawing]
layers = OUTLINE, HOLES    # only these; without it all layers

[drawing.domains]          # only these, each by a point inside, in meters
link = 0.02, 0.015
pin = 0, 0                 # what would be a hole otherwise

[drawing.boundaries]       # new names for curves through or close to a point
left_hole = -0.01, 0
```

A name in `[drawing.boundaries]` applies to one curve segment between two intersections. End
points closer than 1e-5 of the drawing size are connected. Without `[drawing.domains]`, curves
that do not enclose a region are reported, since they usually indicate gaps.
`weakform mesh part.dxf` lists the detected domains and boundaries.

**MSH files** contain a mesh of straight or curved segments, triangles or tetrahedra in the
ASCII format, version 2 or 4.1. Domains and boundaries are named after physical groups,
otherwise `domain_1` and `face_1` with the numbers in the file. Boundary facets without a
group form the boundary `outside`. A planar mesh can be combined with `axisymmetric`,
`extrude`, `revolve` and layers.

**Intervals, rectangles and boxes** have a structured mesh, defined by `size` in `[mesh]`
(automatic by default) or by `divisions`, one number per dimension. Their boundaries are
`x_min`, `x_max`, `y_min` and so on, also with axial symmetry. `[domains]` partitions them
into blocks, which must be aligned with `divisions` if these are given:

```
[domains]
chip = 0.01, 0, 0.02, 0.005
```

The remainder is the domain `rest`. The boundary between two domains is named
after both, in the order of the file with `rest` first: `rest/chip`.

**Shapes** are solids for constructive solid geometry and can be combined with imported parts.
Example: a part in a box of air:

```
[geometry]
shapes = part, air

[shape.part]
step = part.step
turn = 0, 0, 1, 90         # axis and angle in degrees, around the origin
move = 0, 0, 0.1           # after turning
size = 0.002               # largest elements on its surface

[shape.air]
box = -1, -1, -1, 1, 1, 1
```

Each `[shape.NAME]` contains one of

| Entry | Meaning | Faces |
|---|---|---|
| `box = x0, y0, z0, x1, y1, z1` | Two opposite corners | `NAME_x_min`, ... |
| `cylinder = x, y, z, dx, dy, dz, r` | Center of the bottom, axis with its length, radius | `NAME_bottom`, `NAME_top`, `NAME_side` |
| `cone = x, y, z, dx, dy, dz, r1, r2` | The same with the radii at the bottom and top | as above |
| `sphere = x, y, z, r` | Center and radius | `NAME_surface` |
| `torus = x, y, z, ax, ay, az, R, r` | Center, axis, radii of the ring and of its tube | `NAME_surface` |
| `step = part.step` | An imported part; also `stl` with `unit` | `NAME_` and the name in the file |
| `copy = other` | Copy of another shape, to be transformed by `turn` and `move` | as in the other one, with the new name |
| `union = a, b` | Boolean union | those of the shapes |
| `difference = a, b` | First shape minus all others | those of the shapes |
| `intersection = a, b` | Boolean intersection | those of the shapes |

Shapes listed in `[geometry]` become domains with their names. In overlapping regions the
first shape takes precedence, so `air` above surrounds the part. The interface is a boundary
such as `part/air`. To exclude the part from the model, use the `difference` of box and part;
the faces keep their names. An imported assembly has one domain per solid, such as
`part_bolt`. Tangential contact, such as a ball on a plate, should be avoided by a small gap
or overlap.

**Sketches** define points, curves between them, and domains bounded by the curves:

```
[sketch]
a = point 0, 0
b = point 1, 0
c = point 1, 1
ground = line a, b
arch = arc a, b, c        # center, start, end; counterclockwise
...
hole = circle 0.5, 0.2, 0.1
plate = domain ground, side, top; hole
```

A line may connect more than two points. A domain is defined by its outline and its holes,
separated by semicolons. Adjacent domains share curves.

**Boundary subsets** are defined in `[boundaries]`. They select the part of a boundary that is
adjacent to given domains, such as the top of one part of an extruded sketch:

```
[boundaries]
pads = top of pad_1, pad_2
```

The remainder, if any, keeps the original name. `all` selects all outer faces not contained in
a previous entry:

```
[boundaries]
mount = face_3, face_4 of sink
cooled = all of sink
```

**Extrusion and revolution:** `extrude = 0.01` in `[geometry]` extrudes the sketch along `z`;
`revolve = 360` revolves it around the axis `x = 0` by an angle in degrees. The `y` coordinate
of the sketch becomes `z` of the revolved solid. Lateral faces are named after the curves, end
faces `bottom` and `top`, or `start` and `end`. `divisions` in `[geometry]` sets the number of
cells in the direction of extrusion or revolution.

Instead of `extrude`, sections `[layer.NAME]` stack layers from below:

```
[layer.board]
thickness = 0.0016
names = board              # one name for all domains of the sketch

[layer.pins]
thickness = 0.015
domains = pin_1, pin_2     # the others are empty here
names = copper, sink       # instead of those of the sketch
divisions = 5
```

Domains with the same name are merged. Boundary names are prefixed with the name of the layer:
`pins_rim` for the curve `rim`, `pins_bottom` and `pins_top` for exposed faces.
`weakform mesh FILE.model` lists all names.

**Automatic cell sizes** are derived from the geometry and the physics unless a size is given.
The criteria are the resolution of thin walls and gaps, small domains, holes and obstacles,
and of the wavelength in studies with a `frequency`. Boundary layer meshes are added at walls
in turbulent flow and in conductors where the skin depth is small. Flows with `order = 1` or
`method = volumes` get them in narrow gaps that would otherwise be resolved by fewer than the
equivalent of 5, 7 or 10 cells (`coarse`, `normal`, `fine`). The flow rate is then
underestimated by about 4, 2 or 1 % in a wide gap, and by twice that in a duct. `weakform run`
and `weakform mesh` report the criteria that determined the sizes. `accuracy` in `[mesh]` is
`coarse`, `normal` (default) or `fine`. The number of cells is limited, in 3D to about 60000
with `normal`, excluding boundary layers; thin or intricate parts may therefore be
under-resolved. Eigenvalue problems and 3D waves require a direct solver with high memory
demand; in 3D they use larger cells and at most a quarter of this number.

The following entries of `[mesh]` control the mesh of sketches, drawings, STEP and STL files.
`size` disables automatic sizing:

| Entry | Meaning |
|---|---|
| `accuracy` | `coarse`, `normal` or `fine`, for automatic sizes |
| `size` | Length of mesh edges |
| `growth` | Increase of the size per distance from small features, 0.4 |
| `max_angle` | Largest angle in radians of an element on a curve, 0.4 |

These entries apply to the mesh shared by all physics. `[mesh.gas]` defines a separate mesh
for compressible gas, see `[gas]`.

`[mesh.curves]` sets the size along curves of a sketch: `hole = 0.01`. `coefficient_degree` in
`[mesh]` is the polynomial degree assumed for coefficients in the choice of the quadrature
order. The default is 1; increase it for coefficients that vary strongly within an element.

`[mesh.layers]` adds boundary layer cells at walls to resolve steep normal gradients of
velocity, temperature or current density. It is available for all geometries:

| Entry | Meaning |
|---|---|
| `boundaries = floor, wing` | Walls |
| `domains = air` | Domains that contain the layers, by default on all sides of the walls |
| `first` or `thickness` | Height of the first layer, or total height |
| `count` | Number of layers, 8 |
| `growth` | Ratio of the heights of successive layers, 1.3 |

The layer height is reduced in narrow gaps and at sharp edges.

`[refinement]` enables adaptive mesh refinement. The model is solved repeatedly, and the mesh
is regenerated from an error estimate, with anisotropic cells aligned with layers and shocks:

| Entry | Meaning |
|---|---|
| `goal` | Quantity of interest, see below |
| `accuracy = 1 %` | Permissible relative error of the `goal`, 1 % by default |
| `steps` | Maximum number of refinements: 12 with a `goal` or `tolerance`, otherwise 3 |
| `tolerance` | Permissible relative error of gradients |
| `cells` | No refinement beyond this number of cells, 200000 |
| `fraction` | Subdivides the cells that contribute this fraction of the squared error, instead of remeshing |
| `physics = heat, solid` | Sections included in the error estimate, by default all |
| `meshes = gas` | With `[mesh.gas]`: only this mesh, or only the `shared` one. By default `all` |

With a `goal`, refinement is goal-oriented: it is restricted to regions that influence the
goal and ends when the estimated error of the goal is below `accuracy`. This is the
recommended mode. Possible goals:

| Goal | Meaning |
|---|---|
| `goal = drag` | A name in `[results]` |
| `goal = max: von_mises` | A value like those in `[results]`, with `max`, `min`, `average`, `integral` or `at` |
| `goal = T` | A field or formula in the whole model. The error is relative to its range |
| `goal = frequency_1` | A natural frequency |

The accuracy can be given in the same line: `goal = drag, 1 %`. Field goals are not supported
for natural frequencies, 3D magnetic fields and 3D waves. The error is estimated from the
changes between at least three meshes. Goals at singularities, such as the maximum stress at a
re-entrant corner, do not converge; a warning is issued in this case. A `goal` is not
supported in studies with an `end`.

Error indicators are based on jumps between cells of gradients (temperature gradient, strain,
field strength), and of the values for flow pressure and gas variables.

Meshes with boundary layers, periodic meshes and surface meshes are always refined by
subdivision, with a `fraction` of 0.5, or 0.7 for a `goal`.

In a study with an `end`, the mesh is adapted during time integration: it is refined at moving
fronts, shocks and sources and coarsened to the size in `[mesh]` behind them. `tolerance` is
required; time steps with a larger error are repeated on an adapted mesh. `steps` limits the
refinement level, `cells` is 50000 by default, and `fraction` has no effect. Errors are
relative to the maximum magnitude of a field up to the current time. Fields that start from
zero, such as the velocity of a fluid at rest, can therefore cause excessive refinement, which
`typical_size` prevents. The files of an `interval` have different meshes, and the interface
displays each time on its own mesh. Time-dependent adaptation is not supported for 3D magnetic
fields.

## Materials

`[material.NAME]` defines material properties. `domains = a, b` restricts the material to
these domains. A material with an empty list is not used.

| Property | Meaning |
|---|---|
| `energy` | Free energy density, in J/m³, see [below](#free-energy) |
| `dissipation` | Dissipation potential, half of the dissipated power density, in W/m³, see [below](#dissipation-potential) |
| `like = steel` | Uses the library values for all properties not given |
| `temperature_dependent` | Uses temperature-dependent library data where available |
| `density` | Density, in kg/m³ |
| `conductivity` | Thermal conductivity, in W/(m K), also one value for each axis |
| `heat_capacity` | Specific heat capacity, in J/(kg K) |
| `youngs_modulus` | Young's modulus, in Pa, also one value for each axis |
| `poisson_ratio` | Poisson's ratio |
| `expansion` | Coefficient of linear thermal expansion, in 1/K, also one value for each axis |
| `yield_stress` | Yield stress, in Pa |
| `ultimate_strength`, `fatigue_strength` | For `[fatigue]`, see [solids](#solids) |
| `viscosity` | Dynamic viscosity, in Pa s |
| `sound_speed` | Speed of sound, in m/s |
| `electrical_conductivity` | In S/m, for `[electric]` also one value for each axis |
| `band_gap`, ... | For `[semiconductor]`, see [semiconductors](#semiconductors) |
| `ionic_conductivity`, ... | For `[electrolyte]`, see [electrolytes](#electrolytes-and-electrodes) |
| `relative_permittivity` | Relative to vacuum, 1 by default, for `[electric]` also one value for each axis |
| `relative_permeability` | Relative to vacuum, 1 by default |
| `loss_tangent` | Dielectric loss tangent, for studies with a frequency |
| `magnetization` | Permanent magnetization, a vector in A/m |
| `remanence`, `remanence_direction` | Remanent flux density of a permanent magnet in T, instead of `magnetization`, and its direction as a vector of any length |

Further properties are listed with the physics below.

The required properties depend on the physics and the study. The material form of the
graphical interface lists them for each physics as required, optional (the corresponding
effect is neglected if missing) or unused. Without `expansion`, for example, thermal strain is
neglected; the interface shows this coupling as inactive, and `weakform run` prints a note.

Orthotropic properties have one value per axis: `x`, `y`, `z`, or `r`, `z` and the
circumferential direction with axial symmetry.

| Property | Values |
|---|---|
| `conductivity`, `electrical_conductivity`, `relative_permittivity` | Along each axis. The third one can be left out in two dimensions. The last two only for `[electric]` |
| `youngs_modulus`, `expansion` | Along each axis |
| `poisson_ratio` | `xy, xz, yz`: contraction along the second axis under uniaxial stress along the first |
| `angle = 30` | Rotation of the first two material axes, in degrees |
| `shear_modulus` | `xy, xz, yz`, required if one of the previous two has several values |

`weakform materials` lists the library used by `like` and the sources of its values. Not all
properties are available for every material; missing ones must be specified. Properties given
in addition to `like` take precedence:

```
[material.shaft]
domains = shaft
like = steel
yield_stress = 355e6
```

`temperature_dependent` replaces constant values by curves over the temperature `T`, which
must be available, for example from `[heat]`:

```
[material.wire]
like = copper
temperature_dependent
```

Curves are available for aluminium_pure, copper, gold, iron, magnesium, molybdenum, silicon,
silver, titanium_pure, tungsten, zinc, alumina and steel (stiffness and yield stress), and for
air and water at 101325 Pa. Outside the range of a curve, its end value is used. `[flow]`
remains incompressible: a variable `density` only affects gravity and inertia. Values given in
addition to `like` can refer to the tables, for example
`yield_stress = 355e6*steel_strength(T)`.

`like = magnetic_steel` is mild steel with magnetic saturation.

### Free energy

`energy` defines the coupling of `[solid]`, `[heat]`, `[magnetic]` and static `[electric]`
fields by a free energy density. The constitutive relations are its derivatives:

| Derivative by | Gives |
|---|---|
| strain | stress |
| flux density | magnetic field |
| electric field | electric displacement, with the opposite sign |
| temperature | negative entropy, and thus the reversible heat of all processes |
| `[state.NAME]` | heat released by changes of the state variable |

```
[material.rod]
youngs_modulus = 60e9
poisson_ratio = 0.3
expansion = 12e-6
relative_permeability = 10
density = 7800
heat_capacity = 460
conductivity = 50
energy = -10e6*(exx*Bx^2 + eyy*By^2 + 2*exy*Bx*By)
```

This example describes magnetostriction and the inverse effect, the stress dependence of the
permeability.

- The energies of elasticity with thermal expansion and `piezoelectric`, of the magnetic field
  with `relative_permeability` and `remanence`, and of the static electric field with
  `relative_permittivity` are included. `energy` is added to them; `energy = 0` only adds the
  reciprocal effects, such as thermoelastic cooling.
- `youngs_modulus` and `poisson_ratio` can be left out if the formula contains squares of the
  strain, and `heat_capacity` if it is nonlinear in `T`. The energy of the field in vacuum is
  always included.
- Since the independent variable is the electric field and not the displacement, electric
  energy terms are negative: for a dielectric `-permittivity*E^2/2`. With
  `energy = c*(T - 300)*Ex`, the displacement contains `-c*(T - 300)`, which describes the
  electrocaloric effect.
- The formula may contain the strains `exx`, `exy`, ..., the flux density `Bx`, ..., `B`, the
  field `Ex`, ..., `E` with `kind = static`, the temperature `T`, states, the position and
  `t`. In 2D, `ezz` is the out-of-plane strain.
- `T` must be absolute. `heat_capacity` refers to constant stress and field.
- Electromagnetic forces act on solids as with `field_forces`.
- Properties may depend on unknowns other than their conjugate variable: a permeability that
  depends on `B` must be expressed in the formula. For iron with the saturation magnetization
  `M`, this is `-M*a*log((exp(B/a) + exp(-B/a))/2)`.
- If the coupling is too strong, for example if strains make the permeability negative, no
  stable state exists and the study does not converge.
- `free_energy` is the total free energy density without the contribution of `heat_capacity`.

Studies are stationary or in time. Large deformations, plasticity, creep, relaxation, rubber,
bolts, plates, shells, `[porous]`, fluids, `[moving_mesh]` and a `frequency` of `[magnetic]`
are not supported in combination with it. The accuracy of losses due to state variables
depends on the time step and thus on the `tolerance` of the study.

### Dissipation potential

`dissipation` defines irreversible processes by a potential, half of the dissipated power
density, as a function of the driving forces. The fluxes are its derivatives:

| Derivative by | Gives |
|---|---|
| electric field `Ex`, ... with `kind = currents` | current density |
| gradient `T_x`, ... of the temperature | flux of heat divided by `T`, with the opposite sign |
| strain rates `exx_t`, `exy_t`, ... | viscous stress |

```
[material.telluride]
dissipation = 0.5*1e5*(Ex - 2e-4*T_x)^2 + 0.5*1.5*T_x^2/T
```

This example describes a thermoelectric conductor; the Seebeck and Peltier effects both result
from the first term. The dissipated power is a heat source.

- It adds to `conductivity`, `electrical_conductivity` and `seebeck_coefficient`, which can be
  omitted if the formula contains quadratic terms of the same gradient.
- It may also depend on `T`, strains, the flux density, states, the position and `t`, for
  example for a piezoresistive material. These dependencies have no reciprocal effect.
- The driving forces may only occur in second or higher order, and the formula must increase
  in every direction of the driving forces. `dissipated_power`, its contribution to the heat
  source, must not be negative.
- With `T_x` in the formula, `T` must be absolute, and `[heat]` needs an `initial` value above
  zero if the formula divides by it.
- The Hall effect is not dissipative and cannot be described by this potential.
- Viscous stresses are not part of `sxx`, ... and `von_mises`. They need small deformations
  and no `out_of_plane = stress`.

Studies are stationary or time-dependent. Flowing materials are not supported.

## Physics

A section such as `[heat]` activates a physics, in all domains or in those listed in
`domains`. `initial` sets the initial values. `order = 1` selects linear instead of quadratic
elements for heat, solids, flow, electric and planar magnetic fields. In 3D, models with only
linear elements have the shortest solution times.

The error tolerances of time integration and `[refinement]` are relative to the magnitude of a
field. For fields close to zero, such as the velocity of a fluid at rest, this leads to
unnecessarily small steps and cells. `typical_size` in the section of a physics, for example 1
m/s for `[flow]`, is a lower bound for the reference magnitude.

Conditions are defined in subsections. `[heat.NAME]` applies to the boundary or domain with
that name. Any other name requires an entry `boundaries = a, b` or `domains = a, b`.

The following rules apply to all physics:

- Loads and sources are additive. `source` in `[heat]` applies everywhere, `source` in
  `[heat.chip]` is added to it.
- All other quantities, such as prescribed values or a thickness, must be defined exactly once
  per location, either in the section of the physics or in a subsection. Duplicate definitions
  are errors, even with equal values, as are loads that have no effect because of a prescribed
  value. Different components of a vector can be defined in different sections.

The order of the sections is irrelevant. At points and edges shared by boundaries with
different prescribed values, their mean is used, or the mean of the minimum and the maximum if
there are more than two.

**Periodic boundary conditions:** `[periodic.x]` with `boundaries = left, right` couples all
fields on two boundaries that are congruent by translation. Several sections define
periodicity in several directions. For layered solids, two curves of the sketch represent the
lateral faces of all layers. Matching meshes are generated on both boundaries, including
imported solids, intersecting shapes and boundary layers. If a boundary spans several
materials, each requires its own section. A flow without an opening requires
`zero_pressure_at`, since the pressure level is undetermined.

### Heat

Unknown: temperature `T`. Derived: heat flux `qx`, ...

| Entry | Where | Meaning |
|---|---|---|
| `temperature` | boundary | Prescribed value |
| `flux` | boundary | Inward heat flux |
| `convection = h, T0` | boundary | Heat transfer coefficient and ambient temperature |
| `radiation = e, T0` | boundary | Emissivity and temperature of the surroundings |
| `source` | `[heat]` or domain | Volumetric heat source |
| `exterior = k`, `distant_temperature` | outer boundary | Unbounded exterior material, see [below](#unbounded-exterior) |
| `contact_conductance` | interface | Thermal contact conductance per area |

The temperature is continuous across interfaces without a `contact_conductance`, which may
depend on `contact_pressure`.

Convection by `[flow]` and Joule heating by electric currents are included in all shared
domains.

**Phase change:** `latent_heat` (per mass) is absorbed over the temperature interval
`melting_range`, for example `latent_heat = 334e3` and `melting_range = 273, 273.5` for ice.
`melted` is the liquid fraction. It can be used in other properties, such as
`viscosity = 1e-3 + 1e3*(1 - melted)` to immobilize the solid phase in a flow. A narrow
interval requires small cells and time steps.

With natural convection over long times, a solid with a high viscosity can still creep and
distort the melting front. A drag in `[flow]` holds it in place instead:
`force = -drag*(1 - melted)*vx, buoyancy - drag*(1 - melted)*vy`. Increase `drag` until the front
no longer depends on it. Cells that contain the front are blocked partly, so the melted volume
converges only with the first order of the cell size.

**Surface-to-surface radiation** between gray, diffuse surfaces, with occlusion and multiple
reflection:

```
[radiation.oven]
boundaries = wall, heater, plate

[radiation.oven.black]
boundaries = wall, heater
emissivity = 0.8

[radiation.oven.plate]
emissivity = 0.3
```

| Entry | Meaning |
|---|---|
| `boundaries` | All participating surfaces, which must form a closed enclosure |
| `emissivity` | Emissivity from 0 to 1, either for all surfaces or per surface in subsections |
| `surroundings = 293` | Ambient temperature for enclosures with openings |
| `domains = air` | Transparent domains that the radiation passes through, instead of empty space |
| `mirror_x = 0` | Symmetry plane at `x = 0`; also for the other axes |

Temperatures must be absolute. All facets of the participating surfaces are coupled by view
factors. Above 4000 facets, neighboring facets of equal orientation are grouped. More than
about 30000 facets, or fewer with symmetry planes, are rejected.

For surfaces that move, by `large_deformation` in `[solid]` or by `[moving_mesh]`, view
factors and areas are recomputed for the current configuration in each time step.

**Radiation in participating media:** with `absorption` or `scattering`, `[radiation.NAME]`
solves the radiative transfer equation for absorbing, emitting and scattering media instead of
surface-to-surface exchange:

```
[radiation.fire]
domains = gas
absorption = 2
emissivity = 0.8

[radiation.fire.window]
surroundings = 293

[radiation.fire.middle]
symmetry
```

| Entry | Meaning |
|---|---|
| `domains` | Domains of the medium, all by default; requires `[heat]` |
| `absorption`, `scattering` | Absorption and scattering coefficients, in 1/m. Formulas, also of `T`; values in subsections of domains override the general ones |
| `emissivity` | Opaque, diffusely reflecting surface, for all boundaries or for a single one |
| `surroundings = 293` | Open boundary: outgoing radiation leaves, incoming radiation is that of black surroundings at this temperature |
| `symmetry` | Symmetry plane perpendicular to an axis |
| `directions` | As for [inner coordinates](#inner-coordinates): 12 by default, 8 in three dimensions |
| `order` | Polynomial order per cell, 1 (default) or 0 |
| `bands = 2.7e-6, 4.5e-6` | Limits of the wavelength bands in vacuum, in m |
| `weights = 0.3, 0.7 - T/5000, T/5000` | Instead of `bands`: weights of a weighted sum of gray gases, which must add up to 1 |
| `refractive_index` | 1 by default. Emission scales with its square. Partial reflection at open boundaries is only supported in 1D |

`fire` is the incident radiation (intensity integrated over all directions), `fire_qx`, ...
the radiative heat flux. `reaction(window): fire` is the radiative heat flow into the medium.
Net absorption at surfaces enters `[heat]` and is contained in `reaction(wall): T`; the
discrete heat balance is exact. Temperatures must be absolute. Studies with a `frequency` and
moving meshes are not supported.

With `axisymmetric`, azimuthal propagation is included, see `examples/round_furnace.model`.
The axis needs no condition; `symmetry` applies only to planes perpendicular to it. An
infinite cylinder is modeled as a section between two such planes.

**Spectral bands:** with `bands` or `weights`, `absorption`, `scattering` and `emissivity` are
either a single value or a list with one value per band. Two limits define three bands.

```
[radiation.glass]
bands = 2.7e-6, 4.5e-6
absorption = 20, 500, 1e5
refractive_index = 1.5
surroundings = 300
```

Opaque bands are represented by a large absorption coefficient. Surface emission is then
included, and an additional `radiation` in `[heat]` would count it twice. `glass` is the sum
of all bands, `glass_1`, `glass_2`, ... are the individual ones. Without `bands`, the medium
is gray. For combustion gases, `weights` and absorption coefficients of H2O-CO2 mixtures are
available in the literature on the weighted-sum-of-gray-gases model; one of the gases is
usually transparent (absorption 0). Time and memory increase with the number of bands.

The angular resolution usually dominates the error: for a hot square of optical thickness 1,
the wall heat flux has an error of about 1 % with 8 `directions` and 0.3 % with 12. Small
openings far from the emitting region require more: for `examples/combustion_chamber.model`
the error is 12 % with 8, 2 % with 12 and 0.3 % with 16. In gases of low thermal conductivity,
the thermal boundary layer at walls requires boundary layer cells or turbulent heat transport.
Optically thick media, with a mean free path much smaller than a cell, require more
iterations.

### Solids

Unknowns: displacement `ux`, ... Derived: stress `sxx`, `sxy`, ... (`srr`,
`srz`, `srt`, `szz`, `szt`, `stt` with axial symmetry) and `von_mises`.

| Entry | Where | Meaning |
|---|---|---|
| `fixed` | boundary | No displacement |
| `displacement = 0, free` | boundary | Prescribed components |
| `force` | anywhere | Force per volume or area |
| `pressure` | boundary | External pressure |
| `spring = 1e8` | boundary | Stiffness per area of an elastic support, isotropic or as a list of components |
| `damper` | boundary | Viscous damping coefficient per area, likewise |
| `contact` | interface | Unilateral contact between the solids on both sides |
| `contact_with = other` | boundary | Unilateral contact with boundaries of another solid, which need not be adjacent |
| `friction = 0.2` | with `contact` | Coefficient of friction |
| `gap = 1e-5` | with `contact` | Initial gap |

For curved bodies, the contact zone is often much smaller than the parts and is not known to
the automatic sizing. A warning is issued if it spans only a few cells. It can be resolved by
a `goal` in `[refinement]`, such as the pressure at the center, or by a small size in
`[mesh.curves]`.

Entries of `[solid]`: `out_of_plane = strain` (default) or `stress` for one and two
dimensions; `reference_temperature`, the temperature of zero thermal strain (default 293.15);
`inertia` for dynamic analysis, otherwise time-dependent studies are quasi-static;
`large_deformation` for finite strains and rotations with a hyperelastic law. In that case
stresses are Cauchy stresses, a `force` refers to the initial area, and a `pressure` is a
follower load. With `out_of_plane = stress`, the change of thickness is included.

Hyperelastic laws for rubber, used with `large_deformation` instead of `youngs_modulus` and
`poisson_ratio`:

| Property | Strain energy density |
|---|---|
| `mooney_rivlin = C10, C01` | `C10*(I1 - 3) + C01*(I2 - 3)` |
| `yeoh = C1, C2, C3` | `C1*(I1 - 3) + C2*(I1 - 3)^2 + C3*(I1 - 3)^3` |

`I1` and `I2` are the invariants of the isochoric deformation. With a `bulk_modulus` the
material is nearly incompressible, without it fully incompressible.

**Damping:** `loss_factor` (structural damping) applies to studies with a `frequency`.
Rayleigh damping with `mass_damping` (in 1/s) and `stiffness_damping` (in s) also applies to
time-dependent studies. Natural frequencies are undamped. For materials with plasticity, creep
or relaxation (see below), stiffness-proportional damping uses the instantaneous stiffness.

**Contact:** solids that share a boundary are bonded unless it has a `contact`. With
`contact`, separation and sliding by distances small compared to the elements are possible,
and by arbitrary distances with `large_deformation`. Initially separated solids require
`contact_with`, also without `large_deformation`. Each surface must belong to a single solid.
`gap` can depend on the position to describe small deviations in shape; a negative value is
the interference of a press or shrink fit. In time-dependent studies friction depends on the
load history; in stationary studies proportional loading from zero is assumed.
`contact_pressure` is available on boundaries. With finite sliding or `contact_with`, the
`contact_conductance` of other physics applies to the same boundaries and is active only in
the contact zone. In modal analysis, the contact zone of the stationary state is closed and
frictionless. Each body must be constrained in all loaded directions by a support, friction or
`symmetry`; unconstrained rigid-body motion is an error.

**Electromagnetic forces:** `field_forces` applies the forces of magnetic fields and of
`[electric]` with `kind = static` to the solid, including forces on magnetic materials,
current-carrying conductors, electrodes and dielectrics. The effect of the deformation on the
field is included if the solid has `large_deformation` and the adjacent region is part of
`[moving_mesh]`.

**Plasticity:** `plasticity` activates rate-independent von Mises plasticity for materials
with a `yield_stress`. It requires a time-dependent study, since the result depends on the
load history. `ep` is the accumulated equivalent plastic strain. Isotropic hardening is
defined by a yield stress that depends on it: `yield_stress = 250e6 + 2e9*ep`.
`plastic_heating = 0.9` is the fraction of the plastic work converted to heat in `[heat]`.
Without hardening, no solution exists above the limit load.

**Creep:** `creep` activates creep for materials with a `creep_rate`, the equivalent strain
rate, which may depend on `von_mises`, `ep` and the temperature, for example a power law:
`creep_rate = 1e-20*von_mises^4*exp(-3e5/(8.314*T))`. `ep` includes the creep strain. Creep
can be combined with `plasticity`.

**Viscoelasticity:** `relaxation` activates a Prony series of the shear modulus, given by the
relative moduli and the relaxation times. `youngs_modulus` and `poisson_ratio` are the
instantaneous values:

```
[material.polymer]
youngs_modulus = 1e9
poisson_ratio = 0.4
relaxation_fractions = 0.3, 0.5
relaxation_times = 1, 20
```

Relaxation is available in time-dependent studies and with a `frequency`, creep only in
time-dependent studies. Strongly relaxed stresses may require a smaller `tolerance` in
`[study]`.

All three can be combined with orthotropic materials and with `large_deformation`. Strains are
then logarithmic, and `yield_stress` is a Cauchy stress. If the hardening modulus is smaller
than the stress, the deformation localizes and the solution may not converge.

The hyperelastic laws can be combined with all three. `relaxation_fractions` then apply to all
of their coefficients.

**Remote loads** act on a solid through a point outside of the model:

```
[remote.shaft]
boundaries = bore
point = 0, 0, 0.3
force = 0, -500, 0
```

| Entry | Meaning |
|---|---|
| `boundaries` | Boundaries to which the load is distributed |
| `point` | Point of application, by default the origin |
| `force` | Total force, one value per axis; per length in 2D, and only along the axis with axial symmetry |
| `moment` | Total moment, one value per axis, or a single one in 2D |
| `rigid` | The boundaries are constrained to rigid-body motion |
| `displacement = 0, 0, free` | With `rigid`: prescribed displacement of the point |
| `rotation = 0, 0, free` | With `rigid`: prescribed rotations in radians, or a single one in 2D |

Without `rigid`, the load is distributed as a linearly varying traction and adds no stiffness.
With `rigid`, `shift_x_NAME`, ... is the displacement of the point, `tilt_x_NAME`, ... its
rotation (`tilt_z_NAME` in 2D), and `force_x_NAME`, ..., `moment_x_NAME`, ... are the
reactions of prescribed components. They can be used like `[global.NAME]`, also in `force`:
`force = -1e6*shift_x_shaft, 0, 0` is a spring at the point. `rigid` is limited to small
deformation.

**Bolt preload** is applied to the straight part of the shank, which should be a separate
domain:

```
[bolt.shank]
axis = 0, 0, 1
preload = 20e3
until = 1
```

| Entry | Meaning |
|---|---|
| `domains` | The shank, by default the domain with the name of the bolt |
| `axis` | Axial direction, not needed with axial symmetry |
| `preload` | Axial tensile force, per length in 2D |
| `until` | Time-dependent studies: time at which the bolt is locked. After it, the shortening is constant and the force results from the other loads |
| `tightening` | Instead of `preload`: prescribed shortening of the shank |

Without `until`, `preload` is the force under all loads of the model. `tightening_NAME` is the
shortening of the shank, `average(NAME): bolt_force_NAME` its axial force. The shortening from
one model can be used as `tightening` in another. Bolts are limited to small deformation and
isotropic materials without plasticity or creep.

**Fatigue:** `[fatigue]` estimates the number of cycles to crack initiation by the stress-life
method. The solution represents the maximum load, and proportional loading is assumed:

| Entry | Meaning |
|---|---|
| `stress_ratio` | Ratio of minimum to maximum stress: -1 (default) for fully reversed, 0 for pulsating loads |
| `mean_stress` | `goodman` (default), which needs an `ultimate_strength` unless the ratio is -1, `smith_watson_topper` or `ignored` |
| `cycles` | Number of cycles for which `fatigue_safety` is computed |

Materials require `fatigue_strength = A, b` of the Basquin law: a stress amplitude of
`A*(2*N)^b` leads to failure after `N` cycles. `fatigue_life` is the local number of cycles
for the amplitude of the equivalent stress, `fatigue_safety` the permissible load factor for
the given `cycles`. Effects of surface finish, size and welds must be included in `A`.
Non-proportional loading is not covered.

### Plates and beams

`[plate]` (2D, the sketch is the midplane) and `[beam]` (1D) solve the shear-deformable plate
and beam equations. Unknowns: deflection `w` and rotations `rx`, `ry` of the cross-section.
Derived: moments `Mxx`, `Mxy`, `Myy` per length and shear forces `Qx`, `Qy`, or `M` and `Q` in
beams, and `bending_stress`, the equivalent stress at the surfaces. Moments are positive where
the plate curves towards positive `w`.

| Entry | Where | Meaning |
|---|---|---|
| `thickness` | `[plate]` or domain | |
| `width`, `height` | `[beam]` or domain | Rectangular cross-section |
| `area`, `second_moment` | `[beam]` or domain | Arbitrary cross-section; `height` is needed for stresses |
| `load` | `[plate]`, `[beam]` or domain | Force per area, or per length of a beam |
| `tension` | `[plate]`, `[beam]` or domain | Axial tension, a force per length in plates and a force in beams |
| `temperature_difference` | `[plate]`, `[beam]` or domain | Upper minus lower surface, with the `expansion` of the material |
| `shear_factor` | `[plate]`, `[beam]` | 5/6 by default |
| `clamped` | boundary | Neither deflection nor rotation |
| `supported` | boundary | No deflection, free to rotate |
| `deflection`, `rotation = 0, free` | boundary | Prescribed values |
| `force`, `moment` | boundary | Per length of an edge, or at the end of a beam |

`inertia` and studies with `modes` or a `frequency` work as for solids. An elastic foundation
is a load that depends on the deflection: `load = -1e6*w`. A `[solid]` with
`out_of_plane = stress` in the same model adds the membrane problem; the membrane stress
contributes to the bending stiffness, including softening and buckling under compression.

For deflections above about half of the thickness, membrane stiffening is relevant if the
edges are held. `large_deflection` in `[plate]` or `[beam]` includes it and requires a
`[solid]` in the same domains. Slopes are limited to about 0.3. Above the critical load the
solution is not unique; a `[sweep]` of the load and a small lateral load lead to the buckled
solution.

### Shells

`[shell]` solves the shear-deformable shell equations on the mid-surface: a model of
`surfaces` in `[geometry]`, or [boundaries of volumes](#shells-on-boundaries). Unknowns:
displacement `ux`, `uy`, `uz` and rotation `rx`, `ry`, `rz` around the axes. Derived:
`von_mises`, the maximum of the equivalent stresses at both faces, `von_mises_outside` at the
face on the side of the normal and `von_mises_inside` at the opposite one; forces `Nxx`,
`Nxy`, ... and moments `Mxx`, ... per length, and shear forces `Qx`, ... Surfaces that share
an edge are rigidly connected.

| Entry | Where | Meaning |
|---|---|---|
| `thickness` | `[shell]` or domain | |
| `load = 0, 0, -770` | `[shell]` or domain | Force per area |
| `pressure` | `[shell]` or domain | Pressure on the side of the normal; a negative one acts on the other side, as in a tank |
| `temperature_difference` | `[shell]` or domain | Temperature on the side of the normal minus that on the opposite side, with the `expansion` of the material |
| `reference_temperature` | `[shell]` | Temperature of zero thermal strain (default 293.15) |
| `shear_factor` | `[shell]` | 5/6 by default |
| `clamped` | boundary | Neither displacement nor rotation |
| `supported` | boundary | No displacement, free to rotate |
| `symmetry = x` | boundary | Symmetry plane; the axis is its normal |
| `displacement = 0, 0, free`, `rotation` | boundary | Prescribed components |
| `force`, `moment` | boundary | Per length of an edge, with three components |

`inertia` and studies with `modes` or a `frequency` work as for solids. The formulation is
limited to small displacements. The bending boundary layer at edges and folds has a width of
about `sqrt(radius*thickness)`, which the mesh must resolve.

#### Shells on boundaries

In 3D models, `boundaries` selects the faces that are treated as shells, such as the wall of a
fluid-filled tank or the skin of a foam core:

```
[shell]
boundaries = wall, lid
like = steel

[shell.wall]
thickness = 2e-3

[shell.lid]
thickness = 4e-3

[shell.floor]
clamped
```

- The material belongs to `[shell]`, with the properties of `[material.NAME]` or `like`. In a
  model of `surfaces`, a property is given either there or in the material of the domain.
- A section below that names faces of the shell applies to these parts. It can contain
  everything in the table for domains and other properties of the material.
- A section that names any other face applies to the edge where it meets the shell. Supports
  are possible there, but no `force` or `moment`.
- With `[solid]`, both share their displacement, and `inertia` belongs to `[solid]`. The shell
  can continue where there is no solid.
- `[sound]`, `[flow]` and `[gas]` are fully coupled to the shell. They can be on both sides,
  with different pressures; two gases must be separate domains.
- For `[heat]` the shell only takes the temperature of the boundary; tangential heat
  conduction requires a [film](#thin-films).

All names of derived quantities start with `shell_`, such as `shell_von_mises` and `shell_Nxx`.
They, and the unknowns if there is no `[solid]`, only exist on these boundaries, as in
`max(wall): shell_von_mises`. The normal points out of the volume. If there are volumes on
both sides, `nx`, `ny` and `nz` show which way it points.

`large_deformation` is not supported. Regions of `[moving_mesh]` and flows with `deforms`
follow the displacement of the shell. `[refinement]` only considers errors of the volume
fields.

### Thin films

`[film.NAME]` models layers that are thin compared to the cells, such as foils, coatings and
circuit traces, on a boundary or interface:

```
[film.copper]
boundaries = trace
thickness = 35e-6
like = copper
```

It has the same properties as a material. The film

- conducts heat tangentially and stores it with `[heat]`; `source` is a volumetric heat
  source,
- conducts current tangentially, with Joule heating, with `[electric]` of `kind = currents`
  and an `electrical_conductivity`,
- acts as a membrane without bending stiffness on a `[solid]` if it has a `youngs_modulus`.
  `prestress` is the initial stress, `copper_von_mises` the equivalent stress. Its mass is
  included with `inertia`.

Fields are assumed constant across the thickness. For insulating or resistive layers, use
`contact_conductance`. With `large_deformation` or a moving mesh, `thickness` is the initial
value, and the change of thickness is included.

### Electric fields

`[electric]` needs `kind = currents` or `kind = static`. Unknown: potential `V`.
Derived: field `Ex`, ... and its strength `E`; `Jx`, ... and `joule_heating` for
currents, `Dx`, ... for static fields.

| Entry | Where | Meaning |
|---|---|---|
| `kind = currents` | `[electric]` | What is computed, `currents` or `static` |
| `potential` | boundary | Prescribed value |
| `current_density` | anywhere, `currents` | Inward current per area or volume |
| `charge_density` | anywhere, `static` | Charge per area or volume |
| `contact_conductance` | interface, `currents` | Current per area and jump of the potential |
| `current = 2` | boundary, `currents` | Total inward current |
| `charge = 1e-9` | boundary, `static` | Total charge |
| `circuit = 12, 0.3` | boundary, `currents` | Voltage source with a series resistance |
| `floating` | boundary | Conductor at floating potential |
| `exterior = 1` | outer boundary | Unbounded exterior, see [below](#unbounded-exterior) |
| `magnetic_field = 0, 0, 1.5` | `[electric]`, `currents` | Applied flux density for moving conductive fluids |
| `displacement_current` | `[electric]`, `currents` | Includes the displacement current in time-dependent studies, see below |

`current`, `charge`, `circuit` and `floating` define equipotential boundaries whose potential
is determined by the entry. The heat generated at a `contact_conductance` is distributed
equally to both sides.

**Magnetohydrodynamics:** with a `magnetic_field`, the current density in the fluids of
`[gas]` and `[flow]` is `J = electrical_conductivity*(E + v×B)`. The Lorentz force
`lorentz_x`, ... per volume is applied to the fluids automatically. Joule heating of a gas
requires `source = joule_heating` in `[gas]`. The field always has three components:
`x, y, z`, or radial, azimuthal and axial with `axisymmetric`. They can be formulas and
contain `Bx` and `By` of `[magnetic]`. Out-of-plane currents are assumed to be short-circuited
outside of the model. The induced magnetic field is neglected, which requires a small magnetic
Reynolds number: `4e-7*pi` times conductivity, velocity and length must be far below 1.

In studies with a `frequency`, a `relative_permittivity` adds the displacement current. In
time-dependent studies it is activated by `displacement_current`, with a default permittivity
of 1. It is relevant for poor conductors whose charge relaxation time,
`8.854e-12*relative_permittivity` divided by the conductivity, is comparable to the time scale
of the voltage. In metals it is negligible.

In 2D models, currents and charges are per unit depth. `average(NAME): V` is the potential of
an electrode, `reaction(NAME): V` its inward current or charge.

**Thermoelectricity:** with `[heat]`, a `seebeck_coefficient` in V/K activates the Seebeck,
Peltier and Thomson effects. `T` must be absolute. The heat flux includes the Peltier heat, so
`reaction(cold): T` is the cooling power at the cold side.

**Piezoelectricity** couples `[solid]` with `[electric]` of `kind = static`, also in the
frequency domain and in modal analysis. Two properties are required:

| Property | Meaning |
|---|---|
| `piezoelectric = d31, d33, d15` | Strain coefficients in m/V: transverse, longitudinal and shear |
| `polarization = 0, 1` | Direction along the axes of the model, of any length, not turned by `angle` |

Elastic properties refer to constant field, `relative_permittivity` to constant stress. A
boundary without a condition carries no charge (open circuit).

### Semiconductors

`[semiconductor]` solves the drift-diffusion equations for electrons and holes with the
Poisson equation. Unknowns: the electric potential `V` and, in materials with a `band_gap`,
the quasi-Fermi potentials `phi_n` and `phi_p` of electrons and holes. Other domains are
insulators. Example of a diode:

```
[material.silicon]
like = silicon
electron_lifetime = 1e-6
hole_lifetime = 1e-6

[semiconductor]

[semiconductor.p]
acceptors = 1e23

[semiconductor.n]
donors = 1e22

[semiconductor.anode]
voltage = 0.6

[semiconductor.cathode]
voltage = 0

[results]
current = reaction(anode): current
```

| Property of materials | Meaning |
|---|---|
| `band_gap` | In eV |
| `electron_affinity` | Electron affinity, in eV |
| `conduction_states`, `valence_states` | Effective densities of states of both bands, in 1/m³ |
| `electron_mobility`, `hole_mobility` | In m²/(V s) |
| `electron_lifetime`, `hole_lifetime` | Lifetimes of Shockley-Read-Hall recombination at midgap traps, in s. Not included if omitted |
| `radiative_recombination` | Coefficient of radiative recombination, in m³/s |
| `auger_recombination` | Auger coefficients for electrons and holes, in m⁶/s |
| `relative_permittivity` | Also for insulators |

Properties may depend on `T`, the total doping density `impurities` (donors plus acceptors),
the position and all unknowns, for example `electron_mobility = 0.1/(1 + 0.1*E/1e5)` for
velocity saturation. `like = silicon` provides all properties except the lifetimes, which
depend on the material quality.

| Entry | Where | Meaning |
|---|---|---|
| `donors`, `acceptors` | `[semiconductor]`, domains | Densities of ionized dopants in 1/m³, formulas of the position. Values of the main section and of a domain are added |
| `generation` | `[semiconductor]`, domains | Optical generation rate of electron-hole pairs, in 1/(m³ s) |
| `temperature` | `[semiconductor]` | 300 K by default, or `T` where `[heat]` is active |
| `statistics` | `[semiconductor]` | `boltzmann`, or `fermi` for degenerate densities, above about 1e24 1/m³ |
| `voltage` | boundaries | Ohmic contact at this voltage |
| `schottky` | with `voltage` | Schottky contact instead, with this electron barrier in eV |
| `gate`, `work_function` | boundaries | Voltage and work function (in eV) of a gate electrode on an insulator |
| `surface_recombination = 10, 10` | boundaries | Surface recombination velocities of electrons and holes, in m/s |
| `charge_density` | boundaries | Fixed interface charge, in C/m² |

At least one boundary requires a `voltage`. All other boundaries are insulating. Derived: the
densities `electrons` and `holes`, the field `Ex`, ... and `E`, the current densities `Jnx`,
... of electrons, `Jpx`, ... of holes and `Jx`, ... of both, and `recombination`.

`reaction(anode): current` is the terminal current into the device through contacts and gates,
including the displacement current in time-dependent and frequency-domain studies. It is
substantially more accurate than an integral of `Jx`, in particular for reverse currents. With
`frequency` and `operating_point`, `voltage = 0.6 + oscillating(1e-3)` yields the small-signal
conductance and capacitance.

The solver ramps all voltages and the generation simultaneously; `[sweep]` starts from the
previous solution. The mesh must resolve junctions and inversion layers, typically with a few
nanometers. With `[heat]`, Joule heating and recombination heat are included; of the absorbed
light, only the energy released by recombination is considered. Not included: thermoelectric
currents, impact ionization, tunneling and quantum confinement. See
`examples/transistor.model`.

### Particles

`[particles.NAME]` computes trajectories of particles, such as electrons, ions, droplets, dust
or bubbles. Each trajectory represents a steady stream. Example: electrons between two plates:

```
[electric]
kind = static

[electric.cathode]
potential = 0

[electric.anode]
potential = 1000

[particles.electrons]
mass = 9.1093837e-31
charge = -1.602176634e-19

[particles.electrons.cathode]
current = 1e-3
temperature = 1200

[results]
current = arriving(anode): electrons*1.602176634e-19
power = arriving(anode): electrons_energy
```

| Entry of `[particles.NAME]` | Meaning |
|---|---|
| `mass` | In kg, or `diameter` and `density` of spheres |
| `charge` | In C, with its sign |
| `force = 0, 1e-15` | Additional force in N, a formula that may contain the velocity |
| `magnetic_field = 0, 0, 0.1` | Three components in T, instead of the computed field |
| `gravity = 0, -9.81` | Gravity, including buoyancy in a fluid |
| `relativistic` | Relativistic equation of motion |
| `pulse` | A function of the time `t` that multiplies all sources |
| `longest_time` | Maximum time of flight in s. Required if particles can be trapped |
| `domains` | Domains of the particles, all by default |

Charged particles are subject to the fields of `[electric]` and `[magnetic]`, particles with a
`diameter` to the drag of `[flow]` and `[gas]`, with the drag coefficient of a sphere. The
coupling is two-way: space charge enters the electric field, drag acts on the fluid, and the
kinetic energy of impacting particles is a heat source where `[heat]` is active. Fields and
trajectories are iterated to convergence.

Subsections release particles from a boundary, a domain or a point, or define boundary
conditions. Without `bounce`, trajectories end at the outer boundary of the domains.

| Entry of `[particles.NAME.PLACE]` | Meaning |
|---|---|
| `rate`, `current` | Total rate in particles per second, or total current in A |
| `flux` | Rate per area or volume, a formula of the position |
| `position = 0, 0.01` | Point source. The name of the section is then arbitrary |
| `speed` | Normal to the boundary, in m/s |
| `velocity = 1e6, 0` | Instead of `speed`. A third component is the out-of-plane or azimuthal one |
| `temperature` | Adds a thermal velocity distribution at this temperature in K; at boundaries, that of thermionic emission |
| `spread = 5` | Half-angle of the emission cone in degrees, with uniform distribution over the solid angle |
| `count = 200` | Number of trajectories |
| `bounce = 1` | Reflection with this coefficient of restitution for the normal velocity, which may depend on the velocity |
| `absorbs` | Ends trajectories at an interface between domains |

`NAME` is the number density. Individual particles have the velocity `NAME_vx`, ...
(`NAME_vr`, `NAME_vz` and `NAME_vphi` with axial symmetry), `NAME_speed` and the kinetic
energy `NAME_energy` in J. `force`, `bounce` and results can use them.
`arriving(screen): beam` is the total rate of particles that end at a boundary.
`arriving(screen): beam*r^2` is weighted by a formula of the position, the velocity and the
time of flight `t`; divided by `arriving(screen): beam`, it is a mean value.

The density is averaged over the cells around each vertex, which requires several trajectories
per cell. In time-dependent studies, streams are quasi-steady, which is valid if fields change
little during the time of flight. `pulse = sin(100*t)^2` in `[particles.NAME]` multiplies all
sources by a function of `t`. Collisions between particles are neglected. Near the
space-charge limit, a fine mesh is required at the emitter.

### Light rays

`[rays.NAME]` implements geometrical optics, valid for wavelengths much smaller than the model
dimensions; otherwise use [waves](#electromagnetic-waves). Rays propagate in domains whose
material has a `refractive_index`; all others absorb them at the surface. Example: a laser
beam that heats a filter:

```
[material.glass]
refractive_index = 1.5
absorption = 20
conductivity = 1

[heat]

[rays.laser]

[rays.laser.left]
intensity = 1e6*exp(-(y/1e-3)^2)

[results]
passed = arriving(right): laser
```

| Property of materials | Meaning |
|---|---|
| `refractive_index` | Relative to vacuum; 1 for air. May be a continuous formula of the position or of unknowns such as `T` (gradient-index media) |
| `absorption` | Absorption coefficient, in 1/m |

At interfaces between two of these domains, rays are split into a refracted and a reflected
part by the Fresnel equations for unpolarized light. Rays leave the model at outer boundaries.

| Entry of `[rays.NAME.PLACE]` | Meaning |
|---|---|
| `power` | Total power in W |
| `intensity` | Power per area of a boundary, or per volume of a domain, a formula of the position |
| `position = 0, 0.01` | Point source. The name of the section is then arbitrary |
| `direction = 1, 0` | Direction of emission, by default normal to the boundary |
| `spread = 5` | Half-angle of the emission cone in degrees |
| `diffuse` | Diffuse (Lambertian) emission |
| `count = 200` | Number of rays |
| `mirror = 0.95` | Reflectance; the remainder is absorbed |
| `coating = 0.01` | Reflectance of a coating, instead of the Fresnel equations; the remainder is transmitted |
| `absorbs` | Absorbs all rays at this boundary |

`NAME` is the fluence rate in W/m², summed over all directions, and `NAME_absorbed` the
absorbed power density. Where `[heat]` is active, absorption in the volume and at surfaces is
a heat source. `arriving(screen): laser` is the incident power in W, also with a formula of
the position, the time of flight `t` and the direction `laser_kx`, ... as for
[particles](#particles). `pulse` and time-dependent studies are treated in the same way. Plots
with `tracks = laser` omit reflected rays with less than 10 % of the power.

Interference and diffraction are not included. The resolution of a focus is limited by the
cell size.

### Electrolytes and electrodes

`[electrolyte]` solves ion transport in electrolytes, for example for batteries,
electroplating and corrosion; `[electrode.NAME]` defines the electrode reactions. Unknown:
potential `Ve` of the electrolyte, and with `initial` also the concentration `ce` of its salt
in mol/m³. Derived: current density `Jex`, ...

```
[electrolyte]
initial = 1000

[electrode.negative]            # a porous domain with this name
active_fraction = 0.6
exchange_current = 2*sqrt(ce/1000*filling*(1 - filling))
equilibrium = 0.1 + 0.6*exp(-25*filling)
particle_radius = 10e-6
particle_diffusivity = 4e-14
maximum_concentration = 3e4
initial_filling = 0.8
```

Materials require an `ionic_conductivity` in S/m and, with `initial`, a `diffusivity` and the
cation `transference_number`. `thermodynamic_factor` (1 by default) is `1 + d(ln f)/d(ln c)`
with the activity coefficient `f`. All values are those of the bulk electrolyte. In materials
with a `porosity`, effective values are obtained by the factor `porosity/tortuosity`, or
`porosity^1.5` (Bruggeman) without a `tortuosity`. The `electrical_conductivity` of a porous
electrode is the effective value.

| Entry of `[electrolyte]` | Where | Meaning |
|---|---|---|
| `initial` | `[electrolyte]` | Initial concentration. Stationary studies conserve this amount of salt unless a `concentration` is prescribed |
| `temperature` | `[electrolyte]` | 298.15 K by default, or `T` where `[heat]` is active |
| `charge_number` | `[electrolyte]` | Charge number of cation and anion, 1 by default |
| `potential`, `concentration` | boundary | Prescribed values |
| `current_density` | anywhere | Inward cation current per area or volume |
| `inflow` | anywhere | Inward salt flux |

An electrode is a boundary or a porous domain. Without `boundaries` or `domains`, the name of
the section selects it. The reaction current density, positive from the metal into the
electrolyte, follows from the overpotential `n = V - Ve - equilibrium` by the Butler-Volmer
equation:

    exchange_current * (exp(a*F*n/(R*T)) - exp(-c*F*n/(R*T)))

| Entry of `[electrode.NAME]` | Meaning |
|---|---|
| `exchange_current` | Exchange current density in A/m², may depend on all unknowns |
| `equilibrium` | Equilibrium potential in V, metal relative to electrolyte |
| `transfer = 0.5, 0.5` | Transfer coefficients `a` and `c`, including the number of electrons |
| `kinetics = linear` | Linearized kinetics, instead of `butler_volmer` |
| `limiting_current` | Limiting current density, for example due to oxygen transport |
| `entropy` | Entropic coefficient, the temperature derivative of the equilibrium potential in V/K, for `[heat]` |
| `cation_fraction` | Fraction of the reaction current carried by cations of the salt, 1 by default |
| `potential` | Potential of the metal, if not computed by `[electric]` |
| `current` | Instead of `potential`: total current into the electrolyte. The resulting potential is `potential_NAME` |
| `area` | Specific surface area of a porous domain, in 1/m |

Without `potential` and `current`, the potential of the metal is computed by `[electric]` with
`kind = currents`, in the same porous domain or on the other side of the boundary. At least
one potential must be prescribed.

**Intercalation:** diffusion in spherical active particles is solved along the radius at every
point of the porous electrode. This requires a time-dependent study:

| Entry of `[electrode.NAME]` | Meaning |
|---|---|
| `particle_radius` | In m |
| `active_fraction` | Volume fraction of the active material, instead of `area` |
| `particle_diffusivity` | In m²/s, may depend on `filling` |
| `maximum_concentration` | In mol/m³ |
| `initial_filling` | Between 0 and 1 |

In the formulas of an electrode, `filling` is the surface concentration of the particles
relative to `maximum_concentration`. In other formulas it is `filling_NAME`;
`mean_filling_NAME` is the mean over the particle. `reaction_NAME` is the reaction current
density, `overpotential_NAME` the overpotential. At a boundary to a metal, both are defined on
the electrolyte side.

Additional reactions at the same electrode are defined by `[reaction.NAME]` with the entries
from `exchange_current` to `cation_fraction`. If `[electrode.NAME]` has no `exchange_current`,
only these reactions apply. Example: corrosion of steel:

```
[electrode.wall]
boundaries = steel/water

[reaction.iron]
electrode = wall
exchange_current = 1e-2
equilibrium = -0.6
transfer = 1, 1

[reaction.oxygen]
electrode = wall
exchange_current = 1e-4
equilibrium = 0.6
limiting_current = 0.5
```

`reaction_iron` and `overpotential_iron` refer to the individual reaction, `reaction_wall` is
the sum. Reactions can be coupled to `[species]`: `inflow = reaction_oxygen/(4*96485)`. With
`[heat]`, Joule heating, overpotential losses and the reversible heat (`entropy`) are
included. See `examples/battery.model`.

### Magnetic fields

2D: currents are out-of-plane, or azimuthal with axial symmetry; the unknown `A` is the vector
potential in the same direction. 3D: the unknowns are `Ax`, `Ay`, `Az`. 1D: currents flow
along `z`, and the field is `By`. Derived: flux density `Bx`, ... and its magnitude `B`, field
strength `Hx`, ...

| Entry | Where | Meaning |
|---|---|---|
| `insulated` | boundary | No normal flux |
| `exterior` | outer boundary | Unbounded vacuum around the model, see [below](#unbounded-exterior) |
| `current_density` | anywhere | Current per area in a domain or per length on a boundary, with one or three components |
| `frequency` | `[magnetic]` | Time-harmonic field, see below |
| `phase = 90` | with `current_density` | Phase of a time-harmonic current in degrees |

Eddy currents are included in materials with an `electrical_conductivity`. Their losses,
`induction_heating`, are a source in `[heat]`.

`frequency` in `[magnetic]` selects a time-harmonic field, while all other physics are
stationary or time-dependent on a slower scale, as in induction heating. Currents are then
amplitudes. `A`, `Bx`, `Hx`, ... are the real parts, `A_im`, `Bx_im`, `Hx_im`, ... the
imaginary parts, `B` is the amplitude and `induction_heating` the time average. Materials may
depend on `T` and `B`; for a dependence on `B`, the permeability at the amplitude is used
(equivalent linearization).

**Core losses** of laminated or ferrite cores are computed from the solution as `core_loss`
per volume. They are a source in `[heat]` but have no effect on the field. A time-dependent
study or a `frequency` in `[magnetic]` is required:

| Property | Loss per volume for a frequency `f` and an amplitude `B` |
|---|---|
| `hysteresis_loss = k, n` | `k*f*B^n`, with `n = 2` by default |
| `lamination_thickness = d` | `pi^2/6*electrical_conductivity*(d*f*B)^2`, eddy current losses within the sheets. Macroscopic eddy currents are then suppressed |
| `excess_loss = k` | `k*(f*B)^1.5` |

Losses per mass from data sheets must be multiplied by the density. In time-dependent studies,
the losses are computed from the instantaneous rate of the flux density. For sinusoidal fields
their mean equals the values in the table; for purely rotating fields, the hysteresis loss
with `n = 2` is twice as large. The accuracy is lowest for minor loops with a large DC bias.

**Coils** and bars driven by a current or a voltage:

```
[coil.primary]
domains = left_side
return = right_side        # the same wires on their way back
turns = 200
voltage = 325*sin(2*pi*50*t)
fill = 0.5
length = 0.05
```

| Entry | Meaning |
|---|---|
| `domains` | Domains with current along `z`, around the axis or along `direction`; by default the domain with the name of the coil |
| `return` | Domains with current in the opposite direction, in 2D |
| `current` or `voltage` | Formula of the time and of global quantities such as `current_b` of another coil |
| `phase` | Phase of a given current or voltage in degrees, with a `frequency` in `[magnetic]` |
| `turns` | Number of turns in series, 1 by default |
| `resistance` | Of the whole coil, instead of the one from `electrical_conductivity` |
| `fill` | Fill factor of the conductor in the cross-section, 1 by default |
| `solid` | Solid conductor with skin and proximity effect |
| `length` | Out-of-plane length, 1 m by default |
| `direction`, `area` | Direction of the current and area across it, in three dimensions |
| `copies` | Number of identical parts in series, of which the model contains one |

The voltage of a coil is `resistance*current` plus the time derivative of the flux linkage.
Coils are modeled as stranded: the current density is uniform, and eddy currents in the wires
are neglected. In a `solid` conductor (2D only), the current density results from the voltage
and the induced field. It requires an `electrical_conductivity`; `resistance`, `turns`, `fill`
and `return` are not applicable.

`current_NAME`, `voltage_NAME` and `flux_NAME` can be used in all formulas like the unknowns
of `[global.NAME]`; `average: current_NAME` in `[results]` returns the value. The losses
`coil_heating` are a source in `[heat]`. With a `frequency` in `[magnetic]`, currents and
voltages are amplitudes, names with `_im` are imaginary parts, and losses are time averages.
Formulas such as `voltage = -50*current_b`, for a coil with a load of 50 ohms, then apply to
both parts. Example: star connection of three coils:

```
[coil.a]
voltage = 325*sin(2*pi*50*t) - star
...
[global.star]
storage = 0
source = current_a + current_b + current_c
```

In 3D, the current must flow in closed loops or end at outer boundaries: around the `z` axis,
`direction` is `-y, x, 0`. The magnitude of `direction` is irrelevant.

**Rotating machines** in 2D require a circular boundary in the air gap between the rotating
and the stationary part, with a separate air domain on each side:

```
[rotation]
boundaries = slide
angle = 360*50*t           # in degrees
```

| Entry | Meaning |
|---|---|
| `boundaries` | The circle |
| `angle` | Formula of the time and of global quantities such as `[global.NAME]`, in degrees |
| `center` | Center of the circle, `0, 0` by default |
| `outer` | The outer part rotates instead of the inner one |

The rotating part is described in co-rotating coordinates; the mesh is not moved. `x`, `y`,
`Bx`, ... refer to these axes there, so `magnetization` is specified for the angle 0, and
`at(x, y)` is a material point. Images and files show the rotated position. A `torque`
requires cells of air between the listed domains and the circle. Time-dependent studies with
magnets should use `start = stationary` in `[study]`; otherwise the field builds up within the
first time step.

For machines with identical poles, a single sector between two radial cuts is sufficient:

```
[sector.rotor]
boundaries = rotor_cut_1, rotor_cut_2
antiperiodic

[sector.stator]
boundaries = stator_cut_1, stator_cut_2
antiperiodic
```

| Entry | Meaning |
|---|---|
| `boundaries` | Both cuts, or their parts on one side of the circle |
| `antiperiodic` | Fields and currents have the opposite sign in the next sector, as for a single pole. Without it, they are the same |
| `center` | Center of the rotation, `0, 0` by default |

Torques and losses refer to one sector. Coil voltages refer to the whole machine if `copies`
is the number of sectors.

In 3D, `order = 1` selects edge elements with a constant flux density per cell. They have
fewer unknowns on the same mesh but require many more for the same accuracy.

Large 3D models are solved iteratively, including models with conductors, iron and a
`frequency`. The memory demand is several times lower than with `linear_solver = direct`.

### Electromagnetic waves

`[waves]` solves Maxwell's equations for full-wave problems, usually in the frequency domain.
The `frequency` is given in `[study]`, or in `[waves]` if all other physics are stationary or
time-dependent on a slower scale, as in microwave heating. A study with `modes` and
`near_frequency` computes resonances of lossless cavities and, in 2D, cut-off frequencies of
waveguides.

Unknown: the complex amplitude of the electric field. 3D: `Ex`, `Ey` and `Ez`. 2D: `Ez`, or
`Ephi` with axial symmetry, for `polarization = out_of_plane` (default), and the other
components for `polarization = in_plane`. 1D: `Ey`. Derived: magnitude `E`, magnetic field
strength `Hx`, ..., Poynting vector `Sx`, ... and `wave_heating`, a source in `[heat]`. With a
separate `frequency`, `Ex_im`, `Hx_im`, ... are the imaginary parts, and `Sx` and
`wave_heating` are time averages.

Materials may have a `relative_permittivity`, a `relative_permeability`, a
`loss_tangent` and an `electrical_conductivity`. With a `frequency` in `[study]`, the first two
may also be complex, with a negative imaginary part for losses: `relative_permeability = 4 - 0.5*i`.

`order = 3` in `[waves]`, available in 3D and with `polarization = in_plane`, is recommended
for propagation over many wavelengths. The error is of third order in the cell size, and the
default cell size is doubled. For a long waveguide this reduces the number of unknowns to one
fifth at the same accuracy. The gain is smaller at sharp edges, where the field is singular,
and at curved walls, where the geometry is approximated quadratically. Time-dependent studies
support at most order 2.

| Entry | Where | Meaning |
|---|---|---|
| `conductor` | boundary | Perfect electric conductor |
| `metal = 5.8e7` | boundary | Metal with this conductivity, for small skin depth |
| `open` | boundary | First-order absorbing boundary, reflection-free at normal incidence, also for lossy materials |
| `impedance` | boundary | Surface impedance, the ratio of tangential electric and magnetic field |
| `port = TE10` | boundary | Waveguide port with the given mode |
| `power = 1` | with `port` | Time-averaged incident power, 0 by default |
| `axis = 0, 0, 1` | with `port` | Field direction at the center of a circular port, for `TE11` |
| `incoming = 0, 1` | with `open` or `impedance` | Electric field of an incident wave |
| `direction = 1, 0` | with `incoming` | Direction of propagation, by default normal to the boundary |
| `electric_field` | boundary | Prescribed tangential field |
| `current_density` | anywhere | Impressed current density, per width on boundaries |
| `phase` | with a source | Phase in degrees, possibly a formula |
| `absorbing` | domain | Perfectly matched layer |

Boundaries without a condition are perfect magnetic conductors, that is, symmetry planes with
tangential electric field.

An `absorbing` layer encloses the box that contains all other domains. A thickness of half a
wavelength with five cells is sufficient. Material regions adjacent to the layer must be
continued in it.

**Ports** excite and absorb a single mode of a waveguide or cable. The cross-section is
recognized from the boundary, which must be plane and adjacent to a single lossless material.
The first mode index refers to the longer side:

| Cross-section | Modes |
|---|---|
| Rectangle | `TE10`, `TE01`, `TE11`, `TM11`, ... with numbers up to 9 |
| Circle | `TE11`, `TM01` |
| Ring, as in coaxial cables | `TEM` |
| 2D, `out_of_plane` | `TE1`, `TE2`, ... |
| 2D, `in_plane` | `TEM`, `TM1`, `TM2`, ... |
| Axisymmetric | `TEM` for a ring, `TM01` for a circle, `TE01` for a circle with `out_of_plane` |
| 1D | `TEM` |

The edges of the port must be adjacent to a `conductor`, or to a symmetry plane if compatible
with the mode. In 2D, `power` is per unit depth. Results refer to the outgoing wave:
`port(NAME): decibel` or `amplitude` relative to the power that enters through all ports, its
`phase` in degrees, and its mean `power`. `NAME` is that of the section `[waves.NAME]`. With
`power` at a single port, the values in decibels are the parameters S11, S21, ... Other modes
are partly reflected, so ports require a distance to discontinuities; half the width of the
waveguide is often sufficient.

**Far field:** `[far_field]` computes radiation patterns by a near-to-far-field transformation
on a closed surface:

```
[far_field]
boundaries = inside
ground = z

[results]
strongest = far_field(max): decibel
upwards = far_field(0, 0, 1): directivity

[graph.pattern]
far_field = z, x
```

| Entry | Meaning |
|---|---|
| `boundaries` | Closed surface around all sources and bodies, such as the inside of an `absorbing` layer |
| `ground = z` | Infinite conducting ground plane at `z = 0` |
| `electric_symmetry = z` | Symmetry plane at `z = 0`, modeled by a `conductor` |
| `magnetic_symmetry = x, y` | Symmetry planes without a condition |

The surface ends at these planes. The adjacent material must be homogeneous and lossless,
without currents within one element of the surface. `far_field(max)` refers to the direction
of the maximum; other directions are given by a vector, `r, z` with axial symmetry.
`directivity` is the radiation intensity relative to its mean over all directions, `decibel`
the same in dB, and `intensity` the power per solid angle, or per angle and depth in 2D.
Losses in the antenna and mismatch at its port are not included. The graph shows the
directivity in dB over the angle from the first axis to the second one, with a range of 40 dB.

**Time domain:** in a study with an `end` and without a `frequency`, waves are solved in the
time domain, for example for radar pulses. `incoming`, `electric_field` and `current_density`
are then formulas with `t`. All quantities are instantaneous, and `wave_energy` is the energy
density. `metal`, `phase` and `loss_tangent` are not available, and `absorbing` layers must
not be conductive. Material properties must be constant in time. An `initial` electric field
is supported if it has one component. Time integration introduces slight numerical damping,
which decreases with the `tolerance` of the study.

### Sound

Unknown: the sound pressure `p`, or `p_sound` in combination with `[flow]` or `[gas]`.
Requires `density` and `sound_speed`, and a time-dependent, modal or frequency-domain study.

| Entry | Where | Meaning |
|---|---|---|
| `pressure` | boundary | Prescribed pressure, 0 for a sound-soft opening |
| `velocity` | boundary | Inward normal velocity of a vibrating wall |
| `open` | boundary | Non-reflecting boundary, except for materials with an `electrical_conductivity` |
| `impedance` | boundary | Specific acoustic impedance of an absorbing wall |
| `exterior` | boundary | Unbounded exterior of the same fluid, with a `frequency` |
| `incoming = 1` | with `exterior` | Pressure amplitude of an incident plane wave, possibly complex |
| `direction = 1, 0` | with `incoming` | Direction of propagation, along the axis with `axisymmetric` |

With a `frequency`, `Ix`, ... is the time-averaged sound intensity, and
`integral(BOUNDARY): Ix*nx + Iy*ny` the sound power through a boundary.

Boundaries without a condition are sound-hard walls. Solids with `inertia` are fully coupled
to the adjacent sound field.

The region may be part of `[moving_mesh]`. Large changes of shape are supported if they are
slow compared to the speed of sound. Only moving solids generate sound; other walls require a
`velocity`.

### Incompressible flow

Unknowns: velocity `vx`, ... and pressure `p`. Derived: `speed` and `shear_rate`. Requires
`density` and `viscosity`. Non-Newtonian fluids are defined by a viscosity that depends on the
shear rate, for example the power law `viscosity = 5 * max(shear_rate, 0.01)^-0.6`. Viscous
heating is added by `source = 0.1 * shear_rate^2` in `[heat]`, where 0.1 is the viscosity.

| Entry | Where | Meaning |
|---|---|---|
| `wall` | boundary | No-slip wall, at rest or with the given `velocity` |
| `velocity = 1, free` | boundary | Prescribed components |
| `pressure` | boundary | Pressure at an inlet or outlet |
| `force` | anywhere | Force per volume or area |
| `gravity = 0, -9.81` | `[flow]` | Gravity, with the `density` of the material |
| `rotation = 10` | boundary | Angular velocity of a rotating wall, in rad/s |
| `swirl` | boundary | Prescribed azimuthal velocity, 0 by default at inlets |

`swirl` in `[flow]` adds the azimuthal velocity `vt` to axisymmetric flow, for example for
stirred vessels, bearings and cyclones. `swirl_stress` is the azimuthal wall shear stress; the
torque is `integral(lid): r*swirl_stress`. For turbulent swirling flow, the model `sst` is
recommended.

Boundaries without a condition are openings to quiescent surroundings: the static pressure is
0 for outflow, and the total pressure is 0 for inflow. `pressure` prescribes the static
pressure for inflow and outflow. If a pressure-driven flow diverges at an inlet, omit the
condition or use `velocity`. If the velocity is prescribed on all boundaries,
`zero_pressure_at = x, y` in `[flow]` is required to fix the pressure level.

Convection-dominated transport of heat or momentum can cause spurious oscillations on coarse
meshes; `weakform run` issues a warning. `stabilized` in `[flow]` and `[heat]` adds a
consistent stabilization, with little effect on smooth solutions.

`order = 1` in `[flow]` selects linear elements for the velocity, which are always stabilized.
They are intended for large 3D models: time and memory per cell are a fraction of those of
quadratic elements, but about half the cell size is required for the same accuracy. A gap
resolved by a single linear cell has no flow; `weakform run` issues a warning.

`method = volumes` selects a vertex-centered finite volume method. It is locally conservative
for mass, heat and species, has the same number of unknowns as `order = 1`, and supports the
same couplings: heat, species, turbulence, solids and moving meshes. The accuracy of the
velocity is that of `order = 1`. Over- and undershoots of temperature and concentration at
steep gradients are largely suppressed, at the cost of slightly more numerical diffusion.

Finite volumes are recommended for steep gradients of concentration or temperature and for
turbulent heat transfer in 3D. For the flow field itself, quadratic elements are substantially
more accurate on the same mesh, provided they converge. `weakform run` and the interface
suggest volumes where they are expected to be advantageous.

By default, turbulent flow in 3D uses linear elements, all other flows quadratic elements
(`order = 2`).

With linear elements and volumes, temperature, concentrations and the phase fraction also use
linear elements, unless their section defines an `order`.

`turbulent` in `[flow]` solves the Reynolds-averaged equations with an eddy viscosity model:

| Entry | Recommended for |
|---|---|
| `turbulent = spalart_allmaras` | Attached boundary layers and slender bodies; one equation; the default |
| `turbulent = k_epsilon` | Free shear flow and mixing; predicts separation from curved walls too late |
| `turbulent = sst` | Adverse pressure gradients and separation; Menter's shear stress transport model |

A `wall` uses wall functions, so the viscous sublayer need not be resolved. The velocity at
the boundary is then nonzero; it represents the velocity at a small distance from the wall.
Boundaries with all velocity components prescribed are inlets, where `turbulence` is the ratio
of eddy to molecular viscosity: `3` (default) for low free-stream turbulence, 100 or more
downstream of obstacles. `nu_t` is the kinematic eddy viscosity, which also contributes to
heat transport. For `k_epsilon` and `sst`, `intensity` is the turbulence intensity at inlets,
0.02 by default; `k_t` is the turbulent kinetic energy and `omega_t` the specific dissipation
rate. The thermal wall function implies that `T` in the fluid at the wall differs from the
wall temperature, which is the prescribed one or that of an adjacent domain with `[heat]`.
`convection` and `radiation` also refer to the wall temperature. Surfaces of solids are walls.
If they move in a time-dependent study, `[flow]` requires `deforms`.

For the highest accuracy, use `[mesh.layers]` with a `first` height that results in
`average(wall): y_plus` of about 1 or less. `y_plus` is the dimensionless wall distance of the
mesh boundary. Values up to a few hundred are permissible if the wall-adjacent cells are thin
compared to the boundary layer.

On all walls, `friction_x`, ... is the wall shear stress, also in laminar flow. The total drag
is `integral(wing): friction_x + p*nx`.

If Newton's method does not converge for a stationary flow, pseudo-time stepping is used. For
inherently unsteady flows, the result is a time average, and a warning reports the amplitude
of the fluctuations. Use a study with an `end` to resolve them.

**Fluid-structure interaction:** at interfaces with a domain with `[solid]`, no-slip and
two-way coupling are applied automatically. With `deforms` in `[flow]`, the fluid domain
follows the deformation of the solid. Its other boundaries are fixed unless
`mesh_displacement = free, 0` allows the mesh to slide along them, for example at a wall next
to a piston.

### Moving mesh

`[moving_mesh]` lists `domains` without solids whose mesh follows the deformation of adjacent
solids, for example in valves, pumps and electrostatic actuators. For a flow, `deforms` is
equivalent. All equations in these regions are solved in the current configuration (arbitrary
Lagrangian-Eulerian formulation). A `[porous]` material moves with the mesh without mechanical
stiffness, and the pore fluid is displaced by compression.

The mesh follows adjacent solids and is fixed at other boundaries. `displacement` in
`[moving_mesh.NAME]` overrides this, for example `free, 0` for sliding along a wall, or
`0, 0.01*sin(20*t)` for a prescribed piston motion. The fluid at such a boundary requires a
matching `velocity`. Closure of a gap (change of topology) is not supported. If the solution
fails because of collapsed cells, their location is reported.

In these regions and in solids with `large_deformation`, integrals, mean values, fluxes and
fields refer to the current configuration. `at` and the coordinates `x`, `y`, `z` in results
refer to the initial configuration. `mesh_x`, ... is the mesh displacement of non-solid
regions.

### Two-phase flow

`[phases]` models two immiscible fluids by a phase-field method. Unknown: `phase`, 1 in the
first fluid and 0 in the second one. Material properties are functions of it:
`density = 1.2 + 997*phase`. In combination with `[flow]`, coalescence and breakup are
captured. Requires a time-dependent study.

| Entry | Where | Meaning |
|---|---|---|
| `surface_tension` | `[phases]` | Surface tension, in N/m |
| `thickness` | `[phases]` | Interface thickness, over which `phase` rises from 0.1 to 0.9 |
| `speed` | `[phases]` | Typical speed of the flow |
| `distance` | `[phases]` | Initial distance from the interface, positive in the first fluid |
| `initial` | `[phases]` | Initial value of `phase`, instead of `distance` |
| `source` | `[phases]` | Conversion rate of the second fluid into the first one |
| `boiling_temperature` | `[phases]` | Saturation temperature: evaporation above it and condensation below it at the interface. Requires `[heat]` |
| `saturation` | `[phases]` | Equilibrium vapor concentration at the interface, for evaporation into a gas |
| `vapor`, `molar_mass` | `[phases]` | Name of the vapor in `[species]` and its molar mass |
| `evaporation` | `[phases]` | Evaporation mass flux as a formula, instead of the laws above |
| `evaporation_heat` | `[phases]` | Latent heat per mass |
| `contact_angle` | boundary | Contact angle at a wall in degrees, measured in the first fluid, 90 by default |
| `phase` | boundary | Prescribed value, for an inlet |

`distance = 0.01 - sqrt(x^2 + y^2)` defines a circular drop, `distance = 0.1 - y` a layer at
the bottom.

`thickness` is a numerical parameter, much larger than the physical interface thickness. It
should be a fraction of the drop size, and the cell size must not exceed two thirds of it.
Results converge to the sharp-interface limit as it decreases. `speed` scales the mobility,
that is, the relaxation of the interface profile. If it is far too small, the interface is
distorted by the flow; if far too large, small drops dissolve in favor of large ones. The
volume of each fluid is conserved.

`surface_tension` may depend on `T` or on a concentration; the resulting Marangoni stress is
included.

**Phase change** is activated by `boiling_temperature`, `saturation` or `evaporation`. The
fluid of lower density is the vapor, so the densities must differ. The volume expansion is
included in the flow, which requires an opening, and the latent heat in `[heat]`:

```
[phases]
boiling_temperature = 373.15
evaporation_heat = 2.257e6
```

Evaporation into a gas requires the vapor as a species, whose concentration at the interface
follows from the vapor pressure. Its `diffusivity` should be much smaller in the liquid:

```
[phases]
saturation = vapor_pressure(T)/(8.314*T)
vapor = steam
molar_mass = 0.018
evaporation_heat = 2.45e6

[species]
names = steam
```

In results and plots, `evaporation` is the mass rate per volume; its integral is the total
mass rate. Thermal and concentration boundary layers should be several times thicker than the
interface. With `[flow]`, `speed` should not be much smaller than the vapor velocity at the
interface; otherwise the interface is smeared. For small, slowly evaporating drops, `[flow]`
can be omitted. `speed` should then be the regression rate of the surface, such as `1e-5`, to
avoid spurious dissolution. With `method = volumes` and density ratios of several hundred,
three cells per `thickness` allow much larger time steps than two.

### Flow in porous media

`[porous]` solves Darcy's law. Unknown: the pore pressure `pp`. Derived: Darcy velocity `wx`,
... Materials require a `permeability` and the `viscosity` of the fluid; `storage` is the
specific storage per pressure, in 1/Pa.

| Entry | Where | Meaning |
|---|---|---|
| `pressure` | boundary | Prescribed value |
| `inflow` | boundary | Inward volume flux |
| `source` | domain | Volumetric source rate |
| `compressible` | `[porous]` | Mass balance instead of volume balance, for gases |
| `gravity = 0, -9.81` | `[porous]` | Gravity, requires a `fluid_density` |

With `compressible`, `fluid_density` is a formula such as `pp/(287*T)`, `inflow` and `source`
are mass rates, and an `initial` pressure is required, in time-dependent studies also the
`porosity`.

With `[solid]` in the same domain, Biot poroelasticity is solved, for example for
consolidation. Stresses are total stresses. `biot_coefficient` of the material is 1 by
default.

Convection of `[species]` requires the `porosity`, convection of heat `fluid_density` and
`fluid_heat_capacity`. `density`, `heat_capacity` and `conductivity` are then the effective
values of the saturated material. Interfaces with `[flow]` are coupled automatically. If the
porous domain also has a `[solid]`, the interaction with the flow is two-way.

### Species transport

`[species]` solves diffusion, reaction and convection of dilute species in `[flow]` and
`[porous]`. Unknowns are the concentrations with the `names` listed in the section. Materials
require a `diffusivity`, one for all species or one for each. Derived: diffusive flux
`j_NAME_x`, ...

```
[species]
names = a, b
source = -k*a, k*a       # a turns into b

[species.inlet]
concentration = 1, 0
```

| Entry | Where | Meaning |
|---|---|---|
| `concentration = 1, free` | boundary | Prescribed values |
| `inflow` | boundary | Inward fluxes |
| `source` | `[species]` or domain | Volumetric production rates |
| `membrane` | interface | Permeances, flux per difference of concentration |

`charges = 1, -1` in `[species]` adds electromigration in the field of `[electric]`
(Nernst-Planck equation). It requires a `temperature` in `[species]` or `[heat]`, and
concentrations in mol/m³. The space charge must be added explicitly:
`charge_density = 96485*(a - b)`. `stabilized` has the same meaning as for heat.

### User-defined equations

`[equation.NAME]` adds an unknown of this name with the equation

    storage * d(NAME)/dt + div(flux) = source

| Entry | Meaning |
|---|---|
| `flux = -k*u_x, -k*u_y` | One formula per dimension |
| `source`, `storage` | Formulas |
| `domains`, `initial`, `order` | As for all physics |

Formulas may contain all unknowns, so equations can be coupled to each other and to all
physics. `[equation.NAME.BOUNDARY]` prescribes the `value` or the `inflow`, the inward flux.
`[equation.NAME.DOMAIN]` can contain `flux`, `source` and `storage`. Sources are additive;
`flux` and `storage` are defined either there or for all domains.

### Inner coordinates

`[inner.NAME]` defines an additional, non-spatial coordinate, such as the radius in unresolved
particles, a droplet size or a direction of radiation. The unknown of an equation with
`inner = NAME` depends on space and on this coordinate.

| Entry | Meaning |
|---|---|
| `range = 0, 1e-3` | Interval of the coordinate |
| `shape` | `line` (default), `cylinder` or `sphere`, for which the coordinate is the radius |
| `divisions`, `order` | Number of cells (default 8) and polynomial order (default 2, at most 12) |
| `directions = 16` | Instead of `range`: discrete ordinates, a multiple of 4. The number of directions is this value in 1D, a quarter of its square in 2D or with axial symmetry, and half of its square in 3D |

With `[inner.a]` and `[equation.c]`, `c` follows

    storage * dc/dt + div(flux) + d(inner_flux)/da = source

where the last derivative is the divergence for a cylinder or a sphere. All formulas of this
equation can contain `a`; `c_a` is the derivative with respect to it. `[equation.c.a_min]` and
`[equation.c.a_max]` define the `value` or the `inflow` at the ends of the range; the default
is zero flux. For pure advection, that is, if `inner_flux` does not contain `c_a`, the default
is outflow.

In all other formulas, `c` must be reduced by one of these functions:

| Function | Meaning |
|---|---|
| `integral_a(f)` | Integral over the length, the area of the circle, the volume of the sphere, or all directions |
| `mean_a(f)` | Mean value; `mean_c` is that of `c`. Result files contain it and, as components of `c`, all values along the coordinate |
| `at_a(f, 1e-3)` | Value at a fixed coordinate |

Example: a packed bed of porous catalyst spheres with diffusion in the gas between them:

```
[inner.a]
range = 0, 1e-3
shape = sphere
divisions = 4
order = 4

[equation.c]
inner = a
inner_flux = -1e-8*c_a
source = -k*c

[equation.c.a_max]
value = gas

[equation.gas]
flux = -D*gas_x, -D*gas_y
source = -0.6*k*mean_a(c)
```

With `[inner.s]` and `directions`, `sx`, `sy` and `sz` are the direction cosines, also in 1D
and 2D. Example: radiative transfer in an absorbing and scattering medium with a wall of 20 %
diffuse reflectance. Thermal radiation is [built in](#heat):

```
[inner.s]
directions = 16

[equation.I]
inner = s
flux = sx*I, sy*I
source = scattering*(mean_s(I) - I) - absorption*I

[equation.I.wall]
value = 0.2/pi*integral_s(max(sx*nx + sy*ny, 0)*I)

[equation.I.lamp]
value = 100/pi
```

If no `flux` contains a spatial derivative such as `I_x`, the equation is purely advective and
is discretized by a discontinuous Galerkin method. `value` is then the inflow value (0 by
default), and `order` is 1 (default) or 0. In 2D and 3D, a small number of directions causes
ray effects that are not reduced by mesh refinement; refine `directions` together with the
mesh. The number of unknowns is multiplied by the number of values along the coordinate, which
is limited by memory. `reaction(BOUNDARY): c` is the net inflow through a boundary, integrated
over the coordinate. It balances the sources exactly, unlike an integral of `I`. `directions`
are not supported with axial symmetry, except in the built-in form, and advective unknowns are
not supported with `[moving_mesh]`.

### Unbounded exterior

`exterior` at outer boundaries couples the model to an unbounded homogeneous exterior by a
boundary element method. No exterior mesh or truncation boundary is needed:

```
[magnetic]

[magnetic.surfaces]
boundaries = lower_magnet, upper_magnet
exterior
```

| Condition | Meaning |
|---|---|
| `exterior` in `[magnetic.BOUNDARY]` | Vacuum |
| `exterior = 1` in `[electric.BOUNDARY]` | Relative permittivity for `static`, conductivity for `currents` |
| `exterior = 0.5` in `[heat.BOUNDARY]` | Thermal conductivity, for stationary studies |
| `distant_temperature = 293` | Temperature at infinity, required with `[heat]` except in 2D |
| `exterior` in `[sound.BOUNDARY]` | Fluid of the adjacent domain, for studies with a `frequency` |
| `exterior = 1` in `[equation.NAME.BOUNDARY]` | Factor `k` of the flux `-k*grad(NAME)` |

- All outer boundaries of all bodies in this exterior require the entry, with the same value.
  The bodies may be disconnected; gaps between them are part of the exterior.
- Potentials are zero at infinity. In 2D, the potential or temperature at infinity is instead
  determined by the condition that all charges, currents or heat flows add up to zero.
- Boundaries at which the exterior ends are symmetry planes and must be perpendicular to an
  axis. Their condition, or the default one, applies to the whole plane. For 3D magnetic
  fields, `insulated` gives a tangential field, no condition a normal field.
- `force(BODY)`, `torque(BODY)` and `field_forces` include the space outside.
- `at(x, y): p` can also be evaluated in the exterior. Points closer to the surface than the
  cell size are only supported for 3D magnetic fields.
- The acoustic formulation is reflection-free and free of spurious resonances at all
  frequencies. `p` is the total pressure. The phase of an `incoming` wave refers to the
  origin.
- The boundary element matrix is dense, so memory grows with the square of the number of
  surface unknowns. In 3D the limit is about 2,400 triangles for quadratic elements and four
  times as many for linear ones; for magnetic fields about 1,600, or three times as many for
  linear ones.

Examples: `examples/magnets.model` (force between two magnets) and `examples/horn.model`
(sound radiation of a horn).

### State variables

`[state.NAME]` defines a local internal variable for history-dependent material laws, such as
damage, hardening or magnetic hysteresis. It has no spatial coupling and is discontinuous
between cells. Material properties and all other formulas can refer to it by name.

| Entry | Meaning |
|---|---|
| `value = max(NAME_old, T)` | Value at the end of each time step. `NAME_old` is the value at its beginning |
| `rate = -NAME/20` | Time derivative, instead of `value` |
| `initial` | Initial value, 0 by default |
| `domains` | Domains in which it is defined |
| `values` | `points` (default) for values at the integration points, 7 per triangle and 14 per tetrahedron, or `cell` for one value per cell |
| `typical_size` | Magnitude below which values are considered zero |

The law is satisfied at each integration point, so values remain within its bounds. For output
they are extrapolated, limited to the range within the cell.

`[state.NAME.DOMAIN]` gives the `value` or `rate` in a domain, instead of one for all domains.
`rate` and `NAME_old` require a study with an `end`. The law may contain all unknowns,
including the variable itself, and is solved implicitly with the coupled system.

`[solid]` provides the strains `exx`, `eyy`, `exy`, ..., or `err`, `ezz`, `erz` and `ett` with
axial symmetry. These are total infinitesimal strains, including thermal strain.

Strain softening localizes in a single row of cells and is mesh-dependent unless the damage is
driven by a nonlocal strain. `examples/crack.model` implements this by a gradient equation.
Under unstable crack growth no static equilibrium exists, and the study may require very small
steps or fail. A small `storage` in the equation of the damage lets the crack run instead.
`validation/notched_plate.model` computes brittle fracture in this way, from a toughness.

### Global unknowns

`[global.NAME]` adds a scalar unknown with the ordinary differential equation

    storage * d(NAME)/dt = source

In stationary studies, the solution satisfies `source = 0`. Subsections add the `integral` or
the `average` of a formula over a boundary or a domain to the source. Applications are
controllers, electric circuits and lumped bodies:

```
[global.power]                  # of a heater, for example in "flux = power/area"
storage = 100

[global.power.sensor]
average = 293 - T
```

| Entry | Meaning |
|---|---|
| `source` | Formula, 0 by default |
| `storage` | Formula, 1 by default |
| `initial` | Initial value |

The name can be used in all formulas for sources, fluxes and materials, and in `current` and
`circuit` of electrodes, but not in prescribed values such as `temperature`. `average: NAME`
in `[results]` returns its value.

### Compressible flow

`[gas]` solves the compressible Euler or Navier-Stokes equations of an ideal gas. It requires
`heat_capacity_ratio`, `gas_constant` and `initial`, a list of density, velocity and pressure.
Names in formulas: `rho`, `vx`, ..., `p`, `T`, `speed`, `mach`. The specific `heat_capacity`
at constant pressure can replace the ratio and may depend on the temperature `T`:
`heat_capacity = 950 + 0.2*T`. At temperatures where the formula yields inadmissible values,
the last admissible value is used.

| Entry | Where | Meaning |
|---|---|---|
| `state = rho, vx, ..., p` | boundary | External state, for inflow and outflow |
| `state = rho, vx, ..., p` with these names | boundary | Outlet of a supersonic flow |
| `pressure = p` | boundary | Outlet with this static pressure |
| `pressure = p`, `total_temperature = T` | boundary | Outlet with possible backflow of this total temperature |
| `total_pressure = p`, `total_temperature = T` | boundary | Inlet from a reservoir with these stagnation conditions |
| `direction = 1, 0` | with `total_pressure` | Inflow direction, normal to the boundary by default |
| `turbulence = 3` | openings | Eddy viscosity ratio of the entering gas, see below |
| `slip` | boundary | Inviscid wall, the default |
| `wall = T` | boundary | Isothermal no-slip wall |
| `wall = insulated` | boundary | Adiabatic no-slip wall |
| `gravity = 0, -9.81` | `[gas]` | Gravity |
| `source` | `[gas]` | Volumetric heat source, for example due to combustion |

Two discretizations are available: a discontinuous Galerkin method (`method = elements`) and a
vertex-centered finite volume method (`method = volumes`). If neither `method` nor `order` is
given, volumes are used in 3D and if `initial` or a `state` indicates a Mach number above 0.8
or a supercritical pressure ratio, otherwise elements. The selected method is reported after
the mesh size.

`order = 1` (default for elements) is the more accurate choice in smooth flow. Viscous flow,
defined by a material with `viscosity` and `conductivity`, requires `order = 1` or volumes.
`order = 0` is monotone at shocks but highly diffusive. `order = 1` uses slope limiting at
shocks, which increases the computing time.

`method = volumes` uses control volumes around the mesh vertices with linear reconstruction of
density, velocity and pressure. It is robust for strong shocks, such as bow shocks at Mach 20,
and for expansion to near vacuum. In smooth flow it has the same order of convergence as
`order = 1`. The error on the same mesh is up to three times larger, with six times fewer
unknowns, but smaller in low-speed flow around bodies. Viscous flow, `[species]`,
`[moving_mesh]` and all couplings are supported in the same way. Control volumes have plane
faces, so curved walls require sufficiently small cells. Known limitation: for strong shocks
aligned with a structured imported mesh with uniform diagonal orientation, the stagnation
pressure at blunt bodies can be 3 % too high, independent of the cell size. Expansions that
generate a complete vacuum cannot be solved.

`[mesh.gas]` defines a separate mesh for the gas, for example with refinement at shocks and
walls, while solids, fields and liquids use `[mesh]`:

```
[mesh]
size = 0.02

[mesh.gas]
size = 0.002

[mesh.gas.layers]
boundaries = wall
first = 0.0001
```

`[mesh.gas]`, `[mesh.gas.curves]` and `[mesh.gas.layers]` have the entries of `[mesh]`,
`[mesh.curves]` and `[mesh.layers]`, except for `coefficient_degree`. The settings of the two
meshes are independent. Without a size, automatic sizing is applied to the gas mesh. The
meshes may overlap, for example with `[electric]` in the gas, and need not match at walls. The
transfer of heat, forces and currents is conservative. Other physics use the cell averages of
the gas state. Results and images evaluate gas quantities on the gas mesh, and `[output]`
writes a second file with the suffix `_gas`. `[refinement]` adapts both meshes unless `meshes`
selects one. A mesh that is not selected, or that has none of the selected `physics`, is not
changed, and its errors are excluded from the estimate. With `[moving_mesh]`, both meshes
follow the adjacent solids. A separate mesh cannot be combined with `[periodic]`, `surfaces`
and imported meshes. If `viscosity` or `conductivity` of the gas depend on other physics, a
common mesh is required.

For shock-induced separation, `[mesh.layers]` should cover the separated region, about three
times the thickness of the incoming boundary layer. Backflow at a supersonic outlet is not
permissible: a stationary solution whose separation bubble extends to the outlet is not valid.
A warning reports the location.

At a boundary with a `pressure`, supersonic outflow is unaffected by the prescribed value
unless it is high enough to drive a shock into the domain. For backflow, the prescribed value
is the total pressure, and temperature and composition are taken from the interior; under
persistent backflow they are undetermined. A warning reports the location; use
`total_pressure` or `state` in this case. Inflow with a `total_pressure` is limited to sonic
velocity, and outflow is not possible there.

In closed domains, stationary studies conserve the mass of `initial`.

`turbulent` in `[gas]` solves the Reynolds-averaged equations with the Spalart-Allmaras model.
It requires `method = volumes`, which is then selected automatically, and a material with
`viscosity` and `conductivity`. `nu_t` is the kinematic eddy viscosity, which also contributes
to the transport of heat and `[species]`. `turbulence` is the ratio of the undamped eddy
viscosity variable to the molecular viscosity at inlets: `3` (default) for low free-stream
turbulence. Unlike in `[flow]`, there are no wall functions, and the mesh must resolve the
viscous sublayer: `average(wall): y_plus`, the dimensionless height of the wall cells, should
be about 1 or less; a warning is issued above 5. If neither a `size` nor `[mesh.layers]` is
given, suitable layers are added automatically. For plates in supersonic flow, the leading
edge should coincide with the inlet, since cells of high aspect ratio upstream of the edge
impair convergence.

On no-slip walls, `friction_x`, ... is the wall shear stress and `wall_heat` the heat flux
into the wall. Next to a domain with `[heat]`, `wall_heat` is less accurate than the balance
of the solid, such as `reaction(outside): T`. Boundary layers must be resolved, see
`[mesh.layers]`. With about 15 cells across the boundary layer, for example with
`growth = 1.1`, the error of the wall shear stress is a few percent; with 9 cells, it was 10 %
too high for a flat plate. If the model also has a `[flow]`, `friction_x` refers to the
liquid.

Convergence to a stationary flow is improved if `initial` approximates the solution, for
example by a linear pressure profile in `z/length`.

**Coupling to solids:** `domains` restricts the gas to some domains. At interfaces, pressure
loads on domains with `[solid]` and, for viscous flow, no-slip and conjugate heat transfer
with domains with `[heat]` are applied automatically. The gas temperature is then named
`T_gas`. Conditions in `[gas]` are not permitted at these interfaces. `[coupling.NAME]`
selects a different type of interface:

```
[coupling.liner]
contact = insulated
```

| `contact` | Exchange at the interface |
|---|---|
| none | Pressure, friction and heat |
| `insulated` | Pressure and friction |
| `slip` | Pressure |

The effect of the solid's motion on the flow is only included if the gas domains are part of
`[moving_mesh]`. Either all or none of them must be listed there.

Walls then move with the mesh: a `slip` wall acts as a piston, and at a no-slip `wall` the gas
has the velocity of the solid. Without a solid, only the normal velocity of the wall is known;
`velocity = 1, 0` in the same section defines the full velocity, also for walls that slide
without mesh motion. Viscous stresses are neglected at boundaries with a `state`, so these
should be placed in regions of small gradients.

Other `domains` of the model can contain a liquid with `[flow]`, also with `[phases]`, or a porous material. `p`, `vx` and `speed` refer to the gas or the liquid, depending on the location. The interface between gas and liquid is fixed; shear stress and, if the gas has a `conductivity`, heat are exchanged. Exchange of gas with `[porous]` domains includes the convected heat.

**Species and mixtures:** the gas convects the `[species]` in the same domains. The mass
fraction `a/rho` remains within the bounds of the initial and inflow values if mixing layers
are resolved; in jets only a few cells wide, overshoots of 10 % or more can occur, which
`max: a/rho` shows. `concentration` applies to the inflow at a boundary with a `state`; at a
wall it is imposed through diffusion. `diffusivity` is optional and requires `order = 1` or
`method = volumes`; the diffusive flux is proportional to the gradient of `a/rho`.
Alternatively, `fraction` defines `a/rho` of the inflow. It is required with `total_pressure`
and also applies to backflow at a `pressure`.

The gas properties depend on the composition if the species have a `gas_constant`:

```
[gas]                         # air
heat_capacity_ratio = 1.4
gas_constant = 287
initial = 1.2, 0, 0, 1e5

[species]
names = helium, argon
gas_constant = 2077, 208
heat_capacity_ratio = 1.667   # or heat_capacity = 5193, 520

[species.inlet]
fraction = 1, 0
```

Concentrations are then partial densities, and `[gas]` defines the properties of the remainder
of `rho`. This requires `method = volumes`, which is selected automatically. `viscosity` and
other material properties can depend on `helium/rho`. Enthalpy transport by species diffusion
is included. Backflow at a `pressure` has the interior composition unless a
`total_temperature` and a `fraction` are given. At contacts between gases of different
temperature and composition, spurious pressure disturbances of about 1 % occur, decreasing
with mesh refinement. Reactions conserve the thermal energy relative to `T = 0`; the heat of
reaction must be added by `source` in `[gas]`.

For combustion and detonation with a `source` in `[gas]`, see `examples/detonation.model`.

### Time-scale separation

In conjugate heat transfer with unsteady flow, the time scales of the flow (milliseconds) and
of the solid (minutes) can differ by orders of magnitude. `time_scale` in `[gas]` or `[flow]`
slows down all processes in the flow domains by this factor. With `time_scale = 100`, one of
100 vortices is computed with a period 100 times as long; the mean heat flux into the solid is
unchanged, and the number of time steps is reduced by a factor of 100. See
`examples/thermocouple.model`.

```
[flow]
time_scale = min(1000, 1 + t/0.5e-3)
```

The factor can depend on `t`. An initial value of 1 is recommended, since the start-up of the
flow is also prolonged by the factor, which causes an error in the heat transferred to the
solid.

- The error is proportional to the factor. The time scale of the solid must remain long
  compared to the slowed-down flow, and its heat capacity must be much larger than that of the
  fluid multiplied by the factor. Verify the results with half the factor.
- The factor should remain small until vortex shedding is fully developed.
- Mean values, such as solid temperatures, are correct. Fluctuations in the solid are
  overestimated by the factor.
- In all results, flow periods are longer and frequencies lower by the factor.
- Boundary conditions that depend on `t` are not scaled. The frequency of a pulsating inlet
  must be divided by the factor.
- The factor also applies to heat, species and turbulence in the flow domains. It is not
  supported in domains with a moving mesh and has no effect on stationary solutions.

Flows that reach a steady state need no factor, since the adaptive time step then increases
automatically.

## Study

Without `[study]`, or without `end`, the study is stationary.

| Entry | Meaning |
|---|---|
| `end` | Final time |
| `step` | Constant time step, subdivided only if the solver does not converge |
| `stop = voltage < 3` | Termination criterion for a result, with `<` or `>`. The last step ends at the crossing, except with a constant `step` |
| `start` | `initial` values (default), or `stationary` for the stationary solution at time 0 |
| `tolerance` | Error per step relative to the maximum deviation of each unknown from its initial mean value, 1e-3 |
| `first_step`, `largest_step` | Limits of the time step, `end`/10000 and `end`/10 |
| `iterations` | Maximum number of Newton iterations, 25 |
| `linear_solver` | `automatic`, `direct` or `iterative`, which needs less memory for large volumes |
| `modes` | Number of natural frequencies to compute instead |
| `near_frequency` | Computes the natural frequencies closest to this value instead of the lowest |
| `buckling` | Number of critical load factors to compute (linear buckling) |
| `period` | Period of a cyclic study, see below |
| `steps_per_period` | With `period`: number of time steps in each cycle, 40 |
| `frequency` | Frequency of a time-harmonic study |
| `operating_point` | With `frequency`: linearization around the stationary state, see below |

Errors accumulate over the steps, so accurate transient results require a small tolerance.
Steps are aligned with the extrema of expressions that depend only on `t`, so short pulses are
not skipped. A constant `step` is not adjusted.

Natural frequencies refer to the linearization around the stationary state. With large
deformation, stress stiffening and softening are therefore included. A negative frequency
indicates an unstable state, for example a buckled column.

**Buckling:** `buckling = 3` performs a linear buckling analysis of `[solid]`, `[plate]`,
`[beam]` or `[shell]`. It returns the three lowest critical factors for all loads together,
including temperatures and prescribed displacements. A factor below 1 indicates buckling below
the given load. Membrane compression of a plate is defined by `[solid]` with
`out_of_plane = stress` or by a negative `tension`. The analysis assumes small prebuckling
deformation and loads of constant direction. Imperfections are not considered; thin curved
shells can fail at a fraction of the computed load. `load_factor_1`, ... can be used like
results in `[graph.NAME]`, as `goal` in `[refinement]` and in `[optimization]`.

**Frequency domain:** with a `frequency`, the equations must be linear. All loads and
prescribed values are complex amplitudes, for example `force = 10 + 5*i`, with the time
dependence `exp(i*2*pi*frequency*t)`. Material losses are defined by complex properties, such
as `youngs_modulus = 2e9*(1 + 0.02*i)`, and are included in stresses and other derived
quantities. `i` may be used in products, quotients, sums, whole and half powers, `sqrt`,
`exp`, `sin` and `cos`, and any power of a number, such as `(2*i)^0.3`. `abs` is the
magnitude. Linear results are given as amplitude and phase, quadratic ones, such as power, as
time average. Files contain the real and the imaginary part.

**Cyclic studies:** for periodic loads combined with slow processes such as heating, wear or
aging, `period` activates a multiscale time integration in which only selected cycles are
resolved:

```
[study]
period = 0.02
end = 3600
```

The change over one cycle defines the rate of the slow process, which is integrated with steps
over many cycles. Unlike with a `frequency`, arbitrary nonlinearities, such as magnetic
saturation, are permitted, and all couplings are resolved within each cycle. In
`examples/saturated_rod.model`, 102 computed cycles represent 90000.

Without `end`, the periodic steady state is computed directly. It must exist: a heated body,
for example, requires cooling.

- All functions of `t` must be periodic or vary slowly from cycle to cycle. Short,
  non-periodic events may be skipped. `largest_step` limits the skipped time, `end`/10 by
  default, and `tolerance` the error of each slow step.
- Output times are physical times. Tables and graphs contain all steps of the computed cycles;
  `mean(0.02): power` in `[results]` is the mean over the last one.
- The number of cycles is rounded up. Below about 100 cycles, the method offers no advantage.
- State variables may change in each cycle, also by `NAME_old`. Weakly damped vibrations
  require more cycles.
- `step`, `first_step` and `stop`, `[refinement]`, `plasticity`, particles and light rays are
  not supported.

**Small-signal analysis:** with `operating_point`, the stationary state is computed first,
followed by the time-harmonic response of the equations linearized around it. The function
`oscillating` marks the perturbation; all other values define the stationary state:

```
[electrode.negative]
potential = 0.1 + oscillating(0.005)

[study]
frequency = 50
operating_point
```

The equations may be nonlinear. Applications include the impedance of batteries and
electrodes, sound in moving or hot gases, and vibrations of prestressed structures with large
deformation, contact or bolts. Results are proportional to the amplitudes. `t` is not
available. Mean values refer to the operating point; for quantities that vanish there and are
products of oscillating quantities, such as the sound intensity, the time average of the
product is given. `[sweep]`, tables and goals use the amplitude. In files, the real and the
imaginary part include the operating point, which is also written separately with the suffix
`_operating_point.vtu`. Contact is assumed to stick. `[flow]` and `[gas]` require
`method = elements`. Electrode particles, plasticity and creep require a time-dependent study.
In other studies, `oscillating` is zero; in studies with a `frequency` but without
`operating_point`, it has no effect.

Modal analysis is available for `[solid]`, including piezoelectric materials, `[sound]` and
`[waves]`, but not for combinations of these.

`[sweep]` solves the model for several values of a parameter: `load = 0, 5, 10`. The values
can use parameters as given in `[parameters]`: `load = load/2, load, 2*load`. Each stationary
solution starts from the previous one, so a sweep can also serve as a continuation method for
strongly nonlinear models.

### Optimization

`[optimization]` determines optimal parameter values by a derivative-free local search,
typically with 10 to 100 model evaluations for a few parameters:

```
[optimization]
minimize = volume*7850

[optimization.variables]
width = 0.005, 0.1

[optimization.limits]
sag = 1e-3
```

| Entry | Meaning |
|---|---|
| `minimize`, `maximize` | Formula of names in `[results]` |
| `tolerance` | Tolerance of the parameters relative to their range, 1e-3 |
| `first_step` | Initial step of the parameters relative to their range, 0.1 |
| `solutions` | Maximum number of model evaluations, 200 |

`[optimization.variables]` defines the lower and upper bound of each parameter. The search
starts at the value in `[parameters]`. `[optimization.limits]` defines constraints: the upper
bound of a result, or its lower and upper bound.

**Parameter estimation:** instead of `minimize`, `[optimization.targets]` lists measured
values of results, such as `T1 = 320, 0.5`, for a least-squares fit. The second number is the
measurement uncertainty. If there are enough targets, the uncertainty of the parameters is
also reported. Without uncertainties, relative differences are minimized.

To fit a measured time series, provide it as a table, integrate the squared difference by a
global unknown and minimize the result:

```
[table.measured]
file = cooling.csv

[global.difference]

[global.difference.surface]
average = (T - measured(t))^2

[results]
misfit = average: difference
```

Natural frequencies are available as `frequency_1`, `frequency_2`, .... For time-harmonic
results, the mean value is used, or the amplitude if the mean value is zero.

The search is local, so the result can depend on the initial values. Parameter sets for which
the model does not converge are rejected.

## Results

Entries of `[results]` are evaluated and printed at the end of the study.

| Entry | Meaning |
|---|---|
| `max: T`, `min(steel): T` | Extreme values, everywhere, in domains or on boundaries |
| `integral(left): qx*nx` | Integral over boundaries or domains |
| `average(steel): T` | Mean value |
| `at(0.1, 0.2): T` | Value at a point |
| `reaction(left): T` | Reaction of a prescribed value: heat flow, force, current |
| `reaction(anode): current` | Terminal current of a `[semiconductor]` |
| `arriving(screen): beam` | Rate of incident [particles](#particles), or incident power of [rays](#light-rays) |
| `force(magnet): x` | Electromagnetic force on domains |
| `port(output): decibel` | Outgoing wave at a port, see [waves](#electromagnetic-waves) |
| `far_field(max): decibel` | Far-field radiation, see [waves](#electromagnetic-waves) |
| `torque(rotor): z` | Electromagnetic torque about an axis through the origin |
| `mean(0.02): power` | Mean over the last 0.02 s of a formula of previously defined results, in time-dependent studies |

An entry without an operation is a formula of parameters and previously defined results:

```
drag = reaction(cylinder): vx
drag_coefficient = -2*drag/(density*speed^2*diameter)
```

For time-harmonic results, it uses the mean value, or the amplitude if the mean value is zero.
The time is `t`. A formula can also be the `goal` in `[refinement]`.

At interfaces, derivatives are evaluated in the first domain in which the formula is defined,
such as the fluid for `friction_x` or `y_plus`. A domain after the boundary selects a side:
`integral(a/b, b): qx*nx`. Domains without the fields of a formula are excluded, for example
the pipe wall in `average(inlet): vz`. `force` and `torque` require surrounding cells without
currents and charges, usually air. With a `frequency` in `[magnetic]`, they are time averages.
`reaction` is substantially more accurate than an integral of fluxes or stresses. With axial
symmetry, integrals and reactions refer to the full circumference.

`[fields]` defines named formulas that are also written to result files.

`[plot.NAME]` renders the solution, or each mode, as `NAME.png`:

| Entry | Meaning |
|---|---|
| `color = T` | Plotted formula, shown as a graph in 1D |
| `title`, `file` | Instead of the formula and `NAME.png` |
| `domains` | Shows only these |
| `boundaries` | Shows only these, in 3D; formulas can use `nx` and quantities of films and shells |
| `range = 0, 100` | Color range. `auto` selects the minimum or maximum value, as in `0, auto` |
| `colors = viridis` | `automatic`, `blue`, `blue-red`, `viridis`, `inferno`, `gray` or `rainbow`. By default, blue, or blue to red for values of both signs |
| `bands = 10` | Number of discrete colors instead of a continuous scale |
| `reversed` | Reverses the color scale |
| `logarithmic` | Logarithmic color scale |
| `contours` | Contour lines, at the limits of the bands or at round values |
| `grid` | Coordinate grid |
| `extremes` | Marks the locations of minimum and maximum |
| `arrows = vx, vy` | Vector arrows, in 3D on the visible surface |
| `streamlines = vx, vy` | Streamlines of a vector field with approximately uniform spacing |
| `tracks = beam` | Trajectories of [particles](#particles) or [rays](#light-rays) of this name |
| `density = 2` | Relative density of arrows and streamlines along each axis |
| `wireframe` | Shows only the geometry edges, so that interior lines are visible |
| `deformation = 50` | Scale factor of the displacement, or `auto` for a rounded automatic factor, 1 for large displacements. The title shows the factor. Domains without a displacement follow adjacent solids in the image |
| `mesh` | Shows the mesh |
| `revolve = 270` | Shows an axisymmetric model in 3D with the coordinates `x`, `y` and `z`, revolved by an angle in degrees up to 360 |
| `view = -35, 25` | Azimuth and elevation in degrees, in 3D or with `revolve` |
| `cut = x, 0.1` | Section plane at `x = 0.1`; `x, 0.1, flipped` removes the other side. In 3D or with `revolve` |
| `whole = core` | Domains excluded from `cut` and partial `revolve` |
| `hide = air` | Hidden domains |
| `size = 1200, 800` | Image size in pixels |

`[graph.NAME]` plots up to eight curves as `NAME.png`:

| Entry | Meaning |
|---|---|
| `results = a, b` | Names in `[results]`, over time or over the values of a `[sweep]`. For studies of `modes`, also `frequency_1`, ..., and of `buckling`, `load_factor_1`, ... |
| `values = T, sqrt(T)` | Instead of `results`: line plot of formulas |
| `line = 0, 0, 1, 0` | With `values`: coordinates of the start and end point |
| `far_field = z, x` | Instead of `results`: radiation pattern over the angle from the axis `z` to `x`, see [`[far_field]`](#electromagnetic-waves) |
| `logarithmic` | Logarithmic scale of the values |
| `range = 0, 100` | Range of the values, or `auto` |
| `title`, `file`, `size` | As for plots |

For time-harmonic studies, `results` are amplitudes; a sweep of the `frequency` yields the
frequency response.

`[output]` writes files to the working directory:

| Entry | Meaning |
|---|---|
| `file` | Fields in VTK format (`.vtu`) |
| `interval` | Time between files, which are indexed by a `.pvd` file |
| `table` | CSV file of the results at every time step, or for each value of a `[sweep]` |
