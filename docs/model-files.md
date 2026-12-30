# Model files

A model file describes a simulation as text. `weakform run FILE` solves it. The
directory `examples` contains complete models.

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

All quantities are in SI units. Every entry that is misspelled or has no effect
is an error, except for unused properties of materials.

## Formulas

Every number may be a formula with `+ - * / ^`, parentheses, `pi` and the
functions `sin cos tan tanh exp log sqrt abs min max`. `derivative(f, x)` is the exact
derivative of a formula of the coordinates and `t` by one of them. `step(a, w)` rises
smoothly from 0 to 1 around `a = 0` over a distance of about `w`.

Formulas may refer to

- parameters
- the coordinates `x`, `y`, `z`, or `r`, `z` with axial symmetry
- the time `t`
- unknowns and quantities derived from them, listed with each physics below,
  for sources, loads, materials and results. This couples physics; the
  dependence is taken into account exactly by the nonlinear solver. Derivatives
  of an unknown `T` are called `T_x`, `T_y`, ...
- the outward normal `nx`, `ny`, `nz` (`nr`, `nz`) on boundaries

Prescribed and initial values may only depend on parameters, position and time.

Vectors are lists with one value for each dimension of the model.

### Functions and tables

`[functions]` defines functions of any number of values. They may use parameters,
coordinates and functions above them, but unknowns only as their arguments:

```
[functions]
arrhenius(T, E) = exp(-E/(8.314*T))
```

`[table.NAME]` makes a function of one value from measured points:

```
[table.k]
file = conductivity.csv

[material.sample]
conductivity = k(T)
```

| Entry | Meaning |
|---|---|
| `file` | Text file with columns separated by commas, semicolons, tabs or spaces. Lines that do not start with a number are skipped |
| `columns = 1, 2` | Which columns contain the points and their values |
| `x`, `y` | The points and their values as lists instead of a file |
| `interpolation` | `smooth` (default), which does not rise or fall where the points do not, or `linear` |
| `outside` | `constant` (default) keeps the last value beyond the points, `linear` goes on with the last slope |

With a table `h` of the magnetic field strength for each flux density, which should be
`outside = linear`, iron has `relative_permeability = (B + 1e-6)/(4e-7*pi*h(B + 1e-6))`.

## Parameters

Entries of `[parameters]` define names. `weakform run FILE --set NAME=VALUE`
changes them for one run.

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

or is followed by a `[sketch]`. Sketches and drawings can also be turned into solids. With
`axisymmetric`, a rectangle, sketch or drawing is rotated around the axis `x = 0`; formulas then use `r` and `z`.

**Polyhedral meshes** in the format of OpenFOAM are directories. `foam` can name the case, its
directory `constant/polyMesh`, or the file `points` in it. The files must be uncompressed text
in the ASCII format, and their lengths are in meters unless `unit` is given. Patches become
boundaries, and zones of cells domains. The remaining cells are the domain `rest`. A mesh with
patches of the type `empty` consists of a single layer of cells and becomes two-dimensional.
If the layer lies in the plane of `x` and `z`, `z` is called `y`. Cells are divided into
tetrahedra or triangles, and all physics work as usual. Gases and flows with
`method = volumes` use polyhedra around the points of the mesh. MSH files may also contain
quadrilaterals, hexahedra, prisms and pyramids, which are divided in the same way.

**Surfaces.** Thin parts such as tanks, pipes and car bodies need no mesh across their
thickness. `surfaces = wall, lid` keeps nothing but these boundaries and interfaces of any
solid, and `surfaces = all` all of them. Each becomes a domain with its name. The edges between
two of them, or to a boundary that is left out, become boundaries like `wall/lid`. Any number
of surfaces can meet at an edge. Interfaces between parts are walls inside, such as the web of
a beam between two blocks of `[domains]`.

On surfaces, `[shell]` describes thin solids, and `[heat]`, `[electric]`, `[species]`, `[sound]`,
`[porous]` and `[equation.NAME]` work as usual along the surface; the others need a volume. What
enters through both sides is a source per volume: `source = 25*(300 - T)/0.002` cools a sheet
that is 2 mm thick. Derivatives such as `T_x` are those along the surface, and `nx`, `ny`, `nz`
its normal, which points out of the solid.

**STEP files** keep the names of their faces; `weakform mesh part.step` lists
them. Each solid of an assembly becomes a domain with its name, and the contact
of two solids is a boundary like `plate/pin`, across which temperature,
displacement and other fields are continuous unless a condition below says
otherwise. The names of faces then refer to
what remains uncovered. Solids must not overlap, and gaps between them are not closed.

Faces that miss each other are joined, by up to a thousandth of the size of the solid. Tiny
edges and faces narrower than the gaps vanish, and plane faces called `closed_1`, ... close
openings that remain. All of this is listed with the notes on the mesh. Files that only contain
surfaces are read as well if these enclose a volume.

`wrap = 0.002` meshes STEP and STL files that cannot be repaired, with holes, overlaps or faces
that cross. A surface is wrapped around everything in the file. It closes gaps up to twice this
width and follows the original faces elsewhere, but sharp edges can have nicks of about the
width. Details smaller than that are lost, narrow gaps between parts are filled, and everything
becomes the single domain `domain_1`. Boundaries keep the names of STEP files. The notes on the
mesh tell the volume, which should be checked, and the faces that were lost: parts thinner than
three times the width can vanish where they have holes. A small width is accurate but takes
longer; a hundredth of the size of the part is a good start.

**STL files** describe the surface by triangles. Those in a common plane become one
face, and faces at an angle of less than 30 degrees one boundary, such as all around a
hole. Boundaries are called `face_1`, ..., and the bodies of a file with several ones
`body_1`, ... Curved surfaces keep the corners of the file, and the mesh is fine where
its triangles are narrow, so STEP files are better if there is a choice.

**DXF files** contain lines, arcs, ellipses, splines, polylines and blocks in any order.
They are divided where they meet, and each region they enclose becomes a domain:
`domain_1` is the largest one, and so on. Outlines inside of a region are holes. Curves
have the names of their layers, with `_` instead of spaces. Texts, dimensions and
hatches are ignored. The unit is taken from the file, or `unit = 0.001` tells it.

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

A name in `[drawing.boundaries]` applies to one curve between two places where it meets
others. Without `[drawing.domains]`, curves that enclose nothing are reported, as
outlines often have small gaps; ends closer than 1e-5 of the size of the drawing are
connected. `weakform mesh part.dxf` lists what was found.

**MSH files** contain a finished mesh of segments, triangles or tetrahedra, straight or
curved, as text in version 2 or 4.1 of the format. Physical groups give the domains and
boundaries their names; without them they are `domain_1` and `face_1` with the numbers
in the file. What belongs to no group is the boundary `outside`. A planar mesh can be
used with `axisymmetric`, `extrude`, `revolve` and layers.

**Simple shapes** have a regular mesh with the `size` in `[mesh]`, by default an automatic
one, or with `divisions`, one number per dimension. Their
boundaries are `x_min`, `x_max`, `y_min` and so on, also with axial symmetry.
`[domains]` divides them into blocks, which must line up with `divisions` if they are given:

```
[domains]
chip = 0.01, 0, 0.02, 0.005
```

The remainder is the domain `rest`. The boundary between two domains is named
after both, in the order of the file with `rest` first: `rest/chip`.

**Shapes** are solids that can be combined, also with imported ones. This cuts the air
around a part out of a box:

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
| `copy = other` | Another shape again, to `turn` and `move` it | as in the other one, with the new name |
| `union = a, b` | What is in any of the shapes | those of the shapes |
| `difference = a, b` | What is in the first shape but not in the others | those of the shapes |
| `intersection = a, b` | What is in all shapes | those of the shapes |

Shapes listed in `[geometry]` become domains with their names. Where they overlap, the
first one remains, so that `air` above surrounds the part. Their contact is a boundary
like `part/air`. To leave the part out, use the `difference` of the box and the part,
whose faces keep their names. An imported assembly has one domain per solid, such as
`part_bolt`. Faces that only touch without crossing, such as a ball lying on a plate,
should be moved apart or into each other a little.

**Sketches** draw curves between points and form domains from them:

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

A line may connect more than two points. A domain is given by its outline and
its holes, separated by semicolons. Neighboring domains share curves.

**Parts of boundaries** get names of their own in `[boundaries]`. This selects what lies
next to certain domains, such as the top of one part of an extruded sketch:

```
[boundaries]
pads = top of pad_1, pad_2
```

The original boundary keeps the rest, if there is any. `all` stands for all outer faces
that no earlier entry contains, such as those of an imported part in air:

```
[boundaries]
mount = face_3, face_4 of sink
cooled = all of sink
```

**Solids from sketches:** `extrude = 0.01` in `[geometry]` moves the sketch along
`z`, and `revolve = 360` turns it around the axis `x = 0`, by an angle in degrees.
`y` of the sketch becomes `z` of a turned solid. Sides are named after the curves,
and the ends are `bottom` and `top`, or `start` and `end`. `divisions` in
`[geometry]` sets the number of cells along the movement.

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

Domains with the same name become one. The boundaries of a layer have its name in
front: `pins_rim` for the curve `rim`, `pins_bottom` and `pins_top` where nothing
follows. `weakform mesh FILE.model` lists all names.

**Sizes of cells** follow from the geometry and the physics unless they are given. There are
enough cells across thin walls and gaps, along small domains, around holes and obstacles, and
along each wave in studies with a `frequency`. Turbulent flows get thin layers at walls, and
conductors in oscillating magnetic fields get them where currents only flow close to the
surface. Flows with `order = 1` or `method = volumes` get them in narrow gaps where the other
cells are worth less than 5, 7 or 10 across (`coarse`, `normal`, `fine`): too little passes
through a wide gap by about 4, 2 or 1 %, and through a duct by twice that. `weakform run` and `weakform mesh` tell the reasons for the sizes. In `[mesh]`,
`accuracy` is `coarse`, `normal` (default) or `fine`. The number of cells is limited, to about
60000 in volumes with `normal` besides these layers, so details of very thin or intricate parts may remain coarse.
Modes, and waves in volumes, need a direct solver with much memory. Their volumes get larger
cells, and at most a quarter as many.

The following entries of `[mesh]` control the mesh of sketches, drawings, STEP and STL files.
With `size`, no size is chosen automatically:

| Entry | Meaning |
|---|---|
| `accuracy` | `coarse`, `normal` or `fine`, for automatic sizes |
| `size` | Length of mesh edges |
| `growth` | Growth of the size per distance from small features, 0.4 |
| `max_angle` | Largest angle in radians of an element on a curve, 0.4 |

These entries are for the mesh that all physics share. `[mesh.gas]` describes another one
that only a compressible gas uses, see `[gas]`.

`[mesh.curves]` sets the size along curves of a sketch: `hole = 0.01`.
`coefficient_degree` in `[mesh]` raises the accuracy of integrals for
coefficients that vary strongly within an element; the default is 1.

`[mesh.layers]` adds thin layers of cells along walls, which resolve the steep changes in
flows, or of currents and heat close to a surface. They work with all geometries, and the
other cells make room for them:

| Entry | Meaning |
|---|---|
| `boundaries = floor, wing` | Walls |
| `domains = air` | Where the layers are, by default on all sides of the walls |
| `first` or `thickness` | Height of the layer at the wall, or of all layers together |
| `count` | Number of layers, 8 |
| `growth` | Height of a layer compared to that before, 1.3 |

Layers become thinner in narrow gaps and at sharp edges.

`[refinement]` solves a model several times and makes a better mesh in between. Cells become
small where the solution is least accurate, for example around sharp corners, thin layers and
shocks, and larger elsewhere. They are long along layers and thin across them:

| Entry | Meaning |
|---|---|
| `goal` | What has to be accurate, see below |
| `accuracy = 1 %` | The relative error that the `goal` may have, 1 % by default |
| `steps` | Largest number of refinements: 12 with a `goal` or `tolerance`, otherwise 3 |
| `tolerance` | Relative error of gradients that is accurate enough |
| `cells` | No refinement beyond this number of cells, 200000 |
| `fraction` | Divides cells instead, which have this part of the squared error |
| `physics = heat, solid` | Sections whose errors count, by default all |
| `meshes = gas` | With `[mesh.gas]`: only this mesh, or only the `shared` one. By default `all` |

With a `goal`, the mesh is refined until it is known accurately enough, and only where
it depends on the solution. This is usually the best choice, as nothing else has to be decided.
A goal is one of these:

| Goal | Meaning |
|---|---|
| `goal = drag` | A name in `[results]` |
| `goal = max: von_mises` | A value like those in `[results]`, with `max`, `min`, `average`, `integral` or `at` |
| `goal = T` | A quantity or formula in the whole model. The error is relative to how much it varies |
| `goal = frequency_1` | A natural frequency |

The accuracy can also be in the same line: `goal = drag, 1 %`. A whole field is not possible
with natural frequencies, nor with magnetic fields and waves in three-dimensional space.
The error is estimated from the changes between meshes, of which there are at least three. The
largest stress at a sharp inner corner has no limit; a warning tells if the goal does not
settle. A `goal` is not possible in studies with an `end`.

Errors are estimated from jumps between cells. They refer to temperature gradients,
strains, fields and so on, and to the values of pressures in flows and of gases. Quantities at a corner where the exact
solution is infinite, such as the largest stress, never settle.

Cells are divided as well, with a `fraction` of 0.5, or 0.7 for a `goal`, in meshes with wall
layers, in those that repeat themselves and on surfaces in space.

In a study with an `end`, the mesh follows the solution: it becomes fine where a front, a
shock or a hot spot arrives, and as coarse as given by `[mesh]` again behind it. Steps whose
error is above the `tolerance`, which is needed then, are repeated on a better mesh.
`steps` limits how fine the cells become, `cells` is 50000 by default, and `fraction` has
no effect. Errors are relative to the largest size of a field so far. A field that only
begins to develop, such as the velocity of a fluid at rest, may demand many cells for
this reason; its `typical_size` prevents this. The files of an `interval` have different
meshes, and the interface shows each time on its own mesh. This is not possible for magnetic fields in three-dimensional space.

## Materials

`[material.NAME]` lists the properties of a material. `domains = a, b` limits it to some
domains. With an empty list it is not used.

| Property | Meaning |
|---|---|
| `energy` | Free energy per volume, in J/m³, see [below](#materials-with-an-energy) |
| `dissipation` | Half of the power that turns into heat per volume, in W/m³, see [below](#materials-with-a-dissipation) |
| `like = steel` | Takes all other properties from a library |
| `temperature_dependent` | Takes curves over the temperature `T` from the library where it has them |
| `density` | Mass per volume, in kg/m³ |
| `conductivity` | Thermal conductivity, in W/(m K), also one value for each axis |
| `heat_capacity` | Heat per mass and temperature, in J/(kg K) |
| `youngs_modulus` | Stiffness, in Pa, also one value for each axis |
| `poisson_ratio` | Contraction across the direction of a stretch, relative to it |
| `expansion` | Thermal expansion, in 1/K, also one value for each axis |
| `yield_stress` | Stress at which plastic strain begins, in Pa |
| `ultimate_strength`, `fatigue_strength` | For `[fatigue]`, see [solids](#solids) |
| `viscosity` | Dynamic viscosity, in Pa s |
| `sound_speed` | Speed of sound, in m/s |
| `electrical_conductivity` | In S/m, for `[electric]` also one value for each axis |
| `band_gap`, ... | For `[semiconductor]`, see [semiconductors](#semiconductors) |
| `ionic_conductivity`, ... | For `[electrolyte]`, see [electrolytes](#electrolytes-and-electrodes) |
| `relative_permittivity` | Relative to vacuum, 1 by default, for `[electric]` also one value for each axis |
| `relative_permeability` | Relative to vacuum, 1 by default |
| `loss_tangent` | Dielectric losses at a single frequency |
| `magnetization` | That of a permanent magnet, a vector in A/m |
| `remanence`, `remanence_direction` | The flux density of a permanent magnet without a field in T, instead of `magnetization`, and a vector of any length along it |

Further properties are listed with the physics below.

Which properties a model needs depends on its physics and on the study. The form of a material
lists them for each physics: those that are required, those without which an effect is left out,
and those that nothing uses. Without `expansion`, for example, `[heat]` does not act on `[solid]`;
the interface shows this coupling as off, and `weakform run` prints a note.

Some properties can depend on the direction, as in wood, composites and crystals.
They then have one value for each axis: `x`, `y`, `z`, or `r`, `z` and the
circumference with axial symmetry.

| Property | Values |
|---|---|
| `conductivity`, `electrical_conductivity`, `relative_permittivity` | Along each axis. The third one can be left out in two dimensions. The last two only for `[electric]` |
| `youngs_modulus`, `expansion` | Along each axis |
| `poisson_ratio` | `xy, xz, yz`: contraction along the second axis if the first is stretched |
| `angle = 30` | Turns the first two axes of the material, in degrees |
| `shear_modulus` | `xy, xz, yz`, required if one of the previous two has several values |

`weakform materials` lists the library for `like` with the sources of its values. Many
materials only have some of the properties; others that a model needs have to be added.
Properties given besides `like` take precedence:

```
[material.shaft]
domains = shaft
like = steel
yield_stress = 355e6
```

With the switch `temperature_dependent`, which needs a temperature `T`, for example from
`[heat]`, the properties of some materials follow curves:

```
[material.wire]
like = copper
temperature_dependent
```

They exist for aluminium_pure, copper, gold, iron, magnesium, molybdenum, silicon, silver,
titanium_pure, tungsten, zinc, alumina and steel (stiffness and yield stress), and for air
and water at 101325 Pa. Beyond the ends of a curve its last value holds. `[flow]` stays
incompressible: a `density` that varies only changes weight and inertia. Values given besides
`like` can use the tables too, such as `yield_stress = 355e6*steel_strength(T)`.

`like = magnetic_steel` is mild steel that saturates in `[magnetic]`.

### Materials with an energy

`energy` couples `[solid]`, `[heat]`, `[magnetic]` and static `[electric]` fields in a material through a single formula, the
free energy per volume. Everything else follows from its derivatives:

| Derivative by | Gives |
|---|---|
| strain | stress |
| flux density | magnetic field |
| electric field | electric displacement, with the opposite sign |
| temperature | entropy, and with it the heat that all changes take up or release |
| `[state.NAME]` | heat that is released when the material remembers something else |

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

This rod changes its length in a field, and its permeability under load.

- The energies of elasticity with thermal expansion and `piezoelectric`, of the magnetic field
  with `relative_permeability` and `remanence`, and of the static electric field with
  `relative_permittivity` are included. `energy` adds to them; `energy = 0` only
  adds the counterparts of the usual effects, such as cooling when a body is stretched.
- `youngs_modulus` and `poisson_ratio` can be left out if the formula contains squares of the
  strain, and `heat_capacity` if it is nonlinear in `T`. The energy of the field in vacuum is
  always included.
- As the variable is the electric field and not the displacement, energies of electric fields
  count negative: that of a dielectric is `-permittivity*E^2/2`. With `energy = c*(T - 300)*Ex`,
  the displacement contains `-c*(T - 300)`, and the material warms up in a field.
- The formula may contain the strains `exx`, `exy`, ..., the flux density `Bx`, ..., `B`, the
  field `Ex`, ..., `E` with `kind = static`, the temperature `T`, states, the position and `t`. In a plane, `ezz` is the strain across it.
- `T` must be absolute. `heat_capacity` is that at constant stress and field.
- Forces of the field act on solids as with `field_forces`.
- Properties may depend on the unknowns, except on those whose law they are: a permeability that
  depends on `B` has to become part of the formula. For iron that saturates at a magnetization
  `M`, that is `-M*a*log((exp(B/a) + exp(-B/a))/2)`.
- A coupling that is too strong leaves no stable state, for example if strains make the
  permeability negative. The study then does not converge.
- `free_energy` is the sum, without the part of `heat_capacity`.

Studies are stationary or in time. Large deformations, plasticity, creep, relaxation, rubber,
bolts, plates, shells, `[porous]`, fluids, `[moving_mesh]` and a
`frequency` of `[magnetic]` are not supported together with it. Losses of states are as accurate as
the steps in time; a smaller `tolerance` of the study improves them.

### Materials with a dissipation

`dissipation` describes everything in a material that turns into heat through a single formula: half
of that power per volume, as a function of what drives it. Its derivatives are the fluxes:

| Derivative by | Gives |
|---|---|
| electric field `Ex`, ... with `kind = currents` | current density |
| gradient `T_x`, ... of the temperature | flux of heat divided by `T`, with the opposite sign |
| rates of strains `exx_t`, `exy_t`, ... | viscous stress |

```
[material.telluride]
dissipation = 0.5*1e5*(Ex - 2e-4*T_x)^2 + 0.5*1.5*T_x^2/T
```

This is a conductor with the effects of Seebeck and Peltier: both follow from the first square. The
power also heats the material.

- It adds to `conductivity`, `electrical_conductivity` and `seebeck_coefficient`, which can be left
  out if the formula contains squares of the same gradient.
- It may also depend on `T`, strains, the flux density, states, the position and `t`, such as a
  resistance that changes with the strain. These have no counterpart.
- Only squares and higher powers of what drives the fluxes are allowed. The formula must grow in
  every direction; `dissipated_power`, the part of the formula in the heat, must not be negative.
- With `T_x` in the formula, `T` must be absolute, and `[heat]` needs an `initial` value above zero
  if the formula divides by it.
- Currents across the field in a magnetic field (Hall effect) dissipate nothing and cannot be
  described this way.
- Viscous stresses are not part of `sxx`, ... and `von_mises`. They need small deformations and no
  `out_of_plane = stress`.

Studies are stationary or in time, and the material must not flow.

## Physics

A section such as `[heat]` switches a physics on, everywhere or in the domains
listed in `domains`. `initial` sets its initial values, and `order = 1` selects
linear instead of quadratic elements for heat, solids, flow, electric and planar
magnetic fields. In three dimensions, models in which all elements are linear are solved
fastest.

Accuracy in time and that of `[refinement]` are relative to the size of a field. While it
is still almost zero, as in a fluid at rest or before a pulse arrives, this would demand
tiny steps and cells. `typical_size` in the section of a physics, such as 1 m/s for
`[flow]`, is a size that a field will reach, and errors are relative to it until then.

Conditions follow in sections below it. `[heat.NAME]` applies to the boundary or
domain with that name. Any other name can be used together with an entry
`boundaries = a, b` or `domains = a, b`.

One rule applies to all values in a model:

- Loads and sources add up. `source` in `[heat]` acts everywhere, and that in `[heat.chip]`
  comes on top of it.
- Everything else, such as a prescribed value or a thickness, is given once for each place:
  either in the section of the physics or in those below it. A second value is an error, even
  if it is the same, and so is a load without any effect next to a prescribed value.
  Different components of a vector can be in different sections.

Nothing depends on the order of the sections. At the points and edges where boundaries with
different prescribed values meet, the mean value applies, or that between the lowest and the
highest one if there are more than two.

Structures that repeat need only one period of them. A section such as
`[periodic.x]` with `boundaries = left, right` continues all fields from one
boundary to the other, which must be its moved copy. Several sections make the
model repeat in several directions. For solids made of layers, two curves of the sketch
stand for the sides of all layers. Both boundaries need the same shape, and then get
the same mesh, also on imported solids, shapes that cross them and layers at walls. Where
a boundary consists of several materials, each needs a section of its own. A flow without
any opening needs `zero_pressure_at`, as the level of the pressure is arbitrary.

### Heat

Unknown: temperature `T`. Derived: heat flux `qx`, ...

| Entry | Where | Meaning |
|---|---|---|
| `temperature` | boundary | Prescribed value |
| `flux` | boundary | Heat flowing in per area |
| `convection = h, T0` | boundary | Exchange with surroundings at `T0` |
| `radiation = e, T0` | boundary | Emissivity and temperature of the surroundings |
| `source` | `[heat]` or domain | Heat generated per volume |
| `exterior = k`, `distant_temperature` | outer boundary | Material without end around the model, see [below](#unbounded-exterior) |
| `contact_conductance` | interface | Heat per area and difference of temperature |

The temperature is the same on both sides of an interface unless it has a
`contact_conductance`, which may depend on `contact_pressure`.

Heat is carried along by `[flow]`, and generated by electric currents, in all
domains that the physics share.

**Melting:** a material with a `latent_heat` per mass takes it up between the two
temperatures of its `melting_range`, for example `latent_heat = 334e3` and
`melting_range = 273, 273.5` for ice. The name `melted` is the melted fraction. It can be
used in other properties, such as `viscosity = 1e-3 + 1e3*(1 - melted)` for a flow that
the solid part stops. A narrow range needs small cells and steps.

**Radiation between surfaces:** surfaces that see each other through empty space exchange
heat. Hidden surfaces and reflections are taken into account:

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
| `boundaries` | All surfaces that exchange heat, which must be closed around the space |
| `emissivity` | What a surface emits compared to a black one, from 0 to 1, either for all surfaces here or for each of them in sections below |
| `surroundings = 293` | Temperature seen through openings, for spaces that are not closed |
| `domains = air` | The radiation passes through these domains instead of empty space |
| `mirror_x = 0` | The space continues symmetrically beyond the plane `x = 0`; also for the other axes |

Temperatures must be absolute. The facets of the mesh on these surfaces are coupled with each
other. If there are more than 4000, neighbors that face the same direction exchange heat
together. More than about 30000, or less with mirror planes, are refused.

Surfaces may move, with `large_deformation` in `[solid]` or with `[moving_mesh]`. What they
see of each other and their areas then follow from their current places. This takes about as
long in each time step as it does once for surfaces at rest.

**Radiation in media:** hot gases, flames, foams and glass absorb, emit and scatter radiation
on its way. With `absorption` or `scattering`, a section `[radiation.NAME]` describes this
instead of the exchange between surfaces:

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
| `domains` | Where the medium is, everywhere by default; needs `[heat]` |
| `absorption`, `scattering` | Parts of the radiation per length, in 1/m, that turn into heat or into another direction. Formulas, also of `T`; those in sections of domains take the place of the general ones |
| `emissivity` | All around the medium or for a boundary: an opaque surface, which reflects the rest in all directions |
| `surroundings = 293` | The same for an open side, which lets all radiation out, and that of black surroundings with this temperature in |
| `symmetry` | A plane of symmetry perpendicular to an axis |
| `directions` | As for [inner coordinates](#inner-coordinates): 12 by default, 8 in three dimensions |
| `order` | 1 (default) or 0 in each cell |
| `bands = 2.7e-6, 4.5e-6` | Limits between bands of wavelengths in vacuum, in m |
| `weights = 0.3, 0.7 - T/5000, T/5000` | Instead of `bands`: a sum of gray gases, each with its share of the emission, which add up to 1 |
| `refractive_index` | 1 by default. The medium emits more by its square, and open sides reflect a part, which is only supported in one dimension |

`fire` is the radiation from all directions together per area, `fire_qx`, ... its heat flux.
`reaction(window): fire` is the heat that enters the medium as radiation, negative if it leaves.
What surfaces absorb and emit is part of `[heat]`, so that `reaction(wall): T` contains it, and all heat
is balanced exactly. Temperatures must be absolute. Oscillations and moving meshes are not supported.

With `axisymmetric`, light also travels around the axis, as in the example
`round_furnace.model`. The axis needs no condition, and `symmetry` is only for planes across it.
A long cylinder is a short piece between two such planes.

**Bands:** most media are clear for some wavelengths and nearly opaque for others. With `bands` or
`weights`, `absorption`, `scattering` and `emissivity` are either one value for all or a list with one
for each: two limits make three bands.

```
[radiation.glass]
bands = 2.7e-6, 4.5e-6
absorption = 20, 500, 1e5
refractive_index = 1.5
surroundings = 300
```

A large absorption stands for an opaque band, whose radiation comes from the surface. Then
`radiation` in `[heat]` would count it twice. `glass` is the sum of all bands, and `glass_1`, `glass_2`, ... are the
single ones. Without `bands`, properties are the same for all wavelengths. For flames, tables of
`weights` and absorption for mixtures of steam and carbon dioxide are found in the literature
(weighted sum of gray gases); one of the gases is usually clear, with an absorption of 0. Time and
memory grow with the number of bands.

More `directions` matter more than a finer mesh: for a hot square with walls as far apart as light
gets on average, the heat to a wall is about 1 % off with 8 and 0.3 % with 12. Small openings far away from what glows
need more: that in the example `combustion_chamber.model` is 12 % off with 8, 2 % with 12 and 0.3 %
with 16.
In a gas that hardly conducts heat, the temperature changes within a thin layer at walls,
which needs flat cells there or conduction by turbulence.
Thick media, in which light only gets through a small part of a cell, take more iterations.

### Solids

Unknowns: displacement `ux`, ... Derived: stress `sxx`, `sxy`, ... (`srr`,
`srz`, `srt`, `szz`, `szt`, `stt` with axial symmetry) and `von_mises`.

| Entry | Where | Meaning |
|---|---|---|
| `fixed` | boundary | No displacement |
| `displacement = 0, free` | boundary | Prescribed components |
| `force` | anywhere | Force per volume or area |
| `pressure` | boundary | Pressure from outside |
| `spring = 1e8` | boundary | Force per area and displacement of an elastic support, in all directions or as a list for each |
| `damper` | boundary | The same per velocity |
| `contact` | interface | The solids on both sides touch but are not joined |
| `contact_with = other` | boundary | The solid may touch these boundaries of another one, which does not have to be next to it |
| `friction = 0.2` | with `contact` | Largest ratio of friction and pressure |
| `gap = 1e-5` | with `contact` | Distance without load |

Where curved bodies touch, the zone of contact is often much smaller than the parts, and
automatic sizes do not know it in advance. A warning tells if it covers only a few cells. A
`goal` in `[refinement]`, such as the pressure in the middle, resolves it, as does a small
size along the curve of a sketch in `[mesh.curves]`.

Entries of `[solid]`: `out_of_plane = strain` (default) or `stress` for one and
two dimensions; `reference_temperature`, where there is no thermal strain
(default 293.15); `inertia` for vibrations and waves, otherwise
forces are in balance at all times; `large_deformation` for a rubber-like
material that may stretch and turn by any amount. In that case stresses are
those in the deformed shape, a `force` refers to the initial area, and a
`pressure` follows the surface. With `out_of_plane = stress`, sheets become thinner when
they are stretched.

Rubber under large strains is described by one of these laws instead of `youngs_modulus`
and `poisson_ratio`, with `large_deformation`:

| Property | Energy per volume |
|---|---|
| `mooney_rivlin = C10, C01` | `C10*(I1 - 3) + C01*(I2 - 3)` |
| `yeoh = C1, C2, C3` | `C1*(I1 - 3) + C2*(I1 - 3)^2 + C3*(I1 - 3)^3` |

`I1` and `I2` are the invariants of the stretch. A `bulk_modulus` allows small changes of
the volume; without it the material is incompressible.

Materials that vibrate may lose energy. `loss_factor`, the fraction of the elastic energy
lost in a radian, is for studies with a `frequency`. `mass_damping` (in 1/s) and
`stiffness_damping` (in s) also work in time: they resist with a force of
`mass_damping*density` per velocity and with a stress of `stiffness_damping` times the rate
of the elastic one. Natural frequencies are those without damping. Solids that yield,
creep or relax (see below) resist with the stiffness for sudden loads.

Two solids that share a boundary are joined there unless it has a `contact`. Then
they may separate and slide on each other by distances that are small compared to
the elements, or by any distance with `large_deformation`. Solids with a gap between
them can meet through `contact_with`, also without `large_deformation`. Each surface must
belong to a single solid. A `gap` can depend on the position to describe slightly different
shapes, and a negative one is the excess of a press or shrink fit. Friction acts
against the movement in a study in time, and otherwise as if all loads had grown
steadily from zero. The name `contact_pressure` can be used on boundaries. Where solids
slide by any distance or have `contact_with`, the `contact_conductance` of other physics
applies to the same boundaries and only acts where the solids touch. Natural frequencies are those
of solids that stay together where they touch in the stationary state, and slide there without
friction.
A body needs something that holds it in each direction in which forces push it: a support,
friction or a `symmetry`. Otherwise it would move away, which is an error.

With `field_forces`, magnetic fields and those of `[electric]` with `kind = static` pull
at the solid: at iron and magnets, at conductors with currents, at electrodes and at
insulators. The deformation changes the field if the solid has `large_deformation` and
if the region next to it is part of `[moving_mesh]`.

With `plasticity`, materials with a `yield_stress` keep part of their deformation
once the equivalent stress reaches it. This needs a study in time, since the order
of the loads matters, but not how fast they change. The name `ep` stands for the
sum of all plastic strain so far. A yield stress that rises with it describes
hardening: `yield_stress = 250e6 + 2e9*ep`. `plastic_heating = 0.9` turns that
fraction of the work into `[heat]`. Without hardening there is a largest load that
the solid can carry, and no solution beyond it.

With `creep`, materials with a `creep_rate` deform slowly under a load that lasts. It is
the equivalent strain per time, which may depend on `von_mises`, `ep` and
the temperature: `creep_rate = 1e-20*von_mises^4*exp(-3e5/(8.314*T))` for a hot metal.
`ep` then includes this strain. Creep can be combined with `plasticity`.

With `relaxation`, a part of the stiffness fades with time, as in plastics and rubber.
Materials have a list of these parts, as fractions of the shear modulus, and one of the
times they take. `youngs_modulus` and `poisson_ratio` are those of a sudden load:

```
[material.polymer]
youngs_modulus = 1e9
poisson_ratio = 0.4
relaxation_fractions = 0.3, 0.5
relaxation_times = 1, 20
```

Relaxation is possible in studies in time and with a `frequency`, creep only in time.
A smaller `tolerance` in `[study]` helps to follow stresses that become small.

All three also work with materials that depend on the direction, and with
`large_deformation`. The strain is the logarithmic one then, so `ep` is 0.69 if a metal bar
has become twice as long, and `yield_stress` refers to the current area. If the yield stress
rises by less than the stress itself as the strain grows by one, the material gives way in
narrow bands, and a solution may not be found any more.

The laws for rubber can be combined with all three as well. `relaxation_fractions` are
then parts of all its coefficients.

**Loads at a distance** from a solid, such as those of a shaft that is not part of the model, have
sections of their own:

```
[remote.shaft]
boundaries = bore
point = 0, 0, 0.3
force = 0, -500, 0
```

| Entry | Meaning |
|---|---|
| `boundaries` | Boundaries of the solid that take up the load |
| `point` | Where the force acts, by default the origin |
| `force` | Total force, one value per axis; per length in a plane, and only along the axis with axial symmetry |
| `moment` | Total moment, one value per axis, or a single one in a plane |
| `rigid` | The boundaries move as a rigid body, as if a stiff part was attached |
| `displacement = 0, 0, free` | With `rigid`: prescribed movement of the point |
| `rotation = 0, 0, free` | With `rigid`: prescribed angles in radians, or a single one in a plane |

Without `rigid`, the boundaries share the load as a force per area that changes linearly, and
become no stiffer. With it, `shift_x_NAME`, ... are the movement of the point, `tilt_x_NAME`, ...
its angles (`tilt_z_NAME` in a plane), and `force_x_NAME`, ..., `moment_x_NAME`, ... what holds it
where something is prescribed. They can be used like `[global.NAME]`, also in `force`:
`force = -1e6*shift_x_shaft, 0, 0` is a spring at the point. `rigid` needs small deformation.

**Bolts** are tightened with a section for the straight part of the shank, which should be a domain
of its own:

```
[bolt.shank]
axis = 0, 0, 1
preload = 20e3
until = 1
```

| Entry | Meaning |
|---|---|
| `domains` | The shank, by default the domain with the name of the bolt |
| `axis` | Direction along it, not needed with axial symmetry |
| `preload` | The force that pulls in it, per length in a plane |
| `until` | In a study in time: from then on, the bolt keeps the length it was tightened to, and its force follows from the other loads |
| `tightening` | Instead of `preload`: how much shorter the shank is made |

Without `until`, `preload` is the force under all loads of the model. `tightening_NAME` is how much
the shank was shortened, and `average(NAME): bolt_force_NAME` its force. A second model can use the
first one as its `tightening`. Bolts need small deformation and a material without a direction,
plasticity or creep.

**Fatigue:** `[fatigue]` estimates how many cycles a load can be repeated until a crack begins. The
solution is that for the largest load, and all stresses change in proportion to it:

| Entry | Meaning |
|---|---|
| `stress_ratio` | The other end of each cycle compared to the solution: -1 (default) for alternating loads, 0 for loads that come and go |
| `mean_stress` | `goodman` (default), which needs an `ultimate_strength` unless the ratio is -1, `smith_watson_topper` or `ignored` |
| `cycles` | Number of cycles for which `fatigue_safety` is computed |

Materials need a `fatigue_strength = A, b`: an amplitude of the stress of `A*(2*N)^b` leads to
failure after `N` cycles. `fatigue_life` is this number for the amplitude of the equivalent stress
at each place, and `fatigue_safety` the factor by which the load could be larger for the given
`cycles`. Surfaces, size and welds need their own reductions of `A`, and loads that do not
change in proportion need another method.

### Plates and beams

Parts that are thin compared to their length are better described by their middle:
`[plate]` in two dimensions, where the sketch is the plate seen from above, and `[beam]`
in one. Unknowns: deflection `w` and the slopes `rx`, `ry` of the cross-section.
Derived: moments `Mxx`, `Mxy`, `Myy` per length and shear forces `Qx`, `Qy`, or `M`
and `Q` in beams, and `bending_stress`, the equivalent stress at both surfaces. Moments
are positive where the plate curves towards positive `w`. Shear deformation is
included, so thick plates are possible as well.

| Entry | Where | Meaning |
|---|---|---|
| `thickness` | `[plate]` or domain | |
| `width`, `height` | `[beam]` or domain | Rectangular cross-section |
| `area`, `second_moment` | `[beam]` or domain | Any other one; `height` adds stresses |
| `load` | `[plate]`, `[beam]` or domain | Force per area, or per length of a beam |
| `tension` | `[plate]`, `[beam]` or domain | Force per length, or of a beam, that pulls it straight |
| `temperature_difference` | `[plate]`, `[beam]` or domain | Upper minus lower surface, with the `expansion` of the material |
| `shear_factor` | `[plate]`, `[beam]` | 5/6 by default |
| `clamped` | boundary | Neither deflection nor rotation |
| `supported` | boundary | No deflection, free to rotate |
| `deflection`, `rotation = 0, free` | boundary | Prescribed values |
| `force`, `moment` | boundary | Per length of an edge, or at the end of a beam |

`inertia` and studies with `modes` or a `frequency` work as for solids. An elastic
foundation is a load that depends on the deflection: `load = -1e6*w`. A `[solid]` with
`out_of_plane = stress` in the same model describes how the plate stretches; its stress
then acts as tension, or as compression that makes the plate softer until it buckles.

A deflection larger than about half of the thickness also stretches a plate that is held
at its edges, which makes it much stiffer. The switch `large_deflection` in `[plate]` or
`[beam]` includes this, together with a `[solid]` in the same domains. Slopes must remain
small, up to about 0.3. Beyond the critical load, there are several solutions; a `[sweep]`
that raises the load in steps and a small sideways load lead to the buckled one.

### Shells

`[shell]` describes thin parts of any shape by their middle surface: a model of `surfaces` in
`[geometry]`, or [boundaries of volumes](#shells-on-boundaries). Unknowns: displacement `ux`, `uy`, `uz` and rotation `rx`, `ry`, `rz` around the
axes. Derived: `von_mises`, the larger equivalent stress of both sides, `von_mises_outside` on
that of the normal and `von_mises_inside` on the other one; forces `Nxx`, `Nxy`, ... and
moments `Mxx`, ... per length, and shear forces `Qx`, ... Shear deformation is included.
Surfaces that meet at an edge are welded together there.

| Entry | Where | Meaning |
|---|---|---|
| `thickness` | `[shell]` or domain | |
| `load = 0, 0, -770` | `[shell]` or domain | Force per area |
| `pressure` | `[shell]` or domain | Pressure on the side of the normal; a negative one acts on the other side, as in a tank |
| `temperature_difference` | `[shell]` or domain | That of the side of the normal minus the other one, with the `expansion` of the material |
| `reference_temperature` | `[shell]` | Where there is no thermal strain (default 293.15) |
| `shear_factor` | `[shell]` | 5/6 by default |
| `clamped` | boundary | Neither displacement nor rotation |
| `supported` | boundary | No displacement, free to rotate |
| `symmetry = x` | boundary | The other half is a mirror image; the axis is the one across the plane of symmetry |
| `displacement = 0, 0, free`, `rotation` | boundary | Prescribed components |
| `force`, `moment` | boundary | Per length of an edge, with three components |

`inertia` and studies with `modes` or a `frequency` work as for solids. Displacements must be
small compared to the size of the part. Thin shells bend within a distance of about
`sqrt(radius*thickness)` from edges and folds, where the mesh should be finer than that.

#### Shells on boundaries

In a model of volumes in three dimensions, `boundaries` selects the faces that are shells,
such as the wall of a tank with a fluid inside or the skin of a foam core:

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
- `[sound]`, `[flow]` and `[gas]` push at the shell and move with it. They can be on both
  sides, with different pressures; two gases must be different domains.
- For `[heat]` the shell only has a temperature; a [film](#thin-films) lets it conduct heat
  as well.

All names of derived quantities start with `shell_`, such as `shell_von_mises` and `shell_Nxx`.
They, and the unknowns if there is no `[solid]`, only exist on these boundaries, as in
`max(wall): shell_von_mises`. The normal points out of the volume. If there are volumes on
both sides, `nx`, `ny` and `nz` show which way it points.

The displacements must be small, so `large_deformation` is not possible. Regions of
`[moving_mesh]`, and flows with `deforms`, follow the shell nevertheless, for instance a gas
that is compressed. `[refinement]` only considers
the errors of what is computed in the volumes.

### Thin films

Foils, coatings and traces on circuit boards are too thin for a mesh. A film adds what
they do to a boundary or interface instead:

```
[film.copper]
boundaries = trace
thickness = 35e-6
like = copper
```

It has the same properties as a material. Along the boundary it

- conducts and stores heat with `[heat]`; `source` is heat generated in it per volume,
- conducts currents and becomes warm with `[electric]` of `kind = currents`, if it has an
  `electrical_conductivity`,
- stretches with a `[solid]` if it has a `youngs_modulus`, but does not resist bending.
  `prestress` is its stress without deformation, and `copper_von_mises` the equivalent
  stress on its boundaries. It takes part in `inertia`.

Fields do not change across the thickness of a film. For films that resist heat or
currents, use `contact_conductance`. With `large_deformation` or a mesh that moves,
`thickness` is the initial one, and a film that is stretched becomes thinner.

### Electric fields

`[electric]` needs `kind = currents` or `kind = static`. Unknown: potential `V`.
Derived: field `Ex`, ... and its strength `E`; `Jx`, ... and `joule_heating` for
currents, `Dx`, ... for static fields.

| Entry | Where | Meaning |
|---|---|---|
| `kind = currents` | `[electric]` | What is computed, `currents` or `static` |
| `potential` | boundary | Prescribed value |
| `current_density` | anywhere, `currents` | Current that enters per area or volume |
| `charge_density` | anywhere, `static` | Charge per area or volume |
| `contact_conductance` | interface, `currents` | Current per area and jump of the potential |
| `current = 2` | boundary, `currents` | Total current that enters |
| `charge = 1e-9` | boundary, `static` | Total charge |
| `circuit = 12, 0.3` | boundary, `currents` | Source with a voltage and a resistance in series |
| `floating` | boundary | A conductor that is not connected |
| `exterior = 1` | outer boundary | Space without end around the model, see [below](#unbounded-exterior) |
| `magnetic_field = 0, 0, 1.5` | `[electric]`, `currents` | Flux density in which gases and liquids move |
| `displacement_current` | `[electric]`, `currents` | In studies in time, changing fields also pass a current, see below |

`current`, `charge`, `circuit` and `floating` describe electrodes: the potential is the same everywhere on the boundary and
follows from the entry. The heat generated at a `contact_conductance` goes to both sides in
equal parts.

A `magnetic_field` induces a voltage in the fluids of `[gas]` and `[flow]` that move through
it, `J = electrical_conductivity*(E + v×B)`. It pushes at the currents with the force
`lorentz_x`, ... per volume, which acts on the fluids by itself. To let the currents also heat
a gas, give it the `source = joule_heating`. The field always has three components, along
`x, y, z` or, with `axisymmetric`, along `r`, around the axis and along `z`. They can be formulas
and contain `Bx` and `By` of `[magnetic]`. Currents across the plane of a model are not driven by
a potential, as if they returned outside without any resistance. The field of the currents in
the fluid itself is left out, so it has to be weak in comparison: `4e-7*pi` times the
conductivity, the speed and the size must be far below 1.

In a study with a `frequency`, a `relative_permittivity` adds the displacement current. In time, the
switch `displacement_current` adds it, with a permittivity of 1 where a material gives none. This is
for poor conductors whose charges need as long as the voltage changes, `8.854e-12*relative_permittivity`
divided by the conductivity. In metals, it only costs time.

In planar models, currents and charges are those per depth.
`average(NAME): V` and `reaction(NAME): V` give the potential and what flows in.

With `[heat]`, materials with a `seebeck_coefficient` in V/K generate a voltage from
differences in temperature, as in thermocouples, and currents carry heat, as in
Peltier coolers. `T` must be absolute then. The heat flux includes what the
currents carry, so `reaction(cold): T` is the power of a cooler at its cold side.

Piezoelectric materials deform in an electric field and generate one if they are
deformed. This couples `[solid]` with `[electric]` of `kind = static`, also for
oscillations and natural frequencies. They need two properties:

| Property | Meaning |
|---|---|
| `piezoelectric = d31, d33, d15` | Strain per field in m/V: across the polarization, along it, and shear |
| `polarization = 0, 1` | Direction along the axes of the model, of any length, not turned by `angle` |

`youngs_modulus` and the other elastic properties are those without a field, and
`relative_permittivity` is that without stress. A boundary without a condition
carries no charge, as if it was not connected.

### Semiconductors

`[semiconductor]` describes electrons and holes in diodes, transistors, detectors and solar cells
together with the electric field. Unknowns: the electric potential `V` and, where materials have a
`band_gap`, the potentials `phi_n` and `phi_p` of electrons and holes, whose difference to `V` gives
their densities. Other domains are insulators such as oxides. A diode:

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
| `electron_affinity` | Energy from the conduction band to the vacuum, in eV |
| `conduction_states`, `valence_states` | Effective densities of states of both bands, in 1/m³ |
| `electron_mobility`, `hole_mobility` | In m²/(V s) |
| `electron_lifetime`, `hole_lifetime` | Recombination at traps in the middle of the band gap, in s. Without them, there is none |
| `radiative_recombination` | Rate per product of both densities, in m³/s |
| `auger_recombination` | Two factors for collisions with a second electron and a second hole, in m⁶/s |
| `relative_permittivity` | Also for insulators |

Properties may depend on `T`, the density of `impurities` (donors and acceptors together), the
position and all unknowns. `electron_mobility = 0.1/(1 + 0.1*E/1e5)` saturates in strong fields, for
example. `like = silicon` has all but the lifetimes, which depend on how pure the crystal is.

| Entry | Where | Meaning |
|---|---|---|
| `donors`, `acceptors` | `[semiconductor]`, domains | Densities of ionized impurities in 1/m³, formulas of the position. Those of the section itself and of a domain add up |
| `generation` | `[semiconductor]`, domains | Pairs that light creates, in 1/(m³ s) |
| `temperature` | `[semiconductor]` | 300 K by default, or `T` where `[heat]` is active |
| `statistics` | `[semiconductor]` | `boltzmann`, or `fermi` for densities close to those of the states, above about 1e24 1/m³ |
| `voltage` | boundaries | Contact with a metal at this voltage, where nothing is charged |
| `schottky` | with `voltage` | Barrier for electrons from the metal in eV instead |
| `gate`, `work_function` | boundaries | Voltage and work function in eV of a metal on an insulator |
| `surface_recombination = 10, 10` | boundaries | Velocities at which electrons and holes disappear at a surface, in m/s |
| `charge_density` | boundaries | Fixed charge, such as between silicon and its oxide, in C/m² |

At least one boundary needs a `voltage`. At all others, no current leaves. Derived: the densities
`electrons` and `holes`, the field `Ex`, ... and `E`, the current densities `Jnx`, ... of
electrons, `Jpx`, ... of holes and `Jx`, ... of both, and `recombination`.

`reaction(anode): current` is the current into the device through contacts and gates. In time and with
a `frequency`, it includes that of changing electric fields. It is much more accurate than
an integral of `Jx`, also for the smallest currents in the reverse direction. With `frequency` and
`operating_point`, `voltage = 0.6 + oscillating(1e-3)` gives conductances and capacitances.

A solution is found by raising all voltages and the light together, and `[sweep]` starts from the
last one. The mesh must be fine where densities change: across junctions and below gates, a few
nanometers. With `[heat]`, currents and recombination heat the device; light then only adds the energy
that pairs still have when they recombine. A temperature gradient alone drives no current. Avalanches,
tunneling and the confinement of electrons in very thin layers are not included. An example is
`examples/transistor.model`.

### Particles

`[particles.NAME]` follows particles through the model: electrons and ions, drops, dust or bubbles.
Each track stands for a steady stream. Electrons between two plates:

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
| `force = 0, 1e-15` | Any force in N, a formula that may contain the velocity |
| `magnetic_field = 0, 0, 0.1` | Three components in T, in place of the computed field |
| `gravity = 0, -9.81` | With the buoyancy in a fluid |
| `relativistic` | The mass grows at speeds close to that of light |
| `pulse` | A function of the time `t` that multiplies all sources |
| `longest_time` | Ends the tracks after this time in s. Required if particles are trapped |
| `domains` | Where the particles are, everywhere by default |

Charged particles feel the fields of `[electric]` and `[magnetic]`, and those with a `diameter` the
drag of `[flow]` and `[gas]`, with a coefficient for spheres. All of this acts back: the
charge of the particles on the electric field, the drag on the fluid, and the energy with which
they hit a body heats it if `[heat]` is active there. The fields and the tracks are computed in
turn until both agree.

Sections below release particles from a boundary, a domain or a point, or tell what happens at a
boundary. Without `bounce`, particles end where they reach the outline of their domains.

| Entry of `[particles.NAME.PLACE]` | Meaning |
|---|---|
| `rate`, `current` | Particles per second or their current in A, in total |
| `flux` | Particles per second and area or volume, a formula of the position |
| `position = 0, 0.01` | Releases all at this point. The name of the section is then free |
| `speed` | Away from the boundary, in m/s |
| `velocity = 1e6, 0` | Instead of `speed`. Three components include the one out of the plane or around the axis |
| `temperature` | Adds the velocities of a gas at this temperature in K, at boundaries those of the particles that leave a hot surface |
| `spread = 5` | Largest angle to the mean direction in degrees; all directions within are equally frequent |
| `count = 200` | Number of tracks |
| `bounce = 1` | Particles return with this part of their normal speed, which may depend on the velocity |
| `absorbs` | Ends the tracks at a boundary between domains |

`NAME` is the number of particles per volume. Single particles have the velocity `NAME_vx`, ...
(`NAME_vr`, `NAME_vz` and `NAME_vphi` with axial symmetry), `NAME_speed` and the kinetic energy
`NAME_energy` in J. `force`, `bounce` and results can use them.
`arriving(screen): beam` adds up all particles that end at a boundary per second, and
`arriving(screen): beam*r^2` weights them with a formula of the position, the velocity and the time
of flight `t`. Divided by `arriving(screen): beam`, this is a mean value.

The density is a mean over the cells around each vertex, so that it needs several tracks in each
of them. In a study in time, streams are steady at each moment, which is right as long as fields
change little during the time of flight. `pulse = sin(100*t)^2` in `[particles.NAME]` multiplies all
sources by a function of the time `t`. Particles do not hit each other. If the current
through a gap comes close to the largest possible one, the space charge needs a fine mesh at the
source.

### Light rays

`[rays.NAME]` follows light whose waves are much shorter than anything in the model. For others there
are [waves](#electromagnetic-waves). Light goes through the domains whose material has a
`refractive_index`; all others absorb it at their surface. A beam that heats a filter:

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
| `refractive_index` | Compared to vacuum; 1 for air. In a continuous formula of the position or of unknowns such as `T`, light bends |
| `absorption` | Part of the power that is absorbed per length, in 1/m |

At surfaces between two of these domains, light is divided into a refracted and a reflected part by
the formulas of Fresnel for light without a polarization. At the outline, light leaves the model.

| Entry of `[rays.NAME.PLACE]` | Meaning |
|---|---|
| `power` | In W, in total |
| `intensity` | In W per area of the surface, or per volume of a domain, a formula of the position |
| `position = 0, 0.01` | All light comes from this point. The name of the section is then free |
| `direction = 1, 0` | At boundaries, away from them by default |
| `spread = 5` | Largest angle to the direction in degrees |
| `diffuse` | Light from a dull surface, in all directions |
| `count = 200` | Number of rays |
| `mirror = 0.95` | Reflects this part and absorbs the rest |
| `coating = 0.01` | Reflects this part and lets the rest pass, instead of the formulas of Fresnel |
| `absorbs` | Ends all light at this boundary |

`NAME` is the intensity in W/m² as the sum over all directions, and `NAME_absorbed` the power that
is absorbed per volume. Where `[heat]` is active, it heats materials, and so does the light that
mirrors and other bodies absorb. `arriving(screen): laser` is the power that arrives in W, also
with a formula of the position, the time of flight `t` and the direction `laser_kx`, ... as for
[particles](#particles). `pulse` and studies in time are also the same. Plots with
`tracks = laser` leave out reflections with less than a tenth of the power.

There is no interference, and intensities at a focus are limited by the size of cells.

### Electrolytes and electrodes

`[electrolyte]` describes currents of ions in batteries, plating baths and corroding parts,
and `[electrode.NAME]` where they react. Unknown: potential `Ve` of the electrolyte, and with
`initial` also the concentration `ce` of its salt in mol/m³. Derived: current density `Jex`, ...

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

Materials need an `ionic_conductivity` in S/m, and with `initial` a `diffusivity` and a
`transference_number`: the share of the current that cations carry where the concentration is
uniform. A `thermodynamic_factor` (1 by default) is `1 + d(ln f)/d(ln c)` with the activity
coefficient `f`. All of them are those of the free electrolyte. With a `porosity`, only the pores
conduct, along longer ways: values are multiplied by `porosity/tortuosity`, and by
`porosity^1.5` without a `tortuosity`. The `electrical_conductivity` of a porous electrode is that
of the whole domain.

| Entry of `[electrolyte]` | Where | Meaning |
|---|---|---|
| `initial` | `[electrolyte]` | Concentration at the start. A stationary state keeps this amount of salt in the pores, unless a `concentration` is given |
| `temperature` | `[electrolyte]` | 298.15 K by default, or `T` where `[heat]` is active |
| `charge_number` | `[electrolyte]` | Elementary charges of each cation and anion, 1 by default |
| `potential`, `concentration` | boundary | Prescribed values |
| `current_density` | anywhere | Current of cations that enters per area or volume |
| `inflow` | anywhere | Amount of salt that enters |

An electrode is a boundary, or a porous domain that conducts in its pores. Without `boundaries`
or `domains`, it is the one with its name. The current per area of the electrode, positive from
the metal into the electrolyte, follows from the overpotential `n = V - Ve - equilibrium` by
Butler and Volmer:

    exchange_current * (exp(a*F*n/(R*T)) - exp(-c*F*n/(R*T)))

| Entry of `[electrode.NAME]` | Meaning |
|---|---|
| `exchange_current` | In A/m², may depend on all unknowns |
| `equilibrium` | Potential of the metal in V, relative to the electrolyte, at which nothing reacts |
| `transfer = 0.5, 0.5` | The factors `a` and `c`, which include the number of electrons |
| `kinetics = linear` | In proportion to the overpotential, instead of `butler_volmer` |
| `limiting_current` | The largest possible current per area, for example due to the supply of oxygen |
| `entropy` | Change of the equilibrium per temperature in V/K, for `[heat]` |
| `cation_fraction` | The share of the current that cations of the salt carry through the surface, 1 by default |
| `potential` | That of the metal, if `[electric]` does not describe it |
| `current` | Instead of it, the total current into the electrolyte. `potential_NAME` follows |
| `area` | Of the surface per volume of a porous domain, in 1/m |

Without `potential` and `current`, `[electric]` with `kind = currents` describes the metal: in the
same porous domain, or on the other side of the boundary. At least one potential must be
prescribed somewhere.

Particles in a porous electrode take up what reacts, such as lithium. Diffusion along their
radius is solved at every place of the electrode, which needs a study in time:

| Entry of `[electrode.NAME]` | Meaning |
|---|---|
| `particle_radius` | In m |
| `active_fraction` | Share of the volume that the particles fill, instead of `area` |
| `particle_diffusivity` | In m²/s, may depend on `filling` |
| `maximum_concentration` | In mol/m³ |
| `initial_filling` | Between 0 and 1 |

In the formulas of an electrode, `filling` is the concentration at the surface of the particles
relative to the largest one. Elsewhere it is `filling_NAME`, and `mean_filling_NAME` is the mean in
the particles. `reaction_NAME` is the current per area and `overpotential_NAME` the voltage that
drives it. At a boundary to a metal, both exist on the side of the electrolyte.

Further reactions at the same electrode have sections of their own with the entries from
`exchange_current` to `cation_fraction`. If `[electrode.NAME]` has no `exchange_current`, these are
all. Steel that rusts:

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

Then `reaction_iron` and `overpotential_iron` belong to one of them, and `reaction_wall` is the sum.
Reactions can supply or consume `[species]`: `inflow = reaction_oxygen/(4*96485)`. With `[heat]`,
currents, overpotentials and the `entropy` heat the cell. An example is `examples/battery.model`.

### Magnetic fields

Two dimensions: currents are perpendicular to the plane, or run around the axis,
and the unknown `A` is the vector potential in the same direction. Three
dimensions: the components are `Ax`, `Ay`, `Az`. One dimension: currents run along `z`,
and the field is `By`. Derived: flux density `Bx`, ...
and its strength `B`, field strength `Hx`, ...

| Entry | Where | Meaning |
|---|---|---|
| `insulated` | boundary | No flux passes |
| `exterior` | outer boundary | Empty space without end around the model, see [below](#unbounded-exterior) |
| `current_density` | anywhere | Current per area in a domain or per length on a boundary, with one or three components |
| `frequency` | `[magnetic]` | The field oscillates, see below |
| `phase = 90` | with `current_density` | Phase of an oscillating current in degrees |

Changing fields induce currents in materials with an `electrical_conductivity`.
The heat of these currents, `induction_heating`, acts on `[heat]`.

`frequency` in `[magnetic]` lets the field oscillate while everything else is
steady or changes slowly, as in induction heating. Currents are then amplitudes.
`A`, `Bx`, `Hx`, ... are the real parts and `A_im`,
`Bx_im`, `Hx_im`, ... the imaginary parts, `B` is the amplitude and
`induction_heating` the mean over time. Materials may depend on `T` and `B`; one
that depends on `B` is taken to be linear with the permeability for the amplitude.

Cores consist of thin sheets with insulation between them or of ferrite. Their losses, the heat
`core_loss` per volume, follow from properties of the material. They act on `[heat]`, but not
back on the field. They need a study in time or a `frequency` in `[magnetic]`:

| Property | Loss per volume for a frequency `f` and an amplitude `B` |
|---|---|
| `hysteresis_loss = k, n` | `k*f*B^n`, with `n = 2` if it is left out |
| `lamination_thickness = d` | `pi^2/6*electrical_conductivity*(d*f*B)^2`, for currents around the cross-section of each sheet. No other currents are induced then |
| `excess_loss = k` | `k*(f*B)^1.5` |

Data sheets give losses per mass; fits to them have to be multiplied by the density. In a study
in time, the losses follow from the rate of the flux density at each moment. For oscillations of
any frequency, their mean is that of the table; of a field that only turns, hysteresis with
`n = 2` takes twice as much. Small oscillations around a large mean value are the least accurate.

**Coils** and bars that carry a known current or are connected to a voltage have sections
of their own:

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
| `domains` | Where the current flows along `z`, around the axis or along `direction`; by default the domain with the name of the coil |
| `return` | Where it flows the opposite way, in a plane |
| `current` or `voltage` | Formula of the time and of single numbers such as `current_b` of another coil |
| `phase` | Phase of a given current or voltage in degrees, with a `frequency` in `[magnetic]` |
| `turns` | Number of turns in series, 1 by default |
| `resistance` | Of the whole coil, instead of the one from `electrical_conductivity` |
| `fill` | Part of the cross-section filled by the conductor, 1 by default |
| `solid` | One solid conductor, in which the current is displaced to the surface |
| `length` | Length perpendicular to the plane, 1 m by default |
| `direction`, `area` | Direction of the current and area across it, in three dimensions |
| `copies` | Number of equal parts in series of which the model contains one |

The voltage of a coil is `resistance*current` plus the rate of the flux through all turns.
Its wires are thin, so the current density is the same everywhere, and no other currents
are induced. In a `solid` conductor, for two dimensions, the density follows from the
voltage and the changing field. It needs an `electrical_conductivity` and has no other
`resistance`, `turns`, `fill` or `return`.

`current_NAME`, `voltage_NAME` and `flux_NAME` can be used in all formulas like the unknowns
of `[global.NAME]`, and `average: current_NAME` in `[results]` gives the value. The heat
`coil_heating` acts on `[heat]`. With a `frequency` in `[magnetic]`, the names with `_im`
are the imaginary parts, currents and voltages are amplitudes, and the heat is the mean over
time. Formulas such as `voltage = -50*current_b`, for a resistor of 50 ohms at a coil, then
apply to both parts. This connects three coils at a point:

```
[coil.a]
voltage = 325*sin(2*pi*50*t) - star
...
[global.star]
storage = 0
source = current_a + current_b + current_c
```

In three dimensions, the current must flow in closed loops or end at the outside: around
the axis `z`, `direction` is `-y, x, 0`. Its length has no meaning.

**Turning parts** of motors and generators, for models in a plane, need a circle in the air gap
as a boundary between the part that turns and the rest, with a domain of its own for the air on
each side:

```
[rotation]
boundaries = slide
angle = 360*50*t           # in degrees
```

| Entry | Meaning |
|---|---|
| `boundaries` | The circle |
| `angle` | Formula of the time and of single numbers such as `[global.NAME]`, in degrees |
| `center` | Center of the circle, `0, 0` by default |
| `outer` | The outer part turns instead of the inner one |

Neither the mesh nor the coordinates turn. In the turning part, `x`, `y`, `Bx`, ...
belong to axes that turn with it, so `magnetization` stays as it is given for the angle 0, and
`at(x, y)` is a place on the part. Images and files show it turned. A `torque` needs cells of
air between the listed domains and the circle. A study in time with magnets should begin
with `start = stationary` in `[study]`, or their field appears within the first step.

A machine with several equal poles needs only one of them, between two cuts from the center
to the outside:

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
| `boundaries` | Both cuts, or the parts of them on one side of the circle |
| `antiperiodic` | Fields and currents have the opposite sign in the next sector, as for a single pole. Without it, they are the same |
| `center` | Center of the rotation, `0, 0` by default |

Torques and heat are those of one sector. The voltage of a coil is that of the whole machine
with the number of sectors as its `copies`.

In three dimensions, `order = 1` selects elements with a constant flux density per
cell. They need fewer unknowns for the same mesh but many more for the same
accuracy.

Large models in three dimensions are solved iteratively, also with conductors, iron and
a `frequency`, and need several times less memory than with `linear_solver = direct`.

### Electromagnetic waves

`[waves]` describes microwaves, radio waves and light, usually of a single `frequency`. This
is that of `[study]`, or an entry in `[waves]` if everything else is steady or
changes slowly, as in microwave heating. A study with `modes` and `near_frequency`
finds the resonances of cavities without losses, and the cut-off frequencies of
waveguides in two dimensions.

Unknown: the amplitude of the electric field. In three dimensions its components
are `Ex`, `Ey` and `Ez`. In two dimensions, `polarization = out_of_plane` (default)
has `Ez`, or `Ephi` with axial symmetry, and `polarization = in_plane` has the
others. In one dimension the field is `Ey`. Derived: its strength `E`, the magnetic
field strength `Hx`, ..., the flux of energy `Sx`, ... and `wave_heating`, which
acts on `[heat]`. With a separate `frequency`, `Ex_im`, `Hx_im`, ... are the
imaginary parts, and `Sx` and `wave_heating` means over time.

Materials may have a `relative_permittivity`, a `relative_permeability`, a
`loss_tangent` and an `electrical_conductivity`. With a `frequency` in `[study]`, the first two
may also be complex, with a negative imaginary part for losses: `relative_permeability = 4 - 0.5*i`.

`order = 3` in `[waves]` suits fields that travel over many wavelengths, in three dimensions
and with `polarization = in_plane`. Errors fall with the cube of the size of the cells, which are
twice as large by default. A long waveguide then needs a fifth of the unknowns for the same accuracy.
At sharp edges, where the field is not smooth, and at round walls, which cells only follow
with quadratic functions, the advantage is smaller. Pulses in time have at most order 2.

| Entry | Where | Meaning |
|---|---|---|
| `conductor` | boundary | Metal without losses |
| `metal = 5.8e7` | boundary | Metal with this conductivity and a thin skin |
| `open` | boundary | Waves leave without reflection at a right angle, also from materials with losses |
| `impedance` | boundary | Ratio of the electric and magnetic field along the boundary |
| `port = TE10` | boundary | End of a waveguide, with the pattern of its wave |
| `power = 1` | with `port` | Mean power that enters, by default none |
| `axis = 0, 0, 1` | with `port` | Direction of the field in the middle of a circle, for `TE11` |
| `incoming = 0, 1` | with `open` or `impedance` | Electric field of a wave that enters |
| `direction = 1, 0` | with `incoming` | Its direction, by default at a right angle |
| `electric_field` | boundary | Prescribed field along the boundary |
| `current_density` | anywhere | Currents of a source, per width on boundaries |
| `phase` | with a source | Phase in degrees, possibly a formula |
| `absorbing` | domain | Layer that absorbs waves of all directions |

Other boundaries reflect like planes of symmetry with the electric field along them.

An `absorbing` layer surrounds the box that contains all other domains. Half a
wavelength of thickness and five cells across are sufficient. Where it consists of several
materials, continue those of the inside.

**Ports:** waveguides and cables end at a `port`, which lets one pattern of waves in and out.
Its shape is recognized from the boundary, which must be flat, with a single material without
losses. The first number of a mode counts half waves along the longer side:

| Cross-section | Modes |
|---|---|
| Rectangle | `TE10`, `TE01`, `TE11`, `TM11`, ... with numbers up to 9 |
| Circle | `TE11`, `TM01` |
| Ring, as in coaxial cables | `TEM` |
| 2D, `out_of_plane` | `TE1`, `TE2`, ... |
| 2D, `in_plane` | `TEM`, `TM1`, `TM2`, ... |
| Axisymmetric | `TEM` for a ring, `TM01` for a circle, `TE01` for a circle with `out_of_plane` |
| 1D | `TEM` |

The rest of the outline must be a `conductor`, or a plane of symmetry where the pattern allows it.
In 2D `power` is that per depth. Results are those of the wave that leaves:
`port(NAME): decibel` or `amplitude` relative to the power that enters through all ports,
its `phase` in degrees, and its mean `power`. `NAME` is that of the section `[waves.NAME]`. With `power` at a
single port, the values in decibels are the parameters S11, S21, ... Other patterns than the one of the
port are partly reflected, so keep some distance to what disturbs the waves; half the width of the
waveguide is often sufficient.

**Far field:** `[far_field]` computes what antennas radiate from the fields at a surface around them:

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
| `ground = z` | Conducting plate at `z = 0` that extends to infinity; nothing is radiated behind it |
| `electric_symmetry = z` | Plane at `z = 0` with a `conductor` that stands for the other half |
| `magnetic_symmetry = x, y` | Planes of symmetry without a condition |

The surface ends at these planes. Next to it, the material has no losses and is the same
everywhere, and there are no currents within one element of it. `far_field(max)` is about the direction
with the largest value, others are given by a vector, `r, z` with axial symmetry. `directivity` compares
the power per angle with the mean over all directions, `decibel` is the same in decibels, and
`intensity` is the power per solid angle, or per angle and depth in 2D. Losses in the antenna
and reflections at its port are not included. The graph shows decibels over the angle from the first axis to
the second one, at most 40 below the largest value.

In a study with an `end` and without a `frequency`, the waves have any shape in time,
such as the pulses of a radar. `incoming`, `electric_field` and `current_density` are
then formulas with `t`. All names have their values at the moment, and `wave_energy` is
the energy per volume. `metal`, `phase` and `loss_tangent` belong to a single frequency
and are not available, and `absorbing` layers must not conduct a current. Materials must not change with time. An `initial`
electric field is possible if it has one component. Steps in time dampen the waves
slightly, which a smaller `tolerance` of the study reduces.

### Sound

Unknown: the sound pressure `p`, or `p_sound` next to `[flow]` or `[gas]`. Needs `density` and `sound_speed`, and a study in
time, of modes or with a frequency.

| Entry | Where | Meaning |
|---|---|---|
| `pressure` | boundary | Prescribed pressure, zero for an opening |
| `velocity` | boundary | Velocity of a vibrating wall towards the inside |
| `open` | boundary | Waves leave without reflection, except from materials with an `electrical_conductivity` |
| `impedance` | boundary | Pressure divided by velocity of an absorbing wall |
| `exterior` | boundary | The same fluid continues without end, with a `frequency` |
| `incoming = 1` | with `exterior` | Pressure of a plane wave that arrives from there, possibly complex |
| `direction = 1, 0` | with `incoming` | Direction in which it travels, along the axis with `axisymmetric` |

With a `frequency`, `Ix`, ... is the sound intensity, and `integral(BOUNDARY): Ix*nx + Iy*ny`
the power that passes a boundary, as mean value.

Other boundaries are hard walls. A solid with `inertia` and the sound at its
surface act on each other.

The region may be part of `[moving_mesh]`. Its shape may change a lot, but slowly compared
to the speed of sound. Only solids emit sound as they move; other walls need a `velocity`.

### Incompressible flow

Unknowns: velocity `vx`, ... and pressure `p`. Derived: `speed` and `shear_rate`.
Needs `density` and `viscosity`. The viscosity may depend on the shear rate, as in
melts, paint or blood: `viscosity = 5 * max(shear_rate, 0.01)^-0.6` becomes thinner in
fast flow. Friction heats the fluid with `source = 0.1 * shear_rate^2` in `[heat]`, where
0.1 is the viscosity.

| Entry | Where | Meaning |
|---|---|---|
| `wall` | boundary | No velocity, or the `velocity` of a wall that moves or slides |
| `velocity = 1, free` | boundary | Prescribed components |
| `pressure` | boundary | Pressure at an inlet or outlet |
| `force` | anywhere | Force per volume or area |
| `gravity = 0, -9.81` | `[flow]` | Weight, which follows from the `density` |
| `rotation = 10` | boundary | A wall turns around the axis, in rad/s |
| `swirl` | boundary | Prescribed velocity around the axis, 0 by default where fluid enters |

With the switch `swirl` in `[flow]`, a flow with axial symmetry also turns around the
axis, as in stirred vessels, bearings and cyclones. Its velocity is `vt`, and the name
`swirl_stress` on boundaries gives the torque: `integral(lid): r*swirl_stress`. With
`turbulent`, the model `sst` suits swirling flow best.

Boundaries without a condition are open to still surroundings at the pressure 0. Where
fluid enters there, its pressure is lower by the energy `rho*speed^2/2` that it needs to
speed up. With `pressure`, it is as given, whether the fluid enters or leaves. If a flow
that a pressure drives through an inlet grows without limit, leave out the condition or
use `velocity`. If the velocity is prescribed everywhere, the pressure is
only known up to a constant, which `zero_pressure_at = x, y` in `[flow]` fixes.

A flow that carries heat or momentum quickly may cause oscillations on a coarse
mesh, which `weakform run` warns of. The switch `stabilized` in `[flow]` and
`[heat]` suppresses them and hardly affects smooth solutions.

`order = 1` in `[flow]` selects linear elements for the velocity, which are always
stabilized. They suit large volumes: with the same number of cells, they need a fraction
of the time and memory, but about half the size of the cells for the same accuracy. Nothing
flows through a gap that is a single linear cell wide, which `weakform run` warns of.

`method = volumes` describes the flow by balances of small volumes around the points of
the mesh instead. No mass, heat or substance is lost between them. It has the same
number of unknowns as `order = 1`, and everything else can be coupled to it in the same way:
heat, substances, turbulence, solids and meshes that move. The flow itself is as accurate as
with `order = 1`. Temperatures and concentrations hardly exceed their real limits at sharp
changes, which are a little wider instead.

Volumes suit concentrations and temperatures that change suddenly, and heat that turbulent
flow carries through a volume. Quadratic elements describe the flow itself far better with
the same mesh, as long as they converge.
`weakform run` and the interface suggest volumes where they are likely to be better.

Without these entries, turbulent flow in three dimensions uses linear elements. All other
flows use quadratic elements, which `order = 2` also selects.

With linear elements and volumes, temperatures, concentrations and the fraction of two
fluids also use linear elements, unless their section has an `order` of its own.

The switch `turbulent` in `[flow]` computes the mean flow at high Reynolds numbers.
It can name a model:

| Entry | Suits |
|---|---|
| `turbulent = spalart_allmaras` | Flow along walls and around slender bodies, with one more unknown; the default |
| `turbulent = k_epsilon` | Flow far from walls, mixing; detaches too late from curved walls |
| `turbulent = sst` | Flow that slows down and detaches from walls, after Menter |

Friction follows from the known velocity profile next to a
`wall`, so the mesh need not resolve the thin viscous layer. For that, the velocity
at the wall is not zero but that at a small distance from it. Where all components
of the velocity are prescribed, the fluid enters, and `turbulence` sets how much it
is turbulent there: `3` (default) for calm air, 100 or more behind obstacles. The
name `nu_t` stands for the kinematic viscosity that the turbulence adds, which also
spreads heat. For `k_epsilon` and `sst`, `intensity` is the size of the fluctuations
where the fluid enters compared to its velocity, 0.02 by default, and there are the names
`k_t` for their energy per mass and `omega_t` for their frequency. The temperature next to a wall also follows from a known profile, so `T`
in the fluid differs from the temperature of the wall, which is the one that is
prescribed or that of a domain with `[heat]` behind the wall. `convection` and `radiation` act
at the temperature of the wall as well.
Solids in the flow are walls as well. If they move in a study in time, `[flow]` needs `deforms`.

The most accurate results need `[mesh.layers]` at the walls, with a `first` height for
which `average(wall): y_plus` is about 1 or less. `y_plus` on walls is the distance of the
edge of the mesh from the wall in units of the viscous layer. Values up to a few hundred
work as well, but the layers next to the wall should be much thinner than the flow.

On all walls, also of laminar flows, `friction_x` and so on are the force per area by
friction. The pressure adds `p*nx`, so that `integral(wing): friction_x + p*nx` is a drag.

A stationary flow that is not found directly is approached step by step in time.
Some flows never come to rest, such as jets that swing to and fro. The solution is their mean
then, and a warning tells by how much they fluctuate. A study with an `end` shows the changes.

Where the fluid touches a domain with `[solid]`, it sticks to the solid and both
act on each other, without any condition. With the switch `deforms` in `[flow]`,
the region of the fluid also follows the solid. Its other boundaries keep their
place, unless `mesh_displacement = free, 0` lets the mesh slide along them, as at
a wall next to a piston.

### Regions that change their shape

Fluids and gaps next to solids can follow their movement. `[moving_mesh]` lists such
`domains`, which do not contain solids; for a flow, the switch `deforms` does the same.
All other equations in these regions hold in their current shape. A material with
`[porous]` moves with the mesh, like a sponge that is too soft to resist, and the fluid in
its pores has to leave when it is squeezed.
This describes valves and pumps, and actuators whose electrodes come closer.

The mesh follows solids at the edge of the region and keeps its place at other
boundaries. `[moving_mesh.NAME]` changes that with `displacement`, for instance
`free, 0` to slide along a wall, or `0, 0.01*sin(20*t)` for a piston that is not part of
the model. The fluid at such a piston needs a matching `velocity`. The mesh cannot
follow a solid that closes a gap. If no solution is found because cells have lost nearly all
of their volume, the message tells where.

In these regions and in solids with `large_deformation`, integrals and mean values refer
to the current shape, as do fluxes and fields. `at` expects the initial position, and
in results `x`, `y` and `z` are initial coordinates. `mesh_x` and so on tell how far the
mesh of a region that is not a solid has moved.

### Two fluids

`[phases]` describes two fluids that do not mix, such as air and water. Unknown:
`phase`, which is 1 in the first fluid and 0 in the second one. The properties of
the material depend on it: `density = 1.2 + 997*phase`. Together with `[flow]`, the
fluids move, and drops and bubbles can merge and break up. Needs a study in time.

| Entry | Where | Meaning |
|---|---|---|
| `surface_tension` | `[phases]` | Force per length, or energy per area of the interface |
| `thickness` | `[phases]` | Distance over which `phase` rises from 0.1 to 0.9 |
| `speed` | `[phases]` | Typical speed of the flow |
| `distance` | `[phases]` | Initial distance from the interface, positive in the first fluid |
| `initial` | `[phases]` | Initial value of `phase`, instead of `distance` |
| `source` | `[phases]` | Rate at which the second fluid turns into the first one |
| `boiling_temperature` | `[phases]` | The liquid boils where its surface is hotter, and the vapor condenses where it is colder. Needs `[heat]` |
| `saturation` | `[phases]` | Concentration of the vapor at the surface of the liquid, which evaporates into a gas |
| `vapor`, `molar_mass` | `[phases]` | Name of the vapor in `[species]` and its mass per amount |
| `evaporation` | `[phases]` | Mass that evaporates per area of the surface and time, as a formula instead of the laws above |
| `evaporation_heat` | `[phases]` | Heat that this takes per mass |
| `contact_angle` | boundary | Angle in degrees at which the interface meets a wall, measured in the first fluid, 90 by default |
| `phase` | boundary | Prescribed value, for an inlet |

`distance = 0.01 - sqrt(x^2 + y^2)` is a round drop, `distance = 0.1 - y` a layer at
the bottom.

A real interface is much thinner than any cell. The `thickness` is a compromise: it
should be a fraction of the size of the drops, and the cells must not be larger than
two thirds of it. Results approach those of a sharp interface as it decreases. The
`speed` sets how quickly the interface returns to its shape. If it is much too
small, the flow distorts the interface, and if it is much too large, small drops
dissolve and feed large ones. The amount of each fluid remains the same.

`surface_tension` may depend on `T` or on a concentration. The flow is then also
pulled along the interface.

With `boiling_temperature`, `saturation` or `evaporation`, one fluid turns into the other.
The lighter one is the vapor, so that the `density` must differ. The flow makes room for the
vapor, which needs an opening, and `[heat]` supplies what the change takes:

```
[phases]
boiling_temperature = 373.15
evaporation_heat = 2.257e6
```

A drop that dries in air needs the vapor as a substance, whose concentration at the surface
follows from the vapor pressure. Its `diffusivity` should be far smaller in the liquid:

```
[phases]
saturation = vapor_pressure(T)/(8.314*T)
vapor = steam
molar_mass = 0.018
evaporation_heat = 2.45e6

[species]
names = steam
```

`evaporation` is available in results and plots, there as mass per volume and time.
Its integral is the whole mass per time. Layers in which the temperature or the concentration
changes should be several times thicker than the interface. With `[flow]`, `speed` should
not be much smaller than the velocity of the vapor at the surface, or the interface becomes
blurred. Small drops that dry slowly hardly need `[flow]`. Without it, `speed` can be that at
which the surface retreats, such as `1e-5`, so that the drop does not dissolve otherwise.
With `method = volumes` and a vapor that is hundreds of times lighter, three cells per
`thickness` allow far longer time steps than two.

### Flow through pores

`[porous]` describes water in soil, filters and the like by Darcy's law. Unknown:
the pressure in the pores `pp`. Derived: `wx`, ..., the volume that flows through a
unit area per time. Materials need a `permeability` and the `viscosity` of the
fluid; `storage` is the volume of fluid that a unit volume takes up per pressure.

| Entry | Where | Meaning |
|---|---|---|
| `pressure` | boundary | Prescribed value |
| `inflow` | boundary | Volume flowing in per area and time |
| `source` | domain | Volume supplied per volume and time |
| `compressible` | `[porous]` | Balance of the mass instead of the volume, for gases |
| `gravity = 0, -9.81` | `[porous]` | Weight of the fluid, which needs a `fluid_density` |

With `compressible`, the `fluid_density` is a formula such as `pp/(287*T)`. `inflow` and
`source` are masses then, and a study in time needs the `porosity`. The section needs an
`initial` pressure.

With `[solid]` in the same domain, the pressure acts on the solid, and the solid
takes up fluid when it expands, as when wet ground settles. The stresses are those
of solid and fluid together. `biot_coefficient` of the material is 1 by default.

The fluid carries `[species]`, which needs the `porosity`, and heat, which needs
`fluid_density` and `fluid_heat_capacity`. `density`, `heat_capacity` and
`conductivity` then describe the material with the fluid inside. Where `[flow]`
touches the porous domain, the fluid enters and leaves without any condition. If there is
also a `[solid]`, the flow pushes at it and the solid moves through the fluid.

### Substances

`[species]` describes dissolved substances that spread, react and are carried along
by `[flow]` and `[porous]`. Unknowns are the concentrations with the `names` listed
in the section. Materials need a `diffusivity`, one for all substances or one for
each. Derived: the flux due to diffusion `j_NAME_x`, ...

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
| `inflow` | boundary | Amounts flowing in per area and time |
| `source` | `[species]` or domain | Amounts produced per volume and time |
| `membrane` | interface | Amounts that pass per area, time and difference of concentration |

`charges = 1, -1` in `[species]` lets `[electric]` move ions. They need a
`temperature` in `[species]` or `[heat]`, and concentrations in mol/m³. The charge
they carry is not added by itself: `charge_density = 96485*(a - b)`.
`stabilized` works as for heat.

### Equations of your own

`[equation.NAME]` adds an unknown with this name that follows

    storage * d(NAME)/dt + div(flux) = source

| Entry | Meaning |
|---|---|
| `flux = -k*u_x, -k*u_y` | One formula per dimension |
| `source`, `storage` | Formulas |
| `domains`, `initial`, `order` | As for all physics |

Formulas may contain every unknown, so equations can depend on each other and on
all physics. A section `[equation.NAME.BOUNDARY]` prescribes the `value` or the
`inflow`, which is the flux towards the inside. `[equation.NAME.DOMAIN]` can contain
`flux`, `source` and `storage`. Sources add up; `flux` and `storage` are given either there or
for all domains.

### Inner coordinates

`[inner.NAME]` adds a coordinate besides those in space, such as the radius inside of particles
that are too small for the mesh, the size of droplets, or the direction of radiation. An
equation with `inner = NAME` has an unknown that depends on it as well.

| Entry | Meaning |
|---|---|
| `range = 0, 1e-3` | The coordinate goes from one value to another |
| `shape` | `line` (default), `cylinder` or `sphere`, for which the coordinate is the radius |
| `divisions`, `order` | Cells along the range, 8, and order of the polynomials in them, 2, up to 12 |
| `directions = 16` | Instead of `range`: directions in space, a multiple of 4. This is the number in one dimension, a quarter of its square in two dimensions or with axial symmetry, and half of its square in three dimensions |

With `[inner.a]` and `[equation.c]`, `c` follows

    storage * dc/dt + div(flux) + d(inner_flux)/da = source

where the last derivative is the divergence in a cylinder or a sphere. All formulas of this
equation can contain `a`, and `c_a` is the slope along it. `[equation.c.a_min]` and
`[equation.c.a_max]` contain the `value` or the `inflow` at the ends of the range; without them,
nothing passes. If `c` is carried along and not smoothed, because `inner_flux` does not contain
`c_a`, what reaches an end leaves.

All other formulas use one of these functions:

| Function | Meaning |
|---|---|
| `integral_a(f)` | Integral over the length, the area of the circle, the volume of the sphere, or all directions |
| `mean_a(f)` | Mean value; that of `c` is also `mean_c`. Result files contain it and, as parts of `c`, all values along the coordinate |
| `at_a(f, 1e-3)` | Value at a constant position |

This is a layer of porous spheres which consume a gas that spreads between them:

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

With `[inner.s]` and `directions`, the parts of the direction along the axes are `sx`, `sy` and
`sz`, also in one and two dimensions. This is light in a medium that absorbs and scatters
it, with a wall that reflects 20 % in all directions. For heat, there is a
[ready-made form](#heat):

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

If no `flux` contains a slope such as `I_x`, the unknown is carried along and may jump between
cells. Then `value` is what enters through a boundary, where nothing enters without it, and
`order` is 1 (default) or 0. In two and three dimensions, few directions cause stripes that a
finer mesh does not remove; `directions` must be raised together with the divisions of the mesh.
Every value along the coordinate is an unknown at each place, so memory limits their number.
`reaction(BOUNDARY): c` is what enters through a boundary, integrated over the coordinate.
What leaves is part of it, so it balances the sources exactly, unlike an integral of `I`.
`directions` are not available with axial symmetry, except in the ready-made form, and unknowns that are carried along not with
`[moving_mesh]`.

### Unbounded exterior

Around a magnet, an electrode or a hot body, fields often continue in empty space or in one
other material without end. With `exterior` at the outer boundaries, this space needs no mesh
and no boundary far away:

```
[magnetic]

[magnetic.surfaces]
boundaries = lower_magnet, upper_magnet
exterior
```

| Condition | Meaning |
|---|---|
| `exterior` in `[magnetic.BOUNDARY]` | Empty space |
| `exterior = 1` in `[electric.BOUNDARY]` | Relative permittivity for `static`, conductivity for `currents` |
| `exterior = 0.5` in `[heat.BOUNDARY]` | Thermal conductivity, for stationary studies |
| `distant_temperature = 293` | Temperature far away, needed with `[heat]` except in a plane |
| `exterior` in `[sound.BOUNDARY]` | The fluid inside, for studies with a `frequency` |
| `exterior = 1` in `[equation.NAME.BOUNDARY]` | Factor `k` of the flux `-k*grad(NAME)` |

- All outer boundaries of all bodies in this space need the entry, with the same value. The
  bodies may be apart from each other, and a gap between them is part of the space.
- Potentials are zero far away. In a plane, the potential or temperature far away follows from the
  balance of all charges, currents or heat instead, which add up to zero.
- Boundaries where the space ends are symmetry planes and must be perpendicular to an axis. Their
  own condition, or none, holds for the whole plane. For magnetic fields in space, `insulated`
  keeps the field along the plane, and it is perpendicular to a plane without a condition.
- `force(BODY)`, `torque(BODY)` and `field_forces` include the space outside.
- `at(x, y): p` gives a result at any place outside as well, such as the sound pressure in some
  distance. Places closer to the surface than the size of its cells are only possible for
  magnetic fields in space.
- Sound leaves without reflection at every frequency. `p` is the whole pressure, also with an
  `incoming` wave, whose phase is that at the origin.
- Each part of the surface acts on all others, so the memory grows with the square of their number.
  Quadratic elements in space reach the limit with about 2,400 triangles, linear ones with
  about four times as many. For magnetic fields, it is about 1,600, or three times as many.

`examples/magnets.model` calculates the force between two magnets, and
`examples/horn.model` the sound of a horn in the open air.

### Materials with a memory

`[state.NAME]` adds a value that the material remembers at each place, such as damage, hardening
or the state of a magnet. Nothing passes from one place to the next, and the value may jump
between cells. All properties of materials and all other formulas can use it by its name.

| Entry | Meaning |
|---|---|
| `value = max(NAME_old, T)` | The value at the end of each step in time. `NAME_old` is that at its beginning |
| `rate = -NAME/20` | Its change per time, instead of `value` |
| `initial` | Value at the beginning, 0 by default |
| `domains` | Where it exists |
| `values` | `points` for values at the points of integration in each cell, 7 in a triangle and 14 in a tetrahedron (default), or `cell` for one value per cell |
| `typical_size` | Size below which values count as zero |

The law holds at each of these points, so that the values never leave its range. Elsewhere, such
as in plots, they are continued within the range of the cell.

`[state.NAME.DOMAIN]` gives the `value` or `rate` in a domain, instead of one for all domains.
`rate` and `NAME_old` need a
study with an `end`. The law may contain every unknown, also the value itself, and is solved
together with everything that depends on it.

For such laws, `[solid]` defines the strains `exx`, `eyy`, `exy`, ..., or `err`, `ezz`, `erz` and
`ett` around the axis. They are those of small displacements and contain thermal expansion.

A material that loses its strength tears in a single row of cells, whatever their size, unless
its damage follows from a strain that is averaged over some length. `examples/crack.model`
does this with an equation of its own. Where a part tears all at once, there is no solution at
rest, and the study may take very long or fail there.

### Global unknowns

`[global.NAME]` adds a single number that changes in time and follows

    storage * d(NAME)/dt = source

Without a study in time, the source vanishes. Sections below it add the `integral` or
the `average` of a formula over a boundary or a domain to the source. This describes
controllers, electric circuits, or bodies that need no mesh:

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
| `initial` | Value at the start |

The name can be used in all formulas for sources, fluxes and materials, and in `current`
and `circuit` of electrodes, but not for prescribed values such as `temperature`.
`average: NAME` in `[results]` gives its value.

### Compressible flow

`[gas]` needs `heat_capacity_ratio`, `gas_constant` and `initial`, which lists
density, velocity and pressure. Names in formulas: `rho`, `vx`, ..., `p`, `T`,
`speed`, `mach`. `heat_capacity`, at constant pressure per mass, can replace the ratio and may
depend on the temperature `T`: `heat_capacity = 950 + 0.2*T`. Where a formula gives no possible
value, far from the temperatures of the model, the last one is kept.

| Entry | Where | Meaning |
|---|---|---|
| `state = rho, vx, ..., p` | boundary | Gas on the other side, for inflow and outflow |
| `state = rho, vx, ..., p` with these names | boundary | Outlet of a supersonic flow |
| `pressure = p` | boundary | Outlet into a space with this pressure |
| `pressure = p`, `total_temperature = T` | boundary | The same if gas can also enter, which then has this temperature at rest |
| `total_pressure = p`, `total_temperature = T` | boundary | Inlet from a vessel in which the gas is at rest |
| `direction = 1, 0` | with `total_pressure` | Direction in which the gas enters, perpendicular to the boundary by default |
| `turbulence = 3` | openings | How turbulent the entering gas is, see below |
| `slip` | boundary | Wall without friction, the default |
| `wall = T` | boundary | Wall with friction at a temperature |
| `wall = insulated` | boundary | Wall with friction that no heat passes |
| `gravity = 0, -9.81` | `[gas]` | Weight |
| `source` | `[gas]` | Heat generated per volume and time, for example by a flame |

The gas is described by elements that need not be continuous, `method = elements`, or by
control volumes, `method = volumes`. If neither this nor `order` is given, the one that suits
the model better is used: volumes if `initial` or a `state` shows a Mach number above 0.8 or a
pressure ratio at which the gas may become faster than sound, and in three dimensions. The
choice appears below the size of the mesh.

`order = 1` (default for elements) is the more accurate one in smooth flow. Friction, which
a material with `viscosity` and `conductivity` adds, needs it or volumes. `order = 0`
captures shocks without oscillations, but smears everything. At shocks, `order = 1` flattens
the slopes in the cells to keep the solution from overshooting, which takes more time.

`method = volumes` describes the gas by balances of small volumes around the points of the
mesh, with slopes of density, velocity and pressure between them. It captures shocks of any
strength, such as those in front of blunt bodies at Mach 20, and gases that expand almost to
a vacuum. In smooth flows, errors fall as fast as with `order = 1`. They are up to three
times as large on the same mesh, with six times fewer unknowns, but smaller in slow flows
around bodies. Friction, `[species]`,
`[moving_mesh]` and all other physics work in the same way. Volumes have flat sides, so
curved walls need cells that are small enough. Where a strong shock lies along the cells of a
regular mesh from a file, whose diagonals all point the same way, the pressure in front of a blunt
body can be 3 % too high, even with small cells. Streams that part so fast that nothing at all
remains between them have no solution.

With a section `[mesh.gas]`, the gas has a mesh of its own, so that it can have small cells at
shocks and walls while solids, fields and liquids have the cells of `[mesh]`:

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
`[mesh.curves]` and `[mesh.layers]`, except for `coefficient_degree`. Neither mesh takes over
anything from the other. Without a size, that of the gas follows from what the gas needs. Both
meshes may lie at the same place, for example with
`[electric]` in the gas, and need not fit together at walls. What they exchange leaves one
and reaches the other: heat, forces, currents. Other physics know the mean state of the gas in
each of their cells. Results and images use the cells of the gas for its quantities, and
`[output]` writes a second file whose name ends with `_gas`. `[refinement]` changes both
meshes unless its entry `meshes` selects one. The other one then keeps its cells, as does a
mesh without any of the selected `physics`, and its errors are not part of the estimated ones.
With `[moving_mesh]`, both meshes follow the solids at their edges, each with its own cells.
A mesh of its own does not work together with `[periodic]`, `surfaces` and meshes from files. If `viscosity` or `conductivity` of the gas depend on
other physics, both need the same mesh.

Where a shock separates the flow from a wall, the cells of `[mesh.layers]` should reach beyond the
flow that has left the wall, about three times the thickness of the layer ahead of it. At the outlet
of a supersonic flow, gas must not flow back: a stationary solution whose separated part reaches the
outlet is not the one that is sought. A warning tells where this happens.

At a boundary with a `pressure`, gas that leaves faster than sound does not notice the pressure
outside, unless it is high enough to push a shock into the domain. If gas enters there, the
pressure is its total pressure. Its temperature and composition are those inside, which nothing
determines if this goes on. A warning tells where, and `total_pressure` or `state` describe such
gas. Gas with a `total_pressure` enters at most with the speed of sound, as fast as the pressure
inside allows, and does not leave.

Without an opening, a stationary state keeps the mass of `initial`.

The switch `turbulent` in `[gas]` computes the mean flow at high Reynolds numbers with the
model of Spalart and Allmaras. It needs `method = volumes`, which is then chosen automatically,
and a material with `viscosity` and `conductivity`. The name `nu_t` stands for the kinematic
viscosity that the turbulence adds. It also spreads heat and the substances of `[species]`.
`turbulence` compares it, before it is damped near walls, to the viscosity of the gas that
enters: `3` (default) for calm air. Unlike in `[flow]`, the mesh must resolve the viscous layer
at walls: `average(wall): y_plus`, the height of the cells there in units of this layer, should
be about 1 or less, and a warning tells if it is above 5. If neither a `size` nor
`[mesh.layers]` is given, suitable layers are added automatically. Let a plate in a supersonic
flow begin at the inlet: long thin cells ahead of its edge make the flow restless and hard to
solve.

On walls with friction, `friction_x` and so on are the force per area by friction, and
`wall_heat` is the heat per area that enters the wall. Next to a domain with `[heat]`,
`wall_heat` is less accurate than the balance of the solid, such as `reaction(outside): T`. The
cells there must be thin, see `[mesh.layers]`. About 15 cells across the slow layer at a wall, for
example with `growth = 1.1`, make friction accurate to a few percent; with 9 cells, it was too
high by a tenth at a plate. If the model also has a `[flow]`, `friction_x` is that of the
liquid.

A stationary flow is found more easily if `initial` resembles it: `z/length` may be used, for example, to
describe how the pressure falls.

The gas can fill some of the domains, given by `domains`, and touch others. It pushes
at those with a `[solid]`. With friction, it exchanges heat with those with `[heat]` and
sticks to them. The temperature of the gas is then called `T_gas`. No conditions are
needed for this, and there can be none in `[gas]`. A section for the boundary selects another
contact:

```
[coupling.liner]
contact = insulated
```

| `contact` | What the gas exchanges at the interface |
|---|---|
| none | Pressure, friction and heat |
| `insulated` | Pressure and friction |
| `slip` | Pressure |

The movement of the solid only changes the flow if the domains of the gas
are part of `[moving_mesh]`, all of them or none.

There, walls move with the mesh: `slip` walls push the gas like a piston. At a `wall` with
friction, the gas has the velocity of the solid. Without a solid, only the movement
perpendicular to the wall is known, and `velocity = 1, 0` in the same section gives
the whole velocity, also for a wall that slides without any movement of the mesh. Boundaries
with a `state` are free of friction, so place them where the flow hardly changes.
Other `domains` of the same model can contain a liquid with `[flow]`, also with `[phases]`,
or a porous material. The names `p`, `vx` and `speed` stand for those of the gas or of the
liquid, depending on the place. A liquid that touches the gas has a surface that keeps its
place: friction pulls at the liquid along it, and heat passes if the gas has a
`conductivity`. Gas enters and leaves the pores of `[porous]` with its heat.

The gas carries the substances of `[species]` in the same domains. They move with the
mass: `a/rho` stays in the range of the values that start or enter where the mesh resolves the
layers between them. In jets that are only a few cells wide, it can exceed this range by a tenth
or more, which `max: a/rho` shows. `concentration` at
a boundary with a `state` is that of the gas that enters there, and at a wall it is kept
by diffusion. A `diffusivity` is optional and needs `order = 1` or `method = volumes`; the flux follows from
the fraction `a/rho`. `fraction` gives `a/rho` of the gas that enters instead, which is the
only way at a `total_pressure`, and also applies to gas that enters at a `pressure`.

The properties of the gas depend on its composition if the substances have a `gas_constant`:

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

Concentrations are then masses per volume, and `[gas]` describes the rest of `rho`. This needs
`method = volumes`, which is chosen automatically. `viscosity` and other properties of the material
can depend on `helium/rho`. Substances that spread carry their heat along. Gas that enters at
a `pressure` has the composition inside, unless a `total_temperature` and a `fraction` are given.
Where gases of different temperature and composition
meet, the pressure is disturbed by about a percent, less on finer meshes. If a reaction turns
substances into each other, their energy counted from `T = 0` stays the same, to which `source`
in `[gas]` adds the heat of the reaction.

Together with a `source` in `[gas]`, this describes flames and explosions, see
`examples/detonation.model`.

### Fast flow next to slow changes

Gas that sheds vortices or pulsates changes within milliseconds, while a solid next to it takes
minutes to warm up. The time steps have to follow the vortices, so the whole time would need
millions of them. With `time_scale` in `[gas]` or `[flow]`, everything in the domains of the flow
changes more slowly by this factor: `time_scale = 100` leaves one of a hundred vortices, and each
takes a hundred times as long. The solid receives the same mean heat, with a hundredth of the steps.
See `examples/thermocouple.model`.

```
[flow]
time_scale = min(1000, 1 + t/0.5e-3)
```

The factor can depend on `t`. It is best to begin with 1, because the start of the flow also
takes longer by the factor, during which the solid receives too much or too little.

- The error grows in proportion to the factor. The changes of the solid have to remain slow
  compared to the vortices as they appear in the results, and it has to store far more heat than
  the flow times the factor. Compare the results for a factor and half of it.
- Vortices also need their own time to develop, so keep the factor small until they have.
- Mean values are right, such as temperatures of the solid. The solid also sees slower
  fluctuations, so its own fluctuations are too large by the factor.
- Periods of the flow are longer by the factor in all results, and its frequencies are lower.
- Conditions of the flow that depend on `t` are taken as they are. An inlet that pulsates by
  itself needs a frequency that is divided by the factor.
- The factor also applies to heat, substances and turbulence in the domains of the flow. A region
  of the flow whose mesh moves cannot have one, and it has no effect on stationary states.

If a flow settles, no factor is needed: the steps grow by themselves as soon as only the
solid still changes.

## Study

Without `[study]`, or without `end`, the stationary state is computed.

| Entry | Meaning |
|---|---|
| `end` | Time up to which the model is solved |
| `step` | Constant time step, divided only where the solver finds no solution |
| `stop = voltage < 3` | Ends earlier, once a result falls below a limit, or exceeds it with `>`. The last step is shortened to end there, except with a constant `step` |
| `start` | `initial` values (default), or `stationary` for the state in which nothing changes yet at the time 0 |
| `tolerance` | Error per step relative to the largest change of each unknown from its mean value at the start, 1e-3 |
| `first_step`, `largest_step` | Limits of the time step, `end`/10000 and `end`/10 |
| `iterations` | Largest number of Newton iterations, 25 |
| `linear_solver` | `automatic`, `direct` or `iterative`, which needs less memory for large volumes |
| `modes` | Number of natural frequencies to compute instead |
| `near_frequency` | Finds those closest to this frequency instead of the lowest |
| `buckling` | Number of factors for the loads at which a structure buckles |
| `period` | Everything repeats in cycles of this length, see below |
| `steps_per_period` | With `period`: number of time steps in each cycle, 40 |
| `frequency` | Everything oscillates with this frequency |
| `operating_point` | With `frequency`: everything oscillates around the stationary state, see below |

Errors of the steps add up, so accurate results in time need a small tolerance.
Steps end at the peaks of everything that depends on nothing but `t`, such as a source that is
switched on for a moment, so that none is missed. A constant `step` is taken as given.

Natural frequencies are those around the stationary state, which matters for
large deformations: compression lowers them, and a negative frequency means that
the state is unstable, for example because a column buckles.

With `buckling = 3`, `[solid]`, `[plate]`, `[beam]` or `[shell]` is solved for the loads as given,
and then for the three lowest factors by which all of them together, also temperatures and
prescribed displacements, can grow until the structure buckles. A factor below 1 means that it
buckles before the full load. Compression inside a plate comes from `[solid]` with
`out_of_plane = stress` or from a negative `tension`. Deformation before that must be small, and
loads keep their direction. Real parts are not perfectly straight, and thin curved shells may
fail at a fraction of the computed load. `load_factor_1`, ... can be used like results in
`[graph.NAME]`, as `goal` in `[refinement]` and in `[optimization]`.

With a `frequency`, the equations must be linear. All loads and prescribed values
are amplitudes, complex ones if needed: `force = 10 + 5*i`, where the oscillation
is the real part of the amplitude times `exp(i*2*pi*frequency*t)`. Materials can
have losses, such as `youngs_modulus = 2e9*(1 + 0.02*i)`, which stresses and other derived
quantities contain. `i` may be used in products, quotients, sums, whole and half powers, `sqrt`,
`exp`, `sin` and `cos`, and any power of a number, such as `(2*i)^0.3`. `abs` is the size of a
complex number. Results have an amplitude and a phase; those that oscillate twice as fast, like a power,
have a mean value. Files contain the real and the imaginary part.

**Cycles:** alternating currents, pulses and loads that come and go repeat thousands of times
while a part slowly warms up, wears or ages. With `period`, only few of these cycles are computed:

```
[study]
period = 0.02
end = 3600
```

What a cycle changes is the rate of the slow changes, which steps over many cycles follow. Unlike
with a `frequency`, the equations may be nonlinear in any way, such as steel that saturates, and all
couplings act within each cycle. See `examples/saturated_rod.model`, where 102 cycles stand
for 90000.

Without `end`, the solution is the cycle that ends as it begins, however long it would take to get
there. It exists only if something limits the slow changes: a heated body needs cooling.

- Everything that depends on `t` has to repeat with the period, or change little from one cycle to
  the next. A load that is switched on later for a moment may be missed. `largest_step` limits
  the time that is skipped, `end`/10 by default, and `tolerance` the error of each slow step.
- Times are those of the model. Tables and graphs contain all steps of the cycles that were
  computed, and `mean(0.02): power` in `[results]` is the mean over the last one.
- The number of cycles is rounded up. Below about a hundred, nothing is gained.
- Materials with a memory may change in each cycle, also by `NAME_old`. Vibrations with weak
  damping take more cycles.
- `step`, `first_step` and `stop`, `[refinement]`, `plasticity`, particles and light rays are not supported.

**Operating point:** with the switch `operating_point`, the stationary state is computed first, and
then small oscillations around it. The function `oscillating` marks what oscillates, everything else
belongs to the stationary state:

```
[electrode.negative]
potential = 0.1 + oscillating(0.005)

[study]
frequency = 50
operating_point
```

The equations may be nonlinear. Examples are the impedance of batteries and electrodes, sound in a gas
that flows or in hot air, and vibrations of parts under tension, with large deformations, contacts or
bolts. Results are proportional to the amplitudes, however large these are. `t` is not available. Mean
values are those of the operating point. Only what vanishes there and is a product of oscillating
quantities, such as the intensity of sound, has the mean value of the product. `[sweep]`, tables and
goals use the amplitude. In files, the real and the imaginary part contain the operating point, which
also has a file of its own with the ending `_operating_point.vtu`. Touching surfaces do not slip.
`[flow]` and `[gas]` need `method = elements`. Particles in electrodes, plasticity and creep need a
study in time. In other studies, `oscillating` is zero, and in a study with a `frequency` alone, it
changes nothing.

Natural frequencies are found for `[solid]`, also with piezoelectric materials,
`[sound]` or `[waves]`, but not for
several of them together.

`[sweep]` solves the model for several values of a parameter: `load = 0, 5, 10`. The
values can use parameters as given in `[parameters]`: `load = load/2, load, 2*load`.
Each stationary solution starts from the previous one, so a sweep also helps if a
strongly nonlinear model does not converge at once.

### Best values of parameters

`[optimization]` solves the model again and again to find the best values of
parameters. Each solution brings it closer, usually with 10 to 100 of them for a few
parameters:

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
| `tolerance` | Accuracy of the parameters relative to their range, 1e-3 |
| `first_step` | First change of the parameters relative to their range, 0.1 |
| `solutions` | Largest number of solutions, 200 |

`[optimization.variables]` lists the lowest and the highest value of each parameter.
The search starts at the value in `[parameters]`. `[optimization.limits]` lists the
largest value of results, or the lowest and the largest one.

Instead of `minimize`, `[optimization.targets]` lists measured values of results, such as
`T1 = 320, 0.5`, and the parameters are found that match them best. The second number
is the uncertainty of the measurement. The parameters then get an uncertainty as well,
if there are enough targets. Without uncertainties, differences relative to the targets
count.

To match a curve that was measured over time, let a global unknown sum up the squares of
the differences and minimize it, with the curve as a table:

```
[table.measured]
file = cooling.csv

[global.difference]

[global.difference.surface]
average = (T - measured(t))^2

[results]
misfit = average: difference
```

Natural frequencies can be used by the names `frequency_1`, `frequency_2`, .... The mean
value counts of what oscillates, or its amplitude if the mean value is zero.

Only the surroundings of the start are searched, so another start may lead to a better
result. Where the model cannot be solved, the search turns back.

## Results

Entries of `[results]` are printed at the end.

| Entry | Meaning |
|---|---|
| `max: T`, `min(steel): T` | Extreme values, everywhere, in domains or on boundaries |
| `integral(left): qx*nx` | Integral over boundaries or domains |
| `average(steel): T` | Mean value |
| `at(0.1, 0.2): T` | Value at a point |
| `reaction(left): T` | What a prescribed value supplies: heat, force, current |
| `reaction(anode): current` | Current through contacts of a `[semiconductor]` |
| `arriving(screen): beam` | Number of [particles](#particles) that arrive per second, or power of [light](#light-rays) |
| `force(magnet): x` | Force of magnetic and static electric fields on domains |
| `port(output): decibel` | The wave that leaves through a port, see [waves](#electromagnetic-waves) |
| `far_field(max): decibel` | Radiation far from an antenna, see [waves](#electromagnetic-waves) |
| `torque(rotor): z` | Torque of these fields around an axis through the origin |
| `mean(0.02): power` | Mean over the last 0.02 s of a formula of the results above it, in a study in time |

An entry without an operation is a formula of parameters and of the results above it:

```
drag = reaction(cylinder): vx
drag_coefficient = -2*drag/(density*speed^2*diameter)
```

For oscillations, it uses the mean value of a result, or the amplitude if the mean value is
zero. The time is `t`. A formula can also be the `goal` in `[refinement]`.

At boundaries between domains, derivatives are taken from the first domain in which something
contributes to the formula, such as the fluid for `friction_x` or `y_plus`. A
domain after the boundary selects a side: `integral(a/b, b): qx*nx`. Domains without the
fields of a formula do not count, for example the wall of a pipe in `average(inlet): vz`.
`force` and `torque` need cells without currents and charges, usually air, around the
domains. If the field oscillates with the `frequency` in `[magnetic]`, they are the
mean over time. `reaction` is much more accurate than an integral of fluxes or stresses. With
axial symmetry, integrals and reactions are those of the full circumference.

`[fields]` defines names for formulas that are also written to result files.

`[plot.NAME]` draws the solution, or each mode, as an image `NAME.png`:

| Entry | Meaning |
|---|---|
| `color = T` | Formula that is shown, as a graph in one dimension |
| `title`, `file` | Instead of the formula and `NAME.png` |
| `domains` | Shows only these |
| `boundaries` | Shows only these, in three dimensions; formulas can use `nx` and quantities of films and shells |
| `range = 0, 100` | Limits of the colors. `auto` stands for the limit of the values, as in `0, auto` |
| `colors = viridis` | `automatic`, `blue`, `blue-red`, `viridis`, `inferno`, `gray` or `rainbow`. By default, blue, or from blue to red if there are values of both signs |
| `bands = 10` | This number of colors instead of smooth changes |
| `reversed` | Exchanges the colors of small and large values |
| `logarithmic` | Equal distances in the colors stand for equal ratios of the values |
| `contours` | Lines along which the value is the same: between the bands, or at round values |
| `grid` | Lines at round coordinates |
| `extremes` | Marks the places of the smallest and the largest value |
| `arrows = vx, vy` | Arrows for a vector, in three dimensions on the visible surface |
| `streamlines = vx, vy` | Lines that follow a vector, at about equal distances |
| `tracks = beam` | The ways of [particles](#particles) or [light](#light-rays) of this name |
| `density = 2` | Twice as many arrows and streamlines along each axis |
| `wireframe` | Only the edges of the shape, so that lines inside of bodies are visible |
| `deformation = 50` | Exaggerates the displacement by a factor, or by `auto`: a round factor that makes it visible, 1 if it is large. The title shows the factor. Domains without a displacement follow the solids next to them, only in the picture |
| `mesh` | Shows the cells |
| `revolve = 270` | Shows an axisymmetric model as a body in space with the coordinates `x`, `y` and `z`, revolved by an angle in degrees up to 360 |
| `view = -35, 25` | Angles in degrees around the axis `z` and above the horizon, in three dimensions or with `revolve` |
| `cut = x, 0.1` | Removes what is in front of the plane `x = 0.1`, or what is behind it with `x, 0.1, flipped`, in three dimensions or with `revolve` |
| `whole = core` | Domains of which `cut` and `revolve` remove nothing |
| `hide = air` | Does not show these domains, so that what they surround is visible |
| `size = 1200, 800` | In pixels |

`[graph.NAME]` draws up to eight curves as an image `NAME.png`:

| Entry | Meaning |
|---|---|
| `results = a, b` | Names in `[results]`, over time or over the values of a `[sweep]`. For studies of `modes`, also `frequency_1`, ..., and of `buckling`, `load_factor_1`, ... |
| `values = T, sqrt(T)` | Instead of `results`: formulas along a line |
| `line = 0, 0, 1, 0` | With `values`: the coordinates of its start and its end |
| `far_field = z, x` | Instead of `results`: radiation over the angle from the axis `z` to `x`, see [`[far_field]`](#electromagnetic-waves) |
| `logarithmic` | Equal distances stand for equal ratios of the values |
| `range = 0, 100` | Limits of the values, or `auto` |
| `title`, `file`, `size` | As for plots |

For oscillations, `results` are amplitudes, so a sweep of the `frequency` shows the response
of a structure.

`[output]` writes files to the working directory:

| Entry | Meaning |
|---|---|
| `file` | Fields in VTK format (`.vtu`) |
| `interval` | Time between files, which a `.pvd` file lists |
| `table` | Results at every time step, or for each value of a `[sweep]`, as comma-separated values |
