# Reference parts

Parts with details of real ones for tests of the import, the mesh and the physics, built with
FreeCAD:

```
PARTS=scripts/parts OUT=/tmp/parts freecadcmd scripts/parts/vessel.py </dev/null
```

This writes `vessel.step` and `vessel.json` with the volume, area and size of each body.

| Part | Details | For |
|---|---|---|
| `bracket` | Ribs, blends, bush, bolts, faces that touch at zero angle | Solids, contact |
| `heatsink` | 21 fins, paste of 0.05 mm, 36 solder balls, copper of 0.035 mm, board | Heat |
| `manifold` | Pipes that merge, with blends and spline surfaces | Flow, heat |
| `motor` | One pole with buried magnets, slots, air gap of 0.6 mm | Magnetic fields |
| `muffler` | Oval chambers, thin pipes, 40 holes, baffle | Sound |
| `filter` | Waveguide with irises and tuning screws | Waves |
| `vessel` | Dished heads, radial and tilted nozzle, flanges | Solids |
| `mixer` | Channel of 0.2 mm with grooves, bend and posts | Flow, substances |
| `airplane` | Air around one half, sharp rear edges, body with poles at both ends | Flow at high speed |

`examples/parts` contains the parts with a model for each, except for the large
manifold and airplane.
