# Reference parts

CAD parts with realistic details for tests of import, meshing and physics. They are generated
with FreeCAD:

```
PARTS=scripts/parts OUT=/tmp/parts freecadcmd scripts/parts/vessel.py </dev/null
```

This writes `vessel.step` and `vessel.json` with the volume, area and size of each body.

| Part | Details | Used for |
|---|---|---|
| `bracket` | Ribs, blends, bush, bolts, tangential faces | Solids, contact |
| `heatsink` | 21 fins, paste of 0.05 mm, 36 solder balls, copper of 0.035 mm, board | Heat |
| `manifold` | Merging pipes with blends and spline surfaces | Flow, heat |
| `motor` | One pole with buried magnets, slots, air gap of 0.6 mm | Magnetic fields |
| `muffler` | Oval chambers, thin pipes, 40 holes, baffle | Sound |
| `filter` | Waveguide with irises and tuning screws | Waves |
| `vessel` | Dished heads, radial and tilted nozzle, flanges | Solids |
| `mixer` | Channel of 0.2 mm with grooves, bend and posts | Flow, species transport |
| `airplane` | Air around one half, sharp trailing edges, fuselage with degenerate points at both ends | High-speed flow |

`examples/parts` contains the parts and a model for each, except for `manifold` and
`airplane` because of their size.
