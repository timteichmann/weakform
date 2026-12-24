import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Cast bracket: base, wall, bearing boss, two ribs, blends, counterbored holes, bolts, bearing bush
s=fuse(box(-60,-40,0,60,40,12),box(-45,-40,0,45,-26,95),cyl(26,46,(0,-46,78),(0,1,0)),
  prism([(-34,-30,6),(-34,30,6),(-34,30,16),(-34,-26,80),(-34,-30,80)],(8,0,0)),
  prism([(26,-30,6),(26,30,6),(26,30,16),(26,-26,80),(26,-30,80)],(8,0,0)))
def vertical(e): return isinstance(e.Curve,Part.Line) and abs(e.tangentAt(e.FirstParameter).z)>.999 and e.BoundBox.ZMax<12.01 and abs(e.BoundBox.XMin)>59
s=fillet(s,10,vertical)
holes=[(x,y) for x in(-48,48) for y in(-14,24)]
def inner(e):
    b=e.BoundBox
    return isinstance(e.Curve,Part.Line) and abs(b.ZMin-12)<1e-6 and abs(b.ZMax-12)<1e-6 and b.YMax<30.01 and b.XMin>-45.01 and b.XMax<45.01
s=fillet(s,3,inner)
def ribwall(e):
    b=e.BoundBox
    return abs(b.YMin+26)<1e-6 and abs(b.YMax+26)<1e-6 and b.ZMax<72 and b.ZMin>12 and abs(abs(b.XMin)-26)<9 and isinstance(e.Curve,Part.Line)
try: s=fillet(s,2,ribwall)
except Exception as x: print("rib blend failed",x)
s=cut(s,cyl(16,60,(0,-50,78),(0,1,0)),*[cyl(4.5,40,(x,y,-5)) for x,y in holes],*[cyl(9,20,(x,y,8)) for x,y in holes],
  cyl(3,30,(0,-20,78),(0,0,1)))
parts=[("bracket",solid(s))]
bush=cut(cyl(16,48,(0,-47,78),(0,1,0)),cyl(12,60,(0,-50,78),(0,1,0)))
parts.append(("bush",solid(bush)))
for i,(x,y) in enumerate(holes):
    hexa=Part.Face(Part.makePolygon([V(x+7.5*math.cos(a*math.pi/3),y+7.5*math.sin(a*math.pi/3),8) for a in range(7)])).extrude(V(0,0,5.5))
    hexa=hexa.common(Part.makeCone(9.5,6.4,5.5,V(x,y,8)))
    parts.append((f"bolt_{i+1}",solid(fuse(hexa,cyl(4,28,(x,y,-20))))))
save("bracket",parts)
