"""Shapes and output for the reference parts, see README.md."""
import FreeCAD, Part, Import, json, math, os
from FreeCAD import Vector as V
OUT = os.environ.get("OUT", ".")
def box(x0,y0,z0,x1,y1,z1): return Part.makeBox(x1-x0,y1-y0,z1-z0,V(x0,y0,z0))
def cyl(r,h,p=(0,0,0),d=(0,0,1)): return Part.makeCylinder(r,h,V(*p),V(*d))
def prism(points,direction):
    p=[V(*q) for q in points]; return Part.Face(Part.makePolygon(p+[p[0]])).extrude(V(*direction))
def cut(a,*b):
    return a.cut(list(b))
def fuse(a,*b): return a.fuse(list(b)).removeSplitter()
def solid(s):
    assert len(s.Solids)==1,(len(s.Solids),"solids"); return s.Solids[0]
def fillet(s,r,pick):
    e=[x for x in s.Edges if pick(x)]; assert e,"no edges"; return solid(s.makeFillet(r,e))
def save(name,parts):
    doc=FreeCAD.newDocument(name); objs=[]; info={}
    for label,s in parts:
        assert s.isValid(),label
        o=doc.addObject("Part::Feature",label); o.Label=label; o.Shape=s; objs.append(o)
        b=s.BoundBox
        info[label]=dict(volume=s.Volume*1e-9,area=s.Area*1e-6,faces=len(s.Faces),shortest=min(e.Length for e in s.Edges),
          smallest=min(f.Area for f in s.Faces),box=[b.XMin,b.YMin,b.ZMin,b.XMax,b.YMax,b.ZMax])
    Import.export(objs,f"{OUT}/{name}.step")
    json.dump(info,open(f"{OUT}/{name}.json","w"),indent=1)
    for k,v in info.items(): print(name,k,"V=%.6g A=%.6g faces=%d shortest=%.3g smallest=%.3g"%(v["volume"],v["area"],v["faces"],v["shortest"],v["smallest"]))
