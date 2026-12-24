import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Intake manifold: plenum with four swept runners, blends, flange with bolt holes; body and fluid
def runner(x,r):
    c=Part.BSplineCurve(); c.interpolate([V(x,0,0),V(x*1.02,28,14),V(x*1.12,62,18),V(x*1.2,95,-6),V(x*1.2,112,-32)],InitialTangent=V(0,1,.25),FinalTangent=V(0,.25,-1))
    w=Part.Wire(c.toShape()); t=c.tangent(0)[0]
    p=Part.Wire(Part.Circle(V(x,0,0),t,r).toShape())
    return solid(w.makePipeShell([p],True,True))
xs=[-60,-20,20,60]
def union(r,R,ext):
    s=cyl(R,190+2*ext,(-95-ext,0,0),(1,0,0))
    return solid(fuse(s,*[runner(x,r) for x in xs]))
def junction(e):
    b=e.BoundBox; return not e.Closed and False
outer=union(13,29,0)
inner=union(10,25,-4)
def blend(s,r,R):
    # closed curves where runners leave the plenum
    e=[x for x in s.Edges if x.BoundBox.YMin>5 and x.BoundBox.YMax<R+1 and x.BoundBox.ZMax<R+1 and abs(x.BoundBox.XMin)<90 and x.Length>15 and isinstance(x.Curve,(Part.BSplineCurve))]
    print("blend edges",len(e)); return solid(s.makeFillet(r,e))
for n,(r,R) in {"outer":(4,29),"inner":(2.5,25)}.items():
    try: globals()[n]=blend(globals()[n],r,R)
    except Exception as x: print(n,"blend failed",x)
zf=-32
flange=box(-90,97,zf-8,90,127,zf+2)
flange=fillet(flange,8,lambda e:abs(e.tangentAt(e.FirstParameter).z)>.99)
inlet=cyl(20,40,(-130,0,0),(1,0,0)); neck=cyl(16,42,(-130,0,0),(1,0,0))
ends=[cyl(10,14,(x*1.2,112,zf-8-0),(0,0,1)) for x in xs]
low=box(-200,60,zf-60,200,200,zf-8)
fluid=solid(cut(fuse(inner,neck,*ends),low))
body=fuse(outer,flange,inlet)
body=cut(body,fluid,low,*[cyl(3.3,30,(x,y,zf-15)) for x in(-48,0,48) for y in(102,122)])
body=max(body.Solids,key=lambda q:q.Volume)
save("manifold",[("body",body),("fluid",fluid)])
