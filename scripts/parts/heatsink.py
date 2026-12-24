import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Heat sink with 21 fins and root blends, 50 um paste, chip, solder balls, 35 um copper, board
base=box(-30,-30,0,30,30,5)
fins=[box(x-.5,-30,4,x+.5,30,30) for x in[-29.5+2.95*i for i in range(21)]]
s=fuse(base,*fins)
s=fillet(s,.4,lambda e:isinstance(e.Curve,Part.Line) and abs(e.BoundBox.ZMin-5)<1e-6 and abs(e.BoundBox.ZMax-5)<1e-6 and abs(e.BoundBox.XMin)<29.2 and e.Length>50)
s=cut(s,*[cyl(1.6,40,(x,y,-1)) for x in(-26,26) for y in(-26,26)],*[cyl(3.5,40,(x,y,5)) for x in(-26,26) for y in(-26,26)])
z=0; parts=[("sink",solid(s))]
parts.append(("paste",box(-7,-7,-.05,7,7,0)))
chip=box(-7,-7,-.65,7,7,-.05); parts.append(("chip",chip))
bottom=-.65; h=.4; cu=.035
balls=[]
for i in range(6):
  for j in range(6):
    x,y=-5+2*i,-5+2*j
    b=Part.makeSphere(.32,V(x,y,bottom-h/2)).common(box(x-1,y-1,bottom-h,x+1,y+1,bottom))
    balls.append((f"ball_{i*6+j+1}",solid(b)))
parts+=balls
zc=bottom-h
trace=fuse(*[box(-6+4*i,-28,zc-cu,-4+4*i,28,zc) for i in range(3)],*[box(-6+4*i+2,-6,zc-cu,-4+4*i+2,6,zc) for i in range(3)][:3],box(-6,-1,zc-cu,8,1,zc))
parts.append(("copper",solid(trace)))
board=cut(box(-40,-40,zc-cu-1.6,40,40,zc-cu),*[cyl(1.6,9,(x,y,-7)) for x in(-26,26) for y in(-26,26)])
parts.append(("board",solid(board)))
save("heatsink",parts)
