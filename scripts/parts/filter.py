import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# WR-90 waveguide band-pass filter: inductive irises with rounded edges and three tuning screws
a,b=22.86,10.16; t=2
cav=[15.0,16.6,15.0]; w=[10.5,6.8,6.8,10.5]
L=30; x=L; parts=[box(0,-a/2,0,L,a/2,b)]
for i in range(4):
    iris=fillet(box(x-1,-w[i]/2,0,x+t+1,w[i]/2,b),.001,lambda e:False) if False else box(x-.0,-w[i]/2,0,x+t,w[i]/2,b)
    parts.append(iris); x+=t
    if i<3: parts.append(box(x,-a/2,0,x+cav[i],a/2,b)); mid=x+cav[i]/2; parts.append(("screw",mid)); x+=cav[i]
parts.append(box(x,-a/2,0,x+L,a/2,b)); end=x+L
solids=[p for p in parts if not isinstance(p,tuple)]; mids=[p[1] for p in parts if isinstance(p,tuple)]
s=fuse(*solids)
s=fillet(s,1.0,lambda e:isinstance(e.Curve,Part.Line) and e.Length>b-1e-3 and abs(abs(e.BoundBox.YMin)-a/2)<1e-6 and 1<e.BoundBox.XMin<end-1)
scr=[]
for m,d in zip(mids,(1.5,1.2,1.5)):
    c=cyl(1.5,d+1,(m,0,b-d),(0,0,1)); scr.append(c)
s=cut(s,*scr)
print("end",end)
save("filter",[("inside",solid(s))])
