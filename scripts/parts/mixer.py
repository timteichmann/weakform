import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Micro mixer: two inlets join, then a serpentine with staggered grooves and round posts, 0.2 x 0.1 mm channel (model in mm)
w,h=.2,.1
s=[box(-.6,-w/2,0,0,w/2,h).rotated(V(0,0,0),V(0,0,1),a) for a in(-40,40)]
s.append(cyl(w/2,h,(0,0,0)))
s.append(box(0,-w/2,0,1.2,w/2,h))
s.append(cut(cyl(.3+w/2,h,(1.2,.3,0)),cyl(.3-w/2,h,(1.2,.3,0)),box(0,-1,-1,1.2,2,1)))
s.append(box(0.0,.6-w/2,0,1.2,.6+w/2,h))
gro=[]
for i in range(6):
    g=box(-.2,-.02,-.04,.2,.02,.02).rotated(V(0,0,0),V(0,0,1),45 if i%2 else -45).translated(V(.25+.15*i,0,0)).common(box(0,-w/2,-1,1.2,w/2,1)); gro.append(g)
f=fuse(*s,*gro)
f=cut(f,*[cyl(.03,1,(.2+.18*i,.6+(.04 if i%2 else -.04),-.5)) for i in range(5)])
save("mixer",[("fluid",solid(f))])
