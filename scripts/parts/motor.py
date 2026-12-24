import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# One pole (45 deg) of a machine with buried magnets, 6 slots, 0.6 mm air gap, 40 mm long
L=40; A=45
def sector(r0,r1,a0=0,a1=A):
    f=lambda r,a:V(r*math.cos(math.radians(a)),r*math.sin(math.radians(a)),0)
    m=(a0+a1)/2
    e=[Part.LineSegment(f(r0,a0),f(r1,a0)).toShape(),Part.Arc(f(r1,a0),f(r1,m),f(r1,a1)).toShape(),Part.LineSegment(f(r1,a1),f(r0,a1)).toShape(),Part.Arc(f(r0,a1),f(r0,m),f(r0,a0)).toShape()]
    return Part.Face(Part.Wire(e)).extrude(V(0,0,L))
rot=lambda s,a:s.rotated(V(0,0,0),V(0,0,1),a)
stator=sector(80.6,130)
slots=[];coils=[]
for i in range(6):
    a=(i+.5)*A/6
    opening=box(80,-.95,0,84,.95,L)
    pts=[(82,-1.9,0),(83,-3.1,0),(105,-4.6,0),(105,4.6,0),(83,3.1,0),(82,1.9,0)]
    body=prism(pts,(0,0,L))
    body=fillet(body,2.5,lambda e:abs(e.BoundBox.XMin-105)<1e-6 and abs(e.BoundBox.XMax-105)<1e-6 and e.Length>L-1)
    slots.append(rot(fuse(opening,body),a))
    # winding with 0.35 mm insulation, which stays air
    w=body.makeOffsetShape(-.35,1e-4) if False else prism([(84.2,-2.7,0),(104.6,-4.1,0),(104.6,4.1,0),(84.2,2.7,0)],(0,0,L))
    w=fillet(w,2.0,lambda e:abs(e.BoundBox.XMin-104.6)<1e-6 and abs(e.BoundBox.XMax-104.6)<1e-6 and e.Length>L-1)
    coils.append((f"coil_{i+1}",solid(rot(w,a))))
stator=solid(cut(stator,*slots))
rotor=sector(25,80)
mags=[];cuts=[]
# V-shaped magnets; air barriers at both ends leave bridges of 1 mm and about 1.5 mm
for sgn in(-1,1):
    m=box(-10.5,-3,0,10.5,3,L)
    inner=box(-11.8,-2,0,-10,2,L) if sgn>0 else box(10,-2,0,11.8,2,L)
    place=lambda s:s.rotated(V(0,0,0),V(0,0,1),90-sgn*22).translated(V(64,sgn*12.5,0)).rotated(V(0,0,0),V(0,0,1),A/2)
    ex=64+10.5*math.sin(math.radians(22)); ey=sgn*(12.5+10.5*math.cos(math.radians(22)))
    al=math.degrees(math.atan2(ey,ex)); r0=math.hypot(ex,ey)
    barrier=box(r0,-2.5,0,79,2.5,L).rotated(V(0,0,0),V(0,0,1),al+A/2)
    end=cyl(3,L,(10.5*sgn,0,0))
    pocket=fuse(place(fuse(m,inner,end)),barrier)
    mags.append((f"magnet_{(sgn+3)//2}",solid(place(m)))); cuts.append(pocket)
rotor=solid(cut(rotor,*cuts))
air=sector(25,130)
air=cut(air,stator,rotor,*[m for _,m in mags],*[c for _,c in coils])
parts=[("stator",stator),("rotor",rotor)]+mags+coils
for i,q in enumerate(sorted(air.Solids,key=lambda q:-q.Volume)): parts.append((f"air_{i+1}",q))
save("motor",parts)
