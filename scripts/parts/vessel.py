import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Pressure vessel: shell 8 mm, dished heads (ellipsoid by revolved spline-free arcs), radial and tilted nozzles with flanges, blends
R,t,H=200,8,500
def body(r,h,c):   # torispherical outline turned around z
    k=0.17*r+ (0 if c==0 else 0); 
    R2=1.0*r*1.0*2*0.8
    # knuckle and crown arcs, tangential
    cx=r-k; d=R2-k; zc=-math.sqrt(d*d-cx*cx); ang=math.atan2(-zc,cx)
    P=lambda x,z:V(x,0,z)
    top=h/2; tip=top+zc+R2
    kn=P(cx+k*math.cos(ang),top+k*math.sin(ang)); mid1=P(cx+k*math.cos(ang/2),top+k*math.sin(ang/2))
    a2=(ang+math.pi/2)/2; mid2=P(R2*math.cos(a2),top+zc+R2*math.sin(a2))
    m=lambda p:V(p.x,0,-p.z)
    e=[Part.LineSegment(P(r,-top),P(r,top)).toShape(),Part.Arc(P(r,top),mid1,kn).toShape(),Part.Arc(kn,mid2,P(0,tip)).toShape(),
       Part.LineSegment(P(0,tip),P(0,-tip)).toShape(),Part.Arc(P(0,-tip),m(mid2),m(kn)).toShape(),Part.Arc(m(kn),m(mid1),P(r,-top)).toShape()]
    return Part.Face(Part.Wire(e)).revolve(V(0,0,0),V(0,0,1),360)
outer=body(R+t,H,0); inner=body(R,H,0)
n1=cyl(60,320,(0,0,40),(1,0,0)); f1=cyl(100,20,(300,0,40),(1,0,0))
d=(-math.cos(math.radians(35)),0,math.sin(math.radians(35)))
n2=cyl(35,330,(0,0,-60),d); f2=cyl(62,16,(-314*math.cos(math.radians(35)),0,-60+314*math.sin(math.radians(35))),d)
s=fuse(outer,n1,f1,n2,f2)
def junction(e):
    b=e.BoundBox; return not isinstance(e.Curve,Part.Line) and b.XMin>150 and b.XMax<R+t+.01 and b.YMax<61 and b.YMax>55
try: s=fillet(s,10,junction)
except Exception as x: print("blend failed",x)
s=cut(s,inner,cyl(52,400,(0,0,40),(1,0,0)),cyl(29,400,(0,0,-60),d),
  *[cyl(8,40,(290,80*math.cos(i*math.pi/4+.39),40+80*math.sin(i*math.pi/4+.39)),(1,0,0)) for i in range(8)])
save("vessel",[("shell",solid(s))])
