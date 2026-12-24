import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Air around one half of an airplane of 10 m with a sharp rear edge at all wings (model in mm)
def knots(count,degree):
    n=count-degree; return [i/n for i in range(n+1)],[degree+1]+[1]*(n-1)+[degree+1]
def profile(t,count=14):
    h=lambda x:5*t*(0.2969*math.sqrt(x)-0.126*x-0.3516*x**2+0.2843*x**3-0.1036*x**4)
    up=[(x,h(x)) for x in (0.5*(1+math.cos(math.pi*i/count)) for i in range(count))]
    up[0]=(1.0,0.0); return up+[(0.0,0.0)]+[(x,-y) for x,y in reversed(up)]
def wing(sections,up,t):
    # Sections are given by their foremost point and length.
    poles=[[V(*[1e3*(f[i]+x*l*(i==0)+y*l*up[i]) for i in range(3)]) for f,l in sections] for x,y in profile(t)]
    (ku,mu),(kv,mv)=knots(len(poles),3),knots(len(sections),1)
    s=Part.BSplineSurface(); s.buildFromPolesMultsKnots(poles,mu,mv,ku,kv,False,False,3,1)
    skin=s.toShape(); caps=[]
    for v in (0,1):
        c=s.vIso(v).toShape(); caps.append(Part.Face(Part.Wire([c])))
    shell=Part.makeShell([skin]+caps); shell.sewShape(); r=Part.makeSolid(Part.Shell(shell.Faces))
    if r.Volume<0: r.reverse()
    return r
def fuselage(length,radius):
    p=[(0,0),(0,.6),(.06,1),(.2,1.03),(.45,1),(.65,1),(.85,.55),(.97,.35),(1,.15),(1,0)]
    k,m=knots(len(p),3); c=Part.BSplineCurve()
    c.buildFromPolesMultsKnots([V(1e3*x*length,0,1e3*r*radius) for x,r in p],m,k,False,3)
    axis=Part.makeLine(V(1e3*length,0,0),V(0,0,0))
    return Part.Face(Part.Wire([c.toShape(),axis])).revolve(V(0,0,0),V(1,0,0),360)
z,y=(0,0,1),(0,1,0)
s=fuse(fuselage(10,.6),wing([((3.4,0,-.2),2.4),((4.4,2,-.1),1.5),((5.6,5,.25),.7)],z,.12),
  wing([((8.3,0,.15),1.2),((9.2,1.8,.25),.6)],z,.1),wing([((8,0,.1),1.5),((9.3,0,1.9),.7)],y,.1))
save("airplane",[("air",solid(cut(box(-1e4,0,-8e3,2.4e4,1.2e4,8e3),s)))])
