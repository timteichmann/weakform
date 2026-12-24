import os, sys; sys.path.insert(0, os.environ["PARTS"])
from common import *
# Air in a muffler: oval shell with two chambers, a baffle, inlet pipe with 5x8 holes, outlet pipe reaching inside
def oval(x0,x1,ry=50,rz=30):
    c=box(x0,-(ry-rz),-rz,x1,ry-rz,rz)
    return fuse(c,cyl(rz,x1-x0,(x0,-(ry-rz),0),(1,0,0)),cyl(rz,x1-x0,(x0,ry-rz,0),(1,0,0)))
air=cut(oval(0,250),box(140,-60,-40,142,60,40))
# steel pipes 1 mm thick: remove walls, then add inner bores
inl=cut(cyl(15,120,(-0.0,0,0),(1,0,0)),cyl(14,140,(-10,0,0),(1,0,0)))
end=cyl(15,1,(119,0,0),(1,0,0))   # closed end of the perforated pipe
out=cut(cyl(15,150,(100+30,20,0),(1,0,0)),cyl(14,170,(120,20,0),(1,0,0)))
air=cut(air,inl,end,out)
air=fuse(air,cyl(14,60,(-60,0,0),(1,0,0)),cyl(14,320-130,(130,20,0),(1,0,0)))
holes=[]
for i in range(5):
    for k in range(8):
        a=(k+.5*(i%2))*math.pi/4
        holes.append(cyl(2,3,(30+15*i,13*math.cos(a),13*math.sin(a)),(0,math.cos(a),math.sin(a))))
air=fuse(air,*holes)
# hole through the baffle
air=fuse(air,cyl(8,4,(139,-22,0),(1,0,0)))
save("muffler",[("air",solid(air))])
