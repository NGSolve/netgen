"""OCC geometries for test_tutorials: tutorial geometries rebuilt with the
python occ interface, and shapes with singular points (cone apex, sphere pole)"""

from math import pi
from netgen.occ import *

def cube():
    return Box((0,0,0), (1,1,1))

def boxcyl():
    cyls = [Cylinder((x,0.75,0.7), Z, 0.3, 0.8) for x in (0.5, 1.5)]
    return Box((0,0,0.5), (2,1.5,1)) + cyls[0] + cyls[1]

def cubemcyl():
    return cube() - Cylinder((0.5,0.5,0), Z, 0.03, 1)

def cylsphere():
    return Sphere((0,0,0), 1) + Cylinder((-2,0,0), X, 0.5, 4)

def cutcone():
    return Cone(gp_Ax2((0,0,0), X), 1, 0.1, 3, 2*pi)

def sphere():
    return Sphere((0,0,0), 1)

def sphereincube():
    sph = Sphere((0.5,0.5,0.5), 0.3)
    return Glue([cube() - sph, sph])

def torus():
    return WorkPlane(Axes((0,2,0), n=Z, h=X)).Circle(1).Face().Revolve(Axis((0,0,0), X), 360)

def ellipsoid():
    return Ellipsoid(Axes((0,0,0), n=Z, h=X), 2, 1, 1)

def twocubes():
    return Glue([Box((0,0,0), (0.5,1,1)), Box((0.5,0,0), (1,1,1))])

def twocyl():
    return Cylinder((-1,0,0), X, 0.5, 2) + Cylinder((0,-1,0.3), Y, 0.5, 2)

def lshape3d():
    return Box((-1,-1,0), (1,1,1)) - Box((0,-1,0), (1,0,1))

def fichera():
    return cube() - Box((-0.5,-0.5,-0.5), (0.5,0.5,0.5))

def cubeandspheres():
    return cube() * Sphere((0.5,0.5,0.5), 0.75) - Sphere((0.5,0.5,0.5), 0.58)

def matrix():
    spheres = [((0.3,0.4,0.4), 0.1), ((0.7,0.2,0.8), 0.15), ((0.8,0.5,0.4), 0.11),
               ((0.6,0.2,0.8), 0.13), ((0.4,0.3,0.6), 0.14), ((0.6,0.3,0.4), 0.16),
               ((0.2,0.8,0.6), 0.17), ((0.4,0.6,0.5), 0.2)]
    holes = Fuse([Sphere(c, r) for c, r in spheres])
    return Glue([cube() - holes, holes])

def cone_apex():
    return Cone(gp_Ax2((0,0,0), Z), 1, 0, 1, 2*pi)

def steep_cone():
    return Cone(gp_Ax2((0,0,0), Z), 1, 0, 2, 2*pi)

def half_cone():
    return Cone(gp_Ax2((0,0,0), Z), 1, 0, 1, pi)

def pencil():
    return Glue([Cylinder((0,0,-2), Z, 1, 2), Cone(gp_Ax2((0,0,0), Z), 1, 0, 1, 2*pi)])

geometries = { "occ_" + f.__name__ : f for f in
               [cube, boxcyl, cubemcyl, cylsphere, cutcone, sphere, sphereincube, torus,
                ellipsoid, twocubes, twocyl, lshape3d, fichera, cubeandspheres, matrix,
                cone_apex, steep_cone, half_cone, pencil] }
