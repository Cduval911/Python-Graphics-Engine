"""
Name: Cullen Duval
CWID: 10388294
Date:2/26/2025
Assignment #: 4
Description: Creates a checkerboard plane with 3 reflective spheres and lights and shades them
    using the ray tracing method with the phong illumination model
"""

import math
from tkinter import *

CanvasWidth = 800
CanvasHeight = 600
CameraDistance = 500
ViewPoint = (0,0,-CameraDistance)
horizon = 3000

Ia = .3 # intensity of ambient light
Ip = .7 # intensity of point light
L = [1, 1, -1] # lighting vector 45 degree angle
V = [0, 0, -1] # View vector towards viewer

# default lighting values
Kd = .5
Ks = .5
specIndex = 8

skycolor = [0.53, 0.81, 0.92]
illumination_saturation_counter = 0

# Sphere class to store all values of a sphere 
# does not take in refract value
class Sphere():
    def __init__(self, center_point, radius, rgb, Kd, Ks, specIndex, weight_local, weight_reflection):
        self.center_point = center_point
        self.radius = radius
        self.local_color = rgb
        self.Kd = Kd
        self.Ks = Ks
        self.specIndex = specIndex
        self.weight_local = weight_local
        self.weight_reflection = weight_reflection
        # values to be accessed and changed when working with ray tracing
        self.intersect_point = []
        self.t = 0
    
    # calculate the intersection point on a sphere
    def intersect(self, start_point, ray):
        ray = normalize(ray)
        # using formula from notes (l,m,n) is center point, (i,j,k) is ray, (X1,Y1,Z1) is start point
        # a = i^2 + j^2 + k^2
        a = ray[0]**2 + ray[1]**2 + ray[2]**2
        # b = 2i(X1-l)+2j(Y1-m)+2k(Z1-n)
        b = 2*ray[0]*(start_point[0]-self.center_point[0]) + 2*ray[1]*(start_point[1]-self.center_point[1]) + 2*ray[2]*(start_point[2]-self.center_point[2])
        # c =l^2+m^2+n^2+X1^2+Y1^2+Z1^2+2(-l*X1-m*Y1-n*Z1)-r^2
        center_sqr = self.center_point[0]**2 + self.center_point[1]**2 + self.center_point[2]**2
        start_sqr = start_point[0]**2 + start_point[1]**2 + start_point[2]**2
        c = center_sqr + start_sqr + 2 * (-self.center_point[0]*start_point[0]-self.center_point[1]*start_point[1]-self.center_point[2]*start_point[2])-(self.radius**2)

        # calculate t values using quadratic formula
        discriminant = b**2 - 4*a*c
        # determine how many intersections there are
        if discriminant < .001:
            return []
        # calculate t values (they will be the same if only one intersect point)
        t0 = (-b - math.sqrt(discriminant))/(2*a)
        t1 = (-b + math.sqrt(discriminant))/(2*a)
        # ensure we choose the closest VALID t value
        if t0 < t1 and t0 > .001:
            self.t = t0
        elif t1 < t0 and t1 > .001:
            self.t = t1
        else:
            return []
        # calulate intersection point using t value
        X = start_point[0] + ray[0]*self.t
        Y = start_point[1] + ray[1]*self.t
        Z = start_point[2] + ray[2]*self.t

        if Z < .0001 or Z > horizon:
            return []

        # save the intersection point
        self.intersect_point = [X,Y,Z]
        # return intersection point
        return self.intersect_point
    
    # calculate the surface normal at a point on the sphere
    def get_normal(self, point):
        # point-center/radius
        Nx = point[0] - self.center_point[0]
        Ny = point[1] - self.center_point[1]
        Nz = point[2] - self.center_point[2]
        return normalize([Nx,Ny,Nz])
    
    # return a combined intensity value at a point
    def phong_intensity(self, point):
        global L
        # display lighting only if lit from above
        N = self.get_normal(point)
        L = normalize(L)
        NdotL = dotProduct3D(N, L)
        if NdotL < 0:
            NdotL = 0
        # calculate lighting values
        ambient = Ia * self.Kd
        diffuse = Ip * self.Kd * NdotL
        R = reflectLight(N, L)
        # display lighting only if lit from above
        RdotV = dotProduct3D(R, V)
        if RdotV < 0:
            RdotV = 0
        specular = Ip * self.Ks * RdotV**self.specIndex
        # return combined intensity
        return ambient + diffuse + specular

# Plane class to store all values of a plane
class Plane():
    def __init__(self, surface_normal, anchor_point, Kd, Ks, specIndex, weight_local, weight_reflection):
        self.surface_normal = surface_normal
        self.anchor_point = anchor_point
        self.Kd = Kd
        self.Ks = Ks
        self.specIndex = specIndex
        self.weight_local = weight_local
        self.weight_reflection = weight_reflection
        # values to be accessed and changed when working with ray tracing
        self.intersect_point = []
        self.t = 0

    # calculate the intersection point on a plane
    def intersect(self, start_point, ray):
        ray = normalize(ray)
        # calculate t using formula from notes
        # t = -(A*X1+B*Y1+C*Z1-D)/(A*i+B*j+C*k) where (A,B,C) is the plane normal,
        #   (X1,Y1,Z1) is the start point, and (i,j,k) is ray
        D = self.surface_normal[0]*self.anchor_point[0]+self.surface_normal[1]*self.anchor_point[1]+self.surface_normal[2]*self.anchor_point[2]
        numerator = -(self.surface_normal[0]*start_point[0]+self.surface_normal[1]*start_point[1]+self.surface_normal[2]*start_point[2]-D)
        denominator = self.surface_normal[0]*ray[0]+self.surface_normal[1]*ray[1]+self.surface_normal[2]*ray[2]

        # parallel lines don't intersect
        if denominator == 0:
            return []
        
        # ignore objects behind viewer
        t = numerator/denominator
        if t < .001:
            return []

        # store t
        self.t = t
        # calulate intersection point using t value
        X = start_point[0] + ray[0]*self.t
        Y = start_point[1] + ray[1]*self.t
        Z = start_point[2] + ray[2]*self.t

        if Z < .0001 or Z > horizon:
            return []

        # save the intersection point
        self.intersect_point = [X,Y,Z]
        # return intersection point
        return self.intersect_point
    
    # return the surface normal of object at intersect point
    # this function is to avoid conflicts with Sphere
    def get_normal(self, point):
        return self.surface_normal
    
    # decide whether to paint red or white on the checkerboard
    def getLocalColor(self, point):
        if point[0] >= 0:
            colorflag = 1
        else:
            colorflag = 0
        if abs(point[0]) % 200 > 100:
            colorflag = not colorflag
        if abs(point[2]) % 200 > 100:
            colorflag = not colorflag
        if colorflag:
            # red
            return [1,0,0]
        else:
            # white
            return [1,1,1]
    
    # return a combined intensity value at a point (Plane has a constant normal so point is for parity)
    def phong_intensity(self, point):
        global L
        L = normalize(L)
        # display lighting only if lit from above
        N = self.surface_normal
        NdotL = dotProduct3D(N, L)
        if NdotL < 0:
            NdotL = 0
        # calculate lighting values
        ambient = Ia * self.Kd
        diffuse = Ip * self.Kd * NdotL
        R = reflectLight(N, L)
        # display lighting only if lit from above
        RdotV = dotProduct3D(R, V)
        if RdotV < 0:
            RdotV = 0
        specular = Ip * self.Ks * RdotV**self.specIndex
        # return combined intensity
        return ambient + diffuse + specular

# define the spheres in the scene given: surface normal, an anchor point, Kd, Ks, specIndex, weight local, weight for reflections
redSphere = Sphere([300,-100,300], 200, [1,0.5,0.5], Kd, Ks, specIndex, .5, .5)
greenSphere = Sphere([-300,-200,300], 100, [0.5,1,0.5], Kd, Ks, specIndex, .5, .5)
blueSphere = Sphere([0,0,800], 300, [0.5,0.5,1], Kd, Ks, specIndex, .5, .5)

# define the checkerboard plane given the surface normal, an anchor point, Kd, Ks, specIndex, weight local, weight reflection
                        # uses different Kd and Ks
board = Plane([0,1,0], [0,-300,0], .6, .4, specIndex, .5, .5)

# define the list of objects in the scene
scene = [redSphere, greenSphere, blueSphere, board]
# scene = [board]


# functions to render world

# Dot product for 2, 3 dimensional Vectors
def dotProduct3D(P, Q):
    P = normalize(P)
    Q = normalize(Q)

    # return normalized dot product
    return (P[0]*Q[0] + P[1]*Q[1] + P[2]*Q[2])

# generate ca color given a range of intensities
def RGBColorHexCode(color_list):
    global illumination_saturation_counter
    r = str(hex(round(255 * color_list[0])))
    g = str(hex(round(255 * color_list[1])))
    b = str(hex(round(255 * color_list[2])))
    hex_vals = [r,g,b]
    full_color = "#"
    for val in hex_vals:
        if val[0] == "-": # illumination intensity should be negative
            print("Illumination intensity is negative. Setting to 00.")
            trimmedHexString = "00"
        else:
            trimmedHexString = val[2:] # get rid of 0x at the beginning of hex strings
            # convert single digit hex strings to two digit hex strings
            if len(trimmedHexString) == 1:
                trimmedHexString = "0" + trimmedHexString
            if len(trimmedHexString) > 2:
                illumination_saturation_counter += 1
                trimmedHexString = "FF"
        full_color += trimmedHexString
    return full_color


# given two points compute a normalized unit vector
def computeUnitVector(start, end):
    return normalize([
        end[0]-start[0],
        end[1]-start[1],
        end[2]-start[2]])

# convert n dimensional vector into unit vector
def normalize(vector):
    sumOfSquares = 0
    for i in range(len(vector)):
        sumOfSquares += vector[i]**2
    magnitude = math.sqrt(sumOfSquares)
    vect = []
    for i in range(len(vector)):
        vect.append(vector[i]/magnitude)

    return vect

# calculate a 3D reflection vector, R, given a surface normal N and lighting vector L
def reflectLight(N, L):
    R = []
    N = normalize(N)
    L = normalize(L)
    twoCosPhi = 2*(N[0]*L[0] + N[1]*L[1] + N[2]*L[2])

    if twoCosPhi > 0:
        for i in range(3):
            R.append(N[i] - (L[i]/twoCosPhi))
    elif twoCosPhi == 0:
        for i in range(3):
            R.append(-(L[i]))
    else: #twoCosPhi < 0
        for i in range(3):
            R.append(-N[i] + (L[i]/twoCosPhi))
    
    return normalize(R)

# calculate a 3D reflection vector, R, given a surface normal N and ray traced vector T
def reflect(N, T):
    R = []
    N = normalize(N)
    T = normalize(T)
    # edits made in signs of T becaus T points away from viewpoint
    twoCosPhi = 2*(N[0]*-T[0] + N[1]*-T[1] + N[2]*-T[2])

    if twoCosPhi > 0:
        for i in range(3):
            R.append(N[i] + (T[i]/twoCosPhi))
    elif twoCosPhi == 0:
        for i in range(3):
            R.append((T[i]))
    else: #twoCosPhi < 0
        for i in range(3):
            R.append(-N[i] - (T[i]/twoCosPhi))
    
    return normalize(R)


# Traces a single ray, returning the color of the pixel as an [R, G, B] list using a 0-1 scale
def traceRay(startPoint, ray, depth):
    # return black when you reach the bottom of a recursive call
    if depth == 0:
        return [0,0,0]
    # intersect ray with all objects to determine nearest object if any
    tMin = 999999 # initializes to a very large number
    # declare types early so python gives type hints
    object: Sphere | Plane
    nearest_object: Sphere | Plane
    for object in scene:
        if object.intersect(startPoint, ray) != []:
            if object.t < tMin:
                tMin = object.t
                nearest_object = object
    # return sky color if no intersection
    if tMin == 999999:
        return skycolor
    # determine local color and the weight for that color at the intersection point
    if isinstance(nearest_object, Plane):
        color = nearest_object.getLocalColor(nearest_object.intersect_point)
    else:
        color = nearest_object.local_color
    # Phong illumination
    intensity = nearest_object.phong_intensity(nearest_object.intersect_point)
    if inShadow (nearest_object, nearest_object.intersect_point):
        intensity *= .25
    local_color = [color[0]*intensity*2, color[1]*intensity*2, color[2]*intensity*2]
    local_weight = nearest_object.weight_local
    # compute the color of the reflected ray
    reflect_weight = nearest_object.weight_reflection
    reflect_color = traceRay(nearest_object.intersect_point, normalize(reflect(nearest_object.get_normal(nearest_object.intersect_point), ray)), depth-1)
    # combine local and reflective colors together using their respective weights
    return_color = [0,0,0]
    for i in range(3):
        return_color[i] = local_color[i]*local_weight + reflect_color[i]*reflect_weight
    return return_color

# decide if a point is in a shadow or not
def inShadow(start_object, start_point):
    global L
    ray = computeUnitVector(normalize(start_point), normalize(L))
    object: Sphere | Plane
    for object in scene:
        if start_object != object and object.intersect(start_point, ray) != []:
            return 1
    return 0


# this method iterates over each pixel of the image, one row of pixels at a time
def renderImage():
    global L
    global illumination_saturation_counter
    illumination_saturation_counter = 0
    L = normalize(L)
    top = round(CanvasHeight/2)
    bottom = round(-CanvasHeight/2)
    left = round(-CanvasWidth/2)
    right = round(CanvasWidth/2)

    # set center of projection to the viewpoint
    center_of_projection = ViewPoint

    for y in range(top, bottom, -1):
        for x in range(left, right):
            ray = computeUnitVector(center_of_projection, [x, y, 0])
            color = traceRay(center_of_projection, ray, 4)
            w.create_line(right+x, top-y, right+x+1, top-y, fill = RGBColorHexCode(color))
    overSat = illumination_saturation_counter / (CanvasWidth*CanvasHeight) * 100
    print(illumination_saturation_counter, "pixel color values were oversaturated: ", overSat, "%")


# setting up tkinter
root = Tk()
outerframe = Frame(root)
outerframe.pack()

# base tkinter canvas
w = Canvas(outerframe, width=CanvasWidth, height=CanvasHeight)
# draw scene
renderImage()
w.pack()

root.mainloop()