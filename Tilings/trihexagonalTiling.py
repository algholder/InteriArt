from cpUtils import *
import numpy as np
import matplotlib.pyplot as plt

numPathsPerFacet=4
eps=0.01
theta = 0.009
thetaLst = [theta, -theta, 20*theta, -20*theta]

#
# Make some nice rotation matrices according to Angela
#
R = []
for i in range(numPathsPerFacet):
   R.append(np.array([ [np.cos(thetaLst[i]), np.sin(thetaLst[i])], \
                      [-np.sin(thetaLst[i]), np.cos(thetaLst[i])] ]))

#
# Create the Tiling dictionaries
#
shp = {}
trn = {}

#
# The center hexagon
#
# create c vector (nonrandom)
A,b = get2DData(6)
m,n = np.shape(A)
c = np.tile(A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(numPathsPerFacet):
      c[numPathsPerFacet*i+k,:] = A[i,:]@R[k]
shp[0] = {"A":A, "b":b, "c":c}
clr = 'b'
#clr = '#fa4605'
mv = {}
for i in range(6):
   mv[i] = {"theta":i*np.pi/3, "shift":[0,4/np.sqrt(3)], "clr":clr}
for i in range(6):
   mv[6+i] = {"theta":i*np.pi/3, "shift":[4,0], "clr":clr}
trn[0] = mv

#
# A side triangle
#
A,b = get2DData(3)
b = (1/3)*b
m,n = np.shape(A)
c = np.tile(A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(numPathsPerFacet):
      c[numPathsPerFacet*i+k,:] = A[i,:]@R[k]
shp[1] = {"A":A, "b":b, "c":c}
mv = {}
for i in range(6):
   mv[i] = {"theta":i*np.pi/3, "shift":[-4/3,0], "clr":clr}
for i in range(6):
   mv[6+i] = {"theta":i*np.pi/3, "shift":[8/3,0], "clr":clr}

trn[1] = mv

plot2DTiling(shp,trn)
