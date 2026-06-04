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

# tiling structure
shp = {}
trn = {}

#
# Octagon
#
# create c vector (nonrandom)
A,b = get2DData(8)
m,n = np.shape(A)
c = np.tile(A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(numPathsPerFacet):
      c[numPathsPerFacet*i+k,:] = A[i,:]@R[k]
shp[0] = {"A":A, "b":b, "c":c}
clr = 'b'
mv = {}
mv[0] = {"theta":0, "shift":[0,0], "clr":clr}
mv[1] = {"theta":0, "shift":[np.sqrt(2),np.sqrt(2)],"clr":clr}
mv[2] = {"theta":0, "shift":[-np.sqrt(2),np.sqrt(2)],"clr":clr}
mv[3] = {"theta":0, "shift":[np.sqrt(2),-np.sqrt(2)],"clr":clr}
mv[4] = {"theta":0, "shift":[-np.sqrt(2),-np.sqrt(2)],"clr":clr}
mv[5] = {"theta":0, "shift":[0,2*np.sqrt(2)],"clr":clr}
mv[6] = {"theta":0, "shift":[0,-2*np.sqrt(2)],"clr":clr}
trn[0] = mv

#
# A square
#
A,b = get2DData(4)
b = (np.sqrt(2)-1)*b
m,n = np.shape(A)
c = np.tile(A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(4):
      c[numPathsPerFacet*i+k] = A[i,:]@R[k]
shp[1] = {"A":A, "b":b, "c":c}
clr = 'b'
mv = {}
mv[0] = {"theta":0, "shift":[0,np.sqrt(2)], "clr":clr}
mv[1] = {"theta":0, "shift":[0,-np.sqrt(2)], "clr":clr}
mv[2] = {"theta":0, "shift":[np.sqrt(2),0], "clr":clr}
mv[3] = {"theta":0, "shift":[-np.sqrt(2),0], "clr":clr}
mv[4] = {"theta":0, "shift":[np.sqrt(2),2*np.sqrt(2)], "clr":clr}
mv[5] = {"theta":0, "shift":[-np.sqrt(2),2*np.sqrt(2)], "clr":clr}
mv[6] = {"theta":0, "shift":[np.sqrt(2),-2*np.sqrt(2)], "clr":clr}
mv[7] = {"theta":0, "shift":[-np.sqrt(2),-2*np.sqrt(2)], "clr":clr}
trn[1] = mv

plot2DTiling(shp,trn)

