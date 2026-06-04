from cpUtils import *
import numpy as np
import matplotlib.pyplot as plt

numPathsPerFacet =4
eps=0.01
theta = 0.009
thetaLst = [theta, -theta, 20*theta, -20*theta]
#
# Make some nice rotation matrices according to Angela
#
R = []
for i in range(4):
   R.append(np.array([ [cos(thetaLst[i]), sin(thetaLst[i])], [-sin(thetaLst[i]), cos(thetaLst[i])] ]))

#
# The center hexagon
#
# create c vector (nonrandom)
A,b = getData(2, 6)
m,n = np.shape(A)
c = np.tile(-A,(4,1))
for i in range(m):
   for k in range(4):
      c[4*i+k,:] = -A[i,:]@R[k]
plt.figure(figsize=(9,9))
plotFlower(A,b,c,2,0,[0,0],'b')
#plotFlower(A,b,c,2,0,[0,0],'#fa9405')
for i in range(6):
   plotFlower(A,b,c,2,i*np.pi/3,[0,4/sqrt(3)],'b')
   #plotFlower(A,b,c,2,i*np.pi/3,[0,4/sqrt(3)],'#fa4605')

#
# A side triangle
#
A,b = getData(2,3)
b = (1/3)*b
m,n = np.shape(A)
c = np.tile(-A,(4,1))
for i in range(m):
   for k in range(4):
      c[4*i+k,:] = -A[i,:]@R[k]
for i in range(6):
   plotFlower(A,b,c,2,i*np.pi/3,[-4/3,0],'b')
   #plotFlower(A,b,c,2,i*np.pi/3,[-4/3,0],'#fad946')
for i in range(6):
   plotFlower(A,b,c,2,i*np.pi/3,[8/3,0],'b')
   #plotFlower(A,b,c,2,i*np.pi/3,[8/3,0],'#960505')

plt.show()
