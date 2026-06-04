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
# Make an Octagon 
#
# create c vector (nonrandom)
A,b = getData(2, 8)
m,n = np.shape(A)
c = np.tile(-A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(4):
      path[4*i+k] = generatePath(A,b,np.array([-A[i,:]@R[k]]).T)

plt.figure(figsize=(7,12))
plotFlower(path,0,[0,0],'r')
plotFlower(path,0,[sqrt(2),sqrt(2)],'b')
plotFlower(path,0,[-sqrt(2),sqrt(2)],'b')
plotFlower(path,0,[sqrt(2),-sqrt(2)],'b')
plotFlower(path,0,[-sqrt(2),-sqrt(2)],'b')
plotFlower(path,0,[0,2*sqrt(2)],'b')
plotFlower(path,0,[0,-2*sqrt(2)],'b')

#
# A square
#
A,b = getData(2,4)
m,n = np.shape(A)
c = np.tile(-A,(numPathsPerFacet,1))
path = {}
for i in range(m):
   for k in range(4):
      path[4*i+k] = generatePath(A,(sqrt(2)-1)*b,np.array([-A[i,:]@R[k]]).T)
plotFlower(path,0,[0,sqrt(2)],'k')
plotFlower(path,0,[0,-sqrt(2)],'k')
plotFlower(path,0,[sqrt(2),0],'k')
plotFlower(path,0,[-sqrt(2),0],'k')
plotFlower(path,0,[sqrt(2),2*sqrt(2)],'k')
plotFlower(path,0,[-sqrt(2),2*sqrt(2)],'k')
plotFlower(path,0,[sqrt(2),-2*sqrt(2)],'k')
plotFlower(path,0,[-sqrt(2),-2*sqrt(2)],'k')

plt.show()
