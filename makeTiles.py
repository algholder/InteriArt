import numpy as np
from cpUtils import *

n = 4
numTiles = 500
#numPathsPerLeaf = 6

A,b = get2DData(n)
for t in range(numTiles):
   numPathsPerLeaf = 2 + np.random.randint(0,8)
   c = getRand2DCvectors(A,numPathsPerLeaf)
   colr = '#{:06x}'.format(np.random.randint(0, 0xFFFFFF))
   plot2DFlower(A,b,c,0,[0,0],colr,"./tiles/"+str(t)+".png")

