from __future__ import division # safety with double division
import numpy as np
from numpy import linalg
import scipy as sp
import matplotlib.pyplot as plt
from pyomo.environ import *
from pyomo.opt import SolverFactory
import itertools


def get3DVertexData(numFacets):
   # Returns a matrix with each row being the coordinates
   # of one of the Platonic solids, along with some other
   # pertinant information
   if numFacets == 4:
      # tetrahedron
      V = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
      numVertices = 4
      numVerticesOnFacet = 3
      numAdjacentFacets = 3
   elif numFacets == 6:
      # cube
      V = [[1, 1,  1], [-1, 1,  1], [-1, -1,  1], [1, -1,  1], \
           [1, 1, -1], [-1, 1, -1], [-1, -1, -1], [1, -1, -1]]
      numVertices = 8
      numVerticesOnFacet = 4
      numAdjacentFacets = 3
   elif numFacets == 8:
      # octahedron
      V = [[1, 0, 0], [-1, 0,  0], [0, 1, 0], [0, -1, 0], \
           [0, 0, 1], [ 0, 0, -1]]
      numVertices = 6
      numVerticesOnFacet = 3
      numAdjacentFacets = 4
   elif numFacets == 12:
      # dodecahedron
      p = (1 + sqrt(5))/2
      V = [[1, 1, 1], [-1, 1, 1], [1, -1, 1], [1, 1, -1], \
           [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [-1, -1, -1], \
           [0, 1/p, p], [0, -1/p, p], [0, 1/p, -p], [0, -1/p, -p], \
           [1/p, p, 0], [-1/p, p, 0], [1/p, -p, 0], [-1/p, -p, 0], \
           [p, 0, 1/p], [-p, 0, 1/p], [p, 0, -1/p], [-p, 0, -1/p]]
      numVertices = 20
      numVerticesOnFacet = 5
      numAdjacentFacets = 3
   elif numFacets == 20:
      # icosahedron
      p = (1 + sqrt(5))/2
      V = [[0, 1, p], [0, -1, p], [0, 1, -p], [0, -1, -p], \
           [1, p, 0], [-1, p, 0], [1, -p, 0], [-1, -p, 0], \
           [p, 0, 1], [-p, 0, 1], [p, 0, -1], [-p, 0, -1]]
      numVertices = 12
      numVerticesOnFacet = 3
      numAdjacentFacets = 5
   else:
      V = 0
      numVertices = 0
      numVerticesOnFacet = 0
      numAdjacentFacets = 0
      print("number of facets does not agree with a Platonic solid.")
   return V,numVertices,numVerticesOnFacet,numAdjacentFacets

def getData(dim, numFacets):
   if dim == 2:
      theta = np.array(np.arange(numFacets)*2*np.pi/numFacets)
      return np.vstack((np.cos(theta), np.sin(theta))).T, np.ones((numFacets,1))
   if dim == 3:
      # There are only 5 regular 3-dim convex polytopes, i.e the Platonic solids
      # We use an optimization model to generate facets from vertices
      # The dodecahedron and the icosahedron don't solve efficiently.
      #
      # Grab the vertex data for solid
      V,numVertices,numVerticesOnFacet,numAdjacentFacets = \
         get3DVertexData(numFacets)
      #
      # generate facets - way cool optimzation problem
      #

      A = np.zeros(shape=(numFacets, 3))
      Aindex = 0

      for vert in itertools.combinations(V, numVerticesOnFacet):
         a = 0
         # make the perpendicular vertex a
         for v in vert:
            a = np.add(a, np.array(v))
         # solve for k
         k = np.round(np.dot(a, np.array(vert[0])), 4)
         br = False
         for v in vert:
            if np.round(np.dot(a, np.array(v)), 4) != k:
               br = True
         iter_anti = np.zeros(shape=(numVertices - numVerticesOnFacet, 3))
         anti_index = 0
         # check that a is a perpendicular vertex
         for v in V:
            minibr = False
            for p in vert:
               if v == p:
                  minibr = True
            if minibr:
               continue
            iter_anti[anti_index] = v
            anti_index += 1
         for v in iter_anti:
            if np.dot(a, np.array(v)) >= k:
               br = True
         if br:
            continue
         A[Aindex] = a/np.linalg.norm(a,2)
         Aindex += 1
      #print(A)
      return A, np.ones((numFacets,1))
   else:
      print("error in the dimension or the number of facets")
      return 0, 0

def getCvectors(A,numPathsPerLeaf,dim):
   rng=np.random.default_rng()
   m,n = np.shape(A)
   if dim == 2:
      cVec = np.zeros((m*numPathsPerLeaf,dim))
      #edgeMean = 0.08 
      edgeMean = 0.03 + ((0.08 - 0.03)/(7-3))*(m-3)
      tmpA = np.vstack((A,A[0,:])) # removes the need for modular calculations
      for i in range(m):
         c = np.zeros((numPathsPerLeaf,2))
         # Edge paths
         alpha = edgeMean + (edgeMean/3)*rng.standard_normal()
         c[0,:] = (1-alpha)*tmpA[i,:]+alpha*tmpA[i+1,:]
         alpha = edgeMean + (edgeMean/3)*rng.standard_normal()
         c[1,:] = (1-alpha)*tmpA[i+1,:]+alpha*tmpA[i,:]
         # Interior paths (a bit a redundant term, no?)
         alpha = 2*edgeMean + (1-4*edgeMean)*rng.random(size=numPathsPerLeaf-2)
         c[2::,:] = (np.vstack((1-alpha, alpha)).T)@tmpA[i:i+2,:]
         cVec[i*numPathsPerLeaf:(i+1)*numPathsPerLeaf, :] = c
   elif dim == 3:
      # get the vertex data
      V,numVertices,numVerticesOnFacet,numAdjacentFacets = get3DVertexData(m)
      # set some parameters and create space for he c-vectors
      numPathsPerEdge = 5
      numBoundaryDefiningPathsPerVertex = numPathsPerEdge*numAdjacentFacets
      numInternalPathsPerVertex = 20
      #numVerticesToConsider = numVertices
      numVerticesToConsider = 1
      numPathsPerVertex = numInternalPathsPerVertex+numBoundaryDefiningPathsPerVertex
      makePetals = 1
      numLeafPaths = 5
      numPaths = numVerticesToConsider*numPathsPerVertex + \
                 numLeafPaths*makePetals*numVerticesToConsider*numAdjacentFacets
      cVec = np.zeros((numPaths,dim))
      pathType = np.zeros((numPaths,1))
      cVecRow = 0
      # Find the a vectors for each vertex
      for i in range(numVerticesToConsider):
         angleVals = np.zeros((m,1))
         for j in range(len(A)):
            normV = sqrt(sum([k**2 for k in V[i]]))
            normA = sqrt(sum([k**2 for k in A[j]]))
            angleVals[j] = np.round(sum(V[i]*A[j]) / (normV*normA) , decimals=2)
         indx = np.argwhere(angleVals == np.max(angleVals))
         print(angleVals)
         print(V[i])
         print(indx)
         # this is the array of adjacent facets for vertex v
         tmpA = np.array(A[[k[0] for k in indx],:])
         if len(tmpA) != numAdjacentFacets:
            print('Error, we did not identify intersecting facets at vertex')
            return 0
         p,q = np.shape(tmpA)
         edgeCount = 0
         for k in itertools.combinations(range(p),2):
            # see if the k-th pair forms a boundary
            M = AbstractModel()
            M.rowInd = RangeSet(0,p-1)
            M.colInd = RangeSet(0,q-1)
            M.x = Var(M.rowInd, within=NonNegativeReals)
            M.w = Var(within=NonNegativeReals)
            def calcMaxVal(M):
               return M.w
            M.isFacet = Objective(rule=calcMaxVal, sense=maximize)
            def ensureConvComb(M,t):
               return 2*sum(tmpA[s][t]*M.x[s] for s in M.rowInd) \
                      == tmpA[k[0]][t] + tmpA[k[1]][t]
            M.convComb = Constraint(M.colInd, rule=ensureConvComb)
            def ensureLowBnd(M,s):
               return M.x[s] >= M.w
            M.lowBnd = Constraint(M.rowInd, rule=ensureLowBnd)
            def ensureSumToOne(M):
               return sum(M.x[s] for s in M.rowInd) == 1
            M.sumToOne = Constraint(rule=ensureSumToOne)
            instance = M.create_instance()
            Opt = SolverFactory("gurobi", solver_io="python")
            Soln = Opt.solve(instance, tee=False)
            if str(Soln.Solver.Termination_condition) == "optimal":
               instance.solutions.load_from(Soln)
               if value(instance.isFacet) <= 10**(-6):
                  for citr in range(numPathsPerEdge):
                     # alpha is a vector of small adjustments that guarantee convergence to
                     # the vertex, assuming the random values are positive
                     alpha = 0.01 + 0.001*rng.standard_normal(p-2)
                     # beta and gamma are, essentially, a convex combinator of the
                     # facet defining vectors defining an edge
                     beta = rng.random()
                     # Redefine alpha and beta without randomness to guage aesthetics
                     alpha = 0.009*np.ones((p-2,1))
                     if citr == 0:
                        #beta = np.linspace(0.01,0.99,numPathsPerEdge)[citr+1]
                        beta = np.linspace(0.01,0.99,numPathsPerEdge)[citr]
                     elif citr == numPathsPerEdge-1:
                        #beta = np.linspace(0.01,0.99,numPathsPerEdge)[citr-1]
                        beta = np.linspace(0.01,0.99,numPathsPerEdge)[citr]
                     else:
                        beta = np.linspace(0.01,0.99,numPathsPerEdge)[citr]
                     beta = 0.5*(1 + np.cbrt(2*beta-1))
                     gamma = 1 - beta 
                     if beta > gamma:
                        beta = beta - np.sum(alpha)
                     else:
                        gamma = gamma - np.sum(alpha)
                     # compute the c-vector
                     cVec[cVecRow] = beta*tmpA[k[0],:] + gamma*tmpA[k[1],:] + \
                          sum(alpha*tmpA[np.setdiff1d(range(p),k),:])
                     cVecRow = cVecRow + 1
                     #cVec[numPathsPerEdge*edgeCount+citr + \
                     #     numAdjacentFacets*numPathsPerEdge*i,:] = \
                     #     beta*tmpA[k[0],:] + gamma*tmpA[k[1],:] + \
                     #     sum(alpha*tmpA[np.setdiff1d(range(p),k),:])
                  # if make petals
                  if makePetals == 1:
                     for citr in range(numLeafPaths):
                        beta = np.linspace(0.1,0.9,numLeafPaths)[citr]
                        gamma = 1 - beta
                        cVec[cVecRow] = beta*tmpA[k[0],:] + gamma*tmpA[k[1],:] 
                        pathType[cVecRow] = 1  # indicates leaf
                        cVecRow = cVecRow + 1
                  edgeCount = edgeCount + 1
                     #print(cVec)
                  #   alphaTot = 0
                  #   for t in range(p):
                  #      if (t != k[0]) and (t != k[1]):
                  #         alpha = 0.05 + 0.01*rng.standard_normal()
                  #         cVec[citr,:] = cVec[citr,:] + alpha*tmpA
                  #   beta = rng.random()
               else:
                  print("NO Edge between")
                  print(tmpA[k[0]]) 
                  print(tmpA[k[1]])
                  print(value(instance.isFacet))
      return -cVec, pathType
      #cVec = np.zeros((100,dim))
      #for i in range(100):
      #   cVec[i,:] = rng.random(3) - 0.5
      #   #cVec[i,:] = rng.random(3) + [-0.5, -0.5, 0]
   return 0
   #return -cVec

#      cVec = np.zeros((300,dim))
#      for i in range(300):
#         cVec[i,:] = rng.random(3) - 0.5
#         #cVec[i,:] = rng.random(3) + [-0.5, -0.5, 0]
#   return -cVec

def generatePath(A,b,c):
   tol = 10**(-8) # alter this to control tolarence
   numPts = 50  # alter this to get better approximations
   mu = 30*np.exp(-np.linspace(0, 14, numPts))
   m,n = np.shape(A)
   x = np.zeros((n,1))
   s = b # this works because x = 0
   cp = np.zeros((numPts,n))
   for k in range(numPts):
      er = np.linalg.norm(np.vstack((A@x + s - b, c + mu[k]*A.T@(1/s))))
      while er >= tol:
         dx = np.linalg.solve(A.T@np.diag(mu[k]/(s**2).flatten(),0)@A, \
                 A.T@np.diag(mu[k]/(s**2).flatten(),0)@(b - A@x - s) - c - A.T@(mu[k]/s))
         ds = (b - A@x - s) - A@dx
         # find a reasonable step size - the world breaks if s becomes negative
         negInd = np.nonzero(ds < 0)
         if len(-s[negInd]/ds[negInd]) == 0:
            alpha = 1
         else:
            alpha = min(1, 0.9*np.min(-s[negInd]/ds[negInd]))
         x  = x + alpha*dx
         s  = s + alpha*ds
         er = np.linalg.norm(np.vstack((A@x + s - b, c + A.T@(mu[k]/s))))
      cp[k,:] = x.T
   return cp

def plotFlower(path,theta,T,colr):
   pltBorder = 0.1
   #plt.figure(figsize=(5,5))
   pltBound = 0
   for t in path:
      cp = path[t]
      pltBound = max(abs(cp).max(), pltBound)
      plt.plot(cos(theta)*(cp[:,0]+T[0]) + sin(theta)*(cp[:,1]+T[1]), \
               -sin(theta)*(cp[:,0]+T[0]) + cos(theta)*(cp[:,1]+T[1]), \
               linewidth=2.5, color=colr)
   #plt.xlim((-pltBound-pltBorder, pltBound+pltBorder))
   #plt.ylim((-pltBound-pltBorder, pltBound+pltBorder))
   #plt.show()
