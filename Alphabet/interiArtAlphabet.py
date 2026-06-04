from __future__ import division 
from cpUtils import *
import numpy as np
from numpy import linalg
import scipy as sp
import matplotlib.pyplot as plt
import itertools

def make_A():
   ltr = {}
   shft = {}
   scl = {}
   A,b = get2DData(4)
   c = np.array([[-1,-0.02],[1,-0.02]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0]
   scl[0] = [1,1]
   sz = [2,2]
   cp = np.array([[-1,0.01],[1,-0.01]])
   strk = {"A":A, "b":b, "c":c}
   ltr[1] = strk
   shft[1] = [0,0.5]
   scl[1] = [1,2]
   return ltr,shft,scl,sz

def make_I():
   ltr = {}
   shft = {}
   scl = {}
   A,b = get2DData(4)
   c = np.array([[0.01,1],[-0.01,1],[0.01,-1],[-0.01,-1]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0]
   scl[0] = [1,1]
   sz = [2,2]
   return ltr,shft,scl,sz

def make_e():
   ltr = {}
   shft = {}
   scl = {}
   # top
   A,b = get2DData(4)
   c = np.array([[-1,-0.01],[1,-0.01]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0]
   scl[0] = [1,0.5]
   c = np.array([[0.01,-1]])
   strk = {"A":A, "b":b, "c":c}
   ltr[1] = strk
   shft[1] = [-1,-1]
   scl[1] = [1,0.5]
   c = np.array([[1,0]])
   strk = {"A":A, "b":b, "c":c}
   ltr[2] = strk
   shft[2] = [0,-1]
   scl[2] = [1,1]
   c = np.array([[1,0],[-1,0]])
   strk = {"A":A, "b":b, "c":c}
   ltr[3] = strk
   shft[3] = [0,-0.5]
   scl[3] = [1,1]
   sz = [2,1]
   return ltr,shft,scl,sz

def make_i():
   ltr = {}
   shft = {}
   scl = {}
   A,b = get2DData(4)
   c = np.array([[0,-1]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [-0.5,0]
   scl[0] = [1,1]
   sz = [0.5,1]
   return ltr,shft,scl,sz

def make_n():
   ltr = {}
   shft = {}
   scl = {}
   A,b = get2DData(4)
   c = np.array([[-1,-0.01],[1,-0.01]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0]
   scl[0] = [1,1]
   sz = [2,1]
   return ltr,shft,scl,sz

def make_r():
   ltr = {}
   shft = {}
   scl = {}
   A,b = get2DData(4)
   c = np.array([[-1,-0.01]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0]
   scl[0] = [1,1]
   sz = [0.5,1]
   return ltr,shft,scl,sz

def make_t():
   ltr = {}
   shft = {}
   scl = {}
   # top part
   A,b = get2DData(4)
   c = np.array([[-0.01,-1],[0.01,-1]])
   strk = {"A":A, "b":b, "c":c}
   ltr[0] = strk
   shft[0] = [0,0.59*0.59]
   scl[0] = [1,0.6]
   # bottom part
   c = np.array([[-0.01,1],[0.01,1]])
   strk = {"A":A, "b":b, "c":c}
   ltr[1] = strk
   shft[1] = [0,-1/0.6]
   scl[1] = [1,0.6]
   sz = [2,1.2]
   return ltr,shft,scl,sz

def drawString(str, *args):
   # See if we want to translate, rotate, or color
   # NOTE: should add scaling as well
   if len(args) == 0:
      theta = 0
      T = [0,0]
      colr = "k"
   elif len(args) == 1:
      theta = args[0]
      T = [0,0]
      colr = "k"
   elif len(args) == 2:
      theta = args[0]
      T = args[1]
      colr = "k"
   elif len(args) == 3:
      theta = args[0]
      T = args[1]
      colr = args[2]
   else:
      print("Error: Unknown number of optional arguments in drawString")
   #
   # Plot the letters
   #     
   #fig = plt.figure()
   fig = plt.figure(figsize=(2*len(str),4))
   for chr in str:
      ltr,shft,scl,sz = eval('make_'+chr+'()')
      for s in ltr:
         for t in range(len(ltr[s]["c"])):
            cp = generatePath(ltr[s]["A"],ltr[s]["b"],ltr[s]["c"][t,:])
            plt.plot(np.cos(theta)*(cp[:,0]+shft[s][0]+T[0])*scl[s][0] + \
                     np.sin(theta)*(cp[:,1]+shft[s][1]+T[1])*scl[s][1], \
                    -np.sin(theta)*(cp[:,0]+shft[s][0]+T[0])*scl[s][0] + \
                     np.cos(theta)*(cp[:,1]+shft[s][1]+T[1])*scl[s][1], \
                     linewidth=5, color=colr)
      T[0]=T[0]+sz[0]+0.5
   plt.axis("off")
   plt.savefig("InteriArt.png")
   plt.savefig("InteriArtTrBkg.png", transparent=True)
   plt.show()

drawString('InteriArt',0,[0,0],'#3C0008')
