#
# This is a test file to see if we can create a
# photo mosaic as described in the "Basic Example"
# on Photomosaic's Tutorial
#
# see: danielballen.github.io/photomosaic
#
# Note, I had to edit the file in a couple of places
# and imsave requires unit8 format
#

import numpy as np
from skimage.io import imread
from skimage.io import imsave
import photomosaic as pm
import matplotlib.pyplot as plt

#origImage = imread('./Peony.jpg')
#origImage = imread('./AlInWoods.jpg')
#origImage = imread('./InteriSpective.jpg')
#origImage = imread('./InteriArt.jpg')
#origImage = imread('./Tamas.jpeg')
origImage = imread('./BobBosch.jpg')
#pm.rainbow_of_squares('./pool/')
#pool = pm.make_pool('./pool/*.png')
pool = pm.make_pool('./tiles/*.png')
mos = pm.basic_mosaic(origImage,pool,(40,40))
procMos = (mos*255).astype(np.uint8)
#procMos = np.rot90(np.rot90(np.rot90((mos*255).astype(np.uint8))))
imsave('BobBosch.png',procMos)
plt.imshow(mos)
plt.show()
