import os
import sys
import nibabel as nib
import pandas as pd
from pandas import DataFrame
import numpy as np
import umap.umap_ as umap
import pickle

#reopen the space
loaded_reducer = pickle.load((open('00_2017_wm_3D_MOTparcels_2.sav', 'rb')))

#read the csv of the new maps parcellation matrix
mycsvfile = "/path/parcel_LI_apraxia.csv"
data_csv = pd.read_csv(mycsvfile, header = None, sep=',')
X_new = data_csv.values.T

# Project the single sample
embedding = loaded_reducer.transform(X_new)

# Save to file
np.savetxt("/path/coordinates_newMOT_apraxiaLI.csv", embedding, delimiter=",")
