"""
File: main.py

last edited on Fri 30.01.26

@author: Andreas Becker

Main File with interface for cwi files from ULFUS

Notes:
- making dataframe adjust columns and indices depending on scan axis tba
"""


import modules.filehandling as fh
import modules.dathandling as dh
import modules.plthandling as ph

import matplotlib.pyplot as plt
import numpy as np
import scipy as sp

# ------Parameters--------
ascan_start     = int(0)                                                        # sample to start truncating A-scan
ascan_end       = int(10000)                                                    # sample to stop truncating A-scan
bscan_start     = int(0)                                                        # sample to start truncating B-scan
bscan_end       = int(7000)                                                     # sample to stop truncating B-scan
B_xpos          = 'x1'                                                         # defining plane position in B-Scan [Coordinates]
B_ypos          = 'y0'                                                         # defining plane position in B-Scan [Coordinates]
A_xpos          = 'x1'                                                          # defining a-scan X-Position in grid [Coordinates]
A_ypos          = 'y0'                                                         # defining a-scan Y-Position in grid [Coordinates]
c_plane         = (1500,2000)                                                   # defining depth of C-Scan [Samples]
f1              = 1e3                                                           # lower bandpass frequency
f2              = 70e3                                                          # upper bandpass frequency
t1_exc          = 100
t2_exc          = 200

# -----Path and filehandling-------
path = r"C:\Users\dr34s\Documents\Master-Thesis\Messungen\PK6 Flächenscans"
exc_path = r"C:\Users\dr34s\Documents\Master-Thesis\Messungen\Anregungssignale\\"
exc_fName = r'Barker5_preamp.txt'
asd_fnames, cwi_fnames, txt_fnames = fh.getFilenames(path)                                  # get Names of *.asd & *.cwi files
# -----extracting (meta-)data from cwi-files-------
meta, data_bytes = fh.getCWIdata(cwi_fnames[2])
exc_sig, exc_t, exc_sr = fh.read_data_txtfile(exc_path,exc_fName)

# plt.plot(exc_t, exc_sig)
# input('excitation signal start:',t1_exc)
# input('excitation signal end:',t2_exc)

i_exc_t1 = np.where(np.isclose(exc_t*1e6,t1_exc,atol=0))[0][0]
i_exc_t2 = np.where(np.isclose(exc_t*1e6,t2_exc))[0][0]
exc_trunc = exc_sig[i_exc_t1:i_exc_t2]
exc_trunc_t = exc_t[i_exc_t1:i_exc_t2]

for x,i in meta.items():
    print(f"{x}:{i}")

# ------Data Processing-------
# transforming CWI-data --> a-scans
ascans = dh.CWI2ascans(meta, data_bytes)
ascans_ftd=np.zeros((meta['n_s'],meta['n_x']*meta['n_y']))
ascans_env=np.zeros((meta['n_s'],meta['n_x']*meta['n_y']))
ascans_mf=np.zeros((meta['n_s'],meta['n_x']*meta['n_y']))

exc_new_len = int((len(exc_sig) / exc_sr)* meta['sr'])
exc_rs,exc_rs_t = sp.signal.resample(exc_trunc,exc_new_len,t=exc_trunc_t,domain='time')

# normalizing, truncating and filtering data; returns every step as a float64-array
for i in range(ascans.shape[1]):
    ascans_ftd[:,i], ascans_env[:,i], ascans_mf[:,i] = dh.aScanProcessing(meta, ascans[:,i], exc_rs, f1, f2) 

# create dataframe from ascans-array: every cell in the Dataframe (df) represents a a measurement in the scanned grid
CWI_df = dh.aScan2df(meta, ascans_ftd)                                  # df with truncated signals
CWI_env_df = dh.aScan2df(meta, ascans_env)                                      # df with enveloped & truncated signals
CWI_mf_df = dh.aScan2df(meta, ascans_mf)                                      # df with enveloped & truncated signals
idx, cols = CWI_env_df.index.tolist(),CWI_env_df.columns.tolist()               # create Lists with column & index names

a_scan  = CWI_df.loc[A_ypos, A_xpos]                                      # generates Array with selected truncated a_scan from df
ascan_env= CWI_env_df.loc[A_ypos, A_xpos]                                       # generates Array with selected envelope of a_scan from df
ascan_mf= CWI_mf_df.loc[A_ypos, A_xpos]

if meta['scan_ax'] == 1:
    b_plane = CWI_mf_df.loc[:,B_xpos]                                              # accessing plane inside dataframe corresponding to slice/X-Position
    A_pos = int(A_ypos.removeprefix('y'))
if meta['scan_ax'] == 0:
    b_plane = CWI_mf_df.loc[B_ypos,:]
    A_pos = int(A_xpos.removeprefix('x'))
# converting dataframe of B-scan plane to array
bscan = np.empty((len(ascans),len(b_plane)))
for n,i in enumerate(b_plane.index):
    bscan[:,n]=b_plane[i].tolist()

# cscan = dh.df2Cscan(meta, CWI_env_df ,c_plane)                                  # extracting C-Scan plane from Dataframe

# ------Generating Modes of visualization-----------
ph.orientation_df(idx, cols, B_xpos, (A_xpos,A_ypos))                           # table for visualizing A- & B-Scan Postion
ph.plotAscansCWI(meta, a_scan[ascan_start:ascan_end],A_pos,'b')                                 
ph.plotAscansCWI(meta, ascan_env[ascan_start:ascan_end],A_pos,'r')
ph.plotAscansCWI(meta, ascan_mf[ascan_start:ascan_end],A_pos,'g')                                
ph.plotBscans(meta, abs(bscan), bscan_start, bscan_end, B_xpos)                 
# ph.plotCscans(meta, cscan.T, c_plane)                                           
plt.show()
plt.close()
