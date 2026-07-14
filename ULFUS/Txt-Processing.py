"""
File: main.py

last edited on Fri 30.01.26

@author: Andreas Becker

Main File with interface for cwi files from ULFUS

Notes:
- making dataframe adjust columns and indices depending on scan axis tba
"""


import uldat.filehandling as fh
import uldat.datahandling as dh
import uldat.plthandling as ph
import uldat.SignalProcessing as prc
import matplotlib.pyplot as plt
import numpy as np

# ------Parameters--------
ascan_start     = int(0)                                                        # sample to start truncating A-scan
ascan_end       = int(5000)                                                    # sample to stop truncating A-scan
bscan_start     = int(0)                                                        # sample to start truncating B-scan
bscan_end       = int(5000)                                                     # sample to stop truncating B-scan
B_xpos          = 'x1'                                                         # defining plane position in B-Scan [Coordinates]
B_ypos          = 'y0'                                                         # defining plane position in B-Scan [Coordinates]
A_xpos          = 'x1'                                                          # defining a-scan X-Position in grid [Coordinates]
A_ypos          = 'y0'                                                         # defining a-scan Y-Position in grid [Coordinates]
c_plane         = (1500,2000)                                                   # defining depth of C-Scan [Samples]
f1              = 1e3                                                           # lower bandpass frequency
f2              = 70e3                                                          # upper bandpass frequency

t11_ROI      = 380
t12_ROI      = 440
t21_ROI      = 700
t22_ROI      = 800

# -----Path and filehandling-------
path = r'/local/Messungen ISOSaar/US_Daten_2026-03-20_14-28-24/'
asd_fnames, cwi_fnames, txt_fNames = fh.getFilenames(path)                                  # get Names of *.asd & *.cwi files
# -----extracting (meta-)data from cwi-files-------
# meta, data_bytes = fh.getTXTdata(cwi_fnames[1])

meta = dict()
ascans = np.zeros((8000,len(txt_fNames)))

for i,x in enumerate(txt_fNames):
    file = open(txt_fNames[i])
    content = file.readlines()
    prm_line = content[1]
    prm_start = prm_line.find('{')+1
    prm_end = prm_line.find('}')
    Data_line = content[2]
    Data_start = Data_line.find('{')+1
    Data_end = Data_line.find('}')
    prm = np.fromstring(
        prm_line[prm_start:prm_end],
        sep=","   
    )
    Data = np.fromstring(
        Data_line[Data_start:Data_end],
        sep=","   
    )
    N=prm[25]
    ascans[:,i]=Data

# meta['sr']= 40e6/(int(prm[19])+2)
meta['sr']= 10e6
# meta['n_s']=int(prm[25])
meta['n_s']=int(8000)
meta['bsh']=8192
# ------Data Processing-------
# transforming CWI-data --> a-scans

ascans*=1

ascans_ftd=np.zeros((meta['n_s'],len(txt_fNames)))
ascans_env=np.zeros((meta['n_s'],len(txt_fNames)))
# normalizing, truncating and filtering data; returns every step as a float64-array
for i in range(ascans.shape[1]):
    ascans_ftd[:,i], ascans_env[:,i] = prc.aScanProcessing(meta, ascans[:,i], f1, f2) 


'''ROI'''
i_t11, = np.where(np.isclose(t,t11_ROI))[0]
i_t12, = np.where(np.isclose(t,t12_ROI))[0]
Data_ROI1 = ascan_filtered[i_t11:i_t12]
t1_ROI = t[i_t11:i_t12]

i_t21, = np.where(np.isclose(t,t21_ROI))[0]
i_t22, = np.where(np.isclose(t,t22_ROI))[0]
Data_ROI2 = ascan_filtered[i_t21:i_t22]
t2_ROI = t[i_t21:i_t22]

'''detect peak in ROI'''
i_peak_ROI1 = np.where(np.isclose(Data_ROI1, max(Data_ROI1)))[0]
i_peak_ROI1 = i_peak_ROI1[0]
t1_peak = t1_ROI[i_peak_ROI1]

i_peak_ROI2 = np.where(np.isclose(Data_ROI2, max(Data_ROI2)))[0]
i_peak_ROI2 = i_peak_ROI2[0]
t2_peak = t2_ROI[i_peak_ROI2]

# ------Generating Modes of visualization-----------

ph.plotAscansCWI(meta, ascans[ascan_start:ascan_end,0],'Granit Refl','b',t1_peak,t2_peak)
ph.plotAscansCWI(meta, ascans_env[ascan_start:ascan_end,0],'Granit Refl','r')                               
ph.plotBscans(meta, abs(ascans_env), bscan_start, bscan_end, B_xpos)                 
# ph.plotCscans(meta, cscan.T, c_plane)                                           
plt.show()
plt.close()
