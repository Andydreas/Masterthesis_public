"""
File: datahandling.py

Last edited: 25.03.26

@author: Andreas Becker
@ai_assistant: GitHub Copilot (Claude Haiku 4.5)

Datahandling for cwi files from ULFUS

AI USAGE DECLARATION:
- AI Agent: GitHub Copilot using Claude Haiku 4.5
- AI Modifications: Signal processing enhancements (Mar 24-25)
  * Matched filter normalization using Pearson correlation style
  * Envelope detection for matched filter output integration
  * Absolute value preprocessing for envelope compatibility
  * Code refactoring and documentation improvements
- User-Written Core: Original signal processing framework
  * CWI data conversion (CWI2ascans)
  * DataFrame data structure management (aScan2df, df2Cscan)
  * Butterworth filter implementation and parameters
  * Envelope detection algorithm selection
  * Core aScanProcessing logic and signal paths
"""

import numpy as np
import pandas as pd

"""Data Handling"""

meta = dict
data_out = dict
ASDdata_in = []
ASDdata_in = []

TRDC_freq   = np.array([0.0 ,1   ,100 ,1e3 ,10e3,20e3,30e3,42e3,46e3,48e3,50e3,
                        56e3,62e3,70e3,75e3,80e3,90e3,100e3,120e3,150e3,200e3,300e3])
TRDC_amp    = np.array([1e-6,1e-3,2e-2,1e-2,0.1 ,0.28,0.5 ,0.8 ,0.88,0.97, 1  ,
                        0.97,0.8 ,0.5 ,0.28,0.16,0.12,0.08 ,0.06 ,0.03 ,0.01 ,1e-6])

def CWI2ascans(meta, data_bytes_in):

    N = int(meta['n_x'] * meta['n_y']) # total Number of Scans
    data_int = np.empty(N * meta['n_s'], dtype = 'int')
    data_out = np.empty((meta['n_s'], N))
    
    c=0
    m=0
    n=0
    for i in range(len(data_int)):
        if (i % meta['n_s']) == 0:
            c=c+2
        n=m+2
        data_int[i] = int.from_bytes(data_bytes_in[m+c:n+c],                    # converting Bytes with time-discreet Amplitude into integer-Values
                                     byteorder='little',
                                     signed=True)
        m=n
    data_out = np.reshape(data_int, (-1, meta['n_s'])).T                        # seperate 1D-integer-Array into 2D Array
                                                                                # every column is 1 scan
    
    return data_out

#--------not used in this Project --------
def asd2ascan(meta, data, start, end):
    
    ASDdata_in[:] = [(x/meta['bsh'])*100 for x in data]
    ASDdata_out = ASDdata_in[start:end]
    
    return ASDdata_out
# ----------------------------------------



def aScan2df(meta, ascans):
    
    idx = []
    cols = []
    if meta['scan_ax']==0:                                                      # making dataframe adjust depending on scan axis tba
        n_wrap=meta['n_x']                                                      # n_wrap/m_wrap for number of scans do to wrap to next row/column after
        m_wrap=meta['n_y']
    else:
        n_wrap=meta['n_y']
        m_wrap=meta['n_x']
    # grid = np.zeros((meta['n_x'],len(ascans),meta['n_y']),dtype=int)
    n=0
    m=0
    for i in range(len(ascans[0,:])):                                           # create indices and colums for dataframe
        if i%n_wrap==0:
            idx.append(f"y{n}") 
            n+=1
        if i%m_wrap==0:
            cols.append(f"x{m}")
            m+=1
    n=0
    df = pd.DataFrame(index=idx,columns=cols)                                   # format ascans to dataframe
    for c in cols:
        for i in idx:
            df.loc[i,c]=ascans[:,n]
            n+=1
      
    return df

def df2Cscan(meta, df, plane):
    
    c_list = np.empty((len(df.at['y0','x0']),                                   # allocate 3D array with depth of plane[0]toplane[1]
                       meta['n_x'],
                       meta['n_y']),
                       dtype='float')
    c_scan_plane = np.empty((meta['n_x'],                                       # allocate 2D Array for reduction of plane
                             meta['n_y']),
                             dtype='float')

    for m,x in enumerate(df.columns):                                           # transform dataframe to 3D array
        for n,y in enumerate(df.index):
            c_list[:,n,m]=df.at[y,x]   


    for x in np.arange(0,meta['n_x'],1):                                        # reduce 3D to 2D Array with Maximum in z-direction
        for y in np.arange(0,meta['n_y'],1):    
            c_scan_plane[x,y]=max(c_list[plane[0]:plane[1],x,y])
    
    return c_scan_plane