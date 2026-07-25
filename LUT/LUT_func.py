# -*- coding: utf-8 -*-
"""
Created on Tue Jan 13 13:57:17 2026

@author: beckeran
"""
import matplotlib.pyplot as plt
import scipy as sp
import numpy as np
import os

def readSignalFromCSV(path):
    filenames = []
    signals = dict()
    os.chdir(path)
    for files in os.listdir(path):
        if files.endswith(".csv"):
            filenames.append(files)

    for filename in filenames:
        csv_content = np.genfromtxt(f"{path}\{filename}", delimiter=" ,  ",dtype=float, defaultfmt='%.4e')
        signals[filename] =  csv_content
        
    return signals

def genLUTrect(signal, A):
    N = len(signal)
    val_last = signal[0, 0]
    t_last = signal[0, 1]
    t_change_last= t_last
    LUT = np.empty((N, 2),dtype=float)
    n = 0
    for val_i, t_i in signal:
        if val_i != val_last:
            LUT[n, 0] = val_last*A
            t_hold = (t_last -  t_change_last) #<--
            LUT[n, 1] = t_hold
            t_change_last = t_last
            n += 1
        val_last = val_i
        t_last = t_i
    LUT[:,1]=np.round(LUT[:,1],decimals=4) #convert to microseconds
    return LUT[:n]   # trim unused rows

def genLUTchirp(signal, A):
    N = 1024
    
    resampled = np.array((np.arange(N),np.arange(N)),dtype='float').T
    resampled[:, 0],resampled[:, 1] = sp.signal.resample(signal[:,0],N,signal[:,1])
    
    val_last = resampled[0, 0]
    t_last = resampled[0, 1]
    t_change_last= t_last
    LUT = np.zeros((N, 2),dtype=float)
    n = 0
    for val_i, t_i in resampled:
         if val_i != val_last:
             LUT[n, 0] = val_last*A
             t_hold = (t_last -  t_change_last) #<--
             LUT[n, 1] = t_hold
             t_change_last = t_last
             n += 1
         val_last = val_i
         t_last = t_i
    LUT[0, 1] = t_hold
    LUT[:,1]=np.round(LUT[:,1],decimals=4) #convert to microseconds
    LUT[:, 0]/=max(LUT[:, 0])
    LUT[:, 0]*=A

    
    return LUT
    
def MakeLUTCsv(LUT, filename, path):
    os.chdir(path)
    np.savetxt(filename, np.column_stack((LUT[:,0], LUT[:,0], LUT[:,1])), delimiter=" ,  ", fmt='%.6s')