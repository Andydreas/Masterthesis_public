# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 13:07:28 2025

@author: beckeran
"""

# %matplotlib mpy
import modules.SignalProcessing as prc
import matplotlib.pyplot as plt
import scipy as sp
import numpy as np
import os

save_signal = False
save_image = False

sr      = 10e6      # Samplerate in Hz
ampres  = 8192      # Amplitudenauflösung
f1      = 23e3      # untere fg des Filters
f2      = 77e3      # obere fg des Filters
n_taps  = 1024      # Anzahl Koeffizienten
T       = 200e-6    # Dauer des Testsignals
f       = 50e3      # Frequenz des Testsignals



signalpath  = r"/local/master-thesis/Signale/"
savepath    =signalpath+ r"/predistorted/"
filenames = []
signals = dict()
os.chdir(signalpath)

for files in os.listdir(signalpath):
    if files.endswith(".csv"):
        filenames.append(files)

for filename in filenames:
    csv_content = np.genfromtxt(f"{signalpath}/{filename}", delimiter=" ,  ",dtype=float)
    signals[filename] =  csv_content
    
filename = filenames[0]

signal = signals[filename][:,0]
t = signals[filename][:,1]

sig_h_db,sig_h,sig_w = prc.fft(signal, sr)

trf,trf_h,trf_w,trf_h_inv,trf_inv = prc.XducerPD(signal, sig_h, sig_w)

predist_h = sig_h*trf_h_inv
predist = np.fft.ifft(predist_h,len(signal))
predist /= max(predist)
predist_conv = np.convolve(signal, trf_inv,mode='same')

#---------------Plot 1-------------------
rows = 4
cols = 1
fig,ax = plt.subplots(rows,cols,figsize=(6,5))
fig.suptitle(f'{filename}')
fig.subplots_adjust(hspace=1)

ax[0].plot(t*1e-6,signal)

ax[1].plot(sig_w,abs(sig_h),'r')
# ax[1].plot(sig_w,np.repeat(-6,len(sig_w)),'-r',lw=0.5)
# ax[1].text(50e3,-15,'-6dB',color='r',fontsize=5)
ax[1].set_xlim((0,200e3))
# ax[1].set_ylim((-10,1))
ax[1].grid(True)

ax[2].plot(t*1e-6, predist)

ax[3].plot(sig_w,abs(predist_h))
ax[3].set_xlim((0,200e3))
ax[3].grid(True)

os.chdir(savepath)
t= np.round(t, decimals=5)
np.savetxt(f"{filename.removesuffix('.csv')}_PD.csv", np.column_stack((predist_conv.real, t.real)), delimiter=" ,  ", fmt='%.4e')