# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 13:07:28 2025

@author: beckeran
"""

# %matplotlib mpy
import modules.corr_func as func
import matplotlib.pyplot as plt
import scipy as sp
import numpy as np
import os

# save_signal = False
# save_image = False

SR      = int(10e6)      # Samplerate in Hz
ts      = 1/SR
ampres  = 8192      # Amplitudenauflösung
f1      = 23e3      # untere fg des Filters
f2      = 77e3      # obere fg des Filters
f_start = 0
f_end   = 1e6
n_taps  = 1024      # Anzahl Koeffizienten
T       = 100e-6    # Dauer des Testsignals
f       = 50e3      # Frequenz des Testsignals

TRDC_freq = np.array([0.0,1,1e3,10e3,20e3,30e3,42e3,46e3,50e3,52e3,56e3,62e3,70e3,75e3,80e3,90e3,100e3,120e3,200e3,300e3])
TRDC_amp = np.array([1e-10,1e-8,1e-5,0.02,0.28,0.5,0.8,0.88,0.97,1,0.97,0.8,0.5,0.28,0.15,0.09,0.05,0.03,0.01,1e-6])

ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),n_taps)

TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
# TRDC_H = np.interp(freqs, ip_f, TRDC_H)

TRFF = np.fft.irfft(TRDC_H)

path = r'/local/master-thesis/Signale/'

signals = func.readSignalFromFile(path)


PDSIG_SP = rect_sp / TRX_H
PDSIG = np.fft.ifft(PDSIG_SP)
ORIG_SP = PDSIG_SP * TRX_H
ORIG = np.fft.ifft(ORIG_SP)
rows = 4
cols = 1

fig,ax = plt.subplots(rows,cols,figsize=(6,5))
fig.suptitle('test')
fig.subplots_adjust(hspace=0.5)

ax[0].plot(t*1e6,rect)
ax[0].grid(True)

ax[1].plot(freqs,2.0/n_taps*abs(rect_sp_shift),'r')
ax[1].plot(freqs,TRX_H,'b')
ax[1].plot(freqs,abs(PDSIG_SP),'g')
ax[1].set_xlim((0,2e5))
# ax[1].set_ylim((0,3))
ax[1].grid(True)

ax[2].plot(TRFF,lw=1)

ax[3].plot(t*1e6, ORIG[:len(t)],'b')
ax[3].plot(t*1e6, PDSIG[:len(t)],'g')
ax[3].set_xlim((0, 100))
ax[3].grid(True)

# ax[2].plot(t*1e6,TRFF[:len(t)],lw=1)

# plt.figure(2)
# plt.plot(ORIG)
