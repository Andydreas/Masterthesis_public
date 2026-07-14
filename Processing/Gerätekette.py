# -*- coding: utf-8 -*-
"""
Created on Fri Feb 20 10:13:32 2026

@author: beckeran
"""

import os
# os.chdir(r"/local/master-thesis/Python/Korrelation/")

import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
import modules.FileHandling as fh
import modules.SignalProcessing as prc
import modules.PlotTools as pltt

plt.close()

signals=dict()
lim=np.zeros(6)
space=np.zeros(2)
dist=22000
'''set True if you want to save the figure from plot'''
save_signal = True

'''enter Path and filename of waveforms to be correlated'''
signal_path = r'/local/master-thesis/Messungen/Verzerrungsmessung Gerätekette/Chirp/'
img_path = signal_path+"/Auswertung/"

os.chdir(signal_path)
dircontent = os.listdir(signal_path)
filenames = list()
for i in range(len(dircontent)):
    if dircontent[i].endswith('.txt'):
        filenames.append(dircontent[i])



for fName in filenames:
    signal,t,t_offset,sr = fh.read_data_txtfile(signal_path,fName)
    magn_db,magn,f = prc.fft(signal,sr)
    t*=1e6
    t-=min(t)
    cor_sig = prc.norm_corr(signal, signal)

    ROI = (t[len(signal)//2]-t[len(signal)//4],t[len(signal)//2]+t[len(signal)//4])
    
    peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(cor_sig, ROI, t, dist)
    if max(signal)<4.5:
        lim[0],lim[1]=-4,4
        lim[2],lim[3]=10,30
        space[0],space[1]=2.5,1.25
    elif max(signal)<8:
        lim[0],lim[1]=-8,8
        lim[2],lim[3]=10,30
        space[0],space[1]=4,2
    elif max(signal)<100:
        lim[0],lim[1]=-110,110
        lim[2],lim[3]=20,40
        space[0],space[1]=50,25
    elif max(signal)<200:
        lim[0],lim[1]=-210,210
        lim[2],lim[3]=30,45
        space[0],space[1]=100,50
    else:
        lim[0],lim[1]=-250,250
        lim[2],lim[3]=30,45
        space[0],space[1]=100,50
    
    lim[4],lim[5]=-75,75
    peaks[1][:]=peaks[1][:]-(max(t)/2)
    peaks[3][:]=peaks[3][:]-(max(t)/2)
    fig = pltt.GenSignalSubplots(fName.removesuffix('.txt') ,signal, cor_sig, lim, space, peaks ,magn_db,f,t)
    if save_signal==True:
        fig.savefig(img_path+fName.removesuffix('.txt')+".png",bbox_inches='tight')