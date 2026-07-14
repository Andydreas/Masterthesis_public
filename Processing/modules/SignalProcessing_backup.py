# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 12:04:57 2025

@author: beckeran
"""

'''reading Data from files'''

import os
from modules.readTrc import Trc
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

TRDC_freq   = np.array([0.0 ,1   ,100 ,1e3 ,10e3,20e3,30e3,42e3,46e3,48e3,50e3,
                        56e3,62e3,70e3,75e3,80e3,90e3,100e3,120e3,150e3,200e3,300e3])
TRDC_amp    = np.array([1e-6,1e-3,2e-2,1e-2,0.1 ,0.28,0.5 ,0.8 ,0.88,0.97, 1  ,
                        0.97,0.8 ,0.5 ,0.28,0.16,0.12,0.08 ,0.06 ,0.03 ,0.01 ,1e-6])


def read_data_asdfile(path,fName,meta):
    os.chdir(path)
    file = open(fName)
    content = file.readlines()
    
    for i in range(len(content)):
        dataline_prefix = 'data ='
        SRline_prefix = 'downsampling ='
        if content[i].startswith(dataline_prefix):
            #print(['line is', i])
            data_line = i
        if content[i].startswith(SRline_prefix):
            #print(['line is', i])
            SR_line = i
    
    SR = content[SR_line]
    SR = 240e6/(float((SR.replace(SRline_prefix,'').replace('"', ''))))
    
    Data = content[data_line]
    dataprefix = Data.partition(">")[0]+Data.partition(">")[1]
    # cut out Data from line content
    Data = Data.removeprefix(dataprefix)
    Data = Data.replace('"', '')
    Data = Data.split()
    #convert Data from str to int
    Data = list(map(int,Data))
    '''scaling Data to %BSH'''
    for i, x in enumerate(Data):
        Data[i] = (x/meta["max_BSH"])*100
    
    
    return Data, SR

def read_data_txtfile(path,fName):
    os.chdir(path)
    content = np.loadtxt(
        fName,
        delimiter=",",   
        skiprows=5   
    )
    
    values = content[:,1]
    t = content[:,0]
    t_off=t[0]
    t-=t_off
    
    exc_SR = len(t)/max(t)
    
    return values, t, exc_SR
    
def fft(signal,sr):
    '''FFT of signal'''
    yf = sp.fft.fft(signal, norm="ortho")
    xf = sp.fft.fftfreq(len(signal), 1/sr)
    yf_dB = 10*np.log10(abs(yf))
    
    return yf_dB, yf, xf

def read_data_trcfile(path,fName):
    
    trc = Trc()
    os.chdir(path)
    datX, datY, d = trc.open(fName)
    t_u = d["HORIZ_INTERVAL"]
    t_off = d["HORIZ_OFFSET"] 
    SR= round(1/t_u,0)
    #let TimeData begin at actual 0s
    datX = datX+abs(datX[0])
    datY = list(datY)

    return datY, SR, t_u, t_off


def buttfilter(signal, sr, f1, f2):
    filtered=np.empty(np.shape(signal))
    #Filter Data
    sos = sp.signal.butter(2, Wn=[f1, f2], btype= 'bandpass', fs=sr, output='sos')
    filtered = sp.signal.sosfilt(sos, signal)
    w,h   = sp.signal.sosfreqz(sos=sos,fs=sr) 
    return filtered

def XducerModel(signal, sig_mag, sig_freq):
    
    
    TRDC_W = np.linspace(min(sig_freq),max(sig_freq),len(sig_freq))
    ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),2048)
    TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
    TRDC_H = np.interp(TRDC_W, ip_f, TRDC_H)
    TRDC_H = sp.signal.savgol_filter(TRDC_H, window_length=len(TRDC_H)//100, polyorder=4)

    output_sp = sig_mag * TRDC_H
    output = np.fft.irfft(output_sp,len(signal),norm='ortho')
    
    pars  = (TRDC_W,TRDC_H)
    
    return output,pars

def XducerPD(signal, sig_mag, sig_freq):
    
    TRDC_W = np.linspace(min(sig_freq),max(sig_freq),len(sig_freq))
    ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),2048)
    TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
    TRDC_H = np.interp(TRDC_W, ip_f, TRDC_H)
    TRDC_H = sp.signal.savgol_filter(TRDC_H, window_length=18, polyorder=4)
    TRDC_H/= max(TRDC_H)
    
    TRDC_inv = (np.copy(TRDC_H))
    TRDC_inv[1] = TRDC_inv[-1]
    TRDC_inv = 20/(TRDC_inv+1)
    TRDC_inv-=min(TRDC_inv)
    TRDC_inv+=1
    TRDC_inv[np.where(TRDC_W==0)]=0.0
    print(min(TRDC_inv))
    plt.plot(TRDC_W,TRDC_inv)
    plt.grid(True,which='both')
    plt.xlim(-10e3,200e3)
    TRDC_trf = np.fft.ifft(TRDC_H,len(signal),norm='ortho')
    
    return TRDC_trf, TRDC_H, TRDC_W

def norm_div(divident,divisor):
    mean1 = np.mean(divident)
    std_dev1 = np.std(divident)
    divident = (divident - mean1) / std_dev1
    
    mean2 = np.mean(divisor)
    std_dev2 = np.std(divisor)
    divisor = (divisor - mean2) / std_dev2
    
    quotient = divident/divisor

    return quotient

'''detect peak in ROI'''
# i_peak_ROI, = np.where(np.isclose(Data_ROI, max(Data_ROI)))
# i_peak_ROI = i_peak_ROI[0]
# peak_ROI = Data_ROI[i_peak_ROI]
# t_peak = t_ROI[i_peak_ROI]

'''FFT of ROI'''
# yf = abs(sp.fft.rfft(Data_ROI,norm='forward'))
# xf = sp.fft.rfftfreq(len(Data_ROI), i_t)*1e-3
# yf_dB = 20*np.log10(yf)

'''FFT ROI for SNR'''
# f1_ROI = 200
# f2_ROI = 600
# i_f1, = np.where(np.isclose(xf,f1_ROI))[0]
# i_f2, = np.where(np.isclose(xf,f2_ROI))[0]
# yf_ROI = yf[i_f1:i_f2]
# f_ROI = xf[i_f1:i_f2]


'''Correlation'''
def norm_corr(x, y):
    
    x = np.array(x)
    x /= max(x)
    y = np.array(y)
    y /= max(y)
    
    # Z-Normalisierung
    x = (x - np.mean(x)) / np.std(x)
    y = (y - np.mean(y)) / np.std(y)
    
    corr = sp.signal.correlate(x, y, mode='same') / len(x)
    
    return corr

def fft(signal,sr):
    '''FFT of signal'''
    yf = sp.fft.rfft(signal, norm="ortho")
    xf = sp.fft.rfftfreq(len(signal), 1/sr)
    yf_dB = 10*np.log10(yf)
    
    return yf_dB, yf, xf

def ascanfilter(signal,f1,f2,sr):
    signal=np.array(signal)
    sos = sp.signal.butter(3,[f1,f2],
                           btype= 'bandpass', 
                           fs=sr,
                           output='sos') 
    sign_flt = sp.signal.sosfilt(sos, signal)        # Filter signals)
    
    return sign_flt


'''plotting'''
def subpltPos(rows,cols):
    start=1
    end=cols
    pos=[]
    for n in range(rows):

        pos.append((start,end))
        start=end+1
        end=start+cols-1
        
    return pos