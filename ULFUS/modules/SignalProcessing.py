# -*- coding: utf-8 -*-
"""
Created on Thu Mar 26 09:48:03 2026

@author: beckeran
"""

import numpy as np
import scipy as sp

TRDC_freq   = np.array([0.0 ,1   ,100 ,1e3 ,10e3,20e3,30e3,42e3,46e3,48e3,50e3,
                        56e3,62e3,70e3,75e3,80e3,90e3,100e3,120e3,150e3,200e3,300e3])
TRDC_amp    = np.array([1e-6,1e-3,2e-2,1e-2,0.1 ,0.28,0.5 ,0.8 ,0.88,0.97, 1  ,
                        0.97,0.8 ,0.5 ,0.28,0.16,0.12,0.08 ,0.06 ,0.03 ,0.01 ,1e-6])


def norm_corr(x, y):
    
    
    # Z-Normalisierung
    x = (x - np.mean(x)) / np.std(x)
    y = (y - np.mean(y)) / np.std(y)
    
    corr = sp.signal.correlate(x, y, mode='same',method='fft') / len(x)
    
    return corr

def aScanProcessing(meta, ascan, f1, f2):
    # ---Filter-parameters---
    fd = meta['sr']/len(ascan)
    bp_low = int(f1/fd)                                                         
    bp_high= int(f2/fd)
    
    ascan_filtered=np.empty(np.shape(ascan))                            # allocate Array for filtered Signals
    ascan_env=np.empty(np.shape(ascan))                                 # allocate Array for enveloped Signals
    #---------Filter Data---------
    sos = sp.signal.butter(2,[f1,f2],                                           # calculating butterworth Filter coefficients
                           btype= 'bandpass', 
                           fs=meta['sr'],
                           output='sos') 
    
    ascan=np.array(ascan)
    ascan_filtered = sp.signal.sosfilt(sos, ascan)        # Filter signals
    # ascan_analytic = sp.signal.hilbert(np.abs(ascan_trunc))
    ascan_env = sp.signal.envelope(ascan,                 # generate envelope function of filtered signal
                                   (bp_low,bp_high),
                                   n_out=None,
                                   residual=None)
    
    ascan_filtered = np.array(ascan_filtered)
    
    
    return ascan_filtered, ascan_env

def XducerModel(signal, sig_mag, sig_freq):
    
    
    TRDC_W = np.linspace(min(sig_freq),max(sig_freq),len(sig_freq))
    ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),2048)
    TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
    TRDC_H = np.interp(TRDC_W, ip_f, TRDC_H)
    TRDC_H = sp.signal.savgol_filter(TRDC_H, window_length=len(TRDC_H)//20, polyorder=4)

    output_sp = sig_mag * TRDC_H
    output = np.fft.irfft(output_sp,len(signal),norm='ortho')
    
    pars  = (TRDC_W,TRDC_H)
    
    return output,pars

def aScanProcessingMF(meta, ascan, exc_rs, f1, f2, dist_flag):
    # ---Filter-parameters---
    fd = meta['sr']/len(ascan)
    bp_low = int(f1/fd)                                                         
    bp_high= int(f2/fd)
    
    ascan_filtered=np.empty(np.shape(ascan))                            # allocate Array for filtered Signals
    ascan_env=np.empty(np.shape(ascan))                                 # allocate Array for enveloped Signals
    #---------Filter Data---------
    sos = sp.signal.butter(2,[f1,f2],                                           # calculating butterworth Filter coefficients
                           btype= 'bandpass', 
                           fs=meta['sr'],
                           output='sos') 
    
    ascan=np.array(ascan)
    ascan_filtered = sp.signal.sosfilt(sos, ascan)        # Filter signals
    # ascan_analytic = sp.signal.hilbert(np.abs(ascan_trunc))
    ascan_env = sp.signal.envelope(ascan,                 # generate envelope function of filtered signal
                                   (bp_low,bp_high),
                                   n_out=None,
                                   residual=None)
    
    # -----Matched Filter with Normalized Correlation-----
    # Traditional correlation normalization (Pearson correlation style)
    exc_rs = np.array(exc_rs)
    ascan_filtered = np.array(ascan_filtered)
    
    exc_dist,TRDC_pars = XducerModel(exc_rs, np.fft.rfft(exc_rs),
                                     np.fft.rfftfreq(len(exc_rs),1/meta['sr']))
    autocor_exc_dist = norm_corr(exc_rs, exc_rs)
    autocor_max = max(autocor_exc_dist)
    i_autocor_max = np.where(autocor_exc_dist == autocor_max)[0][0]
    
    # Apply matched filter via full correlation (gives response at all positions)
    # Normalize by the product of vector norms (correlation coefficient normalization)
    # This yields values in range [-1, 1] for perfectly correlated signals
    if dist_flag == True:
        ascan_mf_full = sp.signal.correlate(ascan, exc_dist, mode='full')
        norm_factor = np.linalg.norm(ascan) * np.linalg.norm(exc_dist)
        
    else:
        ascan_mf_full = sp.signal.correlate(ascan, exc_rs, mode='full')
        norm_factor = np.linalg.norm(ascan) * np.linalg.norm(exc_rs)
    
    if norm_factor > 0:
       ascan_mf_full = ascan_mf_full / norm_factor
    
    # Trim correlation output to match ascan length
    # The output of full correlation is 2*N-1 long, center it on the A-scan
    start_idx = (len(ascan_mf_full) - len(ascan)) // 2 + i_autocor_max
    ascan_mf = ascan_mf_full[start_idx:start_idx + len(ascan)]
    
    ascan_mf_env = sp.signal.envelope(ascan_mf,                 # generate envelope function of matched Filter output
                                   (bp_low,bp_high),
                                   n_out=None,
                                   residual=None)
    
    return ascan_filtered, ascan_env, ascan_mf ,ascan_mf_env