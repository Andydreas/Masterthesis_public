# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 12:04:57 2025

@author: beckeran

last edit: 01.07.26

"""
'''Signal processing'''


import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

TRDC_freq   = np.array([0.0  ,1.0  ,2.0  ,5.0 ,10.0,100.0,500.0,1e3 ,10e3,15e3,20e3,31e3,40e3,42e3,46e3,48e3,50e3,56e3,62e3,71e3,75e3,78e3,80e3,85e3,90e3,100e3,120e3,150e3,200e3,250 ,300e3])
TRDC_amp    = np.array([1e-12,1e-11,1e-10,1e-9,1e-7,1e-4 ,1e-2 ,0.01,0.04,0.18,0.28,0.5 ,0.67,0.8 ,0.88,0.97, 1  ,0.97,0.8 ,0.5 ,0.28,0.2 ,0.16,0.1 ,0.08,0.04 ,0.04 ,0.02 ,0.01 ,1e-6,1e-12])


def fft(signal,sr):
    '''FFT of signal'''
    yf = sp.fft.fft(signal, norm="ortho")
    xf = sp.fft.fftfreq(len(signal), 1/sr)
    yf_dB = 10*np.log10(abs(yf))
    
    return yf_dB, yf, xf

def buttfilter(signal, sr, f1, f2):
    filtered=np.empty(np.shape(signal))
    #Filter Data
    sos = sp.signal.butter(2, Wn=[f1, f2], btype= 'bandpass', fs=sr, output='sos')
    filtered = sp.signal.sosfilt(sos, signal)
    w,h   = sp.signal.sosfreqz(sos=sos,fs=sr) 
    return filtered

def matched_filter_whitened(meas, exc):

    eps=1e-6
    X = np.fft.fft(exc, n=len(meas))
    Y = np.fft.fft(meas)
    H = np.conj(X) / (np.abs(X)**2 + eps)
    S = Y * H
    s = np.fft.ifft(S)
    
    
    return np.real(s)

def norm_corr(meas, exc):
    
    corr = sp.signal.correlate(meas, exc, mode='same',method='fft')
    corr /= (np.linalg.norm(exc) * np.linalg.norm(meas))
    
    return corr

def matched_filter(meas, exc):
    
    exc_pad = np.zeros(len(meas))
    exc_pad[:len(exc)] = exc
    X = np.fft.fft(exc_pad)
    Y = np.fft.fft(meas)
    H = np.conj(X)
    S = Y * H
    s = np.fft.ifft(S,norm='backward')
    s /= (np.linalg.norm(exc) * np.linalg.norm(meas))
    
    return np.real(s)
    

def XducerModel(signal, sig_mag, sig_freq):
    
    
    TRDC_W = np.linspace(min(sig_freq),max(sig_freq),len(sig_freq))
    ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),2048)
    TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
    TRDC_H = np.interp(TRDC_W, ip_f, TRDC_H)
    TRDC_H = sp.signal.savgol_filter(TRDC_H, window_length=8, polyorder=3,mode='nearest')
    TRDC_H /= max(TRDC_H)
    TRDC_W +=1.3e3
    # output_sp = sig_mag * TRDC_H
    # output = np.fft.irfft(np.fft.ifftshift(output_sp),len(signal),norm='ortho')
    trf = np.fft.fftshift(np.fft.irfft(np.fft.ifftshift(TRDC_H),len(signal),norm='ortho'))
    # trf/=max(trf)
    # plt.plot(trf)
    output = np.convolve(signal, trf, mode='same')
    output/=max(output)
    output*=max(signal)
    
    pars  = (TRDC_W,TRDC_H)
    
    return output,pars

def XducerPD(signal, sig_mag, sig_freq):
    
    TRDC_W = np.linspace(min(sig_freq),max(sig_freq),len(sig_freq))
    ip_f = np.linspace(min(TRDC_freq),max(TRDC_freq),2048)
    TRDC_H = np.interp(ip_f, TRDC_freq, TRDC_amp)
    TRDC_H = np.interp(TRDC_W, ip_f, TRDC_H)
    TRDC_H = sp.signal.savgol_filter(TRDC_H, window_length=8, polyorder=3,mode='nearest')
    TRDC_H /= max(TRDC_H)
    TRDC_W +=1.3e3
    
    TRDC_H_inv = (np.copy(TRDC_H))
    TRDC_H_inv[1] = TRDC_H_inv[-1]
    TRDC_H_inv = 10/(TRDC_H_inv+1)
    TRDC_H_inv-=min(TRDC_H_inv)
    TRDC_H_inv+=1
    TRDC_H_inv[np.where(TRDC_W==0)]=0.0
    # TRDC_H_inv[np.where(np.isclose(TRDC_W,500e3,atol=10)==True)[0][0]:]=0.0
    TRDC_H_inv /= max(TRDC_H_inv)
    TRDC_H_inv = sp.signal.savgol_filter(TRDC_H_inv, window_length=8, polyorder=3,mode='nearest')
    
    print(min(TRDC_H_inv))

    TRDC_trf = np.fft.fftshift(np.fft.irfft(np.fft.ifftshift(TRDC_H),len(signal),norm='ortho'))
    TRDC_trf/= max(TRDC_trf)*100
    TRDC_trf_inv = np.fft.fftshift(np.fft.irfft(np.fft.ifftshift(TRDC_H_inv),len(signal),norm='ortho'))
    TRDC_trf_inv/= max(TRDC_trf_inv)*100

    # plt.plot(TRDC_W,TRDC_H_inv)
    # plt.grid(True,which='both')
    # plt.xlim(-10e3,200e3)
    # plt.show()
    # plt.plot(TRDC_trf_inv)
    # plt.show()
    
    pars  = (TRDC_W,TRDC_H_inv)
    
    # output_sp = sig_mag * TRDC_H
    # output = np.fft.irfft(np.fft.ifftshift(output_sp),len(signal),norm='backward')
    output = np.convolve(signal, TRDC_trf_inv, mode='same')
    # output/= (np.linalg.norm(signal) * np.linalg.norm(TRDC_trf_inv))
    # output*=max(signal)
    
    return output,pars

def norm_div(divident,divisor):
    mean1 = np.mean(divident)
    std_dev1 = np.std(divident)
    divident = (divident - mean1) / std_dev1
    
    mean2 = np.mean(divisor)
    std_dev2 = np.std(divisor)
    divisor = (divisor - mean2) / std_dev2
    
    quotient = divident/divisor

    return quotient

def Peak_find_helper(signal, ROI, t, dist, height):
    """This function returns the values and times of peaks in the ROI of the signal
    Input: signal-array,(ROI-begin,ROI-end) [µs],
    Output: [(peakvals, ROI_peaks, peakvals_neg, ROI_peaks_neg),(signal_peak,t_sign_max)]"""
    t1_ROI=ROI[0]
    t2_ROI=ROI[1]
    if t1_ROI < 0.0:
        t1_ROI=0.0
    i_t1 = np.where(np.isclose(t,t1_ROI,atol=1e-7))[0][0]
    i_t2 = np.where(np.isclose(t,t2_ROI,atol=1e-7))[0][0]
    ROI_max = max(signal[i_t1:i_t2])
    ROI_min = min(signal[i_t1:i_t2])
    if abs(ROI_max) > abs(ROI_min):
        ROI_peak = ROI_max
    else:
        ROI_peak = ROI_min
    
    i_sign_max = np.where(np.isclose(signal[i_t1:i_t2],ROI_peak))[0][0]
    i_sign_max+=i_t1
    signal_peak = signal[i_sign_max]
    t_sign_max = t[i_sign_max]*1e6
    
    #=========================
    # peak finding
    #=========================
    ROI_peaks,ROI_peaks_props = sp.signal.find_peaks(signal[i_t1:i_t2], distance=dist,height=height)
    ROI_peaks+=i_t1
    ROI_peaks=ROI_peaks[np.where(np.isclose(ROI_peaks,i_sign_max,atol=150))[0][0]-1:np.where(np.isclose(ROI_peaks,i_sign_max,atol=150))[0][0]+2]
    
    ROI_peaks_neg,ROI_peaks_neg_props = sp.signal.find_peaks(-signal[i_t1:i_t2],distance=dist,height=height)
    ROI_peaks_neg+=i_t1
    if (min(ROI_peaks_neg)<i_sign_max):
        ROI_peaks_neg=ROI_peaks_neg[np.where(ROI_peaks_neg<i_sign_max)[0][-1]:(np.where(ROI_peaks_neg>i_sign_max)[0][0])+1]
    else:
        ROI_peaks_neg=ROI_peaks_neg[np.where(ROI_peaks_neg==i_sign_max)[0][0]:(np.where(ROI_peaks_neg>i_sign_max)[0][0])+1]

    
    return (signal[ROI_peaks], t[ROI_peaks], signal[ROI_peaks_neg], t[ROI_peaks_neg]),(signal_peak,t_sign_max)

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