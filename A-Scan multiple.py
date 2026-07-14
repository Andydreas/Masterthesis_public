# -*- coding: utf-8 -*-

"""
Created on Mon Aug 19 2024
last edit: 01.07.26

@author: beckeran

"""


import os
import platform
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
if platform.system()=="Windows":
    os.chdir(r'C:\Users\Beckeran\OneDrive - htwsaar.de\Master\Python\ULFUS')
else:
    os.chdir(r'/local/master-thesis/Python/ULFUS')
import modules.filehandling as fh
import modules.datahandling as dh
import modules.SignalProcessing as prc
import modules.plthandling as ph
import modules.analysistools as at

"""Parameters"""
start       = int(0000)
end         = int(10000)
f1          = 20e3                #untere Grenzfrequenz Bandpass
f2          = 80e3                #obere Grenzfrequenz
#Signal ROI
t11_ROI      = 400
t12_ROI      = 580
#repeat echo ROI
t21_ROI      = 700
t22_ROI      = 800
#total noise window
t31_ROI      = 600
t32_ROI      = 900
#electric noise window
t41_ROI      = 50
t42_ROI      = 350
Trig_delay  = 1.85 #delay from trigger to excitation in µs
Trdc_delay = 0.9 #delay from excitation start to excitation by protection in transducer in µs

"""Settings"""

Gain_corr_flag= "n"             # y --> gain normalisation; n --> no gain correcto

#Path to Folder with Measurements
if platform.system()=="Windows":
    path= r'C:\Users\Beckeran\OneDrive - htwsaar.de\Master\Messungen\Brückenteil'
else:
    path= '/local/master-thesis/Messungen/Brückenteil'
asd_fnames, cwi_fnames, txt_fNames = fh.getFilenames(path)
print(asd_fnames)

filenrs = (1,14,17,21,31,39,48)
heights = (450,450,450,450,450,450,420)
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#17becf'] 
snrs_el = np.zeros(len(filenrs))
snrs_total = np.zeros(len(filenrs))
t_peaks = np.zeros(len(filenrs))
amps = np.zeros(len(filenrs))
i=0

for filenr in filenrs:
    file = asd_fnames[filenr]
    meta, data = fh.getASDdata(file)
    # meta, data = fh.getMAUSTXTdata(file)
    # a_scan = dh.asd2ascan(meta, data, start, end)
    data=np.array(data)
    # meta['sr']= 40e6/(int(prm[19])+2)
    meta['sr']= 10e6
    # meta['n_s']=int(prm[25])
    meta['n_s']=int(8000)
    meta['bsh']=8192
    gain=meta['gain']+40
    data=np.array(data)
    # data*=int(10**(10/20))
    ascan_filtered, ascan_env = prc.aScanProcessing(meta, data, f1, f2)
    
    t=np.arange(0,len(data)/meta['sr'],1/meta['sr'])*1e6
    
    # plt.plot(t,data)
    # plt.grid()
    # plt.xlim(00,1000)
    # plt.show()
    # plt.close()
    # %%
    '''ROI'''
    i_t11, = np.where(np.isclose(t,t11_ROI))[0]
    i_t12, = np.where(np.isclose(t,t12_ROI))[0]
    Data_ROI1 = data[i_t11:i_t12]
    t1_ROI = t[i_t11:i_t12]
    
    i_t21, = np.where(np.isclose(t,t21_ROI))[0]
    i_t22, = np.where(np.isclose(t,t22_ROI))[0]
    Data_ROI2 = data[i_t21:i_t22]
    t2_ROI = t[i_t21:i_t22]
    
    i_t31, = np.where(np.isclose(t,t31_ROI))[0]
    i_t32, = np.where(np.isclose(t,t32_ROI))[0]
    Data_ROI3 = data[i_t31:i_t32]
    t3_ROI = t[i_t31:i_t32]
    
    i_t41, = np.where(np.isclose(t,t41_ROI))[0]
    i_t42, = np.where(np.isclose(t,t42_ROI))[0]
    Data_ROI4 = data[i_t41:i_t42]
    t4_ROI = t[i_t41:i_t42]
    
    '''detect peak in ROI'''
    i_peak_ROI1 = np.where(np.isclose(Data_ROI1, max(Data_ROI1)))[0]
    i_peak_ROI1 = i_peak_ROI1[0]
    t1_peak = t1_ROI[i_peak_ROI1]
    
    i_peak_ROI2 = np.where(np.isclose(Data_ROI2, max(Data_ROI2)))[0]
    i_peak_ROI2 = i_peak_ROI2[0]
    t2_peak = t2_ROI[i_peak_ROI2]
    
    '''detect 0 before peak'''
    # i_zero_ROI = np.where(np.isclose(Data_ROI, 0,atol=10))[0]
    # zero_ROI = Data_ROI[i_zero_ROI[0]]
    # t_zero = t_ROI[i_zero_ROI[1]]
    
    # ROI1_peaks,ROI1_peak_props = sp.signal.find_peaks(abs(ascan_filtered[i_t11:i_t12]))
    ROI1_peaks,ROI1_peak_props = sp.signal.find_peaks(abs(data[i_t11:i_t12]),height=heights[i])
    ROI1_peaks+=i_t11
    # ROI1_peak=ROI1_peaks[np.argmax(abs(ascan_filtered[ROI1_peaks]))]
    ROI1_peak=ROI1_peaks[np.argmax(abs(data[ROI1_peaks]))]
    t_peak_ROI1= t[ROI1_peak]
    t_peaks[i] = t[ROI1_peaks[0]]
    
    # ROI2_peaks,ROI2_peak_props = sp.signal.find_peaks(abs(ascan_filtered[i_t21:i_t22]))
    ROI2_peaks,ROI2_peak_props = sp.signal.find_peaks(data[i_t21:i_t22])
    ROI2_peaks+=i_t21
    ROI2_peak = ROI2_peaks[np.argmax(abs(data[ROI2_peaks]))]
    t_peak_ROI2= t[ROI2_peak]
    
    signal_peak = abs((data[ROI1_peak]))/meta['bsh']
    noise_peak = abs(data[ROI2_peak])/meta['bsh']
    noise_total_rms = np.sqrt(np.mean(np.square(data[i_t31:i_t32]/meta['bsh'])))
    noise_el_rms = np.sqrt(np.mean(np.square(data[i_t41:i_t42]/meta['bsh'])))
    snrs_total[i] = np.round(10*np.log10(abs(signal_peak)/(noise_total_rms)),decimals=2)
    snrs_el[i] = np.round(10*np.log10(abs(signal_peak)/(noise_el_rms)),decimals=2)
    snr_peak = np.round(10*np.log10(abs(signal_peak)/(noise_peak)),decimals=2)
    
    amps[i] = signal_peak*100
    
    t_peak_ROI2= t[ROI2_peak]
    TOF = np.round(t_peak_ROI1-Trig_delay-Trdc_delay,decimals=1)
    # TOF = np.round((t_peak_ROI2-t_peak_ROI1)/2,decimals=2)
    # TOF = 'NA'
    delta_t = np.round(t_peak_ROI2 - t_peak_ROI1, 3)
    
    # ph.plotAscansASD(meta, ascan_filtered, t, start, end, file.removeprefix(path).removesuffix('.asd'), 'b',)
    ph.plotAscansASD(meta, data, t, start, end, file.removesuffix('.asd').replace('_',' '), colors[i])
    # plt.vlines(t_peaks[i],-100,+100,color=colors[i],linestyle=':',linewidth=1.5,label='1st peak') # LINE for 1st peak
    # ph.plotAscansASD(meta, ascan_env, t, start, end, file.removeprefix(path).removesuffix('.asd'), 'r',)
    # plt.vlines(t_peak_ROI1,-100,100, color='g',linestyle=':')
    
    # plt.annotate('', xy=(t11_ROI,-95), xytext=(t12_ROI,-95), arrowprops=dict(arrowstyle='<->',color='darkorange'))
    # plt.text(t11_ROI+(t12_ROI-t11_ROI)//2,-94,'ROI',ha='center',fontsize='small',color='darkorange')
    
    # plt.vlines(t_peaks[i],-100,+100,color='salmon',linestyle=':',linewidth=1.5,label='1st peak') # LINE for 1st peak
    # plt.vlines((t11_ROI,t12_ROI),-100,100, color='g',linestyle='--', lw=1.2, label='ROI $S$')
    # plt.vlines((t31_ROI,t32_ROI),-100,100, color='orchid',linestyle='--', lw=1.2, label='ROI $N_{total}$')
    # plt.vlines((t41_ROI,t42_ROI),-100,100, color='coral',linestyle='--', lw=1.2, label='ROI $N_{el}$')
    # plt.legend(loc='upper right',fontsize=11)
    # plt.annotate('', xy=(t11_ROI,-95), xytext=(t12_ROI,-95), arrowprops=dict(arrowstyle='<->',color='g'))
    # plt.annotate('', xy=(t31_ROI,-95), xytext=(t32_ROI,-95), arrowprops=dict(arrowstyle='<->',color='orchid'))
    # plt.annotate('', xy=(t41_ROI,-95), xytext=(t42_ROI,-95), arrowprops=dict(arrowstyle='<->',color='coral'))
    

    # plt.text(991,-96,f"gain = {gain} dB\n1st peak @ {np.round(t_peaks[i],decimals=2)} µs\nTOF = {TOF} µs\n$SNR_{{total}}$ = {snrs_total[i]} dB\n$SNR_{{el}}$ = {snrs_el[i]} dB", 
    #          color='black',fontsize=11,bbox=dict(facecolor='white'),va='bottom',ha='right')
    # fig = plt.gcf()
    # fig.savefig(path+'/Auswertung/'+file.removesuffix('.asd').replace('_',' ')+'.png', format='png',bbox_inches='tight')

    i+=1
    
plt.vlines(t_peaks,-100,+100,color='red',linestyle=':',linewidth=1.5,label='1st peak')    
plt.vlines((t11_ROI,t12_ROI),-100,100, color='g',linestyle='--', lw=1.2, label='ROI $S$')
plt.vlines((t31_ROI,t32_ROI),-100,100, color='orchid',linestyle='--', lw=1.2, label='ROI $N_{total}$')
plt.vlines((t41_ROI,t42_ROI),-100,100, color='coral',linestyle='--', lw=1.2, label='ROI $N_{el}$')
plt.legend(loc='upper right',fontsize=11)
plt.annotate('', xy=(t11_ROI,-95), xytext=(t12_ROI,-95), arrowprops=dict(arrowstyle='<->',color='g'))
plt.annotate('', xy=(t31_ROI,-95), xytext=(t32_ROI,-95), arrowprops=dict(arrowstyle='<->',color='orchid'))
plt.annotate('', xy=(t41_ROI,-95), xytext=(t42_ROI,-95), arrowprops=dict(arrowstyle='<->',color='coral'))

avg_peak =      np.round(np.mean(t_peaks),decimals=1)
avg_snr_el =    np.round(np.mean(snrs_el),decimals=1)
avg_snr_total = np.round(np.mean(snrs_total),decimals=1)
var_amp =       np.round(np.std(amps),decimals=1)
var_snr_el =    np.round(np.std(snrs_el),decimals=1)
var_snr_total = np.round(np.std(snrs_total),decimals=1)
var_t_peak =    np.round(np.std(t_peaks),decimals=1)

plt.text(991, -96, f"Abweichungen\n$σ_{{Ampl.}}$ = {var_amp} dB\n$σ_{{1st peak}}$ = {var_t_peak} µs\n$σ_{{SNR_{{total}}}}$ = {var_snr_total} dB\n$σ_{{SNR_{{el}}}}$ = {var_snr_el} dB", 
         color='black', fontsize=11, bbox=dict(facecolor='white'), va='bottom', ha='right')

fig = plt.gcf()
plt.show()
fig.savefig(path+'/Auswertung/'+'overlay for deviation'+'.png', format='png',bbox_inches='tight')



print(f'snr with combined noise:{snrs_total} dB')
print(f'snr with electronic noise:{snrs_el} dB')
print(f'time of 1st peaks {t_peaks} µs')
print(f'amplitudes {amps} %BSH')
print(f'average of peak height {avg_peak} dB')
print(f'average of electric snr {avg_snr_el} dB')
print(f'average of total snr {avg_snr_total}')
np.savetxt('Metrics.txt',(snrs_el,snrs_total,t_peaks,avg_snr_el,avg_snr_el,avg_snr_total) )
