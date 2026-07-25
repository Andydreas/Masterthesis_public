#-*- coding: utf-8 -*-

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
t11_ROI      = 60
t12_ROI      = 150
#repeat echo ROI
t21_ROI      = 220
t22_ROI      = 300
#total noise window
t31_ROI      = 400
t32_ROI      = 750
#electric noise window
t41_ROI      = 10
t42_ROI      = 50
Trig_delay  = 1.85 #delay from trigger to excitation in µs
Trdc_delay = 0.9 #delay from excitation start to excitation by protection in transducer in µs

"""Settings"""

Gain_corr_flag= "n"             # y --> gain normalisation; n --> no gain correcto

#Path to Folder with Measurements
if platform.system()=="Windows":
    path= r'C:\Users\Beckeran\OneDrive - htwsaar.de\Master\Messungen\Brückenteil'
else:
    path= '/local/master-thesis/Messungen/Granittisch_Transmission/'
asd_fnames, cwi_fnames, txt_fNames = fh.getFilenames(path)
print(asd_fnames)
file = asd_fnames[3]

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

plt.plot(t,data)
plt.grid()
plt.xlim(00,1000)
plt.show()
plt.close()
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
ROI1_peaks,ROI1_peak_props = sp.signal.find_peaks(abs(data[i_t11:i_t12]),height=400)
ROI1_peaks+=i_t11
# ROI1_peak=ROI1_peaks[np.argmax(abs(ascan_filtered[ROI1_peaks]))]
ROI1_peak=ROI1_peaks[np.argmax(abs(data[ROI1_peaks]))]
t_peak_ROI1= t[ROI1_peak]
t_1stpeak_ROI1 = t[ROI1_peaks[0]]

# ROI2_peaks,ROI2_peak_props = sp.signal.find_peaks(abs(ascan_filtered[i_t21:i_t22]))
ROI2_peaks,ROI2_peak_props = sp.signal.find_peaks(data[i_t21:i_t22])
ROI2_peaks+=i_t21
ROI2_peak = ROI2_peaks[np.argmax(abs(data[ROI2_peaks]))]
t_peak_ROI2= t[ROI2_peak]

signal_peak = abs((data[ROI1_peak]))/meta['bsh']
noise_peak = abs(data[ROI2_peak])/meta['bsh']
noise_total_rms = np.sqrt(np.mean(np.square(data[i_t31:i_t32]/meta['bsh'])))
noise_el_rms = np.sqrt(np.mean(np.square(data[i_t41:i_t42]/meta['bsh'])))
snr_total = np.round(10*np.log10(abs(signal_peak)/(noise_total_rms)),decimals=2)
snr_el = np.round(10*np.log10(abs(signal_peak)/(noise_el_rms)),decimals=2)
snr_peak = np.round(10*np.log10(abs(signal_peak)/(noise_peak)),decimals=2)


print(f'snr with combined noise:{snr_total} dB')
print(f'snr with electronic noise:{snr_el} dB')

t_peak_ROI2= t[ROI2_peak]
TOF = np.round(t_peak_ROI1-Trig_delay-Trdc_delay,decimals=2)
# TOF = np.round((t_peak_ROI2-t_peak_ROI1)/2,decimals=2)
# TOF = 'NA'
delta_t = np.round(t_peak_ROI2 - t_peak_ROI1, 3)

# ph.plotAscansASD(meta, ascan_filtered, t, start, end, file.removeprefix(path).removesuffix('.asd'), 'b',)
ph.plotAscansASD(meta, data, t, start, end, file.removesuffix('.asd').replace('_',' '), 'dodgerblue',)
# ph.plotAscansASD(meta, ascan_env, t, start, end, file.removeprefix(path).removesuffix('.asd'), 'r',)
# plt.vlines(t_peak_ROI1,-100,100, color='g',linestyle=':')

# plt.annotate('', xy=(t11_ROI,-95), xytext=(t12_ROI,-95), arrowprops=dict(arrowstyle='<->',color='darkorange'))
# plt.text(t11_ROI+(t12_ROI-t11_ROI)//2,-94,'ROI',ha='center',fontsize='small',color='darkorange')

'---------------Peaks---------------'

plt.vlines((t_peak_ROI1,t_peak_ROI2),-100,100, color='r', linestyle='--',linewidth=1,alpha=1)
plt.annotate('', xy=(t_peak_ROI1,-90), xytext=(t_peak_ROI2,-90), arrowprops=dict(arrowstyle='<->',color='red'))
plt.text(t_peak_ROI1+((t_peak_ROI2-t_peak_ROI1)/2),-88,'TOF',fontsize='small',color='red',ha='center')

'---------------ROI1---------------'
# plt.vlines((t11_ROI,t12_ROI),-100,100, color='g',linestyle=':',alpha=1,label="ROI1")
# plt.text(t11_ROI+0.5*(t12_ROI-t11_ROI),-95,"ROI1", color='g',fontsize='small',ha='center')
'---------------ROI2---------------'
# plt.vlines((t21_ROI,t22_ROI),-100,100, color='darkorange',linestyle=':',alpha=1,label="ROI2")
# plt.text(t21_ROI+0.5*(t22_ROI-t21_ROI),-95,"ROI2", color='darkorange',fontsize='small',ha='center')
# plt.vlines(t_1stpeak_ROI1,-100,+100,color='salmon',linestyle=':',linewidth=1.5,label='1st peak') # LINE for 1st peak
plt.vlines((t11_ROI,t12_ROI),-100,100, color='g',linestyle='--', lw=1.2, label='ROI $S$')
plt.vlines((t31_ROI,t32_ROI),-100,100, color='orchid',linestyle='--', lw=1.2, label='ROI $N_{total}$')
plt.vlines((t41_ROI,t42_ROI),-100,100, color='coral',linestyle='--', lw=1.2, label='ROI $N_{el}$')
plt.legend(loc='upper right',fontsize=11)
plt.annotate('', xy=(t11_ROI,-95), xytext=(t12_ROI,-95), arrowprops=dict(arrowstyle='<->',color='g'))
plt.annotate('', xy=(t31_ROI,-95), xytext=(t32_ROI,-95), arrowprops=dict(arrowstyle='<->',color='orchid'))
plt.annotate('', xy=(t41_ROI,-95), xytext=(t42_ROI,-95), arrowprops=dict(arrowstyle='<->',color='coral'))
plt.text(991,-96,f"gain = {gain} dB\n1st peak @ {np.rint(t_1stpeak_ROI1).astype(int)} µs\nTOF = {np.rint(delta_t).astype(int)} µs\n$SNR_{{total}}$ = {np.rint(snr_total).astype(int)} dB\n$SNR_{{el}}$ = {np.rint(snr_el).astype(int)} dB", 
         color='black',fontsize=11,bbox=dict(facecolor='white'),va='bottom',ha='right')

# plt.text(991,-96,f"gain = {gain} dB\n1st peak @ {np.rint(t_1stpeak_ROI1).astype(int)} µs\n$SNR_{{total}}$ = {np.rint(snr_total).astype(int)} dB\n$SNR_{{el}}$ = {np.rint(snr_el).astype(int)} dB", 
#          color='black',fontsize=11,bbox=dict(facecolor='white'),va='bottom',ha='right')
fig = plt.gcf()
plt.show()
inp = input('save signal [n/y]:')
if inp == 'y':
    fig.savefig(path+'/Auswertung/'+file.removesuffix('.asd').replace('_',' ')+'.png', format='png',bbox_inches='tight')

