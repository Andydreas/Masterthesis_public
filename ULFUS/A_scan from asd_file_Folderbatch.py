#Autor: AB
#20.09.23

import os
import numpy as np
import pandas as pd
import math
from scipy import signal
import matplotlib.pyplot as plt


plt.close()

'''Inputs'''
#Path to Folder with Measurements
path = r'C:\Users\Beckeran\OneDrive - htwsaar.de\Master\Messungen\Granittisch Reflexion'

#gain level for Normalization
Gain_corr_flag= "n"
norm_gain = float(60)



os.chdir(path)
dircontent = os.listdir(path)
filenames = list()
for i in range(len(dircontent)):
    if dircontent[i].endswith('.asd'):
        filenames.append(dircontent[i])

    

'''Parameter'''
data_prefix = 'data ='          #begin of DataCluster
DS_prefix   = 'downsampling ='  #Line for Samplerate
Gain_prefix = 'gain = '         #Line for Gain Value 
SR_max = 240e6                  #Samplerate
max_BSH=8192                    #Maximum Amplitude


for n,filename in enumerate(filenames):
    file = open(filename)
    
    '''reading data from file'''
    content = file.readlines()  #reading all content

    '''Scanning for Data and Metadata'''
    for i in range(len(content)):
        if content[i].startswith(data_prefix):
            data_line = i
    
    for i in range(len(content)):        
        if content[i].startswith(DS_prefix):
            SR_line = i
        if content[i].startswith(Gain_prefix):
            Gain_line = i
        if content[i].startswith("[blends]"):
            break

    '''extracting Metadata'''        
    DS = content[SR_line]
    DS = DS.removeprefix(DS_prefix)
    DS = DS.replace('"', '').replace(' ','')

    gain = content[Gain_line]
    gain = gain.removeprefix(Gain_prefix).replace('"', '').replace(',','')
    gain = int(gain)/10e5
    
    '''Extracting Data'''
    Data = content[data_line]
    data_prefix = Data.partition(">")[0]+Data.partition(">")[1]
    # cut out Data from line content
    Data = Data.removeprefix(data_prefix)
    Data = Data.replace('"', '')
    Data = Data.split()
    #convert Data from str to int
    Data = list(map(int,Data))
    
    #scale data
    Data = Data[0:100000]
    SR = SR_max/int(DS)
    
    '''creating Time base'''
    # number of samples
    n_samples = len(Data)
    # time per sample
    i_t = 1/SR
    # length of scan
    max_t = n_samples * i_t
    # list for time_ticks
    t = []
    
    delta_gain= norm_gain-gain
    corr = 10.0**(delta_gain/20.0)
    
    
    for i in range(n_samples):
        
        temp = i*i_t*1e6
        t.append(temp)
    
    
    '''scaling Data to %BSH'''
    for i, x in enumerate(Data):
        if Gain_corr_flag=="y":
            Data[i] = ((x*corr)/max_BSH)*100
        else: Data[i] = ((x)/max_BSH)*100
    
    data_arr = np.array(Data)
    time_arr = np.array(t)
    
    T = max_t/n_samples
    bp_in = (int(10)),int((50))
    data_env = signal.envelope(data_arr,bp_in)[0,:]
    

    
    sos = signal.butter(2, [10e3,40e3], btype='bandpass', analog=False, output='sos', fs=SR)
    Data_filt = signal.sosfilt(sos, Data, axis=-1, zi=None)
    f_sos = signal.freqz_sos(sos, len(Data), whole=False, fs=SR)
    
    fig = plt.figure(n,figsize=(7,4))
    plt.title(filename.removesuffix('.asd').replace("_", " "))
    plt.xlabel('time in us')
    plt.ylabel('Amplitude in %BSH')
    plt.rcParams['figure.dpi'] = 480
    plt.ylim(-100,100)
    plt.plot(time_arr,data_arr)
    plt.grid(which='both')
    
    textstr = f"Amp={gain}dB"
    # these are matplotlib.patch.Patch properties
    props = dict(boxstyle='round', facecolor='white', alpha=0.5)
    # place a text box in upper left in axes coords
    plt.text(0, 95, textstr, fontsize=6,
        verticalalignment='top', bbox=props)
    
    plt.show()
    fig.savefig(f"{path}/Bilder/{filename.removesuffix('.asd')}.png", format='png')    