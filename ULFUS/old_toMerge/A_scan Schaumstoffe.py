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
path = r'\\MESS-GR\Messdaten_GR\240 000 ModUS Bau\Messung Schaumstoffe'
#gain level for Normalization
gain_norm = float(60)
roi_begin = 2500
roi_end = 15000

os.chdir(path)
dircontent = os.listdir(path)
filenames = list()
labels = list()

for i in range(len(dircontent)):
    if dircontent[i].endswith('.asd'):
        filenames.append(dircontent[i])

'''Parameter'''
data_prefix = 'data ='          #begin of DataCluster
DS_prefix   = 'downsampling ='  #Line for Samplerate
Gain_prefix = 'gain = '         #Line for Gain Value 
SR_max = 240e6                  #Samplerate
max_BSH=8192                    #Maximum Amplitude

'''creating Dataframe'''

data_dict = dict()    

for filename in filenames:
    
    file = open(filename)
    color=filename[3:].removeprefix("_").removesuffix(".asd")
    labels.append(color)
    
    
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
    data = content[data_line]
    data_prefix = data.partition(">")[0]+data.partition(">")[1]
    # cut out Data from line content
    data = data.removeprefix(data_prefix)
    data = data.replace('"', '')
    data = data.split()
    #convert Data from str to int
    data = list(map(int,data))
    
    SR = SR_max/int(DS)
    
    '''creating Time base'''
    # number of samples
    n_samples = len(data)
    # time per sample
    i_t = 1/SR
    # length of scan
    max_t = n_samples * i_t
    # list for time_ticks
    t = []
    
    for i in range(n_samples):
        temp = i*i_t*1e6
        t.append(temp)
        
    '''Gain-correction'''
    gain_delta = gain_norm-gain
    gain_corr = 10.0**(gain_delta/20.0)

    '''scaling gain corrected Data to %BSH'''
    for i, x in enumerate(data):
        data[i] = ((x*gain_corr)/max_BSH)*100
        
    '''store data and time in numpy-array'''
    data_arr = np.array(data)
    time_arr = np.array(t)
    
    '''Envelope'''
    T = max_t/n_samples
    bp_in = (int(1)),int((70))
    data_env = signal.envelope(data_arr,bp_in)[0,:]
    
    '''Filtering'''
    """
    sos = signal.butter(2, [10e3,40e3], btype='bandpass', analog=False, output='sos', fs=SR)
    Data_filt = signal.sosfilt(sos, Data, axis=-1, zi=None)
    f_sos = signal.freqz_sos(sos, len(Data), whole=False, fs=SR)
    """
    
    
    
    '''saving to Dataframe'''
    data_dict[color]= data_arr
    """
    plt.figure(1,figsize=(5,4))
    plt.title(filename)
    plt.xlabel('time in us')
    plt.ylabel('Amplitude in %BSH')
    plt.rcParams['figure.dpi'] = 120
    plt.ylim(-100,100)
    plt.plot(time_arr[roi_begin:roi_end],abs(data_env[roi_begin:roi_end]))
    plt.grid()
    plt.show()
#endofforloop

    """



df = pd.DataFrame(data_dict)
df_roi= df.loc[roi_begin:roi_end,labels[0:15]]
df_max=df_roi.max(axis=0)
df_intpol=df_max.interpolate(method='index', axis=0)

plt.figure(2)
plt.figure(figsize=(10,6))
ax = df_intpol.plot(x_compat=True,grid=True, title= 'Max Amplitude Transmission',xlabel='Schaumstoff',ylabel='%BSH')
ax.set_xticks(range(len(df_intpol)))  # numerische Positionen
ax.set_xticklabels(df_intpol.index, rotation=90)
