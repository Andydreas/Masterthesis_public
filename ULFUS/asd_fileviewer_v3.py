#Autor: AB
#20.09.23

import os
import numpy as np
from tkinter import filedialog
import matplotlib.pyplot as plt
#from tqdm import tqdm
filenames = []
a_scans = dict()
b_scan = np.array([])
c=4000;

'''Path and file-listing'''
path = "//mess-gr/Messdaten_GR/2023 BMBF OCTOPUS-ImaB-Edge 11-07126/23 06 07 Multistatisch ULFUS/Rohdaten"
#path = filedialog.askdirectory()

os.chdir(path)
for files in os.listdir(path):
    if files.endswith(".asd"):
        filenames.append(files)

for filename in filenames:
    '''reading Data from file'''
    content = open(filename).readlines()
    data_prefix = 'data ='
    for i in range(len(content)):
        if content[i].startswith(data_prefix):
            #print(['line is', i])
            data_line = i
            break
    
    Data = content[data_line]
    
    # cut out Data from line content
    Data = Data.removeprefix('data = "<size(s)=1 48000>')
    Data = Data.replace('"', '')
    Data = Data.split()
    Data = np.array(list(map(int, Data)))
    
    #Maximum Amplitude
    max_BSH=8192
    Data=Data/max_BSH*100
        
    #Collect Data in a dictionary
    a_scans[filename] =  Data
    b_scan = np.concatenate([b_scan,Data])
    
b_scan_reshape = np.reshape(b_scan[::-1] , (len(Data),len(a_scans)))


'''creating timebase'''
# Samplerate
SR = 40e6
# number of samples
n_samples = len(Data)
# time per sample
t = 1/SR
# length of scan
max_t = len(Data) * t
# list for time_ticks
x_t = []
max_d = c*max_t

for i in range(n_samples):
    
    temp = (i*t)*1e-6
    x_t.append(temp)
        


plt.imshow(abs(b_scan_reshape), cmap='jet',vmin=0, vmax=100, aspect='auto', extent=[len(a_scans),0,max_t,0])
plt.rcParams['figure.dpi'] = 480
plt.gca().invert_yaxis()
plt.show()