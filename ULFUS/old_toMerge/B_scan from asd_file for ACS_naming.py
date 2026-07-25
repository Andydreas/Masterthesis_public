#Autor: AB
#20.09.23

import os
import numpy as np
from tkinter import filedialog
import matplotlib.pyplot as plt
#from tqdm import tqdm
filenames = []
filenames_sorted = []
a_scans = dict()
b_scan = np.array([])


# Samplerate
SR = 1/10e6
n_samples=14000
n_points=0
snd_pos0=1
rcv_pos0=1
snd_pos = snd_pos0
rcv_pos = rcv_pos0


'''Path and file-listing'''
path = r'\\mess-gr\Messdaten_GR\2023 BMBF OCTOPUS-ImaB-Edge 11-07126\23 12 01 ULFUS Mul'
#path = filedialog.askdirectory()

os.chdir(path)
for files in os.listdir(path):
    if files.endswith(".asd"):
        filenames.append(files)

for names in filenames:
    if names.startswith("1_"):
        n_points += 1
rcv_pos_max=n_points
names = []

for n in enumerate(filenames):
    for rcv_pos in range(rcv_pos_max):
        filenames_sorted.append(str(rcv_pos+1)+'_'+str(snd_pos)+'.asd')
    rcv_pos_max -= 1
    snd_pos += 1

    

for filename in filenames_sorted:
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
    Data = Data.removeprefix('data = "<size(s)=1 '+str(n_samples)+'>')
    Data = Data.replace('"', '')
    Data = Data.split()
    Data = np.array(list(map(int, Data)))
    
    #Maximum Amplitude
    max_BSH=8192
    Data=Data/max_BSH*100
        
    #Collect Data in a dictionary
    a_scans[filename] =  Data
    b_scan = np.concatenate([b_scan,Data])

b_scan = np.reshape(b_scan , (-1,n_samples)).T
#zuschneiden
b_scan_cut = b_scan[0:10000,:]

'''creating timebase'''
# number of samples
n_samples = len(Data)
# time per sample
# length of scan
max_t = (len(b_scan_cut) * SR)*1e6
# list for time_ticks
x_t = []
        

plt.imshow(abs(b_scan_cut), cmap='jet',vmin=2, vmax=100,origin='lower', aspect='auto', extent=[0,len(a_scans),0,max_t])
plt.colorbar() 
plt.rcParams['figure.dpi'] = 480
plt.gca().invert_yaxis()
plt.show()