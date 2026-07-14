#Autor: AB
#20.09.23

import os
import numpy as np
import tkinter as tki
import matplotlib.pyplot as plt


plt.close()


#filename = tki.filedialog.askopenfilename()

path = r'O:\BA\Messungen\20240328_Messungen\Granitblock\Transmission'
os.chdir(path)

filenames = os.listdir(path)

filename = r'sinechirp up, Transmission, 65dB.asd'

'''Parameter'''

# Samplerate
SR = 10e6
#Maximum Amplitude
max_BSH=8192

file = open(filename)

'''reading Data from file'''
content = file.readlines()
data_prefix = 'data ='

for i in range(len(content)):
    if content[i].startswith(data_prefix):
        #print(['line is', i])
        data_line = i
        break

Data = content[data_line]

# cut out Data from line content
Data = Data.removeprefix('data = "<size(s)=1 20000>')
Data = Data.replace('"', '')
Data = Data.split()
#convert Data from str to int
Data = list(map(int,Data))

#scale data
Data = Data[0:10000]

'''creating Time base'''
# number of samples
n_samples = len(Data)
# time per sample
i_t = 1/SR
# length of scan
max_t = n_samples * i_t
# list for time_ticks
t = []



for i in range(n_samples):
    
    temp = i*i_t*1e6
    t.append(temp)


'''scaling Data to %BSH'''
for i, x in enumerate(Data):
    Data[i] = (x/max_BSH)*100

Data_arr = np.array(Data)
time_arr = np.array(t)

plt.figure(1,figsize=(5,4))
plt.xlabel('time in us')
plt.ylabel('Amplitude in %BSH')
plt.rcParams['figure.dpi'] = 120
plt.ylim(-100,100)
plt.plot(time_arr,Data_arr)
plt.grid()
plt.show()