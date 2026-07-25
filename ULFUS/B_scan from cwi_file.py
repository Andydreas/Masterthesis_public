#Autor: AB
#20.09.23

import os
import numpy as np
import scipy as sp
import struct
from tkinter import filedialog
import matplotlib.pyplot as plt

#from tqdm import tqdm

a_scans = np.array([])
a_scans_cut = np.array([])
a_scan_start = int(0)
a_scan_end= int(10000)

snd_pos0=1
rcv_pos0=1
snd_pos = snd_pos0
rcv_pos = rcv_pos0
m=0

max_BSH = (2^32)

'''Path and filehandling'''
path = r'\\MESS-GR\Messdaten_GR\240 000 ModUS Bau\OSSCAR\2024-11-05 OSSCAR PK6'
filename = r'OSCR PK6 Riss 1cm-01-05.11.2024 11_51_46.cwi'
os.chdir(path)
file = open(filename, 'rb')
content = file.read()

"""seperating header and Data"""

hdr_start = content.find(b'<GXML_Root>')
hdr_size = int.from_bytes(content[0:hdr_start], byteorder='little')+hdr_start
dat_bytes = content[hdr_size:len(content)]
hdr_text = str(content[4:hdr_size])
dat_text = str(dat_bytes)

"""automated parameter acquisition from .cwi"""


n_x = int(hdr_text[hdr_text.rfind( "<x type='I32'>"):hdr_text.find("</x>")].removeprefix("<x type='I32'>"))
n_y = int(hdr_text[hdr_text.rfind( "<y type='I32'>"):hdr_text.find("</y>")].removeprefix("<y type='I32'>"))
n_samples = int(hdr_text[hdr_text.rfind("<a-scan_samples type='I32'>"):hdr_text.find("</a-scan_samples>")].removeprefix("<a-scan_samples type='I32'>"))
SR_div = int(hdr_text[hdr_text.rfind("<downsampling type='U16'>"):hdr_text.find("</downsampling>")].removeprefix("<downsampling type='U16'>"))

SR=240e6/SR_div

# Entpacken der Daten

dat_int = np.zeros((n_x*n_y)*n_samples)


for i in range(len(dat_int)):
    
    n=m+2
    dat_int[i] = int.from_bytes(dat_bytes[m:n], byteorder='little', signed=True)
    m=n


#Filter Data
b, a = sp.signal.butter(3,[1e3,40e3], btype= 'bandpass', fs=SR)
w, h = sp.signal.freqs(b, a)
dat_filt = sp.signal.lfilter(b,a,dat_int)

dat_scaled = (dat_filt/max_BSH)
# slice Data to segments according to number of samples
a_scans = np.reshape(dat_scaled, (-1,n_samples)).T



#Cut Data to desired length
a_scans_cut = a_scans[a_scan_start:a_scan_end,:]

"""creating timebase"""

# time per sample
i_t = (1/SR) *1e-6
# length of scan
max_t = n_samples * i_t
# list for time_ticks
t = []

a_scan_start
a_scan_end
max_t = (a_scan_end * i_t)

t=np.zeros(len(a_scans_cut))
for i in (np.arange(a_scan_start, a_scan_end, 1)):
    t[i]= (i * i_t)

        
"""plotting"""

plt.figure(0)
plt.imshow(abs(a_scans_cut), cmap='jet',vmin=0, vmax=100,origin='lower', interpolation='nearest', aspect='auto', extent=[0,len(a_scans),0,max_t])
plt.colorbar()
plt.rcParams['figure.dpi'] = 480
plt.gca().invert_yaxis()
plt.show()

plt.figure(1)
plt.ylim((-100,100))
plt.plot(t,a_scans_cut[:,1])