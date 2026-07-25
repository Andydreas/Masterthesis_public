#Autor: AB
#20.09.23

import os
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

#from tqdm import tqdm


a_scan_start = int(0)
a_scan_end= int(10000)




max_BSH = (82)

'''Path and filehandling'''
path = r'P:\02 Laufend\BMBF ImaB-Edge 11-07126\2_Bearbeitung\AP11_Labor-und-Feldversuche\Kläranlage St.Wendel\Messdaten\08.08.2024\ULFUS'
filename = r'EVS Linie 1&2 5er Raster-01_ImaB Edge-08.08.2024 12_06_26.cwi'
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
SR = 240e6/int(hdr_text[hdr_text.rfind("<downsampling type='U16'>"):hdr_text.find("</downsampling>")].removeprefix("<downsampling type='U16'>"))

grid = int(n_x*n_y)
rng_cut = int(a_scan_end-a_scan_start)
dat_int = np.zeros(grid*n_samples)
a_scans = np.zeros((n_samples, grid))
a_scans_cut = np.zeros((rng_cut, grid))

m=0
n=0
for i in range(len(dat_int)):
    
    n=m+2
    dat_int[i] = int.from_bytes(dat_bytes[m:n], byteorder='little', signed=True)
    m=n


"""Filter Data"""
b, a = sp.signal.butter(3,[1e3,40e3], btype= 'bandpass', fs=SR)
w, h = sp.signal.freqs(b, a)
dat_filt = sp.signal.lfilter(b,a,dat_int)

dat_scaled = (dat_filt/max_BSH)
# slice Data to segments according to number of samples
a_scans = np.reshape(dat_scaled, (-1,n_samples)).T



#Cut Data to desired length
a_scans_cut = a_scans[a_scan_start:a_scan_end,0:42]

"""creating timebase"""

# time per sample
i_t = (1/SR) *1e6

max_t = (a_scan_end * i_t)

t=np.zeros(len(a_scans_cut))
for i in (np.arange(a_scan_start, a_scan_end, 1)):
    t[i]= (i * i_t)

      
"""plotting B-Scan"""



plt.rcParams['figure.dpi'] = 560
plt.figure(0, figsize=[7.5,7.5])
plt.subplots_adjust(hspace=0.5,wspace=0.5)
fig = plt.gcf()


"""Plotting A-Scans"""
ax0 = plt.subplot2grid((2, 6), (1, 1), colspan=6, rowspan=2)
#ax0.set_title('x-pos in samples')
ax0.set_ylabel('depth in µs')
im = ax0.imshow(abs(a_scans_cut), cmap='jet',vmin=0, vmax=100,origin='lower', interpolation='nearest', aspect='auto', extent=[0,len(a_scans_cut[0,:]),0,max_t])
ax0.invert_yaxis()
for i in range(int(len(a_scans_cut[1,:])/n_x)):
    ax0.plot(n_x*i,max_t/2, 'b|', markersize=500)



plt.figure(1, figsize=[12,5])
rows=6
cols=6
j=1
n=1
for i in np.arange(26,30,1):   
    a = str('ax'+str(n))
    a = plt.subplot2grid((rows, cols), (1, j), colspan=1, rowspan=rows)
    a.set_title('Scan nr '+ str(i))
    if(n==1):
        a.set_ylabel('depth in µs')
    if(n>1):
        a.yaxis.set_ticks([])
    a.tick_params(axis='x', which='major', labelsize=6)
    a.set_xlim((-120,120))
    a.grid("on")
    a.plot(a_scans_cut[:,i],t)
    a.invert_yaxis()
    j=j+1
    n=n+1



plt.show()