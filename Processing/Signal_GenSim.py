# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 13:07:28 2025

@author: beckeran
"""

# %matplotlib mpy
import modules.SignalGeneration as gen
import modules.SignalProcessing as prc
import modules.PlotTools as pltt
import matplotlib.pyplot as plt
import numpy as np


save_signal = False
save_image = True
cal_chirp = True
cal_pseudo = True
cal_barker13 = True
cal_barker5 = True
cal_rectmod = False

'''Parameter'''
fs      = 25e3                  # untere Frequenz Chirp
fe      = 75e3                  # obere Frequenz Chirp
f0      = 50e3                  # Mittenfrequenz der Signale
f1      = 40e3                  # untere fg des Filters
f2      = 60e3                  # obere fg des Filters
tau0    = 1/f0                  # Periodendauer der Mittenfrequenz (Frequenz des Barker-Signals)
N       = 13                    # Anzahl an Bits in Barker-Sequenz
rep     = 2                     # Anzahl an Perioden innerhalb eines Chips
PW_Barker = rep*tau0*N     # Pulsweite in s [Faktoren basieren auf Notwendiger Dauer für Barker-Code]
PW_Chirp  = 260e-6
SR      = 10e6                  # Samplerate in Hz
ampres  = 8192                  # Amplitudenauflösung
A       = 1                     # Amplitudenhöhe
BW      = fe-fs                 # Bandbreite
TBWP = PW_Chirp*BW              # Zeit-Bandbreite-Produkt

ROI_t1 = -50e-6
ROI_t2 = 50e-6

# print(f"das Zeit-Bandbreite-Produkt beträgt:{TBWP}")
# print(f"die Pulsweite beträgt :{PW*1e3} ms")
lim=np.zeros(6)
space=np.zeros(2)
lim[0],lim[1]=-1.2,1.2
lim[2],lim[3]=-10,15
lim[4],lim[5]=0,0
space[0],space[1]=0.5,0.25

ROI_t1 += PW_Chirp/2
ROI_t2 += PW_Chirp/2
img_path = r'/local/master-thesis/Signale/Bilder/'
signal_path = r'/local/master-thesis/Signale/'

t_chirp = gen.makeTBase(PW_Chirp, SR)
t_rectmod = gen.makeTBase(PW_Barker, SR)

if cal_chirp == True:
    chirp      = gen.genChirp(A, fs, fe, PW_Chirp, t_chirp)
    chirp_corr    = prc.norm_corr(chirp, chirp)
    magn_chirp_db, magn_chirp, freqs_chirp   = prc.fft(chirp, SR)
    chirp_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(chirp_corr, (ROI_t1,ROI_t2), t_chirp, 1, 0.1)
    title=f"Chirp (f={round(fs*1e-3)} kHz - {round(fe*1e-3)} kHz, t={round(PW_Chirp*1e6)} µs)"
    img = pltt.GenSignalPlots(title, chirp, chirp_corr, lim, space, chirp_peaks, magn_chirp_db, freqs_chirp, t_chirp*1e6)
    img2= pltt.SignalSpectrumPlots(title, chirp, chirp_corr, magn_chirp_db, freqs_chirp, t_chirp*1e6)
    img3= pltt.SignalCorrelationPlots(title, chirp, chirp_corr, chirp_peaks, magn_chirp_db, freqs_chirp, t_chirp*1e6)
    
    if save_signal == True:
        gen.MakeCsvFile(chirp, t_chirp*1e6, f"{title}.csv",signal_path)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_Corr.png",bbox_inches='tight')
    
    # Signal distortion
    chirp_dist,XDC_pars     = prc.XducerModel(chirp, np.fft.fftshift(magn_chirp), np.fft.fftshift(freqs_chirp))
    chirp_dist_corr = prc.norm_corr(chirp_dist, chirp_dist)
    magn_chirp_dist_db, magn_chirp_dist, freqs_chirp_dist  = prc.fft(chirp_dist, SR)
    chirp_peaks_dist,(signal_peak,t_sign_max) = prc.Peak_find_helper(chirp_dist_corr, (ROI_t1,ROI_t2), t_chirp, 1, 0.1)
    img = pltt.GenSignalPlots(f"{title} verzerrt", chirp_dist, chirp_dist_corr, lim, space, chirp_peaks_dist, magn_chirp_dist_db, freqs_chirp_dist, t_chirp*1e6)
    img2= pltt.SignalSpectrumPlots(f"{title} verzerrt", chirp_dist, chirp_dist_corr, magn_chirp_dist_db, freqs_chirp_dist, t_chirp*1e6)
    img3= pltt.SignalCorrelationPlots(f"{title} verzerrt", chirp_dist, chirp_dist_corr, chirp_peaks_dist, magn_chirp_dist_db, freqs_chirp_dist, t_chirp*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}_distorted.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_distorted_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_distorted_Corr.png",bbox_inches='tight')

    # Signal predistortion
    chirp_predist,XDC_pars     = prc.XducerPD(chirp, np.fft.fftshift(magn_chirp), np.fft.fftshift(freqs_chirp))
    chirp_predist_corr = prc.norm_corr(chirp_predist, chirp_predist)
    magn_chirp_predist_db, magn_chirp_predist, freqs_chirp_predist  = prc.fft(chirp_predist, SR)
    chirp_peaks_predist,(signal_peak,t_sign_max) = prc.Peak_find_helper(chirp_predist_corr, (ROI_t1,ROI_t2), t_chirp, 1, 0.3)
    img = pltt.GenSignalPlots(f"{title} vorverzerrt", chirp_predist, chirp_predist_corr, lim, space, chirp_peaks_predist, magn_chirp_predist_db, freqs_chirp_predist, t_chirp*1e6)
    img2= pltt.SignalSpectrumPlots(f"{title} vorverzerrt", chirp_predist, chirp_predist_corr, magn_chirp_predist_db, freqs_chirp_predist, t_chirp*1e6)
    img3= pltt.SignalCorrelationPlots(f"{title} vorverzerrt", chirp_predist, chirp_predist_corr, chirp_peaks_predist, magn_chirp_predist_db, freqs_chirp_predist, t_chirp*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}_predistorted.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_predistorted_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_predistorted_Corr.png",bbox_inches='tight')

plt.plot(XDC_pars[0]*1e-3,XDC_pars[1],color='dodgerblue',lw=1.5)
plt.xlim(-5,150)
plt.ylim(-0.1,1.1)
plt.title('Transducer frequency response',fontsize=22,y=1.07)
plt.xlabel('frequency in kHz',fontsize=18)
plt.ylabel('Level',fontsize=18)
plt.hlines(0.5, -10, 80, colors='red',linestyles='--',lw=1.3)
plt.vlines(30, -1, 0.51, colors='red',linestyles='--',lw=1.1)
plt.vlines(70, -1, 0.51, colors='red',linestyles='--',lw=1.1)
plt.minorticks_on()
plt.grid(visible=True, which='major', color='grey', linestyle='-')
plt.grid(visible=True, which='minor', color='lightgrey', linestyle='--')
plt.grid(True,which='both')


if cal_pseudo == True:
    
    pseudo     = gen.genPsdChirp(A, fs, fe, PW_Chirp, t_chirp)
    pseudo_corr= prc.norm_corr(pseudo, pseudo)
    magn_pseudo_db, magn_pseudo, freqs_pseudo   = prc.fft(pseudo, SR)
    pseudo_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(pseudo_corr, (ROI_t1,ROI_t2), t_chirp, 1, 0.1)
    title = f"Pseudochirp (f={round(fs*1e-3)} kHz - {round(fe*1e-3)} kHz, t={round(PW_Chirp*1e6)} µs)"
    img = pltt.GenSignalPlots(title, pseudo, pseudo_corr, lim, space, pseudo_peaks, magn_pseudo_db, freqs_pseudo, t_chirp*1e6)
    img2= pltt.SignalSpectrumPlots(title, pseudo, pseudo_corr, magn_pseudo_db, freqs_pseudo, t_chirp*1e6)
    img3= pltt.SignalCorrelationPlots(title, pseudo, pseudo_corr, pseudo_peaks, magn_pseudo_db, freqs_pseudo, t_chirp*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_Corr.png",bbox_inches='tight')
    
    # Signal distortion
    pseudo_dist,XDC_pars     = prc.XducerModel(pseudo, np.fft.fftshift(magn_pseudo), np.fft.fftshift(freqs_pseudo))
    pseudo_dist_corr = prc.norm_corr(pseudo_dist, pseudo_dist)
    magn_pseudo_dist_db, magn_pseudo_dist, freqs_pseudo_dist  = prc.fft(pseudo_dist, SR)
    pseudo_dist_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(pseudo_dist_corr, (ROI_t1,ROI_t2), t_chirp, 1, 0.1)
    img = pltt.GenSignalPlots(f"{title} verzerrt", pseudo_dist, pseudo_dist_corr, lim, space, pseudo_dist_peaks, magn_pseudo_dist_db, freqs_pseudo_dist, t_chirp*1e6)
    img2= pltt.SignalSpectrumPlots(f"{title} verzerrt", pseudo_dist, pseudo_dist_corr, magn_pseudo_dist_db, freqs_pseudo_dist, t_chirp*1e6)
    img3= pltt.SignalCorrelationPlots(f"{title} verzerrt", pseudo_dist, pseudo_dist_corr, pseudo_dist_peaks, magn_pseudo_dist_db, freqs_pseudo_dist, t_chirp*1e6)

    if save_image == True:
        img.savefig(f"{img_path}{title}_distorted.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_distorted_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_distorted_Corr.png",bbox_inches='tight')
    
    if save_signal == True:
        gen.MakeCsvFile(pseudo, t_chirp*1e6, f"{title}.csv",signal_path)

    
if cal_barker13 == True:
    
    barker13,t_barker13     = gen.genBarker13(A, f0, SR)
    barker13_corr   = prc.norm_corr(barker13, barker13)
    magn_barker_db, magn_barker, freqs_barker  = prc.fft(barker13, SR)
    barker13_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(barker13_corr, (ROI_t1,ROI_t2), t_barker13, 1, 0.1)
    title=f"Barker13 (f=50 kHz, t={round(max(t_barker13*1e6))} µs)"
    img = pltt.GenSignalPlots(title, barker13, barker13_corr, lim, space, barker13_peaks, magn_barker_db, freqs_barker, t_barker13*1e6)
    img2= pltt.SignalSpectrumPlots(title, barker13, barker13_corr, magn_barker_db, freqs_barker, t_barker13*1e6)
    img3= pltt.SignalCorrelationPlots(title, barker13, barker13_corr, barker13_peaks, magn_barker_db, freqs_barker, t_barker13*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_Corr.png",bbox_inches='tight')
    
    if save_signal == True:
        gen.MakeCsvFile(barker13, t_barker13*1e6, f"{title}.csv",signal_path)
        
    # Signal distortion
    barker13_dist,XDC_pars   = prc.XducerModel(barker13, np.fft.fftshift(magn_barker), np.fft.fftshift(freqs_barker))
    barker13_dist_corr = prc.norm_corr(barker13_dist, barker13_dist)
    magn_barker13_dist_db, magn_barker13_dist, freqs_barker_dist  = prc.fft(barker13_dist, SR)
    barker13_dist_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(barker13_dist_corr, (ROI_t1,ROI_t2), t_barker13, 1, 0.1)
    img = pltt.GenSignalPlots(f"{title} verzerrt", barker13_dist, barker13_dist_corr, lim, space, barker13_dist_peaks, magn_barker13_dist_db, freqs_barker_dist, t_barker13*1e6)
    img2= pltt.SignalSpectrumPlots(f"{title} verzerrt", barker13_dist, barker13_dist_corr, magn_barker13_dist_db, freqs_barker_dist, t_barker13*1e6)
    img3= pltt.SignalCorrelationPlots(f"{title} verzerrt", barker13_dist, barker13_dist_corr, barker13_dist_peaks, magn_barker13_dist_db, freqs_barker_dist, t_barker13*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title} distorted.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_distorted_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_distorted_Corr.png",bbox_inches='tight')
    
if cal_barker5 == True:
    
    barker5,t_barker5     = gen.genBarker5(A, f0, SR)
    barker5_corr   = prc.norm_corr(barker5, barker5)
    magn_barker_db, magn_barker, freqs_barker  = prc.fft(barker5, SR)
    barker5_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(barker5_corr, (-30e-6+(max(t_barker5)/2),30e-6+(max(t_barker5)/2)), t_barker5, 1, 0.1)
    title = f"Barker5 (f=50 kHz, t={round(max(t_barker5*1e6))} µs)"
    img = pltt.GenSignalPlots(title, barker5, barker5_corr, lim, space, barker5_peaks, magn_barker_db, freqs_barker, t_barker5*1e6)
    img2= pltt.SignalSpectrumPlots(title, barker5, barker5_corr, magn_barker_db, freqs_barker, t_barker5*1e6)
    img3= pltt.SignalCorrelationPlots(title, barker5, barker5_corr, barker5_peaks, magn_barker_db, freqs_barker, t_barker5*1e6)
    
    if save_image == True:
        img.savefig(f"{img_path}{title}.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_Corr.png",bbox_inches='tight')
    
    if save_signal == True:
        gen.MakeCsvFile(barker5, t_barker5*1e6, f"{title}.csv",signal_path)
    
    # Signal distortion
    barker5_dist,XDC_pars     = prc.XducerModel(barker5, np.fft.fftshift(magn_barker), np.fft.fftshift(freqs_barker))
    barker5_dist_corr = prc.norm_corr(barker5_dist, barker5_dist)
    magn_barker5_dist_db, magn_barker5_dist, freqs_barker5_dist  = prc.fft(barker5_dist, SR)
    barker5_dist_peaks,(signal_peak,t_sign_max) = prc.Peak_find_helper(barker5_dist_corr, (-30e-6+(max(t_barker5)/2),30e-6+(max(t_barker5)/2)), t_barker5, 1, 0.1)
    img = pltt.GenSignalPlots(f"{title} Mod", barker5_dist, barker5_dist_corr, lim, space, barker5_dist_peaks, magn_barker5_dist_db, freqs_barker5_dist, t_barker5*1e6)
    img2= pltt.SignalSpectrumPlots(f"{title} Mod", barker5_dist, barker5_dist_corr, magn_barker5_dist_db, freqs_barker5_dist, t_barker5*1e6)
    img3= pltt.SignalCorrelationPlots(f"{title} Mod", barker5_dist, barker5_dist_corr, barker5_dist_peaks, magn_barker5_dist_db, freqs_barker5_dist, t_barker5*1e6)
    
    
    if save_image == True:
        img.savefig(f"{img_path}{title}_distorted.png",bbox_inches='tight')
        img2.savefig(f"{img_path}{title}_distorted_SP.png",bbox_inches='tight')
        img3.savefig(f"{img_path}{title}_distorted_Corr.png",bbox_inches='tight')
    
if cal_rectmod == True:
    
    rectmod     = gen.genRectBark13Mod(A, f0, SR, t_rectmod, rep)
    crltd_barker   = prc.norm_corr(rectmod, rectmod)
    magn_barker_db, magn_barker, freqs_barker  = prc.fft(rectmod, SR)
    img = gen.GenSignalPlots("50kHz, Squarewave Barker13 coding", rectmod, crltd_barker, lim, space, magn_barker_db, freqs_barker, t_rectmod*1e6)
    
    
    # gen.plotTRF(XDC_pars[0],XDC_pars[1])
    
    if save_signal == True:
        gen.MakeCsvFile(rectmod, t_rectmod*1e6, f"{title}.csv",signal_path)

'''distorted Signals'''



# barker5_dist    = gen.distort(barker5, SR)
# barker5_dist_corr = gen.norm_corr(barker5, barker5_dist, A)
# barker13_dist    = gen.distort(barker13, SR)
# barker13_dist_corr = gen.norm_corr(barker13, barker13_dist, A)
# rectmod_dist    = gen.distort(rectmod, SR)
# barker5_dist_corr = gen.norm_corr(rectmod, rectmod_dist, A)