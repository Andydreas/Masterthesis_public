"""
PlotTools.py

Modul für spezialisierte Plotting-Funktionen:
- Signal-Analyse Plots
- Korrelations-Plots
- Matched-Filter Plot mit Peak-Metriken

Author: AB
last edit: 30.06.26
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

def plotTRF(w,h):
    # ----- displaying filter for simulated linear distortion through transducer -----
    h_dB = 20*np.log10(abs(h))
    plt.figure()
    plt.grid()
    plt.xlim(1e3,2e5)
    plt.ylim(-0.1,1)
    plt.xlabel("Frequency in Hz")
    plt.ylabel("Magnitude in dB")
    plt.plot(w, h)


'''plotting'''
def GenSignalPlots(title ,signal, cor_sig, lim, space ,peaks ,yf,xf,t):
    #fit timebase to plottable units
    rows = 3
    cols = 1
    xlabel=-0.1
    ylabel=0.5
    
    t_corr=(t-(max(t)/2))
        
    val_peaks_pos = peaks[0]
    t_peaks_pos = (peaks[1]*1e6-(max(t)/2))
    val_peaks_neg = peaks[2]
    t_peaks_neg = (peaks[3]*1e6-(max(t)/2))
    
    color1='dodgerblue'
    color2='dodgerblue'
    color3='dodgerblue'
    lw=1.5
    plt.rcParams['figure.dpi'] = 480
    fig, ax = plt.subplots(rows,cols,figsize=(7,5))
    # fig.suptitle(title.replace('_',' '), y=1.05,fontsize='medium')
    fig.subplots_adjust(hspace=0.5,top =1)
    
    for axis in ax:
        axis.tick_params(which='major', direction='inout', length=6,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)
        axis.tick_params(which='minor', direction='inout', length=3,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)    
        
    
    #-------Signal----------
    # ax[0].set_title('Signal')
    ax[0].minorticks_on()
    ax[0].yaxis.set_major_locator(ticker.MultipleLocator(space[0]))
    ax[0].yaxis.set_minor_locator(ticker.MultipleLocator(space[1]))
    ax[0].set_title(title,fontsize=12)
    ax[0].set_ylabel('Amplitude [V]',fontsize=10)
    ax[0].yaxis.set_label_coords(xlabel,ylabel)
    ax[0].set_xlabel('µs',loc='right',fontsize=10)
    ax[0].set_ylim(lim[0],lim[1])
    ax[0].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[0].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    if title=="Barker13": 
        ax[0].plot(t,signal,ds='steps',color=color1,lw=lw)
    else:
        ax[0].plot(t,signal,color=color1,lw=lw)
        
    #------Spectrum---------
    ax[1].set_title('Spektrum',fontsize=12)
    ax[1].set_ylabel('Magnitude [dB]',fontsize=10)
    ax[1].yaxis.set_major_locator(ticker.MultipleLocator(10))
    ax[1].yaxis.set_minor_locator(ticker.MultipleLocator(2))
    ax[1].yaxis.set_label_coords(xlabel,ylabel)
    ax[1].set_xlabel("kHz",loc='right',fontsize=10) 
    ax[1].set_xlim((0,300))
    ax[1].set_ylim((lim[2],lim[3]))
    ax[1].minorticks_on()
    ax[1].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[1].grid(visible=True, which='minor', color='lightgrey', linestyle=':')   
    ax[1].plot(np.fft.fftshift(xf*1e-3), np.fft.fftshift(yf.real),color=color2,lw=lw)
    
    #----correlation----
   
    ax[2].set_title('Autokorrelation',fontsize=12)
    ax[2].set_ylabel(r'Corr. [100%]',fontsize=10)
    ax[2].yaxis.set_label_coords(xlabel,ylabel)
    ax[2].set_yticks((-1,-0.5,0,0.5,1.0))
    ax[2].yaxis.set_major_locator(ticker.MultipleLocator(1))
    ax[2].yaxis.set_minor_locator(ticker.MultipleLocator(0.25))
    ax[2].set_xlabel('µs',loc='right',fontsize=10)
    # ax[2].minorticks_on()
    ax[2].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[2].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    ax[2].plot(t_peaks_pos,val_peaks_pos, marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_pos,decimals=2),t_peaks_pos,val_peaks_pos,["right","center","left"],[-5,0,+5]):
        ax[2].text(i+off,j+0.1,f"{x}",ha=loc,fontsize=9)
    ax[2].plot(t_peaks_neg,val_peaks_neg, marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_neg,decimals=2),t_peaks_neg,val_peaks_neg,["right","left"],[-5,+5]):
        ax[2].text(i+off,j-0.1,f"{x}",ha=loc,fontsize=9)
    ax[2].plot(t_corr, cor_sig,color=color3,lw=lw)
    ax[2].set_xlim(min(t_corr),max(t_corr))
    ax[2].set_ylim(-1.5,1.5)
    
    plt.show()
    return fig

def GenSignalSubplots(title ,signal, cor_sig, lim, space ,peaks ,yf,xf,t):
    #fit timebase to plottable units
    rows = 3
    cols = 1
    xlabel=-0.1
    ylabel=0.5
    
    t_corr=t-(max(t)/2)
        
    val_peaks_pos = peaks[0]
    val_peaks_neg = peaks[2]
    
    color1='dodgerblue'
    color2='dodgerblue'
    color3='dodgerblue'
    lw=1.5
    plt.rcParams['figure.dpi'] = 480
    fig, ax = plt.subplots(rows,cols,figsize=(7,5))
    # fig.suptitle(title.replace('_',' '), y=1.05,fontsize='medium')
    fig.subplots_adjust(hspace=0.5,top =1)
    
    for axis in ax:
        axis.tick_params(which='major', direction='inout', length=6,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)
        axis.tick_params(which='minor', direction='inout', length=3,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)    
        
    
    #-------Signal----------
    ax[0].set_title('Signal',fontsize=14)
    ax[0].set_ylabel('Amplitude [V]',fontsize=12)
    ax[0].yaxis.set_label_coords(xlabel,ylabel)
    ax[0].set_xlabel('µs',loc='right',fontsize='medium')
    ax[0].set_ylim(lim[0],lim[1])
    ax[0].minorticks_on()
    ax[0].yaxis.set_major_locator(ticker.MultipleLocator(space[0]))
    ax[0].yaxis.set_minor_locator(ticker.MultipleLocator(space[1]))
    ax[0].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[0].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    if title=="Barker13": 
        ax[0].plot(t,signal,ds='steps',color=color1,lw=lw)
    else:
        ax[0].plot(t,signal,color=color1,lw=lw)
        
    #------Spectrum---------
    ax[1].set_title('Spektrum',fontsize=14)
    ax[1].set_ylabel('Magnitude [dB]',fontsize=12)
    ax[1].yaxis.set_major_locator(ticker.MultipleLocator(10))
    ax[1].yaxis.set_minor_locator(ticker.MultipleLocator(2))
    ax[1].yaxis.set_label_coords(xlabel,ylabel)
    ax[1].set_xlabel("kHz",loc='right',fontsize='medium') 
    ax[1].set_xlim((0,300))
    ax[1].set_ylim((lim[2],lim[3]))
    ax[1].minorticks_on()
    ax[1].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[1].grid(visible=True, which='minor', color='lightgrey', linestyle=':')   
    ax[1].plot(np.fft.fftshift(xf*1e-3), np.fft.fftshift(yf.real),color=color2,lw=lw)
    
    #----correlation----
   
    ax[2].set_title('Autokorrelation',fontsize=14)
    ax[2].set_ylabel(r'Korr. [100%]',fontsize=12)
    ax[2].yaxis.set_label_coords(xlabel,ylabel)
    ax[2].set_yticks((-1,-0.5,0,0.5,1.0))
    ax[2].yaxis.set_minor_locator(ticker.MultipleLocator(0.5))
    ax[2].set_xlabel('µs',loc='right',fontsize='medium')
    # ax[2].minorticks_on()
    ax[2].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    # ax[2].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    ax[2].plot(peaks[1],peaks[0], marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_pos,decimals=2),peaks[1],peaks[0],["right","center","left"],[-5,0,+5]):
        ax[2].text(i+off,j+0.1,f"{x}",ha=loc,fontsize=11)
    ax[2].plot(peaks[3],peaks[2], marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_neg,decimals=2),peaks[3],peaks[2],["right","left"],[-5,+5]):
        ax[2].text(i+off,j-0.1,f"{x}",ha=loc,fontsize=11)
    ax[2].plot(t_corr, cor_sig,color=color3,lw=lw)
    ax[2].set_xlim(min(t_corr),max(t_corr))
    ax[2].set_ylim(-1.0,1.5)
    
    plt.show()
    return fig

def SignalSpectrumPlots(title ,signal, crltd ,yf,xf,t):
    #fit timebase to plottable units
    rows = 2
    cols = 1
    xlabel=-0.1
    ylabel=0.5
    
    color1='dodgerblue'
    color2='dodgerblue'
    color3='dodgerblue'
    lw=1.5
    

    
    fig,ax = plt.subplots(rows,cols,figsize=(6,4))
    fig.suptitle(title, y=1.05,fontsize='medium')
    fig.subplots_adjust(hspace=0.5,top =1)
    plt.rcParams['figure.dpi'] = 480
    
    for axis in ax:
        axis.tick_params(which='major', direction='inout', length=6,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)
        axis.tick_params(which='minor', direction='inout', length=3,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)   
    
    #-------Signal----------
    # ax1.set_title(title)
    ax[0].set_ylabel('Amplitude [V]',fontsize=10)
    ax[0].set_ylim(-1.2,1.2)
    ax[0].yaxis.set_label_coords(xlabel,ylabel)
    ax[0].set_xlabel('µs',loc='right',fontsize=10)
    ax[0].minorticks_on()
    ax[0].yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax[0].yaxis.set_minor_locator(ticker.MultipleLocator(0.25))
    ax[0].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[0].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    if title=="Barker13": 
        ax[0].plot(t,signal,ds='steps',color=color1,lw=lw)
    else:
        ax[0].plot(t,signal,color=color1,lw=lw)
        
    #------Spectrum---------
    ax[1].set_title('Spektrum',fontsize=12)
    ax[1].set_ylabel('Magnitude [dB]',fontsize=10)
    ax[1].yaxis.set_label_coords(xlabel,ylabel)
    ax[1].set_xlabel("kHz",loc='right',fontsize=10)
    ax[1].set_xlim((0,300))
    ax[1].set_ylim((-10,15))
    ax[1].minorticks_on()
    ax[1].yaxis.set_major_locator(ticker.MultipleLocator(5))
    ax[1].yaxis.set_minor_locator(ticker.MultipleLocator(2.5))
    ax[1].grid(visible=True, which='major', color='grey', linestyle='--')
    ax[1].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    ax[1].plot(np.fft.fftshift(xf*1e-3), np.fft.fftshift(yf.real),color=color2,lw=lw)
    
    plt.show()
    return fig

def SignalCorrelationPlots(title ,signal, cor_sig, peaks, yf, xf, t):
    #fit timebase to plottable units
    rows = 2
    cols = 1
    xlabel=-0.1
    ylabel=0.5
    
    val_peaks_pos   = peaks [0]
    t_peaks_pos     = (peaks[1]*1e6-(max(t)/2))
    val_peaks_neg   = peaks [2]
    t_peaks_neg     = (peaks[3]*1e6-(max(t)/2))

    color1='dodgerblue'
    color2='dodgerblue'
    color3='dodgerblue'
    lw=1.5
    fig,ax = plt.subplots(rows,cols,figsize=(6,4))
    fig.subplots_adjust(hspace=0.5,top =1)
    plt.rcParams['figure.dpi'] = 480
    
    for axis in ax:
        axis.tick_params(which='major', direction='inout', length=6,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)
        axis.tick_params(which='minor', direction='inout', length=3,
                        bottom=True,top=True,left=True,right=True,
                        labelbottom=True,labeltop=False,labelleft=True,labelright=False)  
    
    #-------Signal----------
    ax[0].set_title(title,fontsize=12)
    ax[0].set_ylabel('Amplitude [V]',fontsize=10)
    ax[0].yaxis.set_label_coords(xlabel,ylabel)
    ax[0].set_xlabel('µs',loc='right',fontsize=10)
    ax[0].set_ylim(-1.2,1.2)
    ax[0].minorticks_on()
    ax[0].yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax[0].yaxis.set_minor_locator(ticker.MultipleLocator(0.25))
    ax[0].grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    ax[0].grid(visible=True, which='minor', color='lightgrey', linestyle=':')
    if title=="Barker13": 
        ax[0].plot(t,signal,ds='steps',color=color1,lw=lw)
    else:
        ax[0].plot(t,signal,color=color1,lw=lw)

    #----correlation----
    t-=(max(t)/2)
    ax[1].set_title('Autokorrelation',fontsize=12)
    ax[1].set_ylabel('Corr. [100%]',fontsize=10)
    ax[1].yaxis.set_label_coords(xlabel,ylabel)
    ax[1].set_xlabel('µs',loc='right',fontsize=10)
    ax[1].minorticks_on()
    ax[1].grid(visible=True, which='major', color='grey', linestyle='--')
    ax[1].grid(visible=True, which='minor', color='lightgrey', linestyle=':',alpha=0.6)
    ax[1].yaxis.set_major_locator(ticker.MultipleLocator(0.5))
    ax[1].yaxis.set_minor_locator(ticker.MultipleLocator(0.25))
    
    ax[1].plot(t_peaks_pos,val_peaks_pos, marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_pos,decimals=3),t_peaks_pos,val_peaks_pos,["right","center","left"],[-2,0,+2]):
        ax[1].text(i+off,j+0.08,f"{x}",ha=loc,fontsize=8)
    ax[1].plot(t_peaks_neg,val_peaks_neg, marker='o', fillstyle='none', ms=5, mec='red',lw=0) 
    for x,i,j,loc,off in zip(np.round(val_peaks_neg,decimals=3),t_peaks_neg,val_peaks_neg,["right","left"],[-2,+2]):
        ax[1].text(i+off,j-0.1,f"{x}",ha=loc,fontsize=8)
    
    # if title!="Barker13": 
    #     ax[1].set_xlim((max(t)/2)-(max(t)/8),(max(t)/2)+(max(t)/8))
    ax[1].plot(t, cor_sig, color=color3, lw=lw)
    ax[1].set_xlim(min(t),max(t))
    ax[1].set_ylim(-1.5,1.5)
    
    plt.show()
    return fig

#======================================================================================
#   AI
#====================================================================================== 

def setup_plot_formatting(fontsize_small=8, fontsize_medium=10, fontsize_big=12, dpi=480):
    """
    Konfiguriert matplotlib-Einstellungen für konsistente Plots.
    
    Parameters:
    -----------
    fontsize_small : int
        Kleine Schriftgröße
    fontsize_medium : int
        Mittlere Schriftgröße
    fontsize_big : int
        Große Schriftgröße
    dpi : int
        Auflösung der Plots
    """
    plt.rcParams['figure.dpi'] = dpi
    plt.rc('font', size=fontsize_small)
    plt.rc('axes', titlesize=fontsize_small)
    plt.rc('axes', labelsize=fontsize_medium)
    plt.rc('xtick', labelsize=fontsize_small)
    plt.rc('ytick', labelsize=fontsize_small)
    plt.rc('legend', fontsize=fontsize_small)
    plt.rc('figure', titlesize=fontsize_big)
    plt.rc('lines', linewidth=1, color='dodgerblue')


def plot_spectrum_analysis(TRDC_W, TRDC_H, meas_w, meas_h, exc_rs_w, exc_rs_h,
                           meas_filename, meas_path, save_signal, subpltPos_func):
    """
    Erstellt Figure 0: Spektrum-Analyse Plot (optional, auskommentiert).
    
    Parameters:
    -----------
    TRDC_W : np.array
        Frequenzvektor für Transducer
    TRDC_H : np.array
        Frequenzgang Transducer
    meas_w : np.array
        Frequenzvektor Messung
    meas_h : np.array
        FFT Messung
    exc_rs_w : np.array
        Frequenzvektor Anregung
    exc_rs_h : np.array
        FFT Anregung
    meas_filename : str
        Messdateiname
    meas_path : str
        Speicherpfad
    save_signal : bool
        Speichern des Plots
    subpltPos_func : callable
        Subplot-Position Funktion
    """
    
    setup_plot_formatting()
    
    fig = plt.figure(0)
    rows = 3
    cols = 1
    subpltpos0 = subpltPos_func(rows, cols)
    
    plt.subplots_adjust(hspace=0.5)
    linecolor = 'dodgerblue'
    lw = 0.8
    
    ax0 = plt.subplot(rows, cols, subpltpos0[0])
    ax0.plot(TRDC_W * 1e-3, abs(TRDC_H), color=linecolor, lw=lw)
    ax0.set_xlim(0, 300)
    ax0.grid(True)
    ax0.set_title('Transducer Frequency-Response')
    
    ax1 = plt.subplot(rows, cols, subpltpos0[1])
    ax1.plot(np.fft.fftshift(meas_w) * 1e-3, abs(np.fft.fftshift(meas_h)), color=linecolor, lw=lw)
    ax1.set_xlim(0, 300)
    ax1.grid(True)
    ax1.set_title('Echo')
    
    ax2 = plt.subplot(rows, cols, subpltpos0[2])
    ax2.plot(np.fft.fftshift(exc_rs_w) * 1e-3, abs(np.fft.fftshift(exc_rs_h)), color=linecolor, lw=lw)
    ax2.set_xlim(0, 300)
    ax2.set_title('distorted excitation signal')
    ax2.grid(True)
    
    if save_signal:
        fig.savefig(f"{meas_path}/Auswertung/{meas_filename.removesuffix('.asd')}_spectrum.png")


def plot_signal_analysis(meas_filename, exc_rsmpl_ROI_t, exc_rsmpl_ROI, exc_dist,
                         t_ROI, meas_ROI, exc_rsmpl_ROI_t_centered, autocor_exc_dist,
                         meas_path, save_signal, subpltPos_func):
    """
    Erstellt Figure 2: Signal-Analyse Plot mit 4 Subplots.
    
    Parameters:
    -----------
    meas_filename : str
        Messdateiname
    exc_rsmpl_ROI_t : np.array
        Zeitvektor Anregungssignal (µs)
    exc_rsmpl_ROI : np.array
        Anregungssignal
    exc_dist : np.array
        Verzerrtes Anregungssignal
    t_ROI : np.array
        Zeitvektor ROI
    meas_ROI : np.array
        ROI Messsignal
    exc_rsmpl_ROI_t_centered : np.array
        Zentrierter Zeitvektor für Autokorrelation
    autocor_exc_dist : np.array
        Autokorrelation des verzerrten Anregungssignals
    meas_path : str
        Pfad zur Speicherung
    save_signal : bool
        Speichern des Plots
    subpltPos_func : callable
        Funktion zum Berechnen von Subplot-Positionen
    """
    
    setup_plot_formatting()
    
    fig = plt.figure(2, figsize=(7, 5))
    plt.suptitle(meas_filename.removesuffix(".asd"), fontsize='medium')
    plt.subplots_adjust(hspace=0.8)
    
    rows, cols = 4, 1
    subpltpos = subpltPos_func(rows, cols)
    linecolor = 'dodgerblue'
    lw = 0.8
    
    # Subplot 1: Undistorted Source Signal
    ax1 = plt.subplot(rows, cols, subpltpos[0])
    ax1.set_title('source signal')
    ax1.set_ylabel('[V]')
    ax1.grid()
    ax1.plot(exc_rsmpl_ROI_t, exc_rsmpl_ROI, color=linecolor, lw=lw)
    
    # Subplot 2: Distorted Source Signal
    ax2 = plt.subplot(rows, cols, subpltpos[1])
    ax2.set_title('distorted source signal')
    ax2.set_ylabel('[V]')
    ax2.grid()
    ax2.plot(exc_rsmpl_ROI_t, exc_dist, color=linecolor, lw=lw)
    
    # Subplot 3: ROI from Measurement
    ax12 = plt.subplot(rows, cols, subpltpos[2])
    ax12.plot(t_ROI - min(t_ROI), meas_ROI, color=linecolor, lw=lw)
    ax12.set_title('ROI from measurement')
    ax12.set_ylabel('[%BSH]')
    ax12.grid()
    
    # Subplot 4: Autocorrelation
    ax3 = plt.subplot(rows, cols, subpltpos[3])
    ax3.set_title('autocorrelation from distorted source signal')
    ax3.set_ylabel('r-factor')
    ax3.set_xlabel('in µs')
    ax3.set_ylim(-1.1, 1.1)
    ax3.grid()
    ax3.plot(exc_rsmpl_ROI_t_centered, autocor_exc_dist, color=linecolor, lw=lw)
    
    if save_signal:
        fig.savefig(f"{meas_path}/Auswertung/{meas_filename.removesuffix('.asd')}_correlation.png")


def plot_received_signal(t, meas_sig, cor_sign, t1_ROI, t2_ROI, TOF, cor_ROI_peaks,
                         peakvals, meas_filename, meas_path, xlim=2000, save_signal=False,
                         subpltPos_func=None):
    """
    Erstellt Figure 3: Empfangenes Signal & Korrelation Plot.
    
    Parameters:
    -----------
    t : np.array
        Zeitvektor (µs)
    meas_sig : np.array
        Messsignal
    cor_sign : np.array
        Korrelationssignal
    t1_ROI : float
        Start der ROI (µs)
    t2_ROI : float
        Ende der ROI (µs)
    TOF : float
        Time of Flight
    cor_ROI_peaks : np.array
        Indizes der Peaks in Korrelation
    peakvals : np.array
        Peak-Amplituden
    meas_filename : str
        Messdateiname
    meas_path : str
        Pfad zur Speicherung
    xlim : float
        X-Achsen-Limit
    save_signal : bool
        Speichern des Plots
    subpltPos_func : callable
        Funktion zum Berechnen von Subplot-Positionen
    """
    
    setup_plot_formatting()
    
    fig = plt.figure(3, figsize=(7, 5))
    rows, cols = 2, 1
    subpltpos = subpltPos_func(rows, cols)
    plt.subplots_adjust(hspace=0.4)
    plt.suptitle(meas_filename.removesuffix(".asd"), fontsize='large')
    
    linecolor = 'dodgerblue'
    lw = 0.8
    LW_SMALL = 0.3
    alpha = 0.6
    
    # Subplot 1: Received Signal
    ax4 = plt.subplot(rows, cols, subpltpos[0])
    ax4.plot(t, meas_sig, color=linecolor, lw=lw)
    ax4.set_title('Received Signal')
    ax4.set_ylabel('[%BSH]')
    ax4.set_xlabel('TOF in µs', fontsize='small', loc='right')
    ax4.grid()
    ax4.set_xlim(0, xlim)
    ax4.plot(t1_ROI, 0, 'b|', markersize=500, alpha=alpha)
    ax4.plot(t2_ROI, 0, 'b|', markersize=500, alpha=alpha)
    ax4.text(t1_ROI + 0.5 * (t2_ROI - t1_ROI), min(meas_sig), "ROI",
             color='b', fontsize='small', ha='center')
    
    # Subplot 2: Correlation with Peaks
    ax5 = plt.subplot(rows, cols, subpltpos[1])
    ax5.plot(t, cor_sign, color=linecolor, lw=lw)
    ax5.set_title('Correlated with distorted signal')
    ax5.set_ylabel('r-faktor')
    ax5.set_xlabel('TOF in µs', fontsize='small', loc='right')
    ax5.set_xlim(0, xlim)
    ax5.set_ylim(-0.5, 0.5)
    ax5.grid()
    
    # Peak-Markierungen
    ax5.plot(t[cor_ROI_peaks], cor_sign[cor_ROI_peaks], marker='o',
             fillstyle='none', ms=5, mec='red', lw=0)
    
    # Peak-Werte beschriften
    for x, i, j, loc, off in zip(np.round(peakvals, decimals=4), t[cor_ROI_peaks],
                                   cor_sign[cor_ROI_peaks], ["right", "center", "left"],
                                   [-10, 0, +10]):
        ax5.text(i + off, j + 0.03, f"{x}", ha=loc, fontsize=5)
    
    # TOF-Markierung
    ax5.plot(TOF, 0, 'r|', markersize=500, linewidth=LW_SMALL, alpha=alpha)
    ax5.text(TOF + 200, min(cor_sign), f"projected TOF={TOF}µs",
             color='r', fontsize='small')
    
    if save_signal:
        fig.savefig(f"{meas_path}/Auswertung/{meas_filename.removesuffix('.asd')}_received.png")


def plot_processed_signal_correlation(t, prcsd, t1_ROI, t2_ROI, cor_prcsd, t_cor_prcsd_max,
                                       cor_prcsd_peak, TOF_prcsd, meas_filename, meas_path,
                                       xlim=2000, save_signal=False, subpltPos_func=None):
    """
    Erstellt Figure 4: Verarbeitetes Signal & Korrelation Plot (optional, auskommentiert).
    
    Parameters:
    -----------
    t : np.array
        Zeitvektor (µs)
    prcsd : np.array
        Verarbeitetes Signal
    t1_ROI : float
        Start der ROI (µs)
    t2_ROI : float
        Ende der ROI (µs)
    cor_prcsd : np.array
        Korrelation des verarbeiteten Signals
    t_cor_prcsd_max : np.array
        Zeit des Maximalwertes
    cor_prcsd_peak : float
        Maximalwert der Korrelation
    TOF_prcsd : np.array
        TOF des verarbeiteten Signals
    meas_filename : str
        Messdateiname
    meas_path : str
        Speicherpfad
    xlim : float
        X-Achsen-Limit
    save_signal : bool
        Speichern des Plots
    subpltPos_func : callable
        Subplot-Position Funktion
    """
    
    setup_plot_formatting()
    
    fig = plt.figure(4, figsize=(7, 5))
    rows = 2
    cols = 1
    subpltpos = subpltPos_func(rows, cols)
    plt.subplots_adjust(hspace=0.4)
    plt.suptitle(meas_filename.removesuffix(".asd"), fontsize='large')
    
    linecolor = 'dodgerblue'
    lw = 0.8
    LW_SMALL = 0.3
    alpha = 0.6
    
    # Subplot 1: Processed Signal
    ax6 = plt.subplot(rows, cols, subpltpos[0])
    ax6.set_title('Signal processed with extracted transferfunction')
    ax6.plot(t, prcsd, color=linecolor, lw=lw)
    ax6.set_xlim(0, xlim)
    ax6.plot(t1_ROI, 0, 'b|', markersize=500, alpha=alpha)
    ax6.plot(t2_ROI, 0, 'b|', markersize=500, alpha=alpha)
    ax6.text(t1_ROI + 0.5 * (t2_ROI - t1_ROI), min(prcsd), "ROI",
             color='b', fontsize='small', ha='center')
    ax6.set_xlabel('TOF in µs', fontsize='small', loc='right')
    ax6.grid()
    
    # Subplot 2: Correlation with Processed Signal
    ax7 = plt.subplot(rows, cols, subpltpos[1])
    ax7.set_title('correlated with undistorted signal')
    ax7.plot(t, cor_prcsd, color=linecolor, lw=lw)
    ax7.set_xlim(0, xlim)
    ax7.plot(t_cor_prcsd_max, cor_prcsd_peak, marker='o', ms=5, mec='red', fillstyle='none')
    ax7.plot(TOF_prcsd, 0, 'r|', markersize=500, linewidth=LW_SMALL, alpha=alpha)
    ax7.text(TOF_prcsd + 200, min(cor_prcsd), f"projected TOF={TOF_prcsd}µs",
             color='r', fontsize='small')
    ax7.grid()
    ax7.set_xlabel('TOF in µs', fontsize='small', loc='right')
    ax7.set_ylabel('r-faktor')
    
    if save_signal:
        fig.savefig(f"{meas_path}/Auswertung/{meas_filename.removesuffix('.asd')}_processed.png")


def plot_matched_filter_with_metrics(ax, t, matched_flt, TOF, cor_ROI_peaks, cor_sign, 
                                      peakvals, peak_metrics, metrics_infobox_text,
                                      xlim=1000):
    """
    Plottet Matched-Filter Output mit Peak-Analyse-Metriken in Info-Box.
    
    Parameters:
    -----------
    ax : matplotlib axis
        Die zu verwendende Achse
    t : np.array
        Zeitvektor in µs
    matched_flt : np.array
        Matched-Filter Output
    TOF : float
        Time of Flight (projiziert)
    cor_ROI_peaks : np.array
        Indizes der erkannten Peaks
    cor_sign : np.array
        Korrelationssignal
    peakvals : np.array
        Amplituden der Peaks
    peak_metrics : dict
        Berechnet Peak-Metriken
    metrics_infobox_text : str
        Formatierter Text für Info-Box
    xlim : float
        X-Achsen-Limit
    
    Returns:
    --------
    ax : matplotlib axis
        Die gefüllte Achse
    """
    
    linecolor = 'dodgerblue'
    lw = 0.8
    
    # Hauptplot
    ax.plot(t, matched_flt, color=linecolor, lw=lw, label='Matched Filter')
    ax.plot(TOF, 0, 'r|', markersize=500, lw=0.1, alpha=0.6)
    ax.text(TOF + 10, max(matched_flt), f"projected TOF={TOF}µs", 
            color='r', fontsize='small')
    
    # Peak-Markierungen
    ax.plot(t[cor_ROI_peaks], cor_sign[cor_ROI_peaks], marker='o', 
            fillstyle='none', ms=5, mec='red', lw=0, label='Detected Peaks')
    
    # Peak-Werte beschriften
    for x, i, j, loc, off in zip(np.round(peakvals, decimals=4), t[cor_ROI_peaks], 
                                   cor_sign[cor_ROI_peaks], ["right", "center", "left"], 
                                   [-10, 0, +10]):
        ax.text(i + off, j + 0.03, f"{x}", ha=loc, fontsize=5)
    
    ax.set_title('Matched Filter Output')
    ax.set_xlim(0, xlim)
    ax.set_ylim(-1, 1)
    ax.set_xlabel('TOF in µs', fontsize='small', loc='right')
    ax.set_ylabel('Normalized Cross-Correlation', fontsize='small')
    ax.grid(True)
    ax.legend(loc='upper left', fontsize='small')
    
    # INFO-BOX mit Metriken (rechts unten)
    props = dict(boxstyle='round', facecolor='wheat', alpha=0.8)
    ax.text(0.98, 0.02, metrics_infobox_text, transform=ax.transAxes, fontsize=8,
            verticalalignment='bottom', horizontalalignment='right', bbox=props, 
            family='monospace')
    
    return ax
