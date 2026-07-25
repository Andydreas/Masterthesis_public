"""
File: plthandling.py

Last edited: 25.03.26

@author: Andreas Becker
@ai_assistant: GitHub Copilot (Claude Haiku 4.5)

Plothandling for cwi files from ULFUS

AI USAGE DECLARATION:
- AI Agent: GitHub Copilot using Claude Haiku 4.5
- AI Modifications: Visualization modernization and parameterization (Mar 24-25)
  * Added vmax, interpolation, and plot_title parameters to functions
  * Refactored figure layout from subplot2grid to cleaner fig/ax pattern
  * Improved colorbar positioning and label formatting
  * Unified colormap and styling across all B-scan visualizations
  * Updated title structure with main title + subtitle system
- User-Written Core: Original visualization functions and design
  * orientation_df: grid position visualization
  * plotAscansCWI and plotAscansASD: A-scan waveform plotting
  * plotBscans: B-scan 2D visualization approach
  * plotCscans: C-scan en face view design
  * Data normalization and scaling logic
  * Grid, colormap, and display parameter choices
"""

import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
import matplotlib.ticker as ticker
import pandas as pd
import numpy as np


def orientation_df(idx, cols, Bpos, Apos):
    data = [[f"x({x})|y({y})" for x in idx] for y in cols]                      # cell content for dataframe (unused)

    df = pd.DataFrame(                                                          # creat dataframe matching grid of measurements
        data,
        index=[f"{x}" for x in cols],
        columns=[f"{y}" for y in idx]
    )

    Bpos_idx = df.index.get_loc(Bpos)                                           # find index for specified B-Scan position
    Apos_idx = (df.index.get_loc(Apos[0])+1,df.columns.get_loc(Apos[1]))        # find index for specified A-Scan position
    
    # ------ Plotting --------
    fig, ax = plt.subplots()
    ax.axis("off")

    empty_cells = [["" for _ in range(len(df.columns))]
                   for _ in range(len(df.index))]

    table = ax.table(
        cellText=empty_cells,
        rowLabels=df.index,
        colLabels=df.columns,
        loc="center",
        cellLoc="center",
        # colWidths=[1] * len(df.columns)
    )

    table.auto_set_font_size(False)
    table.set_fontsize(13)
    table.scale(2, 2)

    
    for col in range(len(df.columns)):                                          # highlight B-Scan row
        table[( Bpos_idx+1, col)].set_facecolor("lightcoral") 
    table[Apos_idx].set_facecolor("lightskyblue")                               # highlight A-Scan position
    # plt.title("Position of specified scans")
    plt.show()
    
    return df


def plotAscansCWI(meta, Data, Apos, linecolor,t1_peak,t2_peak):
    "Parameters :\nmeta,\nData,\nApos,\nlinecolor,\nt1_peak,\nt2_peak"
    Data= Data/np.float64(meta['bsh'])*100                                      # normalize to amplitude resolution in percent
    t=np.arange(0,len(Data)/meta['sr'],1/meta['sr'])                            # create Timebase for A-Scan
    t=t[:len(Data)]
    

    
    #------- Plotting ---------
    plt.figure(1, figsize=[8,4])
    plt.rcParams['figure.dpi'] = 480
    plt.grid(True)
    plt.title(Apos)
    plt.ylim((-100,100))
    plt.ylabel('%BSH')
    plt.xlabel('TOF in µs')
    plt.plot(t*1e6, Data, color=linecolor)
    plt.plot(t1_peak,0, '|', color= 'lightcoral', markersize=500)
    # plt.plot(TOF,0, 'r|', markersize=500)
    
def plotAscansASD(meta, Data, t, start, end, fName, linecolor):
    Data= Data/np.float64(meta['bsh'])*100                                      # normalize to amplitude resolution in percent

    #------- Plotting ---------
    plt.figure(1, figsize=[8,4])
    plt.tick_params(which='major', direction='inout', length=6,
                    bottom=True,top=True,left=True,right=True,
                    labelbottom=True,labeltop=False,labelleft=True,labelright=False)
    plt.tick_params(which='minor', direction='inout', length=4,
                    bottom=True,top=True,left=True,right=True,
                    labelbottom=True,labeltop=False,labelleft=True,labelright=False)   
    plt.rcParams['figure.dpi'] = 480
    plt.grid(True,which='both')
    plt.title(fName,fontsize=12)
    plt.ylim((-100,100))
    plt.xlim((t[start],t[end]))
    plt.ylabel('%BSH',labelpad=1,fontsize=12)
    plt.xlabel('Zeit [µs]',loc='right',fontsize=12)
    plt.tick_params('both',labelsize=12)
    plt.minorticks_on()
    plt.grid(visible=True, which='major', color='grey', linestyle='--',alpha=0.8)
    plt.grid(visible=True, which='minor', color='lightgrey', linestyle=':')   
    plt.plot(t[start:end], Data[start:end], color=linecolor,linewidth=1.2)

def plotBscans(meta, Data, bscan_start, bscan_end, B_pos, vmax=100, interpolation='hanning', plot_title=""):
    """
    Plot B-Scan from bandpass filtered signals.
    
    Parameters:
    -----------
    meta : dict
        Metadata dictionary containing sampling rate and amplitude resolution
    Data : numpy array
        2D B-scan data array
    bscan_start, bscan_end : int
        Sample range to plot
    B_pos : str
        B-scan position (for subtitle)
    vmax : float
        Maximum value for colorbar scaling (default: 100 for %BSH)
    interpolation : str
        Interpolation method for imshow (default: 'hanning')
    plot_title : str
        Main title for the plot (displayed at top)
    """
    # Normalize data to amplitude resolution in percent
    data_norm = np.abs(Data) / np.float64(meta['bsh']) * 100
    data_plot = data_norm[bscan_start:bscan_end]
    x_size = data_plot.shape[1]
    
    # Create time base for y-axis
    t = np.arange(bscan_start/meta['sr'], bscan_end/meta['sr'], 1/meta['sr']) * 1e6
    
    # Setup positioning labels
    pos_xlabels = np.arange(0, x_size)
    xlabels = [f'y{i}' for i in pos_xlabels]
    ylabels = np.round(np.arange(t[0], t[-1]+1, 50), 0)
    pos_ylabels = np.round(np.linspace(0, t[-1]-t[0], len(ylabels)), 0)
    
    plt.rcParams['figure.dpi'] = 480
    fig = plt.figure(figsize=[6, 5])
    ax = fig.add_subplot(111)
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=14, fontweight='bold')
        subtitle = f'B-Scan Filtered - Slice through {B_pos}'
    else:
        subtitle = f'B-Scan Filtered - Slice through {B_pos}'
    
    ax.set_title(subtitle, fontsize=11)
    ax.set_ylabel('Depth (µs)', fontsize=10)
    ax.set_xlabel('Position', fontsize=10)
    ax.grid(True, lw=0.1, color='white')
    img = ax.imshow(data_plot, cmap='jet', vmin=0, vmax=vmax, origin='lower',
                    interpolation=interpolation, aspect='auto', extent=[0, x_size, t[0], t[-1]])
    cbar = plt.colorbar(img, ax=ax)
    cbar.set_label('Amplitude (%BSH)', fontsize=9)
    cbar.ax.tick_params(labelsize=8)
    ax.set_xticks(pos_xlabels)
    ax.set_xticklabels(xlabels, fontsize=8,rotation = 45)
    ax.set_yticks(pos_ylabels)
    ax.set_yticklabels(ylabels.astype(int), fontsize=8)
    ax.invert_yaxis()
    plt.tight_layout()
    plt.show()
    
def plotCscans(meta, cscan, plane, vmax=100, interpolation='kaiser', plot_title=""):
    """
    Plot C-Scan (en face view) of a specific depth plane.
    
    Parameters:
    -----------
    meta : dict
        Metadata dictionary
    cscan : numpy array
        2D C-scan data array
    plane : tuple
        (start_idx, end_idx) for depth range in samples
    vmax : float
        Maximum value for colorbar scaling (default: 100 for %BSH)
    interpolation : str
        Interpolation method for imshow (default: 'kaiser')
    plot_title : str
        Main title for the plot (displayed at top)
    """
    data_norm = (cscan / np.float64(meta['bsh'])) * 100
    
    plt.rcParams['figure.dpi'] = 480
    fig = plt.figure(figsize=[6, 5])
    ax = fig.add_subplot(111)
    
    plane_depth_start = plane[0] / meta['sr'] * 1e6
    plane_depth_end = plane[1] / meta['sr'] * 1e6
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=14, fontweight='bold')
        subtitle = f'C-Scan at {plane_depth_start:.1f}µs - {plane_depth_end:.1f}µs'
    else:
        subtitle = f'C-Scan at {plane_depth_start:.1f}µs - {plane_depth_end:.1f}µs'
    
    ax.set_title(subtitle, fontsize=11)
    ax.set_ylabel('X Position', fontsize=10)
    ax.set_xlabel('Y Position', fontsize=10)
    ax.grid(True, lw=0.1, color='white')
    
    img = ax.imshow(data_norm, cmap='jet', vmin=0, vmax=vmax, 
                    interpolation=interpolation, aspect='auto')
    cbar = plt.colorbar(img, ax=ax)
    cbar.set_label('Amplitude (%BSH)', fontsize=9)
    cbar.ax.tick_params(labelsize=8)
    
    plt.tight_layout()
    plt.show()


# ===== A-Scan Comparison Plotting Functions =====

def plotAscanComparison_subplots(meta, ascan_filtered, ascan_env, ascan_mf, start, end, A_pos, plot_title=""):
    """
    Plot all three A-scan processing stages in separate stacked subplots
    with individual y-axis scaling for clarity.
    
    Parameters:
    -----------
    meta : dict
        Metadata dictionary containing sampling rate and amplitude resolution
    ascan_filtered : numpy array
        Bandpass filtered A-scan signal
    ascan_env : numpy array
        Envelope of filtered A-scan
    ascan_mf : numpy array
        Matched filter output
    start, end : int
        Sample range to plot
    A_pos : int
        A-scan position (for subtitle)
    plot_title : str
        Main title for the plot (displayed at top)
    """
    # Normalize to amplitude resolution in percent
    filtered = ascan_filtered[start:end] / np.float64(meta['bsh']) * 100
    envelope = ascan_env[start:end] / np.float64(meta['bsh']) * 100
    mf = ascan_mf[start:end] / np.float64(meta['bsh']) * 100
    
    # Create timebase
    t = np.arange(0, len(filtered) / meta['sr'], 1 / meta['sr'])
    t = t[:len(filtered)]
    
    # Create subplots
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(12, 8), sharex=True)
    
    # Add main title and subtitle
    fig.suptitle(plot_title+f'\nA-Scan Comparison - Position {A_pos}', fontsize=14, fontweight='bold')
    plt.rcParams['figure.dpi'] = 480
    
    ax1.plot(t * 1e6, filtered, color='blue', linewidth=0.8)
    ax1.set_ylabel('Filtered Signal (%BSH)', fontsize=10)
    ax1.grid(True, alpha=0.3)
    ax1.set_title('bandpass filtered A-scan', fontsize=11)
    
    ax2.plot(t * 1e6, envelope, color='red', linewidth=0.8)
    ax2.set_ylabel('Envelope (%BSH)', fontsize=10)
    ax2.grid(True, alpha=0.3)
    ax2.set_title('enveloped A-scan', fontsize=11)
    
    ax3.plot(t * 1e6, mf, color='green', linewidth=0.8)
    ax3.set_ylabel('Matched Filter (r-factor)', fontsize=10)
    ax3.set_xlabel('Time of Flight (µs)', fontsize=10)
    ax3.grid(True, alpha=0.3)
    ax3.set_title('enveloped matched-Filter output', fontsize=11)
    
    plt.tight_layout()
    plt.show()


def plotAscanComparison_normalized(meta, ascan_filtered, ascan_env, ascan_mf, start, end, A_pos, plot_title=""):
    """
    Plot all three A-scan processing stages normalized to [0, 1]
    on a single plot for direct shape comparison.
    
    Parameters:
    -----------
    meta : dict
        Metadata dictionary containing sampling rate
    ascan_filtered : numpy array
        Bandpass filtered A-scan signal
    ascan_env : numpy array
        Envelope of filtered A-scan
    ascan_mf : numpy array
        Matched filter output
    start, end : int
        Sample range to plot
    A_pos : int
        A-scan position (for subtitle)
    plot_title : str
        Main title for the plot (displayed at top)
    """
    # Extract ranges
    filtered = ascan_filtered[start:end]
    envelope = ascan_env[start:end]
    mf = ascan_mf[start:end]
    
    # Normalize each signal to [0, 1]
    filtered_norm = (filtered - np.min(filtered)) / (np.max(filtered) - np.min(filtered))
    envelope_norm = (envelope - np.min(envelope)) / (np.max(envelope) - np.min(envelope))
    mf_norm = (mf - np.min(mf)) / (np.max(mf) - np.min(mf))
    
    # Create timebase
    t = np.arange(0, len(filtered) / meta['sr'], 1 / meta['sr'])
    t = t[:len(filtered)]
    
    # Plot
    fig = plt.figure(figsize=(12, 5))
    plt.rcParams['figure.dpi'] = 480
    plt.plot(t * 1e6, filtered_norm, 'b', label='Filtered Signal', linewidth=0.8, alpha=0.8)
    plt.plot(t * 1e6, envelope_norm, 'r', label='Envelope', linewidth=0.8, alpha=0.8)
    plt.plot(t * 1e6, mf_norm, 'g', label='Matched Filter', linewidth=0.8, alpha=0.8)
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=14, fontweight='bold', y=0.98)
        subtitle = f'Normalized A-Scan Comparison - Position {A_pos}'
        plt.title(subtitle, fontsize=11, pad=10)
    else:
        plt.title(f'Normalized A-Scan Comparison - Position {A_pos}', fontsize=12, fontweight='bold')
    
    plt.xlabel('Time of Flight (µs)', fontsize=10)
    plt.ylabel('Normalized Amplitude', fontsize=10)
    plt.legend(loc='upper right', fontsize=10)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()


def plotAscanComparison_envelope_overlay(meta, ascan_filtered, ascan_env, ascan_mf, start, end, A_pos, plot_title=""):
    """
    Plot envelope as baseline with matched filter overlay (scaled to envelope amplitude).
    Useful for visualizing matched filter peak detection capability.
    
    Parameters:
    -----------
    meta : dict
        Metadata dictionary containing sampling rate and amplitude resolution
    ascan_filtered : numpy array
        Bandpass filtered A-scan signal (for reference)
    ascan_env : numpy array
        Envelope of filtered A-scan
    ascan_mf : numpy array
        Matched filter output
    start, end : int
        Sample range to plot
    A_pos : int
        A-scan position (for subtitle)
    plot_title : str
        Main title for the plot (displayed at top)
    """
    # Normalize to amplitude resolution in percent
    envelope = ascan_env[start:end] / np.float64(meta['bsh']) * 100
    mf = ascan_mf[start:end] / np.float64(meta['bsh']) * 100
    
    # Create timebase
    t = np.arange(0, len(envelope) / meta['sr'], 1 / meta['sr'])
    t = t[:len(envelope)]
    
    # Normalize matched filter to envelope scale
    if np.max(np.abs(mf)) > 0:
        mf_scaled = (mf / np.max(np.abs(mf))) * np.max(envelope)
    else:
        mf_scaled = mf
    
    # Plot
    fig = plt.figure(figsize=(12, 5))
    plt.rcParams['figure.dpi'] = 480
    plt.fill_between(t * 1e6, 0, envelope, alpha=0.3, color='red', label='Envelope')
    plt.plot(t * 1e6, envelope, 'r-', linewidth=1.5, label='Envelope', alpha=0.9)
    plt.plot(t * 1e6, mf_scaled, 'g--', linewidth=1.2, label='Matched Filter (scaled)', alpha=0.8)
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=14, fontweight='bold', y=0.98)
        subtitle = f'Envelope with Matched Filter Overlay - Position {A_pos}'
        plt.title(subtitle, fontsize=11, pad=10)
    else:
        plt.title(f'Envelope with Matched Filter Overlay - Position {A_pos}', fontsize=12, fontweight='bold')
    
    plt.xlabel('Time of Flight (µs)', fontsize=10)
    plt.ylabel('Amplitude (%BSH)', fontsize=10)
    plt.legend(loc='upper right', fontsize=10)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()


# ===== B-Scan Comparison Functions (Envelope vs Matched Filter) =====

def plotBscanComparison_envelope(meta, data_env, bscan_start, bscan_end, B_pos, interpolation, vmax=100, plot_title=""):
    """Plot B-Scan from envelope signals with normalized scale.
    
    Parameters:
    -----------
    vmax : float
        Maximum value for colorbar scaling (default: 100 for %BSH)
    interpolation : str
        Interpolation method for imshow (default: 'hanning')
    plot_title : str
        Main title for the plot (displayed at top)
    """
    data_norm = np.abs(data_env) / np.max(data_env) * 100
    data_plot = data_norm[bscan_start:bscan_end]
    x_size = data_plot.shape[1]
    
    t = np.arange(bscan_start/meta['sr'], bscan_end/meta['sr'], 1/meta['sr']) * 1e6
    pos_xlabels = np.arange(0, x_size)
    xlabels = [f'y{i}' for i in pos_xlabels]
    ylabels = np.round(np.arange(t[0], t[-1]+1, 50), 0)
    pos_ylabels = np.round(np.linspace(0, t[-1]-t[0], len(ylabels)), 0)
    
    plt.rcParams['figure.dpi'] = 480
    fig = plt.figure(figsize=[6, 5])
    ax = fig.add_subplot(111)
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=14, fontweight='bold')
        subtitle = f'B-Scan Envelope - Slice through {B_pos}'
    else:
        subtitle = f'B-Scan Envelope - Slice through {B_pos}'
    
    ax.set_title(subtitle, fontsize=14)
    ax.set_ylabel('Time of Flight [µs]', fontsize=12)
    ax.set_xlabel('Position', fontsize=12)
    ax.grid(True, lw=0.1, color='white')
    img = ax.imshow(data_plot, cmap='turbo', vmin=5, vmax=vmax, origin='lower',
                    interpolation=interpolation, aspect='auto', extent=[0, x_size, t[0], t[-1]])
    cbar = plt.colorbar(img, ax=ax)
    ticks = np.arange(5, 105, step=5)
    cbar.set_ticks(ticks)
    cbar.set_label('Amplitude (%BSH)', fontsize=12)
    cbar.ax.tick_params(labelsize=8)
    ax.set_xticks(pos_xlabels)
    ax.set_xticklabels(xlabels, fontsize=8,rotation = 90)
    ax.set_yticks(pos_ylabels)
    ax.set_yticklabels(ylabels.astype(int), fontsize=8)
    ax.invert_yaxis()
    plt.tight_layout()
    plt.show()


def plotBscanComparison_matchedfilter(meta, data_mf_env, bscan_start, bscan_end, B_pos, interpolation,vmax=1, plot_title=""):
    """Plot B-Scan from matched filter envelope output.
    
    Parameters:
    -----------
    vmax : float
        Maximum value for colorbar scaling (default: 0.8 for correlation range)
    interpolation : str
        Interpolation method for imshow (default: 'hanning')
    plot_title : str
        Main title for the plot (displayed at top)
    """
    data_plot = data_mf_env[bscan_start:bscan_end]
    data_plot/= np.max(data_plot)
    x_size = data_plot.shape[1]
    
    t = np.arange(bscan_start/meta['sr'], bscan_end/meta['sr'], 1/meta['sr']) * 1e6
    pos_xlabels = np.arange(0, x_size)
    xlabels = [f'y{i}' for i in pos_xlabels]
    ylabels = np.round(np.arange(t[0], t[-1]+1, 50), 0)
    pos_ylabels = np.round(np.linspace(0, t[-1]-t[0], len(ylabels)), 0)
    
    plt.rcParams['figure.dpi'] = 480
    fig = plt.figure(figsize=[6, 5])
    ax = fig.add_subplot(111)
    
    # Add main title and subtitle
    if plot_title:
        fig.suptitle(plot_title, fontsize=12, fontweight='bold')
        subtitle = f'B-Scan Matched Filter (Enveloped) - Slice through {B_pos}'
    else:
        subtitle = f'B-Scan Matched Filter (Enveloped) - Slice through {B_pos}'
    
    ax.set_title(subtitle, fontsize=12)
    ax.set_ylabel('Time of Flight [µs]', fontsize=10)
    ax.set_xlabel('Position', fontsize=10)
    ax.grid(True, lw=0.1, color='white')
    img = ax.imshow(data_plot, cmap='turbo', vmin=0.05, vmax=vmax, origin='lower',
                    interpolation=interpolation, aspect='auto', extent=[0, x_size, t[0], t[-1]])
    cbar = plt.colorbar(img, ax=ax)
    ticks = np.arange(0.05, 1.05, step=0.05)
    cbar.set_ticks(ticks)
    cbar.set_label('Corr. [100%]', fontsize=10)
    cbar.ax.tick_params(labelsize=8)
    ax.set_xticks(pos_xlabels)
    ax.set_xticklabels(xlabels, fontsize=8,rotation = 90)
    ax.set_yticks(pos_ylabels)
    ax.set_yticklabels(ylabels.astype(int), fontsize=8)
    ax.invert_yaxis()
    plt.tight_layout()
    plt.show()


def plotBscanComparison_sidebyside(meta, data_env, data_mf_env, bscan_start, bscan_end, B_pos, 
                                   vmax_env=100, vmax_mf=1, interpolation='hanning', plot_title=""):
    """Plot both B-Scans (Envelope and Matched Filter) side-by-side.
    
    Parameters:
    -----------
    vmax_env : float
        Maximum value for envelope colorbar (default: 100 for %BSH)
    vmax_mf : float
        Maximum value for matched filter colorbar (default: 0.8 for correlation)
    interpolation : str
        Interpolation method for imshow (default: 'hanning')
    plot_title : str
        Main title for the plot (displayed at top)
    """
    data_env_norm = np.abs(data_env) / np.float64(meta['bsh']) * 100
    data_mf_norm = data_mf_env
    
    env_plot = data_env_norm[bscan_start:bscan_end]
    mf_plot = data_mf_norm[bscan_start:bscan_end]
    x_size = env_plot.shape[1]
    
    t = np.arange(bscan_start/meta['sr'], bscan_end/meta['sr'], 1/meta['sr']) * 1e6
    pos_xlabels = np.arange(0, x_size)
    xlabels = [f'y{i}' for i in pos_xlabels]
    ylabels = np.round(np.arange(t[0], t[-1]+1, 50), 0)
    pos_ylabels = np.round(np.linspace(0, t[-1]-t[0], len(ylabels)), 0)
    
    plt.rcParams['figure.dpi'] = 480
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=[12, 5])
    
    # Add main title if provided
    if plot_title:
        fig.suptitle(plot_title, fontsize=12, fontweight='bold')
    
    ax1.set_title(f'B-Scan Envelope - {B_pos}', fontsize=12, fontweight='bold')
    ax1.set_ylabel('Time of Flight [µs]', fontsize=10)
    ax1.set_xlabel('Position', fontsize=10)
    ax1.grid(True, lw=0.1, color='white')
    img1 = ax1.imshow(env_plot, cmap='turbo', vmin=0, vmax=vmax_env, origin='lower',
                      interpolation=interpolation, aspect='auto', extent=[0, x_size, t[0], t[-1]])
    cbar1 = plt.colorbar(img1, ax=ax1)
    ticks = np.linspace(mf_plot.min(), mf_plot.max(), num=10)
    cbar1.set_ticks(ticks)
    cbar1.set_label('Amplitude (%BSH)', fontsize=10)
    cbar1.ax.tick_params(labelsize=8)
    
    ax2.set_title(f'B-Scan Matched Filter (Enveloped) - {B_pos}', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Depth (µs)', fontsize=10)
    ax2.set_xlabel('Position', fontsize=10)
    ax2.grid(True, lw=0.1, color='white')
    img2 = ax2.imshow(mf_plot, cmap='jet', vmin=0, vmax=vmax_mf, origin='lower',
                      interpolation=interpolation, aspect='auto', extent=[0, x_size, t[0], t[-1]])
    cbar2 = plt.colorbar(img2, ax=ax2)
    cbar2.set_label('r-factor', fontsize=10)
    cbar2.ax.tick_params(labelsize=8)
    
    for ax in [ax1, ax2]:
        ax.set_xticks(pos_xlabels)
        ax.set_xticklabels(xlabels, fontsize=8,rotation=45)
        ax.set_yticks(pos_ylabels)
        ax.set_yticklabels(ylabels.astype(int), fontsize=8)
        ax.invert_yaxis()
    
    plt.tight_layout()
    plt.show()