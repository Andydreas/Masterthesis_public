"""
CWI Processing - B-Scan Comparison Analysis

Reads ULFUS .cwi files, processes A-scans with bandpass filtering,
envelope detection, and matched filtering. Generates B-scan comparisons
between envelope and matched filter outputs.

Author: Andreas Becker
Last edited: 25.03.26

AI USAGE DECLARATION:
- AI Agent: GitHub Copilot using Claude Haiku 4.5)
- AI Modifications: Configuration, formatting, and integration enhancements (Mar 24-25)
  * Configuration section structure with plot_title parameter
  * Metadata printing formatting and alignment improvements
  * Processing workflow organization and section headers
  * Function parameter passing and integration
- User-Written Core: Processing algorithm and workflow design
  * A-scan processing loop logic
  * DataFrame construction from processed signals
  * B-scan extraction algorithm
  * Processing choices (bandpass frequencies, filter type, envelope methods)
  * Visualization workflow sequencing
"""

import modules.filehandling as fh
import modules.datahandling as dh
import modules.plthandling as ph
import modules.SignalProcessing as prc

import matplotlib.pyplot as plt
import numpy as np
import scipy as sp

# ============================================================================
# CONFIGURATION
# ============================================================================

# Visualization title (displayed as main title on all plots)


# Data parameters
ascan_start = int(0)
ascan_end = int(10000)
bscan_start = int(0)
bscan_end = int(7000)

# Grid position selection
B_xpos = 'x12'
A_xpos = 'x12'
A_ypos = 'y10'
B_ypos = 'y10'

# Filter parameters (Hz)
f_low = 1e3
f_high = 100e3

# Excitation signal time window (µs)
t1_exc = 50
t2_exc = 330

# File paths and names
path = r"/local/master-thesis/Messungen/PK6 Flächenscans"
exc_path = r"/local/master-thesis/Messungen/Anregungssignale/"
exc_fName = r'Chirp_25kHzto75kHz_260us.txt'

# ============================================================================
# DATA LOADING
# ============================================================================

print("Loading data...")
asd_fnames, cwi_fnames, txt_fnames = fh.getFilenames(path)
sel_fname = cwi_fnames[2]
meta, data_bytes = fh.getCWIdata(sel_fname)
exc_sig, exc_t, exc_sr = fh.getexcTXTData(exc_path, exc_fName)

plot_title = 'Chirp'
dist_flag = False

if dist_flag == True:
    plot_title+=" distorted"

# Display metadata
print("\n" + "="*60)
print("METADATA")
print("="*60)
for key, value in meta.items():
    print(f"  {key:20s}: {value}")
print("="*60)

# ============================================================================
# SIGNAL PREPROCESSING
# ============================================================================

# Truncate excitation signal to specified time window
i_exc_t1 = np.where(np.isclose(exc_t*1e6, t1_exc, atol=0))[0][0]
i_exc_t2 = np.where(np.isclose(exc_t*1e6, t2_exc))[0][0]
exc_trunc = exc_sig[i_exc_t1:i_exc_t2]
exc_trunc_t = exc_t[i_exc_t1:i_exc_t2]

plt.plot(exc_trunc_t,exc_trunc)
# %%


# Resample excitation to match measurement sampling rate
exc_duration = exc_trunc_t[-1] - exc_trunc_t[0]
exc_new_len = int(np.round(exc_duration * meta['sr'])) + 1
exc_rs, exc_rs_t = sp.signal.resample(exc_trunc, exc_new_len, t=exc_trunc_t, domain='time')

# ============================================================================
# A-SCAN PROCESSING
# ============================================================================

print("\nProcessing A-scans...")
ascans = dh.CWI2ascans(meta, data_bytes)

# Initialize output arrays
ascans_ftd = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))
ascans_env = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))
ascans_mf = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))
ascans_mf_env = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))

# Process each A-scan
for i in range(ascans.shape[1]):
    ascans_ftd[:,i], ascans_env[:,i], ascans_mf[:,i], ascans_mf_env[:,i]  = prc.aScanProcessingMF(
        meta, ascans[:,i], exc_rs, f_low, f_high, dist_flag
    )


#=============================================================================
#
#=============================================================================



# ============================================================================
# DATAFRAME CONVERSION & B-SCAN EXTRACTION
# ============================================================================

print("Creating dataframes and extracting B-scans...")

# Convert to DataFrames
CWI_df = dh.aScan2df(meta, ascans_ftd)
CWI_env_df = dh.aScan2df(meta, ascans_env)
CWI_mf_df = dh.aScan2df(meta, ascans_mf)
CWI_mf_env_df = dh.aScan2df(meta, ascans_mf_env)

idx = CWI_env_df.index.tolist()
cols = CWI_env_df.columns.tolist()

# Extract A-scan at specified position
a_scan = CWI_df.loc[A_ypos, A_xpos]
ascan_env = CWI_env_df.loc[A_ypos, A_xpos]
ascan_mf = CWI_mf_df.loc[A_ypos, A_xpos]
ascan_mf_env = CWI_mf_env_df.loc[A_ypos, A_xpos]

# Extract B-scan plane
if meta['scan_ax'] == 1:
    b_plane_env = CWI_env_df.loc[:, B_xpos]
    b_plane_mf_env = CWI_mf_env_df.loc[:, B_xpos]
    A_pos = int(A_ypos.removeprefix('y'))
    
elif meta['scan_ax'] == 0:
    b_plane_env = CWI_env_df.loc[B_ypos, :]
    b_plane_mf_env = CWI_mf_env_df.loc[B_ypos, :]
    A_pos = int(A_xpos.removeprefix('x'))

# Convert DataFrames to arrays
def df2array(df_plane):
    """Convert DataFrame B-scan plane to 2D array"""
    arr = np.empty((len(a_scan), len(df_plane)))
    for n, i in enumerate(df_plane.index):
        arr[:, n] = df_plane[i].tolist()
    return arr

bscan_env = df2array(b_plane_env)
bscan_mf_env = df2array(b_plane_mf_env)

# ============================================================================
# VISUALIZATION
# ============================================================================

print("\nGenerating visualizations...")

# Show grid position reference
ph.orientation_df(idx, cols, B_xpos, (A_xpos, A_ypos))

# A-Scan comparisons (3 different viewing modes)
print("  1. A-Scan comparison: Stacked subplots")
ph.plotAscanComparison_subplots(meta, a_scan[ascan_start:ascan_end],
                                 ascan_env[ascan_start:ascan_end],
                                 ascan_mf_env[ascan_start:ascan_end],
                                 0, len(a_scan[ascan_start:ascan_end]), A_pos, plot_title)

print("  2. A-Scan comparison: Normalized overlap")
ph.plotAscanComparison_normalized(meta, a_scan[ascan_start:ascan_end],
                                   ascan_env[ascan_start:ascan_end],
                                   ascan_mf_env[ascan_start:ascan_end],
                                   0, len(a_scan[ascan_start:ascan_end]), A_pos, plot_title)

print("  3. A-Scan comparison: Envelope + MF overlay")
ph.plotAscanComparison_envelope_overlay(meta, a_scan[ascan_start:ascan_end],
                                         ascan_env[ascan_start:ascan_end],
                                         ascan_mf_env[ascan_start:ascan_end],
                                         0, len(a_scan[ascan_start:ascan_end]), A_pos, plot_title)

# B-Scan comparisons
print("  4. B-Scan: Envelope only")
ph.plotBscanComparison_envelope(meta, bscan_env, bscan_start, bscan_end, B_xpos,'hanning', plot_title=plot_title)

print("  5. B-Scan: Matched Filter only")
ph.plotBscanComparison_matchedfilter(meta, bscan_mf_env, bscan_start, bscan_end, B_xpos,'hanning', plot_title=plot_title)

# print("  6. B-Scan: Side-by-side comparison")
# ph.plotBscanComparison_sidebyside(meta, bscan_env, bscan_mf_env, bscan_start, bscan_end, B_xpos, plot_title=plot_title)

print("\nDone! Displaying plots...")
plt.show()
plt.close('all')
