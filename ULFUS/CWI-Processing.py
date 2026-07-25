"""
CWI Processing - Envelope Analysis

Reads ULFUS .cwi files, processes A-scans with bandpass filtering
and envelope detection. Generates comprehensive B-scan visualizations.

Author: Andreas Becker
Last edited: 25.03.26

AI USAGE DECLARATION:
- AI Agent: GitHub Copilot using Claude Haiku 4.5
- AI Modifications: Code organization and structure improvements (Mar 25)
  * Reformatted configuration section headers and layout
  * Updated metadata printing formatting with alignment
  * Integrated plot_title parameter into visualization calls
  * Refactored comment style consistency
- User-Written Core: Original main structure, processing workflow, and logic
  * A-scan processing loop and algorithm
  * DataFrame creation and B-scan extraction
  * Data flow and processing pipeline
  * Function selections and calling sequence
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
plot_title = "50kHz Puls"

# Data parameters
ascan_start = int(0)
ascan_end = int(10000)
bscan_start = int(0)
bscan_end = int(7000)

# Grid position selection
B_xpos = 'x10'
A_xpos = 'x10'
A_ypos = 'y10'
B_ypos = 'y10'

# Filter parameters (Hz)
f_low = 1e3
f_high = 100e3

# C-Scan plane parameters
c_plane = (1500, 2000)

# File paths and names
path = r'/local/master-thesis/Messungen/PK6 Flächenscans/'

# ============================================================================
# DATA LOADING
# ============================================================================

print("Loading data...")
asd_fnames, cwi_fnames, txt_fnames = fh.getFilenames(path)
meta, data_bytes = fh.getCWIdata(cwi_fnames[3])

# Display metadata
print("\n" + "="*60)
print("METADATA")
print("="*60)
for key, value in meta.items():
    print(f"  {key:20s}: {value}")
print("="*60)

# ============================================================================
# A-SCAN PROCESSING
# ============================================================================

print("\nProcessing A-scans...")
ascans = dh.CWI2ascans(meta, data_bytes)

# Initialize output arrays
ascans_ftd = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))
ascans_env = np.zeros((meta['n_s'], meta['n_x']*meta['n_y']))

# Process each A-scan
for i in range(ascans.shape[1]):
    ascans_ftd[:,i], ascans_env[:,i] = prc.aScanProcessing(meta, ascans[:,i], f_low, f_high)

# ============================================================================
# DATAFRAME CONVERSION & B-SCAN EXTRACTION
# ============================================================================

print("Creating dataframes and extracting B-scans...")

# Convert to DataFrames
CWI_df = dh.aScan2df(meta, ascans_ftd)
CWI_env_df = dh.aScan2df(meta, ascans_env)

idx = CWI_env_df.index.tolist()
cols = CWI_env_df.columns.tolist()

# Extract A-scan at specified position
a_scan = CWI_df.loc[A_ypos, A_xpos]
ascan_env = CWI_env_df.loc[A_ypos, A_xpos]

# Extract B-scan plane
if meta['scan_ax'] == 1:
    b_plane_env = CWI_env_df.loc[:, B_xpos]
    A_pos = int(A_ypos.removeprefix('y'))
    
elif meta['scan_ax'] == 0:
    b_plane_env = CWI_env_df.loc[B_ypos, :]
    A_pos = int(A_xpos.removeprefix('x'))

# Convert DataFrames to arrays
def df2array(df_plane):
    """Convert DataFrame B-scan plane to 2D array"""
    arr = np.empty((len(a_scan), len(df_plane)))
    for n, i in enumerate(df_plane.index):
        arr[:, n] = df_plane[i].tolist()
    return arr

bscan_env = df2array(b_plane_env)

# ============================================================================
# VISUALIZATION
# ============================================================================

print("\nGenerating visualizations...")

# Show grid position reference
ph.orientation_df(idx, cols, B_xpos, (A_xpos, A_ypos))

# A-Scan comparison visualizations
print("  1. A-Scan: Filtered signal")
ph.plotAscansCWI(meta, a_scan[ascan_start:ascan_end], A_pos, 'b')

print("  2. A-Scan: Envelope")
ph.plotAscansCWI(meta, ascan_env[ascan_start:ascan_end], A_pos, 'r')

# B-Scan visualization
print("  3. B-Scan: Envelope")
ph.plotBscans(meta, bscan_env, bscan_start, bscan_end, B_xpos, plot_title=plot_title)

print("\nDone! Displaying plots...")
plt.show()
plt.close('all')
