"""
Author: Andreas Becker
For Fraunhofer IZFP
Date: 17.03.24

Description: 
This Script generates a csv file for a Lookup-table with n_val number of values, 
representing a stepped sine wave with a linear frequency sweep from f1 to f2
for a set number of values per period (n_prd).
Plots are generated for Inspection of the Waveform's Properties
"""

# %matplotlib ipympl
import LUT_func as func
import numpy as np
import scipy as sp


# Amplitude in %
A = 100
# total number of samples
N = 1024

save_signal=False

'''Path and file-listing'''
signalpath = r"C:\Users\Beckeran\OneDrive - htwsaar.de\Master\Signale\predistorted"
LUTpath = r"X:\Sensorapplikation\01_Studenten_Gäste\AnBecker\Masterarbeit\LUTs"
signals = func.readSignalFromCSV(signalpath)
LUTs = dict()
for signal in signals:
    # print(f"type of passed object:{type(signal)}, Value of passed object: {signal}")
    if signal == "Chirp_25kHzto75kHz_260µs.csv" or "Chirp_25kHzto75kHz_260µs_PD.csv":
        LUTs[signal] = func.genLUTchirp(signals[signal], A)
    else:
        LUTs[signal] = func.genLUTrect(signals[signal], A)

for signal in signals:
        func.MakeLUTCsv(LUTs[signal], f"LUT_{signal}", LUTpath)
