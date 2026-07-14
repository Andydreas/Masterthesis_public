# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""

#Autor: AB
#20.09.23

#C-Scan incorrect

import filehandling as fh
import DataHandling as dh
import plotting as plot

a_scan_start = int(2000)
a_scan_end= int(3000)
start_Cplane = int(2200)-a_scan_start
end_Cplane = int(2400)-a_scan_start
f1 = 20e3
f2 = 80e3
params = dict

show_markers=True

'''Path and filehandling'''
path = r'\\mess-gr\Messdaten_GR\240 000 ModUS Bau\OSSCAR\2024-11-05 OSSCAR PK6'
filename = r'OSCR PK6 Riss 1cm-01-05.11.2024 11_51_46.cwi'

'''Dataprocessing'''
data_bytes,hdr_text = fh.getDataFromFile(path,filename)
p = fh.getParamsfromhdr(hdr_text)

a_scans, a_scans_cut = dh.meas2ascan(p, data_bytes, a_scan_start, a_scan_end)
a_scans_scaled, a_scans_filt = dh.AscanProcessing(p, a_scans_cut, f1, f2)

c_scan_plane, c_scan = dh.Ascan2Cscan(p, start_Cplane, end_Cplane, a_scans_scaled)
        
plot.createImage(p, a_scans_scaled, a_scan_start, a_scan_end, c_scan_plane, start_Cplane, end_Cplane, show_markers )

