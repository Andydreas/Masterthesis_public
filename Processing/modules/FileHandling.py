# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 12:04:57 2025

@author: beckeran
"""

'''reading Data from files'''

import os
from modules.readTrc import Trc
import numpy as np

'''Parameter'''
data_prefix = 'data ='          #begin of DataCluster
DS_prefix   = 'downsampling ='  #Line for Samplerate
Gain_prefix = 'gain = '         #Line for Gain Value
gain_prefix = 'gain = '         # Line for Gain Value
SAP_prefix = 'sap length = '
SR_max = 240e6                  #Samplerate
SAP_len = 10000e-9              #SAP length in seconds ()

def getFilenames(meas_path,exc_path):
    
    os.chdir(meas_path)                                                              # change to path from passed param
    measdir_content = os.listdir(meas_path)                                               # list content of given directory
    os.chdir(exc_path)
    excdir_content = os.listdir(exc_path)
    asd = list()
    txt = list()
    for i in range(len(measdir_content)):
        if measdir_content[i].endswith('.asd'):                                      # get filenames of *.asd files
            asd.append(measdir_content[i])
    for i in range(len(excdir_content)):        
        if excdir_content[i].endswith('.txt'):                                      # get filenams of *.txt files
            txt.append(excdir_content[i])
        
    return asd, txt

def read_data_asdfile(path,fName):
    
    meta={
          "max_BSH" : 8192 #Amplitude resolution
          }
    os.chdir(path)
    file = open(fName)
    content = file.readlines()
    
    for i in range(len(content)):                                               
        if content[i].startswith(data_prefix):
            data_line = i
    
    for i in range(len(content)):        
        if content[i].startswith(DS_prefix):
            SR_line = i
        if content[i].startswith(SAP_prefix):
            SAP_line = i
        if content[i].startswith(gain_prefix):
            Gain_line = i
        if content[i].startswith("[blends]"):
            break
    
    Data = content[data_line]
    dataprefix = Data.partition(">")[0]+Data.partition(">")[1]
    # cut out Data from line content
    Data = Data.removeprefix(dataprefix)
    Data = Data.replace('"', '')
    Data = Data.split()
    #convert Data from str to int
    Data = list(map(int,Data))
    '''scaling Data to %BSH'''
    for i, x in enumerate(Data):
        Data[i] = (x/meta["max_BSH"])*100
    
    '''extracting Metadata'''        
    ds = content[SR_line]
    SR = SR_max/int(ds.removeprefix(DS_prefix).replace('"', '').replace(' ',''))
    SAP_len = int(content[SAP_line].removeprefix(SAP_prefix).replace('"', '').replace(',',''))
    gain = content[Gain_line]
    gain = int(gain.removeprefix(gain_prefix).replace('"', '').replace(',',''))/10e5
    
    '''writing Metadata'''
    meta = {
        'fName'     : fName,
        'gain'      : gain,
        'sr'        : SR,
        'amp_res'   : 8192,
        'sap'       : SAP_len*2e-9}
    
    return Data, SR, meta

def read_data_txtfile(path,fName):
    os.chdir(path)
    content = np.loadtxt(
        fName,
        delimiter=",",   
        skiprows=5   
    )
    
    values = content[:,1]
    t = content[:,0]
    t_off=t[0]
    
    exc_SR = len(t)/max(t)
    
    return values, t, t_off, exc_SR

def read_data_trcfile(path,fName):
    
    trc = Trc()
    os.chdir(path)
    datX, datY, d = trc.open(fName)
    t_u = d["HORIZ_INTERVAL"]
    t_off = d["HORIZ_OFFSET"] 
    SR= round(1/t_u,0)
    #let TimeData begin at actual 0s
    datX = datX+abs(datX[0])
    datY = list(datY)

    return datY, SR, t_u, t_off

def handle_preset(meas_path, meas_filename, new_values, aligned, save_preset,
                  use_preset, rtol=1e-6, atol=1e-9):
    """
    use_preset = True  ? Preset MUSS geladen werden (Fehler wenn nicht vorhanden)
    use_preset = False ? neue Parameter verwenden (Preset optional speichern)
    """

    preset_file = meas_filename.removesuffix('.asd') + '_preset.txt'
    preset_path = os.path.join(meas_path, preset_file)

    # --- FALL 1: Preset erzwingen ---
    if use_preset==True:
        if not os.path.exists(preset_path):
            raise FileNotFoundError("Kein Preset vorhanden, bitte Preset erstellen")

        print("Preset-Modus aktiv - lade Parameter")

        try:
            values = np.loadtxt(preset_path)

            if values.shape != new_values.shape:
                raise ValueError("Preset hat falsches Format")

            return values, True

        except Exception as e:
            raise RuntimeError(f"Preset konnte nicht geladen werden: {e}")

    # --- FALL 2: Manuelle Parameter ---
    else:
        print("Manueller Modus  verwende aktuelle Parameter")

        old_values = None

        if os.path.exists(preset_path):
            try:
                old_values = np.loadtxt(preset_path)

                if old_values.shape != new_values.shape:
                    raise ValueError
            except Exception:
                print("Preset fehlerhaft  wird überschrieben")
                old_values = None

        # Vergleich
        save_needed = False

        if old_values is None:
            print("Kein gültiges Preset gefunden  erstelle neues")
            save_needed = True
        else:
            if not np.allclose(new_values, old_values, rtol=rtol, atol=atol):
                print("Parameter geändert  aktualisiere Preset")
                save_needed = True
            else:
                print("Parameter unverändert  kein Speichern nötig")

        # Speichern
        if aligned and save_preset and save_needed:
            np.savetxt(
                preset_path,
                new_values,
                delimiter=", ",
                fmt='%.4e'
            )
            print("Preset gespeichert")

        return new_values, False