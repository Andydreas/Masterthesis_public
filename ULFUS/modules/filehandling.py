"""

File: filehand.py

last edited on Fri 30.01.26

@author: Andreas Becker

Filehandling for cwi files from ULFUS
"""



import os
import numpy as np

Metadata = dict

def getFilenames(path):
    
    os.chdir(path)                                                              # change to path from passed param
    dircontent = os.listdir(path)                                               # list content of given directory
    asd = list()
    cwi = list()
    txt = list()
    for i in range(len(dircontent)):
        if dircontent[i].endswith('.asd'):                                      # get filenames of *.asd files
            asd.append(dircontent[i])
        if dircontent[i].endswith('.cwi'):                                      # get filenams of *.cwi files
            cwi.append(dircontent[i])
        if dircontent[i].endswith('.txt'):                                      # get filenams of *.txt files
            txt.append(dircontent[i])
        
    return asd, cwi, txt

def getexcTXTData(path,fName):
    os.chdir(path)
    content = np.loadtxt(
        fName,
        delimiter=",",   
        skiprows=5   
    )
    
    values = content[:,1]
    t = content[:,0]
    t_off=t[0]
    t-=t_off
    
    exc_SR = len(t)/max(t)
    
    return values, t, exc_SR

def getCWIdata(filename):
    
    file = open(filename, 'rb')                                                 # open specified file
    content = file.read()                                                       # read all content from File
    
    #-------- seperating header and Data -----------
    hdr_start = content.find(b'<GXML_Root>')                                    # find Line with Start of Header
    hdr_size = int.from_bytes(content[0:hdr_start], 
                              byteorder='little')+hdr_start                     # read size of Header from Start-byte
    data_bytes = content[hdr_size:len(content)]                                 # read binary Data-Cluster
    hdr_text = str(content[hdr_start:hdr_size])                                 # read header text per line into list
    
    '''Parameter'''
    SR_max = 240e6                                                              # maxmum samplingrate of Device
    
    #-------- extract Metadata from Header ---------
    #n_x: number of measurments along x-axis in grid
    #n_y: number of measurments along y-axis in grid
    #n_x: number of samples in one measurement
    #sr : downsampling factor from SR_max
    #bsh: amplitude resolution (De: BildSchirmHöhe)
    #scan_ax: axis which was scanned along (in correspondance to index-axis)
    #snd_vel: sound velocity of the scanned material
    
    metadata = {
        'fName': filename,
        'n_x' : int(hdr_text[hdr_text.rfind("<x type='I32'>"):hdr_text.find("</x>")].removeprefix("<x type='I32'>")),
        'n_y' : int(hdr_text[hdr_text.rfind("<y type='I32'>"):hdr_text.find("</y>")].removeprefix("<y type='I32'>")),
        'n_s' : int(hdr_text[hdr_text.rfind("<a-scan_samples type='I32'>"):hdr_text.find("</a-scan_samples>")].removeprefix("<a-scan_samples type='I32'>")),
        'sr'  : SR_max/int(hdr_text[hdr_text.rfind("<downsampling"):hdr_text.find("</downsampling>")].removeprefix("<downsampling type='U16'>")),
        'bsh' : int(8192),
        'scan_ax' : int(hdr_text[hdr_text.rfind("<scan_axis type='U16'>"):hdr_text.find("</scan_axis>")].removeprefix("<scan_axis type='U16'>")),
        'snd_vel' : int(hdr_text[hdr_text.rfind("<sound_velocity type='DBL'>"):hdr_text.find("</sound_velocity>")].removeprefix("<sound_velocity type='DBL'>"))
        }
    
    return metadata, data_bytes


# unused and not relevant for this project

def getASDdata(fName):
    
    data_prefix = 'data ='                                                      # begin of DataCluster
    ds_prefix   = 'downsampling ='                                              # Line for Samplerate
    gain_prefix = 'gain = '                                                     # Line for Gain Value
    SAP_prefix = 'sap length = '
    sr_max = 240e6                                                              # Samplerate
    
    file = open(fName)
    content = file.readlines()                                                  # reading all content
    
    '''Scanning for Data and Metadata Location'''
    for i in range(len(content)):                                               
        if content[i].startswith(data_prefix):
            data_line = i
    
    for i in range(len(content)):        
        if content[i].startswith(ds_prefix):
            SR_line = i
        if content[i].startswith(SAP_prefix):
            SAP_line = i
        if content[i].startswith(gain_prefix):
            Gain_line = i
        if content[i].startswith("[blends]"):
            break

    '''extracting Metadata'''        
    ds = content[SR_line]
    sr = sr_max/int(ds.removeprefix(ds_prefix).replace('"', '').replace(' ',''))
    SAP_len = int(content[SAP_line].removeprefix(SAP_prefix).replace('"', '').replace(',',''))
    gain = content[Gain_line]
    gain = int(gain.removeprefix(gain_prefix).replace('"', '').replace(',',''))/10e5
    
    '''writing Metadata'''
    meta = {
        'fName' : fName,
        'gain'     : gain,
        'sr'    : sr ,
        'bsh'   : 8192,
        'sap'   : SAP_len*2e-9}
    
    '''Extracting Data'''
    Data = content[data_line]
    data_prefix = Data.partition(">")[0]+Data.partition(">")[1]
    # cut out Data from line content
    Data = Data.removeprefix(data_prefix)
    Data = Data.replace('"', '')
    Data = Data.split()
    #convert Data from str to int
    Data = list(map(int,Data))
    
    return meta, Data

def getMAUSTXTdata(fName):
    
    meta=dict()
    
    file = open(fName)
    content = file.readlines()
    
    prm_line = content[1]
    prm_start = prm_line.find('{')+1
    prm_end = prm_line.find('}')
    Data_line = content[2]
    Data_start = Data_line.find('{')+1
    Data_end = Data_line.find('}')
    prm = np.fromstring(
        prm_line[prm_start:prm_end],
        sep=","   
    )
    Data = np.fromstring(
        Data_line[Data_start:Data_end],
        sep=","   
    )
    
    meta['n_s']=int(prm[25])
    meta['bsh']=8192
    meta['sr']= 40e6/(int(prm[19])+2)
    
    
    return meta, Data