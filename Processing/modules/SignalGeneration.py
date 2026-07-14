# -*- coding: utf-8 -*-
"""
Created on Thu Dec 18 12:04:57 2025

@author: beckeran
"""

import os
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

def readSignalFromFile(path):
    filenames = []
    signals = dict()
    os.chdir(path)
    for files in os.listdir(path):
        if files.endswith(".csv"):
            filenames.append(files)

    for filename in filenames:
        csv_content = np.genfromtxt(f"{path}/{filename}", delimiter=" ,  ",dtype=float)
        signals[filename] =  csv_content
        
    return signals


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
    t-=t_off
    
    exc_SR = len(t)/max(t)
    
    return values, t, exc_SR

def makeTBase(pw, sr):
    N = int(np.round(pw * sr))
    t = np.linspace(0, pw, N, endpoint=False)
    return t

'''Signal generation'''
def genChirp(A,fs,fe,pw,t):
    bw      = fe - fs                # Bandbreite
    signal = A * np.sin(2*np.pi*(fs*t+0.5*(bw/pw)*t**2))
    
    return signal

def genPsdChirp(A,fs,fe,pw,t):
    bw      = fe - fs                # Bandbreite
    signal = A * sp.signal.square(2*np.pi*(fs*t+0.5*(bw/pw)*t**2))
    
    return signal


def genBarker13(A, f0, sr):
    seq = np.array([1,1,1,1,1,-1,-1,1,1,-1,1,-1,1])
    N = len(seq)
    
    t_i=np.arange(0,(1/f0)-(1/sr),1/sr)
    chip = sp.signal.square(2*np.pi*f0*t_i)

    chips = []
    for bit in seq:
        chips.append(A * bit * chip)
    signal = np.concat(chips)
    t = np.linspace(0,((1/f0)*N),len(signal))

    signal = np.concatenate(chips)
    
    return signal, t

def genBarker5(A, f0, sr):
    seq = np.array([1,1,1,-1,1])
    N = len(seq)
    
    t_i=np.arange(0,(1/f0)-(1/sr),1/sr)
    chip = sp.signal.square(2*np.pi*f0*t_i)

    chips = []
    for bit in seq:
        chips.append(A * bit * chip)
    signal = np.concat(chips)
    t = np.linspace(0,((1/f0)*N),len(signal))

    signal = np.concatenate(chips)
    
    return signal, t



def genRectBark13Mod(A, f0, sr, t, rep):
    seq = np.array([1,1,1,1,1,-1,-1,1,1,-1,1,-1,1])
    chip_duration = rep * (1 / f0)
    t_chip = np.linspace(0, chip_duration-(1/sr), int((chip_duration)*sr))
    chip = sp.signal.square(2 * np.pi * f0 * t_chip)
    signal = np.empty(0)
    
    for bit in seq:
        signal = np.append(signal, chip*bit)
    return signal


    
def MakeCsvFile(signal, t, filename, path):
    os.chdir(path)
    t= np.round(t, decimals=5)
    np.savetxt(filename, np.column_stack((signal, t)), delimiter=" ,  ", fmt='%.4e')