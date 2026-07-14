"""
SignalExtraction.py

Modul für Signalzuschneidung und ROI-Extraktion:
- Timebase-Erstellung
- ROI-Extraktion aus Mess- und Anregungssignalen
- Signalvorbereitung und Resampling

Author: AB
last edit: 31.03.26
"""

import numpy as np
import scipy as sp


def create_timebase(meas_sig, meas_SR):
    """
    Erstellt einen Zeitvektor basierend auf Messsignallänge und Abtastrate.
    
    Parameters:
    -----------
    meas_sig : np.array
        Messsignal
    meas_SR : float
        Abtastrate des Messsignals in Hz
    
    Returns:
    --------
    t : np.array
        Zeitvektor in Sekunden
    """
    t = np.arange(0, len(meas_sig) / meas_SR, (1 / meas_SR))
    return t


def extract_excitation_roi(exc_sig, exc_t, t1_exc, t2_exc):
    """
    Extrahiert einen Bereich des Anregungssignals zwischen zwei Zeitpunkten.
    
    Parameters:
    -----------
    exc_sig : np.array
        Anregungssignal
    exc_t : np.array
        Zeitvektor des Anregungssignals
    t1_exc : float
        Startzeit in µs
    t2_exc : float
        Endzeit in µs
    
    Returns:
    --------
    exc_trunc : np.array
        Zugeschnittenes Anregungssignal
    exc_trunc_t : np.array
        Zugeschnittener Zeitvektor (normalisiert auf 0)
    """
    i_exc_t1 = np.where(np.isclose(exc_t, t1_exc / 1e6))[0][0]
    i_exc_t2 = np.where(np.isclose(exc_t, t2_exc / 1e6))[0][0]
    
    exc_trunc = exc_sig[i_exc_t1:i_exc_t2]
    exc_trunc_t = exc_t[i_exc_t1:i_exc_t2] - exc_t[i_exc_t1]
    
    return exc_trunc, exc_trunc_t


def extract_measurement_roi(meas_sig, t, t1_ROI, t2_ROI):
    """
    Extrahiert ROI aus Messsignal zwischen zwei Zeitpunkten.
    
    Parameters:
    -----------
    meas_sig : np.array
        Messsignal
    t : np.array
        Zeitvektor des Messsignals
    t1_ROI : float
        Startzeit in µs
    t2_ROI : float
        Endzeit in µs
    
    Returns:
    --------
    meas_ROI : np.array
        ROI aus Messsignal
    t_ROI : np.array
        Zeitvektor der ROI
    i_t1 : int
        Start-Index der ROI
    i_t2 : int
        End-Index der ROI
    """
    i_t1 = np.where(np.isclose(t, t1_ROI / 1e6))[0][0]
    i_t2 = np.where(np.isclose(t, t2_ROI / 1e6))[0][0]
    
    meas_ROI = meas_sig[i_t1:i_t2]
    t_ROI = t[i_t1:i_t2]
    
    return meas_ROI, t_ROI, i_t1, i_t2


def resample_to_length(signal, t_orig, target_length):
    """
    Resampled ein Signal auf eine bestimmte Länge.
    
    Parameters:
    -----------
    signal : np.array
        Zu resamplandes Signal
    t_orig : np.array
        Originaler Zeitvektor
    target_length : int
        Zielanzahl von Samples
    
    Returns:
    --------
    signal_rsmpl : np.array
        Resampltes Signal
    t_rsmpl : np.array
        Resamplter Zeitvektor
    """
    signal_rsmpl, t_rsmpl = sp.signal.resample(
        signal, target_length, t=t_orig, domain='time'
    )
    return signal_rsmpl, t_rsmpl


def apply_filter(signal, lowcut, highcut, sr):
    """
    Wendet einen Bandpass-Filter auf ein Signal an.
    
    Parameters:
    -----------
    signal : np.array
        Zu filtrendes Signal
    lowcut : float
        Untere Grenzfrequenz in Hz
    highcut : float
        Obere Grenzfrequenz in Hz
    sr : float
        Abtastrate in Hz
    
    Returns:
    --------
    filtered : np.array
        Gefiltertes Signal
    """
    sos = sp.signal.butter(2, Wn=[lowcut, highcut], btype='bandpass', fs=sr, output='sos')
    filtered = sp.signal.sosfilt(sos, signal)
    return filtered
