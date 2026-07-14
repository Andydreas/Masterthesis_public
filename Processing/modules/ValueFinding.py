"""
ValueFinding.py

Modul für Wertefindung und Peak-Erkennung:
- Peak-Suche in Korrelationssignalen
- TOF-Berechnung
- Auswertung von Messwerten

Author: AB
last edit: 31.03.26
"""

import numpy as np
import scipy as sp


def find_main_peaks(signal, roi_indices):
    """
    Findet den Hauptpeak in einem Signal innerhalb eines ROI.
    
    Parameters:
    -----------
    signal : np.array
        Zu durchsuchendes Signal
    roi_indices : tuple (i_t1, i_t2)
        ROI-Indizes
    
    Returns:
    --------
    dict mit:
        - max_value: Amplitude des stärksten Peaks
        - min_value: Amplitude des schwächsten (negativsten) Peaks
        - main_peak: Index des Hauptpeaks
        - main_peak_value: Wert des Hauptpeaks
    """
    i_t1, i_t2 = roi_indices
    signal_roi = signal[i_t1:i_t2]
    
    max_val = np.max(signal_roi)
    min_val = np.min(signal_roi)
    
    # Bestimme den Hauptpeak (größerer Absolutwert)
    if abs(max_val) > abs(min_val):
        main_peak_val = max_val
        main_peak_idx = i_t1 + np.where(signal_roi == max_val)[0][0]
    else:
        main_peak_val = min_val
        main_peak_idx = i_t1 + np.where(signal_roi == min_val)[0][0]
    
    return {
        'max_value': max_val,
        'min_value': min_val,
        'main_peak_idx': main_peak_idx,
        'main_peak_value': main_peak_val
    }


def find_secondary_peaks(signal, roi_indices, main_peak_idx, distance=10):
    """
    Findet Sekundär-Peaks (Nebenkeulen) neben dem Hauptpeak.
    
    Parameters:
    -----------
    signal : np.array
        Zu durchsuchendes Signal
    roi_indices : tuple (i_t1, i_t2)
        ROI-Indizes
    main_peak_idx : int
        Index des Hauptpeaks
    distance : int
        Minimaler Abstand zwischen Peaks
    
    Returns:
    --------
    dict mit:
        - peak_indices: Indizes aller gefundenen Peaks
        - peak_values: Werte aller Peaks
        - nearest_secondary: Index des nächsten Nebenpeak neben dem Hauptpeak
    """
    i_t1, i_t2 = roi_indices
    
    # Finde positive und negative Peaks
    peaks_pos, _ = sp.signal.find_peaks(signal[i_t1:i_t2], distance=distance)
    peaks_neg, _ = sp.signal.find_peaks(-signal[i_t1:i_t2], distance=distance)
    
    peaks_pos += i_t1
    peaks_neg += i_t1
    
    # Kombiniere alle Peaks
    all_peaks = np.concatenate([peaks_pos, peaks_neg])
    all_peaks = np.sort(all_peaks)
    
    # Finde Peaks neben dem Hauptpeak
    peak_vals = signal[all_peaks]
    
    # Sortiere nach Abstand vom Hauptpeak
    distances = np.abs(all_peaks - main_peak_idx)
    sorted_indices = np.argsort(distances)
    
    # Nimm die 3 nächsten Peaks (nach dem Hauptpeak)
    secondary_peaks_idx = all_peaks[sorted_indices[1:4]] if len(all_peaks) > 1 else []
    
    return {
        'peak_indices': all_peaks,
        'peak_values': peak_vals,
        'nearest_secondary': secondary_peaks_idx
    }


def calculate_tof(t_main_peak, t_autocor_max, Trig_delay):
    """
    Berechnet die Time-of-Flight (Flugzeit).
    
    Parameters:
    -----------
    t_main_peak : float
        Zeit des Hauptpeaks in µs
    t_autocor_max : float
        Zeit des Autokorrelations-Maximums in µs
    Trig_delay : float
        Trigger-Verzögerung in Sekunden (wird zu µs konvertiert)
    
    Returns:
    --------
    TOF : float
        Berechnete Flugzeit in µs
    """
    TOF = round((t_main_peak - t_autocor_max - Trig_delay * 1e6), 3)
    return TOF


def find_autocorrelation_max(signal):
    """
    Findet das Maximum einer Autokorrelationsfunktion.
    
    Parameters:
    -----------
    signal : np.array
        Autokorrelationssignal
    
    Returns:
    --------
    dict mit:
        - max_value: Der Maximalwert
        - max_index: Index des Maximums
        - max_time: Zeitindex des Maximums (normalisiert)
    """
    max_val = np.max(signal)
    max_idx = np.where(signal == max_val)[0][0]
    
    return {
        'max_value': max_val,
        'max_index': max_idx,
        'max_time': max_idx
    }
