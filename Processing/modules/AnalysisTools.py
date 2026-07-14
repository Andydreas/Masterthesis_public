"""
AnalysisTools.py

Modul für erweiterte Signalanalyse-Funktionen:
- Peak-Analyse und -Erkennung
- Metrik-Berechnung aus Korrelationssignalen
- Haupt- und Nebenkeulen-Identifikation
- Verbesserte Korrelations-Peak-Findung mit Sidelobe-Erkennung
- Zeitbereichs-Darstellung von Messsignalen

Author: AB
last edit: 01.04.26
"""

import numpy as np
import scipy as sp


def analyze_peaks(signal, signal_roi_indices, min_distance=10):
    """
    Analysiert Peaks in einem Signal und findet Haupt- und Nebenkeulen.
    
    Parameters:
    -----------
    signal : np.array
        Das zu analysierende Signal
    signal_roi_indices : tuple (i_t1, i_t2)
        Indizes für ROI (Bereich von Interesse)
    min_distance : int
        Minimaler Abstand zwischen Peaks
    
    Returns:
    --------
    dict mit Peak-Informationen:
        - all_peaks_pos: Indizes positiver Peaks
        - all_peaks_neg: Indizes negativer Peaks
        - main_peak_idx: Index des stärksten Peaks
        - side_peaks_idx: Indizes der Nebenkeulen
        - all_peaks_sorted: Alle Peaks sortiert nach Amplitude
    """
    i_t1, i_t2 = signal_roi_indices
    
    # Finde alle Peaks (positive und negative)
    peaks_pos, props_pos = sp.signal.find_peaks(signal[i_t1:i_t2], distance=min_distance)
    peaks_neg, props_neg = sp.signal.find_peaks(-signal[i_t1:i_t2], distance=min_distance)
    
    peaks_pos += i_t1
    peaks_neg += i_t1
    
    # Sortiere nach Amplitude
    if len(peaks_pos) > 0:
        sorted_pos_idx = np.argsort(signal[peaks_pos])[::-1]
        peaks_pos = peaks_pos[sorted_pos_idx]
    
    if len(peaks_neg) > 0:
        sorted_neg_idx = np.argsort(-signal[peaks_neg])[::-1]
        peaks_neg = peaks_neg[sorted_neg_idx]
    
    # Identifiziere Haupt- und Nebenkeulen
    main_peak_idx = None
    side_peaks_idx = []
    
    all_peaks_sorted = sorted(
        [(idx, signal[idx], 'pos') for idx in peaks_pos] +
        [(idx, signal[idx], 'neg') for idx in peaks_neg],
        key=lambda x: abs(x[1]), reverse=True
    )
    
    if len(all_peaks_sorted) > 0:
        main_peak_idx = all_peaks_sorted[0][0]
        side_peaks_idx = [item[0] for item in all_peaks_sorted[1:3]]  # Nächste 2 Peaks
    
    return {
        'all_peaks_pos': peaks_pos,
        'all_peaks_neg': peaks_neg,
        'main_peak_idx': main_peak_idx,
        'side_peaks_idx': side_peaks_idx,
        'all_peaks_sorted': all_peaks_sorted
    }


def calculate_peak_metrics(signal, peak_analysis):
    """
    Berechnet Metriken aus der Peak-Analyse.
    
    Parameters:
    -----------
    signal : np.array
        Das analysierte Signal
    peak_analysis : dict
        Ergebnis von analyze_peaks()
    
    Returns:
    --------
    dict mit Metriken: 
        - main_peak_amplitude: Amplitude der Hauptkeule
        - side_peak_amplitudes: Liste der Nebenkeule-Amplituden
        - distance_percent: Prozentualer Abstand Haupt-/Nebenkeule
        - pos_neg_difference: Differenz zwischen max pos und min neg Peak
        - pos_neg_ratio: Verhältnis pos/neg Peaks
    """
    metrics = {}
    
    if peak_analysis['main_peak_idx'] is not None:
        main_amp = signal[peak_analysis['main_peak_idx']]
        metrics['main_peak_amplitude'] = main_amp
        
        # Nebenkeulen
        side_amps = [signal[idx] for idx in peak_analysis['side_peaks_idx'] 
                     if idx is not None]
        metrics['side_peak_amplitudes'] = side_amps
        
        if len(side_amps) > 0:
            # Prozentualer Abstand Haupt-/Nebenkeule
            avg_side_amp = np.mean(np.abs(side_amps))
            distance_percent = (abs(main_amp) - avg_side_amp) / abs(main_amp) * 100
            metrics['distance_percent'] = distance_percent
        else:
            metrics['distance_percent'] = 0.0
        
        # Differenz zwischen positiven und negativen Peaks
        pos_amps = signal[peak_analysis['all_peaks_pos']]
        neg_amps = signal[peak_analysis['all_peaks_neg']]
        
        if len(pos_amps) > 0 and len(neg_amps) > 0:
            max_pos = np.max(np.abs(pos_amps))
            max_neg = np.min(neg_amps)  # Minimum weil negativ
            pos_neg_diff = abs(max_pos - max_neg)
            metrics['pos_neg_difference'] = pos_neg_diff
            metrics['pos_neg_ratio'] = max_pos / abs(max_neg) if max_neg != 0 else 0
        else:
            metrics['pos_neg_difference'] = 0.0
            metrics['pos_neg_ratio'] = 0.0
    
    return metrics


def create_metrics_infobox(peak_metrics):
    """
    Erstellt den Text für die Metriken Info-Box.
    
    Parameters:
    -----------
    peak_metrics : dict
        Ergebnis von calculate_peak_metrics()
    
    Returns:
    --------
    str: Formatierter Text für die Info-Box
    """
    if not peak_metrics or 'main_peak_amplitude' not in peak_metrics:
        return "No peak data"
    
    lines = [
        "=== Peak Metrics ===",
        f"Main: {peak_metrics['main_peak_amplitude']:.4f}",
    ]
    
    if 'side_peak_amplitudes' in peak_metrics and peak_metrics['side_peak_amplitudes']:
        side_amps = peak_metrics['side_peak_amplitudes']
        for i, amp in enumerate(side_amps[:2], 1):
            lines.append(f"Side {i}: {amp:.4f}")
    
    if 'distance_percent' in peak_metrics:
        lines.append(f"Distance %: {peak_metrics['distance_percent']:.2f}%")
    
    if 'pos_neg_difference' in peak_metrics:
        lines.append(f"Pos/Neg Diff: {peak_metrics['pos_neg_difference']:.4f}")
    
    if 'pos_neg_ratio' in peak_metrics:
        lines.append(f"Pos/Neg Ratio: {peak_metrics['pos_neg_ratio']:.2f}")
    
    return "\n".join(lines)


def find_correlation_peaks(signal, roi_indices, max_peak_index=None, prominence_threshold=0.0):
    """
    Improved peak finding for correlation signals with consistent detection of sidelobes.
    Automatically detects if the main peak is positive or negative and finds appropriate sidelobes.
    
    Parameters:
    -----------
    signal : np.array
        The correlation signal to analyze
    roi_indices : tuple (i_t1, i_t2)
        Indices defining the region of interest
    max_peak_index : int, optional
        Index of the known maximum peak. If None, will be found automatically.
    prominence_threshold : float
        Minimum prominence for peak detection (relative to signal range)
    
    Returns:
    --------
    dict with:
        - max_peak_idx: Index of maximum absolute peak
        - pos_sidelobes: Indices of positive sidelobes (same polarity as main peak)
        - neg_peaks: Indices of negative peaks adjacent to main peak
        - all_peak_indices: All relevant peak indices
        - peak_values: Corresponding signal values
        - main_peak_polarity: 'positive' or 'negative'
    """
    i_t1, i_t2 = roi_indices
    roi_signal = signal[i_t1:i_t2]
    
    # Find maximum absolute peak in ROI (regardless of sign)
    if max_peak_index is None:
        max_peak_idx = i_t1 + np.argmax(np.abs(roi_signal))
    else:
        max_peak_idx = max_peak_index
    
    # Determine polarity of main peak
    main_peak_value = signal[max_peak_idx]
    main_peak_polarity = 'positive' if main_peak_value >= 0 else 'negative'
    
    # Calculate prominence threshold based on signal range
    signal_range = np.ptp(roi_signal)  # peak-to-peak
    min_prominence = prominence_threshold * signal_range
    
    # Find all positive and negative peaks
    pos_peaks, _ = sp.signal.find_peaks(roi_signal, prominence=min_prominence, distance=1)
    pos_peaks += i_t1
    
    neg_peaks, _ = sp.signal.find_peaks(-roi_signal, prominence=min_prominence, distance=1)
    neg_peaks += i_t1
    
    # Initialize sidelobe arrays
    same_polarity_sidelobes = []
    opposite_polarity_peaks = []
    
    if main_peak_polarity == 'positive':
        # Main peak is positive, find positive sidelobes and negative adjacent peaks
        target_peaks = pos_peaks
        opposite_peaks = neg_peaks
    else:
        # Main peak is negative, find negative sidelobes and positive adjacent peaks
        target_peaks = neg_peaks
        opposite_peaks = pos_peaks
    
    # Find sidelobes of the same polarity as main peak
    if len(target_peaks) > 0:
        # Peaks to the left of max
        left_peaks = target_peaks[target_peaks < max_peak_idx]
        if len(left_peaks) >= 1:
            same_polarity_sidelobes.extend(left_peaks[-1:])  # Last 1 (closest to max)
        
        # Peaks to the right of max
        right_peaks = target_peaks[target_peaks > max_peak_idx]
        if len(right_peaks) >= 2:
            same_polarity_sidelobes.extend(right_peaks[:2])  # First 2 (closest to max)
        elif len(right_peaks) == 1:
            same_polarity_sidelobes.append(right_peaks[0])
    
    # Find opposite polarity peaks adjacent to max peak
    if len(opposite_peaks) > 0:
        # Find opposite peaks immediately adjacent to main peak (like original logic)
        left_opposite = opposite_peaks[opposite_peaks < max_peak_idx]
        right_opposite = opposite_peaks[opposite_peaks > max_peak_idx]
        
        # Take the closest one on each side (last before, first after)
        adjacent_opposite = []
        if len(left_opposite) > 0:
            adjacent_opposite.append(left_opposite[-1])  # Closest before
        if len(right_opposite) > 0:
            adjacent_opposite.append(right_opposite[0])  # Closest after
        
        opposite_polarity_peaks = np.array(adjacent_opposite)
    
    # Collect all peak indices and values
    all_peak_indices = [max_peak_idx] + same_polarity_sidelobes + list(opposite_polarity_peaks)
    peak_values = signal[all_peak_indices]
    
    return {
        'max_peak_idx': max_peak_idx,
        'pos_sidelobes': same_polarity_sidelobes,
        'neg_peaks': adjacent_opposite,  # Always the negative peaks (minima) adjacent to main
        'all_peak_indices': all_peak_indices,
        'peak_values': peak_values,
        'main_peak_polarity': main_peak_polarity
    }


def print_time_domain_measurement(signal, time_array, title="Time Domain Measurement", xlim=None):
    """
    Print/display the measurement signal in time domain before analysis.
    
    Parameters:
    -----------
    signal : np.array
        The measurement signal
    time_array : np.array
        Time array in microseconds
    title : str
        Plot title
    xlim : tuple, optional
        X-axis limits (t1, t2) in microseconds
    """
    import matplotlib.pyplot as plt
    
    plt.figure(figsize=(10, 6))
    plt.plot(time_array, signal, 'b-', linewidth=1)
    plt.title(title)
    plt.xlabel('Time (µs)')
    plt.ylabel('Amplitude')
    plt.grid(True, alpha=0.3)
    
    if xlim:
        plt.xlim(xlim)
    else:
        plt.xlim(time_array[0], time_array[-1])
    
    # Auto-scale y-axis with some margin
    y_margin = 0.1 * (np.max(signal) - np.min(signal))
    plt.ylim(np.min(signal) - y_margin, np.max(signal) + y_margin)
    
    plt.tight_layout()
    plt.show()
