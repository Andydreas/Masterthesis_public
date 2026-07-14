# -*- coding: utf-8 -*-
"""
@ai_assistant: GitHub Copilot (Claude Haiku 4.5)
"""
import numpy as np
import scipy as sp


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