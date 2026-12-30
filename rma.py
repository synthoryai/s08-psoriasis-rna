"""Robust multi-array average for the two pinned S08 platforms.

The grid, tie handling and convergence rule follow preprocessCore.
No reference intensities or scores are read by this module.
"""

import numpy as np
from scipy.special import ndtr


def density_mode(x):
    """Mode on an interpolated Epanechnikov density grid. x is sorted."""
    n = 16384
    q1, q3 = np.percentile(x, [25, 75])
    sd = x.std(ddof=1)
    scale = min(sd, (q3 - q1) / 1.34) or sd or abs(x[0]) or 1
    bw = 0.9 * scale * len(x) ** (-0.2)
    low, high = x[0] - 7 * bw, x[-1] + 7 * bw
    # Split each measurement between adjacent grid points.
    pos = (x - low) * ((n - 1) / (high - low))
    left = pos.astype(np.intp)
    fraction = pos - left
    mass = np.bincount(left, 1 - fraction, minlength=2*n)
    mass += np.bincount(left + 1, fraction, minlength=2*n)
    distances = np.fft.fftfreq(2*n) * (2*n) * 2 * (high - low) / (2*n - 1)
    kernel = np.maximum(0, 1 - (distances / (np.sqrt(5) * bw)) ** 2)
    density = np.fft.irfft(np.fft.rfft(mass) * np.fft.rfft(kernel))[:n]
    grid = np.linspace(low, high, n)
    output = np.linspace(low + 4*bw, high - 4*bw, n)
    return output[np.argmax(np.interp(output, grid, density))]


def background(x):
    """Normal plus exponential correction on sorted perfect-match intensities."""
    first = density_mode(x)
    mu = density_mode(x[x < first])
    lower = x[x < mu] - mu
    sigma = np.sqrt(2 * np.sum(lower**2) / (len(lower) - 1))
    rate = 1 / density_mode(x[x > mu] - mu)
    centered = x - mu - rate * sigma**2
    z = centered / sigma
    corrected = centered + sigma * np.exp(-0.5 * z**2) / (np.sqrt(2*np.pi) * ndtr(z))
    if not np.isfinite(corrected).all() or (corrected <= 0).any():
        raise ValueError("Invalid background-corrected intensities")
    return corrected


def sorted_profile(values, selected):
    """Collect a full quantile profile plus the midranks of all selected probes."""
    values.sort()
    lo = np.searchsorted(values, selected, side="left")
    hi = np.searchsorted(values, selected, side="right")
    if (hi <= lo).any():
        raise ValueError("Selected intensity missing from quantile population")
    return background(values), lo + hi - 1


def normalize_ranks(target, ranks):
    """Interpolate at the middle rank of each tie, including half-integer ranks."""
    return (target[ranks // 2] + target[(ranks + 1) // 2]) / 2


def summarize(values):
    """Tukey median polish for one probe set, probes by arrays."""
    residual = np.log2(values)
    row = np.zeros(values.shape[0])
    col = np.zeros(values.shape[1])
    overall = previous = 0.0
    for _ in range(10):
        change = np.median(residual, axis=1)
        residual -= change[:, None]
        row += change
        center = np.median(col)
        col -= center
        overall += center
        change = np.median(residual, axis=0)
        residual -= change
        col += change
        center = np.median(row)
        row -= center
        overall += center
        loss = np.abs(residual).sum()
        if loss == 0 or abs(1 - previous / loss) < 0.01:
            break
        previous = loss
    return overall + col
