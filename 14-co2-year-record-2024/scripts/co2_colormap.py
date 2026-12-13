"""NASA-SVS-style 'Carbon Dioxide' colormap (blue -> cyan -> teal -> green ->
yellow -> orange -> red), tuned to match the 'A Year in the Life of Earth's
CO2' colorbar. Approximated analytically (cleaner than pixel-sampling the
curved-opacity reference bar)."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

# (position, R, G, B) in 0..1
_STOPS = [
    (0.00, 0.16, 0.26, 0.88),   # deep blue  (low / clean air)
    (0.12, 0.10, 0.75, 0.96),   # cyan
    (0.25, 0.00, 0.46, 0.52),   # dark teal (the characteristic mid-dip)
    (0.38, 0.00, 0.40, 0.24),   # dark green
    (0.50, 0.33, 0.76, 0.20),   # green
    (0.64, 0.78, 0.93, 0.08),   # yellow-green
    (0.74, 1.00, 0.95, 0.00),   # yellow
    (0.85, 1.00, 0.55, 0.00),   # orange
    (1.00, 0.88, 0.06, 0.05),   # red (high / source regions)
]


def co2_cmap():
    pos = [s[0] for s in _STOPS]
    cdict = {
        "red":   [(p, s[1], s[1]) for p, s in zip(pos, _STOPS)],
        "green": [(p, s[2], s[2]) for p, s in zip(pos, _STOPS)],
        "blue":  [(p, s[3], s[3]) for p, s in zip(pos, _STOPS)],
    }
    return LinearSegmentedColormap("nasa_co2", cdict, N=256)
