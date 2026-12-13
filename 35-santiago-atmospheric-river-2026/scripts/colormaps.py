"""Colormaps for the Santiago atmospheric-river visualization."""
from matplotlib.colors import LinearSegmentedColormap


def imerg_cmap():
    """GPM/IMERG rain rate (NASA-SVS scale): blue -> cyan -> green -> yellow -> orange -> red -> magenta."""
    cols = ["#2746d4", "#2b8ce0", "#2fd0cf", "#46d66b", "#b7f76a",
            "#f7f74a", "#f7a83a", "#f23a2f", "#b01fb0"]
    return LinearSegmentedColormap.from_list("imerg", cols, N=256)


def snow_cmap():
    """Frozen precipitation: pale cyan -> white (reads as snow against the dark relief)."""
    cols = ["#7fd4e8", "#bfeaf5", "#eafaff", "#ffffff"]
    return LinearSegmentedColormap.from_list("snow", cols, N=256)
