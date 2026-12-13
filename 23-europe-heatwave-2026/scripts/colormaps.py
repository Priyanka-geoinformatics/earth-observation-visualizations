"""Colormaps for the Europe heatwave viz."""
from matplotlib.colors import LinearSegmentedColormap


def temp_cmap():
    """NASA 'Temperature low->high' rainbow: deep blue -> cyan -> green -> yellow -> orange -> red."""
    cols = ["#1b1f8c", "#2746d4", "#2b8ce0", "#27c6d0", "#35c94f",
            "#b7e24a", "#f5e23a", "#f2a23a", "#ef5a2a", "#c81e1e", "#7a1111"]
    return LinearSegmentedColormap.from_list("temp", cols, N=512)
