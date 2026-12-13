"""Colormaps for the North India flood viz (match SVS #3850 'colour quality')."""
from matplotlib.colors import LinearSegmentedColormap


def temp_cmap():
    """NASA 'Temperature low->high' rainbow: deep blue -> cyan -> green -> yellow -> orange -> red.

    This is the same ramp used on SVS #3850's globe (there labelled 290-312 K).
    """
    cols = ["#1b1f8c", "#2746d4", "#2b8ce0", "#27c6d0", "#35c94f",
            "#b7e24a", "#f5e23a", "#f2a23a", "#ef5a2a", "#c81e1e", "#7a1111"]
    return LinearSegmentedColormap.from_list("temp", cols, N=512)


def rain_cmap():
    """GPM/IMERG-style precipitation ramp: light cyan -> blue -> green ->
    yellow -> orange -> red -> magenta, the classic 'rain rate' palette used on
    NASA precipitation globes. Alpha is applied separately by the overlay."""
    cols = ["#bdeaff", "#5cb3ff", "#2a6cff", "#1546d2", "#17b24a",
            "#8fe02a", "#f3e322", "#ffab17", "#ff5a1f", "#e01e1e", "#c40c8c"]
    return LinearSegmentedColormap.from_list("rain", cols, N=512)
