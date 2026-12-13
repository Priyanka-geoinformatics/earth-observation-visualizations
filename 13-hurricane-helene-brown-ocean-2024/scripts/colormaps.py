import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

# IMERG rain rate: light green -> green -> yellow -> orange -> red -> magenta
def imerg_cmap():
    cols = ["#b7f7c0","#56d66b","#2fa33a","#f7f74a","#f7b23a","#f23a2f","#b01fb0"]
    return LinearSegmentedColormap.from_list("imerg", cols, N=256)

# Soil moisture: dry (red/brown) -> wet (blue)  (reference: red=dry, blue=wet)
def soil_cmap():
    cols = ["#7a3b10","#c06a1f","#e0a85a","#f2e2b0","#bfe0e8","#5aa8d6","#1f5fb0","#0b2e80"]
    return LinearSegmentedColormap.from_list("soil", cols, N=256)

# Accumulated precip (grey-map phase): blue -> cyan -> green -> yellow -> red
def accum_cmap():
    cols = ["#2b2bd0","#2bb0d0","#2bd06b","#d0d02b","#d06b2b","#d02b2b","#902b90"]
    return LinearSegmentedColormap.from_list("accum", cols, N=256)
