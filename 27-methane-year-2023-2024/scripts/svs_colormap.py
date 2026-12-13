"""
NASA-SVS 'A Year in the Life of CO2' colormap + opacity transfer function,
extracted pixel-accurately from the reference video colorbar (390-408 ppmv),
and remappable to any gas range (e.g. methane ~1800-1950 ppbv).

Structure (fractional position 0..1 across the value range):
  low   : blue -> cyan            (opaque, cool)   ~ first ~17%
  mid   : dark teal -> dark green (transparent)    ~ background zone
  high  : yellow-green -> yellow -> orange -> red (opaque, warm)
"""
import numpy as np
from pathlib import Path
import matplotlib.colors as mcolors

_HERE = Path(__file__).resolve().parent
_REF = _HERE.parent / "reference"

# Fractional color anchors (pos in 0..1, R,G,B 0..255) taken from the CO2 bar
# (390->0.0 ... 408->1.0). These reproduce the exact SVS look.
_ANCHORS = [
    (0.000, (  7,  62, 254)),  # 390 deep blue
    (0.056, (  5, 125, 255)),  # 391
    (0.111, (  2, 185, 255)),  # 392
    (0.167, (  0, 240, 255)),  # 393 cyan
    (0.260, (  0,  53,  44)),  # 395 -> sharp drop to dark teal/green (transparent zone)
    (0.333, (  0,  55,  31)),  # 396 dark green
    (0.444, (  1,  50,   7)),  # 398
    (0.500, (  3,  51,   0)),  # 399 dark green (background center)
    (0.611, ( 26,  53,   0)),  # 401
    (0.667, (206, 254,   0)),  # 402 -> sharp jump to bright yellow-green
    (0.722, (254, 254,   0)),  # 403 yellow
    (0.778, (255, 254,   0)),  # 404
    (0.833, (254, 209,   0)),  # 405 gold
    (0.889, (255, 146,   1)),  # 406 orange
    (0.944, (255,  76,   0)),  # 407
    (1.000, (244,   0,   0)),  # 408 red
]


def rgb_lut(n=256):
    """n x 3 float array in 0..1 reproducing the SVS color ramp."""
    pos = np.array([a[0] for a in _ANCHORS])
    cols = np.array([a[1] for a in _ANCHORS], float) / 255.0
    g = np.linspace(0, 1, n)
    return np.clip(np.stack([np.interp(g, pos, cols[:, c]) for c in range(3)], 1), 0, 1)


def opacity_lut(n=256, center=0.5, gamma=1.6):
    """U-shaped opacity: 0 at the transparent background `center` (0..1 fraction),
    rising to ~1 at BOTH ends (each side normalized independently so the blue
    'old air aloft' and the red 'source' extremes both read as solid)."""
    g = np.linspace(0, 1, n)
    center = min(max(center, 1e-3), 1 - 1e-3)
    left = (center - g) / center           # 1 at g=0 -> 0 at center
    right = (g - center) / (1 - center)     # 0 at center -> 1 at g=1
    u = np.where(g < center, left, right)
    return np.clip(u, 0, 1) ** gamma


def opacity_lut_high(n=256, center=0.5, gamma=1.6):
    """One-sided opacity for source-driven gases (e.g. CO): fully transparent at
    and below the background `center`, rising to ~1 only toward the warm high end.
    Keeps the SVS color ramp but renders low background / clean air invisible so
    elevated plumes glow over an unobscured globe."""
    g = np.linspace(0, 1, n)
    center = min(max(center, 1e-3), 1 - 1e-3)
    right = (g - center) / (1 - center)   # 0 at center -> 1 at g=1
    u = np.where(g < center, 0.0, right)
    return np.clip(u, 0, 1) ** gamma


def matplotlib_cmap(name="svs_co2"):
    """A matplotlib ListedColormap of the color ramp (no alpha)."""
    return mcolors.ListedColormap(rgb_lut(256), name=name)


def rgba_lut(n=256, center=0.5, gamma=1.6):
    """n x 4 (RGBA, 0..1): SVS colors with the U-shaped opacity transfer function."""
    rgb = rgb_lut(n)
    a = opacity_lut(n, center=center, gamma=gamma)
    return np.concatenate([rgb, a[:, None]], 1)


# Prefer the pixel-exact arrays saved from the frame if present.
def rgb_lut_exact(n=256):
    f = _REF / "co2_colormap_FINAL_rgb.npy"
    if f.exists():
        arr = np.load(f) / 255.0
        if n != arr.shape[0]:
            g = np.linspace(0, 1, n); src = np.linspace(0, 1, arr.shape[0])
            arr = np.stack([np.interp(g, src, arr[:, c]) for c in range(3)], 1)
        return np.clip(arr, 0, 1)
    return rgb_lut(n)


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    rgb = rgb_lut_exact(256); a = opacity_lut(256)
    fig, ax = plt.subplots(2, 1, figsize=(9, 2.4))
    ax[0].imshow(rgb[None], aspect="auto"); ax[0].set_title("SVS color ramp"); ax[0].set_yticks([])
    ax[1].plot(np.linspace(0, 1, 256), a); ax[1].set_title("opacity (U-shape)"); ax[1].set_xlim(0, 1)
    plt.tight_layout(); plt.savefig(_REF / "svs_colormap_module_check.png", dpi=110)
    print("wrote", _REF / "svs_colormap_module_check.png")
