import sys
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
src = sys.argv[1]
im = Image.open(src).convert("RGB")
print("source size", im.size)
im = im.resize((5400, 2700), Image.LANCZOS)
im.save("data/basemap/earth.png")
print("wrote data/basemap/earth.png", im.size)
