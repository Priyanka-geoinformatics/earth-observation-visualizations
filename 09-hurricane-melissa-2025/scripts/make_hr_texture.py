from PIL import Image
Image.MAX_IMAGE_PIXELS = None
im = Image.open("data/basemap/NE1_HR_LC_SR_W.tif").convert("RGB")
print("source", im.size)
im.resize((8192, 4096), Image.LANCZOS).save("data/basemap/earth_hr.png")
print("wrote data/basemap/earth_hr.png (8192x4096)")
