# LinkedIn post — "A Year in the Life of Earth's CO₂ (2024 record edition)"

---

🌍 I recreated NASA's famous "A Year in the Life of Earth's CO₂" — but with the data that made 2024 a milestone we'd rather not have hit.

NASA's Scientific Visualization Studio released the original a decade ago using a GEOS-5 model simulation. It's one of the most-shared climate visualizations ever made: you watch carbon dioxide swirl, pulse and breathe across the planet through a full year. I wanted to see what that same visual looks like today — because 2024 was not an ordinary year for carbon dioxide.

📈 The headline: 2024 saw the largest annual rise in atmospheric carbon dioxide in the 67-year record of direct measurement — about +3.5 parts per million in a single year. The global average passed 423.9 parts per million, and Mauna Loa Observatory touched 427 parts per million. The field is visibly "hotter" than the original visualization's 2014 baseline — so much so that the whole color scale had to be shifted upward.

🎥 So I built it: a 97-second, 1080p film of a full year of global carbon dioxide — in both a black "space" version and a clean white version for slides and print.

---

🔬 THE DATA & METHOD (for the curious)

• Source: Copernicus Atmosphere Monitoring Service (CAMS) — Global Greenhouse Gas Forecasts, retrieved from the Copernicus Atmosphere Data Store.
• Quantity: column-averaged carbon dioxide (XCO₂) — the whole-atmosphere mean concentration of carbon dioxide over each point, in parts per million. Its global mean is the ~423 ppm figure in the news, so it's an honest match to the record-jump story.
• Period: 1 March 2024 → 28 February 2025 (a full 12-month cycle; the archive for this product begins 1 March 2024), capturing the seasonal maximum → spring draw-down → return.
• Native resolution: 0.1° global grid, assimilating satellite and surface observations.
• Color scale: 415–432 parts per million (the original NASA visualization used 390–408 — a stark measure of how far we've moved in ten years).

🛠️ THE BUILD
• Python, with xarray for the data cube, Cartopy + Matplotlib for the Mollweide-projection globe, and a shaded-relief Earth as the underlay.
• 365 daily fields, temporally interpolated ×8 to 2,913 frames for smooth, continuous motion.
• Rendered in parallel across 10 CPU cores, encoded to H.264 at 1080p / 30 fps.
• One hard-won lesson: the data file was compressed in a way that made a naïve "read one day at a time" approach try to decompress ~690 GB of data — it stalled for 90 minutes. Reading the whole cube in a single pass cut that to ~5 minutes. A good reminder that how you read scientific data matters as much as how you plot it.

---

💭 Why it matters: visualizations like this don't change the physics — but they make an abstract number ("+3.5 ppm") into something you can feel. Carbon dioxide is invisible and well-mixed, so it's easy to forget it's there. Watching a year of it move is a different kind of understanding.

Data: Copernicus Atmosphere Monitoring Service (CAMS). Record statistics: World Meteorological Organization / NOAA. Visualization concept inspired by NASA's Scientific Visualization Studio. Built independently for science communication.

Happy to share the method or the code — drop a comment. 👇

#ClimateChange #CarbonDioxide #DataVisualization #EarthObservation #Copernicus #CAMS #OpenData #ClimateScience #Python #ScienceCommunication #GHG #NetZero

---

## Posting notes (not part of the post)
- Attach **both** MP4s, or lead with the black version (higher visual impact) and put the white one in the comments.
- Suggested first comment to boost reach: "Technical details + data sources in the post. The original NASA visualization used 2014 data on a 390–408 ppm scale; this one needed 415–432 ppm. That shift *is* the story."
- Double-check the exact record figures against the latest WMO Greenhouse Gas Bulletin / NOAA Global Monitoring Laboratory before posting, in case numbers were revised.
- Tag Copernicus (@CopernicusEU / @CopernicusECMWF) and, if appropriate, your organization.
