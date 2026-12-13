# LinkedIn post — The warm-pool salinity front sliding across the Pacific

🛰️ A comment on my last salinity post sent me straight back to the data — and the ocean delivered.

The question was about the western Pacific warm pool: does the freshwater cap sitting on top of it shift with El Niño and La Niña, and could that stratification actually feed the ENSO cycle? Here is what NASA's SMAP salinity shows.

El Niño (DJF 2015–16) vs La Niña (DJF 2020–21), tropical Pacific. The magenta line is the 34.8 PSU isohaline — the eastern edge of the fresh warm pool, i.e. the salinity front.

The physics, in one picture:
• El Niño: westerly wind bursts relax the trades and push the fresh pool — and the deep convection that feeds it — eastward. The front slides toward the central Pacific and the eastern basin freshens (blue anomaly).
• La Niña: strong trades pin the fresh pool in the far west, and the central and eastern Pacific turn saltier (red anomaly).

Why this is more than a pretty pattern: that freshwater cap builds a barrier layer — a salinity-stratified lid that decouples the warm surface from the cooler thermocline below. Where it sits matters:
• it insulates a reservoir of near-surface heat that tropical cyclones can tap,
• it modulates how efficiently the upper ocean recharges and discharges heat across the ENSO cycle,
• and it reshapes the vertical density structure that equatorial Kelvin waves propagate on.

How strongly these upper-ocean salinity feedbacks modulate ENSO is still an open research question — but this is the observational fingerprint, and it is only measurable because we can now retrieve salinity from orbit.

Data & method: SMAP JPL CAP Level-3 monthly sea surface salinity (0.25°), free via NASA PO.DAAC/Earthdata. December–February composites for a strong El Niño and a La Niña; anomalies against a 2016–2023 climatology; a 34.8 PSU front contour; tropical-Pacific maps in Python (xarray, Cartopy). The clip cross-fades the two phases so you can watch the front slide.

The bigger point: a radiometer built to measure soil moisture on land is now resolving the salinity signature of the planet's largest interannual climate oscillation. Open data, open tools.

One honest caveat: the 2015–16 El Niño was far stronger than the 2020–21 La Niña, so the asymmetry you see is physical, not a plotting artefact.

#RemoteSensing #Salinity #SMAP #ENSO #ElNino #Oceanography #EarthObservation #ClimateChange #Pacific #NASA #OpenData
