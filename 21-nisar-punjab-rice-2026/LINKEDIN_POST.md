# LinkedIn post — nisar_punjab_rice_falsecolor.png
# Voice: SAR scientist

---

I've spent most of my career building and interpreting synthetic aperture radar. This image is the kind of thing that still makes me stop and smile.

🛰️ A rice landscape in Punjab, imaged by **NISAR** — the NASA–ISRO Synthetic Aperture Radar mission — at L-band, through whatever haze, smoke and cloud sat over the Indo-Gangetic Plain last autumn. Radar doesn't care. It makes its own illumination and the ~24 cm wavelength walks right through the atmosphere.

This is a false-color composite over a 10 km tile in the Faridkot–Moga rice belt, four acquisitions between 9 Oct and 14 Nov 2026, 10 m pixels. The colors aren't cosmetic — each channel is a physical scattering quantity from the geocoded polarimetric covariance (GCOV) product:

🟢 Green — HV, the cross-polarized return. Volume scattering from a crop canopy depolarizes the signal, so standing vegetation lights up here.
🔴 Red — HH, the co-polarized return. Bare and harvested fields are surface-scattering dominated.
🔵 Blue — the temporal variance of HV across the four dates: where the canopy signal changed fastest.

A few things I love about it as a radar person:

L-band earns its place. At 1.25 GHz you get canopy penetration and sensitivity to structure and soil moisture that shorter wavelengths (C-, X-band) saturate on. You're seeing into the field, not just off the top of it.

It's a time series, not a snapshot. With a 12-day exact repeat, the real science is in the deltas — coherence, backscatter change, the harvest moving field by field. These four dates already show the kharif-rice-to-rabi-wheat turnover, with wet-soil and irrigation signatures lifting the November cross-pol return.

And a caveat I'd put on any slide: cross-pol isn't a vegetation index. Rough, wet soil raises HV too — so I read these as scattering mechanisms, then attribute, not the other way around.

Everything here is calibrated, geocoded (RTC γ⁰) and — critically — open. NISAR L-band is free through NASA Earthdata and the Alaska Satellite Facility (ASF DAAC). I made this with the GCOV granules and a few lines of Python.

Data: NISAR L2 GCOV · ASF DAAC / NASA Earthdata · descending track 135 / frame 073 · Boundary: Survey of India

#NISAR #SAR #SyntheticApertureRadar #Radar #Polarimetry #RemoteSensing #EarthObservation #L_band #OpenData #Agriculture #NASA #ISRO
