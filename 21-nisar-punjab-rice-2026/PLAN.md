# NISAR false-color seasonal composite — recreation plan

Goal: recreate the look of NASA's **"Maize Triangle"** image
(`southafricaag_nisar_20260310_lrg.jpg`) from the 21 July 2026 Earthdata news
item — a false-color composite derived from NISAR L-band data where:

- **Green** = vegetated areas
- **Red**   = unvegetated / bare surfaces
- **Blue**  = how *rapidly* the vegetated areas changed over the growing season

Most pixels are a mix, giving the varied palette.

## What the source image actually is

- Derived from the NISAR **GCOV** product — *Geocoded Polarimetric Covariance*,
  Level-2 (DOI 10.5067/NIL2GCOV-P1), **Frequency A**, 10–20 m pixels.
- The original South Africa scene used early **BETA** data over the Southern-
  Hemisphere **2025–2026** summer season.
- Public **provisional** data began 20 Jul 2026; **validated** data released
  6 Nov 2026 — so the clean, usable window for us is the **2026 Northern-
  Hemisphere growing season** (observations 17 Jun 2026 →).

## Reproduction technique (what we build)

Pull a GCOV **time series** (dual-pol HH + HV, Frequency A) over one farming
region, ~8–14 acquisitions across the 2026 kharif/summer season (12-day repeat).
Per pixel, over the season:

| Channel | Physical meaning            | Metric from GCOV time series                     |
|---------|-----------------------------|--------------------------------------------------|
| **G**   | vegetation (volume scatter) | time-mean of HV (γ⁰, dB)                          |
| **R**   | bare / unvegetated (surface)| time-mean of HH, or HH−HV contrast               |
| **B**   | rate of vegetation change   | temporal std-dev (or max−min) of HV across season|

Per-channel percentile stretch → 8-bit → RGB composite → geocoded map overlay
on a light basemap, SoI boundary for any India scene. Optional: a short
season animation (one frame per acquisition) in the same palette.

## Candidate regions (NH 2026 season — within the available data window)

1. **Indian Punjab / Indo-Gangetic Plain — 2026 kharif rice** *(recommended)*
   - Flooded paddies → canopy growth → senescence → harvest → wheat sowing:
     one of the most dramatic SAR phenology signals on Earth.
   - NISAR is the NASA–ISRO joint mission, so an Indian farmbelt is the natural
     showcase; strong fit with prior India work (SoI boundary, Sutlej, Delhi).
   - L-band penetrates rice canopy; flooded fields are unmistakable in backscatter.

2. **US Corn Belt (Iowa) — 2026 summer maize/soy**
   - Direct analog to the "Maize Triangle" (maize = corn); tidy section-line
     fields make the false-color pop. Clean, well-understood phenology.

3. **Nile Delta, Egypt — 2026 summer crops**
   - Extreme visual drama: irrigated green wedge against red desert; sharpest
     vegetated/unvegetated contrast of the three.

Alternatives using the same GCOV false-color technique but a different story
(color semantics shift): a 2026 monsoon **flood** under vegetation (L-band's
signature strength), or **deforestation** forest/non-forest change.

## Pipeline (CONFIG-block style, matching prior projects)

- `scripts/download_gcov.py` — asf_search query (GCOV provisional/validated,
  Freq A, region bbox, 2026 season) → HDF5 granules into `data/`.
- `scripts/make_falsecolor.py` — read HH/HV covariance terms, build the
  time-series R/G/B metrics, stretch, composite, geocode → `figures/`.
- `figures/` — the still composite (+ optional season animation).

## Status / open items

- `asf_search` not yet in `melissa_viz` — `pip install asf_search` when we start.
- Earthdata creds confirmed in `~/.netrc`.
- Exact available acquisition dates per region must be confirmed via asf_search
  at build time (full first-year record still filling in through end of 2026).
