# LinkedIn post — A Global View of Seasonal Ocean Chlorophyll

🌊 It's **Aquaculture Day** — a good moment to look at what every fish and shellfish farm ultimately depends on. We watch forests green up with the seasons. But half of Earth's photosynthesis happens somewhere we can't see — the surface ocean. So I built the ocean's version of that seasonal "greening" map.

This rotating globe shows **chlorophyll-a** — the pigment in phytoplankton, the microscopic plant life that forms the base of the entire marine food web — pulsing through the year. Think of it as watching the ocean *breathe*.

🛰️ **What you're seeing**
A 12-month climatology (an average seasonal cycle), fading month to month as the globe turns once through the year:
• Deep navy = "ocean deserts" — the nutrient-starved subtropical gyres
• Green→yellow→red = productive water: spring blooms, upwelling zones, coastal shelves

Watch for the North Atlantic spring bloom igniting, the permanent green ribbons off Peru, NW Africa and Namibia where winds drag nutrients to the surface, and the equatorial Pacific cold-tongue lighting up. These are the engines of the world's great fisheries.

📊 **Data & method (fully open, no paywall)**
• Source: NOAA S-NPP **VIIRS**, Science Quality, Global 4 km, monthly chlorophyll-a — the operational successor to NASA's MODIS
• Access: NOAA CoastWatch **ERDDAP** (no login required)
• Climatology: 6 years (2016–2021), averaged by calendar month
• Processing: Python (xarray, NumPy) — log-scaling across ~3 orders of magnitude, a NASA-OBPG-style ocean-color ramp, bounded gap-filling for cloud/polar-night holes
• Render: Cartopy orthographic globe → H.264

🔬 **Why chlorophyll is one of the most useful variables in Earth observation**
Chlorophyll-a is a single, satellite-measurable number that proxies ocean plant life — and that unlocks a surprising range of applications:

1. **Fisheries & food security** — productivity drives where fish are; chlorophyll fronts predict catch zones and inform sustainable quotas.
2. **Aquaculture** — fitting for today: the same signal helps site fish/shellfish farms in productive-but-stable water, and flags harmful algal blooms that can wipe out a pen overnight.
3. **Carbon & climate** — phytoplankton run the ocean's biological carbon pump, drawing down CO₂. Tracking chlorophyll helps quantify this sink and detect long-term shifts.
4. **Harmful algal blooms (HABs)** — anomalous chlorophyll spikes are an early-warning signal for toxic blooms that close beaches, kill fish, and threaten drinking water and public health.
5. **Ecosystem & climate indicators** — bloom timing (phenology) is a sensitive marker of warming, stratification, and regime shifts like marine heatwaves.
6. **Machine learning & forecasting** — long, gridded chlorophyll records are ideal training data for models that forecast blooms, fish habitat, and ocean productivity.
7. **Water quality & SDGs** — monitoring coastal eutrophication and supporting UN Sustainable Development Goal 14 (Life Below Water).

The deeper point: a single, consistent, planet-scale measurement — collected daily for decades and made openly available — turns into fisheries management, aquaculture decisions, public-health alerts, climate accounting, and ML forecasting. That's the quiet power of open Earth-observation data.

Built with open data and open-source tools. Happy to share the pipeline. 🌍

#AquacultureDay #RemoteSensing #OceanColor #DataScience #EarthObservation #ClimateChange #MachineLearning #Oceanography #Phytoplankton #NOAA #OpenData #DataVisualization #Sustainability
