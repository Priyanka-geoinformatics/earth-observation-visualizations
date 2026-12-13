# Earth Observation Visualizations

Open-data, NASA-SVS-style visualisations of Earth's weather, climate, air quality, water and land change - built in Python from freely available satellite and reanalysis archives (NASA, NOAA, Copernicus/ECMWF, USGS, NISAR).

Each folder holds the **render code** for one piece published on [LinkedIn](https://www.linkedin.com/in/priyanka-geoinformatics/) by [@Priyanka-geoinformatics](https://github.com/Priyanka-geoinformatics). Numbers follow the LinkedIn posting order. Raw data and rendered videos are **not** committed (data is re-downloadable from the sources listed; videos live on LinkedIn) - see each folder's README to reproduce.

## Visualizations

| # | Project | Data source | Link |
|---|---------|-------------|------|
| 2 | [NISAR InSAR of the M7.7 Panama earthquake (2026)](./02-nisar-panama-earthquake-2026/) | NISAR L2 geocoded unwrapped interferogram (NASA/ISRO), processed via ASF. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7523459016233230336/) |
| 3-8, 16 | [GRACE/GRACE-FO water storage - India, Asia & 24-year global](./03-grace-water-storage-india-asia-global/) | NASA GRACE/GRACE-FO data assimilation, Catchment land-surface model (NASA GSFC & National Drought Mitigation Center). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7523821544641495041/) |
| 9 | [Hurricane Melissa (2025) - rainfall, cloud tops & track](./09-hurricane-melissa-2025/) | NASA/JAXA GPM IMERG; NASA/NOAA merged infrared; NOAA NHC best-track. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7526035965220696064/) |
| 10 | [Valencia DANA flood (October 2024) - 3D clouds](./10-valencia-dana-flood-2024/) | NASA MERRA-2 (GES DISC), collection M2I3NVASM. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7526427637368426497/) |
| 11 | [North Atlantic marine heatwave (2023)](./11-north-atlantic-marine-heatwave-2023/) | NOAA OISST v2.1; NASA/JPL OSCAR currents; NASA Blue Marble. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7526730976115228673/) |
| 12 | [Tropical Cyclone Freddy (2023) - longest-lived on record](./12-cyclone-freddy-2023/) | NASA/JAXA GPM IMERG; IBTrACS track. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7527114679433773056/) |
| 13 | [Hurricane Helene (2024) - inland flooding & soil moisture](./13-hurricane-helene-brown-ocean-2024/) | NASA GPM IMERG; NASA SMAP L4; NASA MERRA-2. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7527464017414733824/) |
| 14 | [A Year in the Life of CO2 - record 2024](./14-co2-year-record-2024/) | Copernicus CAMS Global Greenhouse Gas forecasts (XCO2). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7527817721384726528/) |
| 15 | [ASIA-AQ 2024 - surface ozone](./15-asia-aq-surface-ozone-2024/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7528180865504333824/) |
| 17 | [ASIA-AQ 2024 - sulfur dioxide](./17-asia-aq-so2-2024/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7528936803978874880/) |
| 18 | [Canada wildfires (June 2025) - carbon monoxide](./18-canada-wildfires-co-2025/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7529289556001734657/) |
| 19 | [ASIA-AQ 2024 - carbon monoxide](./19-asia-aq-co-2024/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7530040117160476675/) |
| 20 | [ASIA-AQ 2024 - aerosol optical depth](./20-asia-aq-aerosol-optical-depth-2024/) | NASA GEOS-CF (NASA GMAO), AOD at 550 nm. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7530350794106245120/) |
| 21 | [NISAR L-band over Punjab rice (2026)](./21-nisar-punjab-rice-2026/) | NISAR L2 GCOV (NASA/ISRO); ASF DAAC. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7531453635130462208/) |
| 22 | [ASIA-AQ 2024 - mineral dust](./22-asia-aq-mineral-dust-2024/) | NASA GEOS-CF (NASA GMAO), dust AOD at 550 nm. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7531810001170907138/) |
| 23 | [Western Europe heatwave (June 2026)](./23-europe-heatwave-2026/) | NASA MERRA-2 (2-m temperature, 10-m winds). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7532186776262787073/) |
| 24 | [ASIA-AQ 2024 - fine particulate matter (PM2.5)](./24-asia-aq-pm25-2024/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7532534357979234304/) |
| 25 | [Ocean chlorophyll - seasonal 'greening' globe](./25-ocean-chlorophyll-seasonal/) | NOAA S-NPP VIIRS via NOAA CoastWatch ERDDAP (2016-2021). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7533254698682847232/) |
| 26 | [Mawsynram - the wettest place on Earth (June 2022)](./26-mawsynram-rainfall-2022/) | NASA/JAXA GPM IMERG Final V07; Boundaries: Survey of India. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7533621559371038721/) |
| 27 | [A Year of Earth's Methane - volumetric](./27-methane-year-2023-2024/) | Copernicus CAMS EAC4 reanalysis (ECMWF). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7534035580943265792/) |
| 28 | [Gurugram urban growth (1973-2025)](./28-gurugram-urban-growth-1973-2025/) | USGS Landsat archive (MSS->OLI surface reflectance). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7534350604153008128/) |
| 29 | [Earth Observing Fleet (2026)](./29-earth-observing-fleet-2026/) | CelesTrak TLEs (Skyfield/SGP4); NASA Blue Marble. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7534734814973865984/) |
| 30 | [July 2023 North India floods](./30-north-india-floods-2023/) | NASA MERRA-2; NASA GPM IMERG. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7535113991199559680/) |
| 31 | [Amazon & Pantanal fires (2024) - carbon monoxide](./31-amazon-pantanal-fires-co-2024/) | NASA GEOS-CF (NASA GMAO). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7535437682638786560/) |
| 33 | [Antarctic sea-ice record low (Feb 2023)](./33-antarctic-sea-ice-record-low-2023/) | NSIDC-0051 v2 passive-microwave sea-ice concentration (NASA/NSIDC). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7536253719533989888/) |
| 34 | [India monsoon deficit (2023)](./34-india-monsoon-deficit-2023/) | NASA/JAXA GPM IMERG daily; Boundaries: Survey of India. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7536529064413671425/) |
| 35 | [Santiago atmospheric river (October 2026)](./35-santiago-atmospheric-river-2026/) | NASA GPM IMERG (half-hourly). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7536904359268429825/) |
| 36-37 | [Sea-surface salinity - climatology & ENSO](./36-sea-surface-salinity-smap/) | NASA SMAP JPL CAP L3 monthly salinity (PO.DAAC/Earthdata). | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7537158873561047040/) |
| 38 | [Kedarnath cloudburst & floods (June 2013)](./38-kedarnath-cloudburst-2013/) | NASA/JAXA GPM IMERG Final V07; Boundaries: Survey of India. | [LinkedIn](https://www.linkedin.com/feed/update/urn:li:activity:7537966352452485120/) |

## License
Code released under the MIT License (see `LICENSE`). Satellite/reanalysis data belong to their respective providers (NASA, NOAA, Copernicus/ECMWF, USGS, ISRO) under their own terms.
