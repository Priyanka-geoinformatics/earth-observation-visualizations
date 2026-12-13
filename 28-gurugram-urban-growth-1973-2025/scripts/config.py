# Configuration for the Gurugram urban-growth Landsat time-lapse.
# NASA-SVS-style false-color animation (NIR-Red-Green: vegetation red,
# impervious surfaces grey-blue) recreating "Urban Growth in Las Vegas"
# for Gurugram (Gurgaon) - farmland on the Aravalli edge that became one of
# India's largest corporate and residential hubs in a single generation.

NAME      = "Gurugram"
TITLE     = "Urban Growth in Gurugram"
SUBTITLE  = "From farmland to Millennium City, 1973–2025"
CAPTION   = ("False color: impervious surfaces (streets, rooftops) appear grey-blue; "
             "vegetation appears red. In fifty years Gurugram grew from Aravalli "
             "farmland into a dense city sprawling south and west toward Manesar.")

# Area of interest: Gurugram core + Manesar (SW) + southern sector corridor.
CENTER    = (77.03, 28.44)                  # Gurugram core (locator marker)
BBOX      = [76.85, 28.28, 77.22, 28.60]    # ~36 x 35 km
CRS       = "EPSG:32643"                     # UTM 43N
RES       = 30                              # metres

EPOCHS = [
    ("1973", "1972-10-01", "1974-05-31"),
    ("1979", "1977-10-01", "1980-05-31"),
    ("1990", "1989-10-01", "1991-03-31"),
    ("1995", "1994-10-01", "1996-03-31"),
    ("2000", "1999-10-01", "2001-03-31"),
    ("2005", "2004-10-01", "2006-03-31"),
    ("2010", "2009-10-01", "2011-03-31"),
    ("2015", "2014-10-01", "2016-03-31"),
    ("2020", "2019-10-01", "2021-03-31"),
    ("2025", "2023-10-01", "2025-03-31"),
]

REF_EPOCH = "2015"
LOCATOR_LABEL = "Gurugram"
