# The L-band Advantage for Near-Fault Coseismic Measurement: Coherence and Fringe-Rate Limits of NISAR vs Sentinel-1 over the Vegetated 2026 Mw 7.7 Azuero-Soná (Panama) Earthquake

_Full draft Letter for IEEE GRSL — v3, 2026-11-15. All quantities trace to `STATUS.md` and
`data/*.json`; all 14 references verified with DOIs (see verification banner) — no placeholders remain._

**Arun Kumar Shukla and Priyanka Shukla**

_Atlantic International Research Centre (AIR Centre), Azores, Portugal._

_Corresponding author: Arun Kumar Shukla (e-mail: arun.shukla@aircentre.org)._

---

## Abstract

Measuring the steep displacement field within a few kilometers of a large rupture is where
interferometric SAR (InSAR) is most valuable and most likely to fail, particularly in the
vegetated tropics where short-wavelength C-band decorrelates. The NASA–ISRO Synthetic Aperture
Radar (NISAR) mission now provides routine L-band coverage, enabling a direct, coincident test
of the long-hypothesized L-band advantage. We compare NISAR L-band and Sentinel-1 C-band
interferograms spanning the 9 October 2026 Mw 7.7 Azuero-Soná, Panama, earthquake, a strike-slip
rupture beneath wet tropical forest. Over a common near-fault footprint, L-band preserves higher
coherence (mean 0.46 vs 0.27) and a larger coherent fraction (0.90 vs 0.34). More importantly,
we separate coherence loss from a second, distinct failure mode: phase aliasing. Using
unwrapping-free NISAR pixel offsets as the true displacement gradient, we show that 51.6% of
pixels coherent in both sensors still require a super-Nyquist (>0.5 cycle/pixel) C-band fringe
rate — so C-band loses the near-fault signal to aliasing, not decorrelation — while only 0.6%
exceed L-band's limit; the result is robust to the 1.4° cross-sensor incidence difference. The
recovered L-band field, tied to the U.S. Geological Survey (USGS) finite fault in the absence of
local GNSS, resolves an across-fault line-of-sight step of ~1.8 m. These results quantify, with
coincident data, a regime in which L-band recovers near-fault deformation that C-band cannot,
for a reason independent of decorrelation.

_Index Terms_ — NISAR, L-band, synthetic aperture radar interferometry (InSAR), coseismic
deformation, coherence, phase aliasing, fringe rate, pixel offsets, Panama.

---

## I. Introduction

The displacement field within a few fault lengths of a large earthquake constrains shallow
slip, fault geometry, and near-surface rheology, yet this near-fault zone is where spaceborne
geodesy most often fails. InSAR maps coseismic displacement at centimeter precision over
hundreds of kilometers [1], [2], but two limitations converge near the rupture. First, the
phase decorrelates where the ground scatters incoherently between acquisitions — acute in dense
vegetation and worsening at shorter wavelength [3], [4]. Second, even where coherence survives,
the fringe rate — the spatial rate of change of phase — can exceed the half-cycle-per-pixel
Nyquist limit of unwrapping, so the steep near-fault gradient aliases and is lost or
underestimated [5]. These failure modes are physically distinct, but because they strike the
same pixels they are routinely conflated, and the second is rarely isolated with coincident
multi-frequency data.

Radar wavelength bears on both. L-band (~24 cm) penetrates canopy and holds temporal coherence
far better than C-band (~5.5 cm) in forest [4], [6]; and for a given displacement its ~4.4×
longer wavelength produces a proportionally lower fringe rate, keeping the near-fault gradient
sub-Nyquist where C-band aliases. The advantage is long anticipated but rarely tested, which
requires near-coincident L- and C-band acquisitions bracketing the same large event over the
same vegetated ground.

NISAR [7] changes this. Its routine global L-band observations have already captured coseismic
deformation — e.g., the June 2026 Venezuela Mw 7.2/7.5 doublet, combined with ALOS-2 and
Sentinel-1 for source studies — so NISAR is an operational, not prospective, L-band geodetic
instrument. What is missing is a controlled single-event comparison that separates the coherence
and fringe-rate advantages quantitatively rather than invoking the wavelength argument
qualitatively.

The 9 October 2026 Azuero-Soná earthquake (USGS Mw 7.7; 17:56 UTC; 7.607°N, 80.757°W; 10 km
depth [8]) is a near-ideal natural experiment: a predominantly strike-slip rupture beneath the
wet tropical forest of Panama's Azuero Peninsula, where C-band should struggle most. A
fortuitous NISAR descending pass (track 141) imaged the secondary scene only ~6 h after the
mainshock, capturing the field before aftershocks and landsliding decorrelated the near field,
while Sentinel-1 descending track 113 brackets the same event over the same ground. No GNSS lies
within ~3° of the epicenter, placing the full burden of near-fault measurement on the radar. The
Sentinel-1 ascending track imaged the area only post-event, so no coincident C-band ascending
pair — hence no C-band multi-geometry inversion — exists; this asymmetry shows that revisit
timing, not only wavelength, governs what each mission captures.

Using these coincident data, our contributions are: (1) a common-footprint comparison of L- vs
C-band coherence over the near-fault zone in wet tropical forest; (2) an *empirical* separation
of aliasing from decorrelation — using unwrapping-free NISAR pixel offsets as the ground-truth
displacement gradient, we measure the fraction of jointly coherent pixels at which the required
C-band fringe rate is super-Nyquist, and show it is suppressed at L-band; and (3) a validated
near-fault L-band displacement field, reconstructed from pixel offsets where the provisional
phase saturates and tied to an external finite-fault model. Together these delineate, with data
rather than argument, the regime in which L-band recovers near-fault deformation that C-band
cannot.

---

## II. Data

**NISAR L-band.** We use NISAR Level-2 geocoded unwrapped interferogram (GUNW) products
(frequency A, HH, center frequency ~1.24 GHz, wavelength λ_L = 0.244 m) on descending track 141,
frame 85: five consecutive 12-day pairs spanning 22 August to 21 October 2026, the coseismic pair
being 27 September (reference) / 9 October (secondary, ~6 h after the mainshock [8]). Each product
supplies geocoded unwrapped phase, coherence magnitude, the split-spectrum ionosphere phase
screen, connected-component labels, and per-pixel line-of-sight (LOS) and along-track unit
vectors. Metadata confirm NISAR is left-looking on all tracks, near-fault incidence ~46° (swath
median 41.4°). For multi-geometry work we add ascending GUNW products (tracks 4 and 76), both of
which post-date the mainshock (Section IV), and NISAR pixel-offset (GOFF) slant-range and azimuth
products for the descending coseismic pair as an unwrapping-free displacement reference.

**Sentinel-1 C-band.** The only Sentinel-1 pair that both covers the epicenter and brackets the
mainshock is descending track 113 (5–17 October 2026), processed to coherence, unwrapped phase,
LOS, incidence, and look vectors with the HyP3 GAMMA workflow [9], [11] (VV, 40 m posting). The
ascending track imaged the area only post-event (16 October), so no coincident C-band ascending
pair — and hence no C-band multi-geometry inversion — exists.

**Auxiliary data.** We use the USGS finite-fault model (`us6000u18k`: Mw 7.7; strike 295°, dip 60°,
rake −16°; 232 subfaults; moment 2.96 × 10²⁰ N·m [8]) for validation and absolute referencing. No
GNSS station lies within ~3° of the epicenter in the Nevada Geodetic Laboratory holdings [12], so
no local tie is available.

## III. Methods

All fields are resampled to a common 40 m grid and, unless noted, referenced to a far-field
point R (80.9014°W, 7.2973°N; 37.8 km SSW), the most stable point common to both sensors
(coherence 0.74/0.83 for L/C; LOS scatter 0.1 cm). Because the Mw 7.7 field exceeds the ~110 km
frame, no in-scene point is truly fixed, so absolute LOS is recovered by external tie
(Section III-E). Near-fault statistics are computed within 25 km of the epicenter over pixels
with coherence ≥ 0.3.

**A. Coherence comparison.** All coherence statistics and the radial profile are computed over
the *common footprint* — the identical ground pixels in both sensors — rather than each sensor's
own swath, which otherwise biases the comparison through differing footprints.

**B. Ionosphere correction.** The GUNW split-spectrum ionosphere phase screen [13] is subtracted
from the L-band LOS. Its near-constant part is absorbed by referencing to R; the spatially
varying part removes a smooth near-fault ramp (median ~−1.0 m LOS). Amplitude-based pixel offsets
are ionosphere-insensitive and are not corrected.

**C. Near-fault displacement from pixel offsets.** A connected-component analysis shows the
coseismic interferogram fragments into components carrying independent 2π datums, and the
provisional L2 unwrapper collapses the super-fringe-rate gradient, so the phase is unreliable
within ~20 km of the fault (anti-correlated with the offsets there). We therefore reconstruct the
near-fault field from the SNR-masked, plane-detrended, smoothed slant-range offsets [14],
cross-calibrated onto the phase datum by a constant in the 26–36 km ring where the two agree
(correlation 0.96). The final field uses offsets within 20 km, phase beyond 26 km, and a linear
blend between — seam-free, with far/intermediate field identical to the phase.

**D. Fringe-rate / aliasing metric.** We quantify aliasing independently of decorrelation. The
*required* fringe rate is the gradient of the unwrapping-free offset LOS divided by the
half-wavelength (12.195 cm for L, 2.775 cm for C); the *realized* C-band rate is the gradient of
the Sentinel-1 unwrapped LOS, likewise normalized. Over pixels coherent in *both* sensors we
report the fraction whose required rate exceeds the 0.5 cycle/pixel Nyquist limit. The two
sensors view the near-fault at nearly equal incidence (46.4° NISAR vs 44.9° Sentinel-1; verified
from the look vectors and HyP3 incidence map), so the required-rate scaling between them is
bounded to 0.976–1.026 (sin/cos ratios), and we report the statistic across this bracket.

**E. Absolute referencing and validation.** We validate the mechanism and recover the datum with
an elastic half-space (Okada) forward model [10] of the USGS finite fault [8], in both a
uniform-slip equivalent and the full 232-subfault distribution. It reproduces the far-field
(>30 km) LOS at correlation 0.91 (uniform slip), fixing R's absolute LOS to −25 cm; the absolute
field is the R-referenced field plus this offset, with distributed slip bracketing the tie
uncertainty (−25 to −40 cm).

**F. Multi-geometry decomposition (secondary).** Where ascending and descending phase are both
coherent we combine the two LOS fields with per-pixel look vectors to solve East and Up, adding
the descending azimuth offset to recover North. East (correlation 0.73 vs the model) and North
(0.69) are well resolved; the vertical is not (−0.74), owing to near-polar geometry and the
post-event timing of the ascending acquisitions, so we report the horizontal field and caveat
the vertical.

---

## IV. Results

**A. Coherence preservation.** Within 25 km of the fault over the common footprint, L-band
retains a mean coherence of 0.46 against 0.27 for C-band (gain +0.20) and a coherent-pixel
fraction (≥0.3) of 0.90 against 0.34 (Fig. 2, Table I). The contrast widens toward the fault;
computing each sensor over its own swath understates the gap (L 0.36, C 0.25) through a footprint
artifact. The advantage is reference-invariant. This confirms, with coincident data over wet
tropical forest, the first component of the L-band advantage — L-band keeps more of the
near-fault field *interpretable at all*.

**B. Aliasing is distinct from decorrelation.** The central result isolates a second, independent
failure mode. Over the 78 262 pixels coherent in *both* sensors, 51.6% have a true
(offset-derived) displacement gradient whose required C-band fringe rate is super-Nyquist
(>0.5 cycle/pixel), versus only 0.6% exceeding L-band's limit (Fig. 3). Where the required rate is
steepest (≥0.8 cycle/pixel) the *realized* Sentinel-1 rate flat-lines at ~0.09 cycle/pixel — the
C-band phase cannot follow the gradient even though the pixels are coherent (median
realized/required ratio 0.11 inside the alias zone vs 0.32 outside). Across roughly half the
jointly coherent near-fault area, then, C-band loses the signal to *aliasing, not decorrelation*,
while L-band's 4.4× longer wavelength keeps it recoverable in principle. The statistic is robust
to geometry (0.50–0.53 for C-band across the 0.976–1.026 incidence bracket; 0.006 for L-band) and
uncontaminated by the separate Mw 6.6 event 77 km west: excluding a buffer of up to 40 km around
it removes zero near-fault pixels and leaves the fractions unchanged (C 0.516, L 0.006).

**C. Near-fault displacement field.** The offset-reconstructed field resolves an across-fault LOS
step of ~1.8 m (1.80 m pure offsets; 1.40 m hybrid, diluted by the 20–26 km transition). The
provisional unwrapped phase yields only 0.92 m — a ~2× underestimate from the same
super-fringe-rate saturation that defeats C-band, here degrading even the automated L-band
unwrapper (Fig. 4). The reconstruction agrees with the phase to correlation 0.96 in the 26–36 km
ring, so the far field is unchanged; the maximum near-fault LOS gradient is 12.5 cm per 40 m pixel.

**D. Absolute tie and validation.** Referenced to R, the pre-event interferograms sit at
−7/+2/+2 cm — a clean no-deformation baseline validating the referencing (Fig. 5a). The Okada
forward model reproduces the far-field LOS at correlation 0.91 and fixes R's absolute LOS to
−25 cm (−24 cm by plane fit; −25 to −40 cm across uniform and distributed slip), the datum no
in-scene point can supply, agreeing with the data in pattern and amplitude (RMS 41 cm > 30 km). A
persistent sign difference at the near-fault point P — data +23 cm vs model −27 cm — survives
distributed slip and coincides with a near-nodal line, so we report it as a real
geodetic–seismic difference, not an artifact.

**E. Multi-geometry field (secondary).** Ascending + descending LOS with the descending azimuth
offset yields a NISAR-only horizontal field (Fig. 5b): East shows the north and south blocks moving
in opposite senses, consistent with left-lateral strike slip (2nd–98th percentile −278 to +3 cm),
and the newly resolved North correlates 0.69 with the model. The vertical is unreliable
(correlation −0.74) because both ascending pairs post-date the mainshock, so we present the
horizontal field only. That the clean coseismic capture rests on a fortuitous same-evening
descending pass — while the 12-day revisit placed the nearest ascending acquisitions days later —
is itself a lesson: for near-fault work, acquisition timing can matter as much as wavelength.

---

**TABLE I**
_Near-fault L-band (NISAR) vs C-band (Sentinel-1) comparison. Statistics are over the common
footprint, within 25 km of the epicenter, for pixels with coherence ≥ 0.3._

| Quantity | NISAR L-band | Sentinel-1 C-band |
|---|:---:|:---:|
| Radar wavelength (cm) | 24.4 | 5.55 |
| Near-fault incidence angle (°) | 46.4 | 44.9 |
| Mean coherence | 0.46 | 0.27 |
| Coherent-pixel fraction (≥ 0.3) | 0.90 | 0.34 |
| Super-Nyquist pixel fraction ᵃ | 0.006 | 0.516 |

| Derived near-fault quantity | Value |
|---|:---:|
| Coherence gain (L − C) | +0.195 |
| Max LOS gradient (cm per 40-m pixel) | 12.5 |
| Across-fault LOS step — pixel offsets ᵇ | 1.80 m |
| Across-fault LOS step — hybrid (offset+phase) | 1.40 m |
| Across-fault LOS step — raw unwrapped phase | 0.92 m |
| Far-field Okada tie: correlation (> 30 km) | 0.91 |
| Absolute LOS at reference R | −25 cm |

ᵃ Fraction of pixels coherent in **both** sensors (n = 78 262) whose offset-derived
displacement gradient requires a super-Nyquist (> 0.5 cycle/pixel) fringe rate; the C-band
value spans 0.50–0.53 across the 0.976–1.026 cross-sensor incidence bracket.
ᵇ Near-fault truth, reconstructed from unwrapping-free pixel offsets; the raw phase
underestimates it by ~2× owing to super-fringe-rate saturation of the provisional L2 unwrapper.

_FIGURE MAP (draft → file): Fig. 1 study area + coseismic LOS → `figures/panama_REAL_los_pub.png`;
Fig. 2 L-vs-C coherence/LOS → `figures/fig_L_vs_C_matched.png`; Fig. 3 aliasing →
`figures/fig_aliasing_empirical.png`; Fig. 4 near-fault offset rebuild →
`figures/fig_nearfault_offset_rebuild.png`; **Fig. 5 (merged) validation & kinematics →
`figures/fig_validation_kinematics.png`** — (a) Okada far-field tie + pre-event baseline
(from `fig_okada_tie.png`), (b) NISAR-only 3-D horizontal field (from `fig_nisar_3d_full.png`).
Five figures total (was six; Figs. 5–6 consolidated for the GRSL 5-page limit)._

---

## V. Discussion

**Two advantages, one easily overlooked.** The L-band benefit is usually framed as coherence,
and our data confirm it: L-band keeps nearly three times the near-fault coherent area of C-band
(Section IV-A). But coherence is not sufficient. Across roughly half of the pixels coherent in
*both* sensors, the C-band fringe rate required to represent the true displacement is
super-Nyquist, so C-band loses the signal to aliasing regardless of coherence (Section IV-B). A
study reporting only coherence would conclude C-band succeeded on those pixels; in fact the
gradient there is unrecoverable. Separating the two failure modes — possible only with an
unwrapping-free gradient truth such as pixel offsets — turns the wavelength argument from a
qualitative expectation into a measured quantity.

**A predictable alias zone.** The effect is deterministic. The required fringe rate scales as
the LOS gradient divided by the half-wavelength, so for a given rupture the super-Nyquist zone is
~4.4× wider in map area at C-band than at L-band and grows with magnitude and shallowness of slip.
For large, shallow continental earthquakes this is a predictable annulus around the fault — here
several kilometers wide — in which C-band cannot recover the gradient even under ideal coherence
and L-band can, directly relevant to how L- and C-band sensors should be tasked and combined for
rapid near-fault response.

**Even L-band unwrapping can saturate.** The same limit degraded the *provisional* NISAR L2
unwrapper within ~20 km of the fault, underestimating the across-fault step by ~2× (0.92 vs 1.8 m;
Section IV-C). The L-band advantage is that the signal stays sub-Nyquist and therefore
*recoverable* — but recovering it here required pixel offsets, not the automated phase: a caution
for users of provisional L2 products near large ruptures and an argument for offset-aided or
reprocessed unwrapping there.

**Timing and geometry bind as tightly as wavelength.** The clean capture depended on a descending
pass only ~6 h after the mainshock; the nearest ascending acquisitions fell days later, after
near-field decorrelation, so the vertical is unconstrained and no C-band ascending pair exists at
all. Wavelength governs what is recoverable in principle; revisit cadence and geometry govern what
is actually captured — both must be weighed in multi-sensor coseismic planning.

**Limitations.** This is a single, well-suited event. The absolute tie rests on a seismic
finite-fault model rather than GNSS (none within ~3°), with ~15 cm datum uncertainty; the
split-spectrum ionosphere correction leaves a few-centimeter residual that trades off with
deformation; and the Sentinel-1 pair is not an exact temporal twin of the NISAR pair, though both
bracket the mainshock. None affects the headline coherence and aliasing statistics, which are over
coherent common pixels and reference- and datum-invariant.

## VI. Conclusion

Using coincident L- and C-band interferograms over the 9 October 2026 Mw 7.7 Azuero-Soná
earthquake — a strike-slip rupture beneath wet tropical forest — we quantify the L-band advantage
for near-fault measurement and resolve it into two distinct mechanisms. L-band preserves more
near-fault coherence (0.46 vs 0.27; coherent fraction 0.90 vs 0.34) and, independently, keeps the
steep gradient below the unwrapping Nyquist limit where C-band cannot: across ~52% of jointly
coherent pixels the required C-band fringe rate is super-Nyquist, versus <1% at L-band. The
near-fault field, reconstructed from pixel offsets and tied to the USGS finite fault, resolves an
across-fault LOS step of ~1.8 m that the provisional phase underestimates by half. These results
delineate, with data rather than argument, the regime in which L-band recovers near-fault
deformation inaccessible to C-band — set not by decorrelation alone but also by a predictable,
wavelength-dependent aliasing limit. As NISAR builds a global L-band record alongside C-band
Sentinel-1, mapping that alias zone should inform how the two are combined for near-fault geodesy.

_ACKNOWLEDGMENTS: The authors thank Jingyi Ann Chen (University of Texas at Austin) and João
Pinelo (Chief Data Scientist, AIR Centre) for valuable discussions. NISAR data courtesy NASA/ISRO,
distributed by the Alaska Satellite Facility (ASF) DAAC. Sentinel-1 InSAR products were generated by ASF DAAC HyP3 using the hyp3_gamma plugin
v9.1.0 (GAMMA release 20240627); contains modified Copernicus Sentinel data 2026, processed by ESA.
Earthquake source parameters and the finite-fault model are from the USGS Earthquake Hazards
Program._

---

## References

> **Verification status (2026-11-15):** all 14 references verified against external sources
> (publisher records, DBLP, DOI registries, the USGS event API, and the HyP3 product metadata) —
> volume/issue/pages/year and DOIs confirmed; no placeholders remain. [8] confirmed via the USGS
> event API (`us6000u18k`, reviewed); [9] taken from the delivered HyP3 product README
> (hyp3_gamma plugin v9.1.0, GAMMA release 20240627). Format is IEEE; renumber if references change.

[1] D. Massonnet and K. L. Feigl, "Radar interferometry and its application to changes in the
Earth's surface," _Rev. Geophys._, vol. 36, no. 4, pp. 441–500, 1998, doi: 10.1029/97RG03139.

[2] R. Bürgmann, P. A. Rosen, and E. J. Fielding, "Synthetic aperture radar interferometry to
measure Earth's surface topography and its deformation," _Annu. Rev. Earth Planet. Sci._,
vol. 28, pp. 169–209, 2000, doi: 10.1146/annurev.earth.28.1.169.

[3] H. A. Zebker and J. Villasenor, "Decorrelation in interferometric radar echoes," _IEEE
Trans. Geosci. Remote Sens._, vol. 30, no. 5, pp. 950–959, Sep. 1992, doi: 10.1109/36.175330.

[4] P. A. Rosen, S. Hensley, I. R. Joughin, F. K. Li, S. N. Madsen, E. Rodríguez, and R. M.
Goldstein, "Synthetic aperture radar interferometry," _Proc. IEEE_, vol. 88, no. 3,
pp. 333–382, Mar. 2000, doi: 10.1109/5.838084.

[5] C. W. Chen and H. A. Zebker, "Two-dimensional phase unwrapping with use of statistical
models for cost functions in nonlinear optimization," _J. Opt. Soc. Amer. A_, vol. 18, no. 2,
pp. 338–351, Feb. 2001, doi: 10.1364/JOSAA.18.000338.

[6] Y. Morishita and R. F. Hanssen, "Temporal decorrelation in L-, C-, and X-band satellite
radar interferometry for pasture on drained peat soils," _IEEE Trans. Geosci. Remote Sens._,
vol. 53, no. 2, pp. 1096–1104, Feb. 2015, doi: 10.1109/TGRS.2014.2333814.

[7] K. Kellogg _et al._, "NASA-ISRO Synthetic Aperture Radar (NISAR) mission," in _Proc. IEEE
Aerosp. Conf._, Big Sky, MT, USA, 2020, pp. 1–21, doi: 10.1109/AERO47225.2020.9172638.

[8] U.S. Geological Survey, "M 7.7 — 10 km WSW of Pitaloza Arriba, Panama (event us6000u18k),"
Earthquake Hazards Program, 2026. Origin 2026-10-09 17:56:05 UTC, 7.607°N, 80.757°W, depth 10 km,
M_ww 7.7 (reviewed). [Online]. Available:
https://earthquake.usgs.gov/earthquakes/eventpage/us6000u18k (accessed Nov. 15, 2026).

[9] K. Hogenson, H. Kristenson, J. Kennedy, A. Johnston, J. Rine, T. Logan, J. Zhu, F. Williams,
J. Herrmann, J. Smale, and F. Meyer, "Hybrid Pluggable Processing Pipeline (HyP3): A cloud-native
infrastructure for generic processing of SAR data," computer software, 2020,
doi: 10.5281/zenodo.4646138. Processed by ASF DAAC HyP3 with the hyp3_gamma plugin v9.1.0 (GAMMA
release 20240627); HyP3 GAMMA plugin doi: 10.5281/zenodo.3962936.

[10] Y. Okada, "Surface deformation due to shear and tensile faults in a half-space," _Bull.
Seismol. Soc. Amer._, vol. 75, no. 4, pp. 1135–1154, Aug. 1985, doi: 10.1785/BSSA0750041135.

[11] C. Werner, U. Wegmüller, T. Strozzi, and A. Wiesmann, "Gamma SAR and interferometric
processing software," in _Proc. ERS-ENVISAT Symp._, Gothenburg, Sweden, Oct. 16–20, 2000.

[12] G. Blewitt, W. C. Hammond, and C. Kreemer, "Harnessing the GPS data explosion for
interdisciplinary science," _Eos_, vol. 99, Sep. 2018, doi: 10.1029/2018EO104623.

[13] G. Gomba, A. Parizzi, F. De Zan, M. Eineder, and R. Bamler, "Toward operational
compensation of ionospheric effects in SAR interferograms: The split-spectrum method," _IEEE
Trans. Geosci. Remote Sens._, vol. 54, no. 3, pp. 1446–1461, Mar. 2016,
doi: 10.1109/TGRS.2015.2481079.

[14] R. Michel, J.-P. Avouac, and J. Taboury, "Measuring ground displacements from SAR
amplitude images: Application to the Landers earthquake," _Geophys. Res. Lett._, vol. 26,
no. 7, pp. 875–878, Apr. 1999, doi: 10.1029/1999GL900138.
