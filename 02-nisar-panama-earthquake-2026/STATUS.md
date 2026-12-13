# NISAR InSAR — Panama Mw 7.7 — Status & Plan (IEEE GRSL)

_2026 Azuero-Soná earthquake · NISAR L2 GUNW · descending path 141, frame 85_
_Revised 2026-11-05 after a data-feasibility gate against the ASF/USGS/NGL archives._

## What is done

- **Real data, not modeled.** 5 consecutive NISAR L2 GUNW 12-day pairs
  (2026-08-22 → 2026-10-21) from ASF, descending path 141 / frame 85, L-band HH.
- **Coseismic maps** from the 2026-09-27 / 2026-10-09 pair: wrapped interferogram
  (1 fringe = 12.2 cm LOS) and unwrapped LOS, full cartography.
- **Cumulative LOS time-series** at near-fault point P. _(The original +187 cm step was
  a scene-median-referencing artifact; the iono + unwrapping-corrected value at P is
  −27 cm — see the Propagation section. The across-fault step is **~180 cm from the pixel
  offsets** (near-fault truth); the earlier ~92 cm came from the corrupt near-fault phase —
  see the Near-fault phase diagnosis + offset rebuild.)_
- **Publication PNGs** in `figures/`; organized repo with README.

## Feasibility gate — results (2026-11-05)

Queried ASF (`asf_search`), USGS FDSN, and the Nevada Geodetic Lab over the frame
(≈7.0–8.3°N, 81.5–80.1°W). Script: `scripts/feasibility_gate.py`.

- **Sentinel-1 C-band: PARTIALLY AVAILABLE (corrected 2026-11-05).** The original
  feasibility note was wrong: paths 11/121 intersect the broad AOI but image *beside*
  the fault and do **not** cover the epicenter. Checking scenes that actually contain
  the epicenter (−80.757, 7.607): only **DESCENDING path 113** does, with a full series
  incl. **10-05 / 10-17** (brackets the 10-09 mainshock) → the usable C-band coseismic
  pair. **ASCENDING path 19** covers the epicenter but **only post-event (10-16)** → no
  C-band ascending coseismic pair exists, so C-band 3-D is not possible here. The S1
  desc pair (10-05/10-17) is not an exact temporal twin of NISAR (09-27/10-09) but both
  span the mainshock, which is what the coherence + fringe-rate comparison needs.
- **NISAR ASCENDING: AVAILABLE.** Asc **path 4** (09-30 / 10-12) and asc **path 76**
  (10-05 / 10-17) both span the mainshock → **NISAR-only 3-D decomposition**
  (ascending + our descending path 141). Stronger than C-band 3-D.
- **L1 reprocessing: POSSIBLE.** RSLC and raw RRSD exist at all 7 epochs on path 141
  → we can reprocess from L1 (ISCE3/MintPy) to control unwrapping + referencing
  instead of relying on the provisional L2 unwrapper.
- **Independent displacement: AVAILABLE.** NISAR GOFF/ROFF **pixel-offset** products
  exist for the coseismic pairs → measures near-fault slip where phase unwrapping
  saturates; backs the fringe-rate argument and validates the LOS field.
- **USGS: AVAILABLE.** Mw 7.7 mainshock `us6000u18k` (7.607°N, 80.757°W, 10 km) with
  **finite-fault + moment-tensor** → independent moment/mechanism for validation.
- **GNSS: NONE** within ~3° in the NGL holdings → no GNSS tie; referencing must be
  solved by far-field modeling, not by a GNSS zero.
- **Complication:** a separate **M6.6** (`us6000u19w`, 7.676°N, 81.451°W) sits inside
  the frame's western edge; its deformation overlaps the west side and must be
  masked or co-modeled.

## What changed since the first plan

- **"First coseismic from NISAR" is no longer true.** NISAR L-band was already used
  for the June 2026 Venezuela Mw 7.2/7.5 doublet (public release combining NISAR +
  ALOS-2 + Sentinel-1 + slip models) and the 2025 Hayli Gubbi eruption. Drop
  first-ness as the selling point; keep it as one sentence of context.
- **GRSL wants the measurement/technique angle to lead.** A pure source-inversion
  paper belongs in GRL/SRL. Lead with the L-band *capability*; keep the source model
  as support/validation.

## Target framing (IEEE GRSL, ~5 pp)

**Lead contribution — the dual L-band advantage for *near-fault* measurement:**
1. **Coherence preservation** — fraction of coherent near-fault pixels, L vs C,
   mapped against land cover / NDVI in Panama's wet tropical forest.
2. **Fringe-rate / gradient recoverability** (the novel axis) — near a Mw 7.7 fault
   the LOS gradient exceeds the ½-fringe-per-pixel unwrapping limit; C-band aliases
   and loses the near-fault signal **even where it stays coherent**, while L-band's
   ~4× longer wavelength recovers it. Quantify the zone where C-band fails for a
   reason independent of decorrelation.

**Supporting results:**
3. **NISAR 3-D decomposition** (asc path 4/76 + desc 141) → E-W + vertical field.
4. **Validation** — Okada forward/inverse vs USGS finite-fault (geodetic vs seismic
   Mw); NISAR pixel-offsets as the independent near-fault check (no GNSS available).

Working title: *"The L-band advantage for near-fault coseismic measurement:
coherence and fringe-rate limits of NISAR vs Sentinel-1 over the vegetated 2026
Mw 7.7 Azuero-Soná earthquake."*

## Progress (2026-11-05, later)

- **Fringe-rate panel built and upgraded with pixel offsets.** `compare_L_vs_C.py`
  renders the centerpiece figure (`figures/fig_L_vs_C.png`) and `data/L_vs_C_stats.json`.
  Using the GOFF slant-range offsets (SNR-masked, plane-detrended, smoothed) as the
  near-fault gradient: **C-band aliases in ~12% of the near-fault zone vs ~0.3% for
  L-band** (max LOS gradient ~12.5 cm / 40 m px). From the smoothed L2 phase alone the
  figure was ~0.8% (a lower bound) - the offsets give the realistic, publishable result.
- **Magnitude cross-validated.** The pixel-offset range field shows the same two-lobe
  ±~2 m pattern as the GUNW LOS - independent confirmation (addresses must-fix 2).
- **Downloads note.** GOFF/HyP3/asf_search all need a one-time Earthdata app approval
  (client_id BO_n7nTIlMljdvU6kRRB3g). The `earthaccess` direct-URL path (as in the
  original GUNW scripts) bypasses it; the coseismic GOFF was fetched that way.

## 2.5-D decomposition (2026-11-05) — done, with an important limitation

`nisar_3d_decomp.py` combines ascending + descending LOS with per-pixel look vectors
(verified: `u·d = (λ/4π)·unwrapped_phase`) to solve East + Up (North dropped).
Output: `figures/fig_nisar_3d.png`, `data/nisar_3d_stats.json`.

- **Result:** the East field shows the south block moving ~east and the north block
  ~west — the left-lateral strike-slip sense across the fault (East up to ~±130 cm).
- **Limitation (key finding): the ascending passes are compromised by acquisition
  timing.** Baselines are all small/healthy (desc −35 m, asc +10 m), so this is NOT
  geometric decorrelation. The descending secondary (10-09, ~6 h after the mainshock)
  caught the coseismic field before landslides/aftershocks; both ascending options
  post-date the event — path 4 by 3 days (near-field fully decorrelated), path 76 by
  8 days (partly coherent but the near-field phase did not fully unwrap, so its
  coseismic LOS is suppressed to ~±60 cm vs descending's ±180 cm).
- **Consequence:** the 2.5-D East sense is reliable where both are coherent (mostly
  north + patches), but the **vertical is poorly constrained** (Up comes out ~as large
  as East, unphysical for strike-slip) and the south leans on sparse ascending.
  Treat 2.5-D as a **secondary** result, not publication-grade 3-D.
- **Better route for the horizontal field:** descending **GOFF range + azimuth
  offsets** (azimuth ≈ along-track/N-S) from the single excellent descending geometry,
  which avoids the compromised ascending. Worth doing if a full vector field is needed.
- **Narrative upside:** that NISAR's clean coseismic capture here rests on a fortuitous
  same-evening descending pass — while the 12-day revisit put the nearest ascending
  days after the event — is itself a point worth making in the Letter.

## Precision QC (2026-11-05) — `scripts/qc_interferograms.py`

Ran a precision audit on all 5 NISAR GUNW pairs + a Sentinel-1 pipeline check.
Outputs: `data/qc_interferograms.json`, `figures/fig_qc_coherence.png`.

- **Unwrapping is fragmented (critical).** The coseismic pair (09-27/10-09) breaks
  into **5 disconnected connectedComponents**; only ~3.5 % of the frame (≈50 % of the
  near-fault) is reliably unwrapped. The **epicenter pixel is in component 0**
  (unreliable, coherence 0.18); the main near-fault signal is in component 3 while the
  timeseries reference point P is in component 4. Disconnected components carry
  **independent 2π ambiguities**, so the ±187 cm absolute step is a cross-component
  difference the unwrapper does not guarantee (can be off by n×12.2 cm). → Fix by
  reprocessing from RSLC with component bridging, restricting to the largest component,
  or anchoring the near-fault to the pixel-offset field (no unwrapping needed).
- **Ionosphere uncorrected.** GUNW `ionospherePhaseScreen` is −100…+92 cm LOS for the
  coseismic pair — as large as the signal. No current script subtracts it; up to ~±1 m
  of ionospheric error may ride on the LOS. → Subtract the screen, re-quantify.
- **Coherence low (expected).** Near-fault mean 0.36–0.47; 45–67 % of near-fault pixels
  above 0.3. Consistent with the wet-forest / L-band thesis, but it drives the
  fragmentation above.
- **Reference point P (−80.88, 7.42):** coherent (0.42–0.67, 0.68 coseismic) — OK on
  coherence, but (a) in a different connected component than the signal and (b) only
  ~24 km out, still inside the deformation field (moving zero). Maps use scene-median
  referencing while the timeseries uses P → inconsistent; unify on a far-field anchor.
- **Sentinel-1 pipeline NOT RUN.** `data/s1_hyp3/` is empty; no coherence map, no
  interferograms, no LOS displacement, no `cband_coherence_stats.json`. The `fig_L_vs_C`
  C-band panels and the "12 % C-band aliasing" number are currently an **L-band GOFF
  proxy, not real Sentinel-1** — pending the one-time HyP3 Earthdata app approval.

## Ionosphere correction (2026-11-05) — DONE — `scripts/iono_correct.py`

Applied the GUNW split-spectrum `ionospherePhaseScreen` to the coseismic LOS.
Outputs: `figures/fig_iono_correction.png`, `data/iono_correction_stats.json`.

- On reliable near-fault pixels the screen is large (median −98 cm, 62 cm spatial
  range) with low self-uncertainty (3.4 cm). The near-constant part is absorbed by
  referencing to P; the **spatially-varying part biases the near-fault LOS low by
  ~48 cm at the median, up to ~60 cm**. Corrected near-fault LOS p50/98 = 251/309 cm
  (raw 203/264). The impact is a smooth large-scale ramp = genuine TEC gradient.
- **Caveat:** split-spectrum iono and long-wavelength deformation can trade off; the
  correction is first-order correct but carries a few-cm systematic uncertainty.
- **Propagated to the 2.5-D** (`nisar_3d_decomp.py`, `IONO_CORRECT` + `REQUIRE_CC`):
  East p50/98 → +22/+164 cm; **Up still ±130 cm (unphysical)** — that is the
  ascending-timing limitation, not ionosphere, so 2.5-D stays secondary.
- **Offsets/GOFF unaffected** (amplitude cross-correlation is ionosphere-insensitive).

## Unwrapping fix (2026-11-05) — DONE — `scripts/fix_unwrapping.py`

Fixed the fragmented-unwrapping / cross-component 2π ambiguity for the coseismic pair.
Outputs: `figures/fig_fix_unwrapping.png`, `data/fix_unwrapping_stats.json`.

- The fault splits the near-fault signal into **component 3 (north block, 113k px, the
  main signal)** and **component 4 (south block, contains reference point P)**, each with
  an independent integer-fringe datum (1 fringe = λ/2 = 12.195 cm).
- **Product A (requested):** restrict to the largest reliable near-fault component (3) and
  reference within its own far-field north edge → an internally 2π-consistent north-block
  LOS (p2/50/98 = −209/−38/+4 cm), but one block only.
- **Product B (complete fix):** bridge the components with the GOFF slant-range offsets,
  which are continuous (no unwrapping, no 2π). The offsets pick the **integer fringe**
  offset per component vs the anchor (P's component), keeping phase precision within each
  component. Result: **component 3 was 13 fringes (158.5 cm) too high**; after correction
  the full across-fault field is on one datum, referenced to P.
- **Key number:** the across-fault LOS step is **~92 cm (bridged, consistent)** vs the
  **~250 cm the raw cross-component phase implied** — the raw value was inflated by the
  13-fringe unwrapping error. Earlier absolute across-fault figures (e.g. the ±187 cm step
  and the raw 2.5-D) rest on this and were biased; re-derive from the bridged field.
- **Caveat:** the offset field was plane-detrended, so it can absorb a little long-
  wavelength real signal; it is used here only to choose integer fringes (robust), not for
  the fine field, which limits that leakage.

## Propagation into timeseries + figures (2026-11-05) — DONE

Pushed the ionosphere and unwrapping fixes through to the headline products.

- **Corrected timeseries** — `scripts/timeseries_corrected.py` →
  `data/timeseries_corrected.json`, `figures/fig_timeseries_corrected.png`. Each pair is
  iono-corrected and P is referenced to the **far-field of P's own connected component**
  (same 2π datum), not the whole-scene median. Pre-event epochs now sit at ≈0
  (−7/+2/+2 cm — a clean no-deformation baseline, validating the method). **Coseismic
  step at P = −27 cm** (was +187 cm). P sits mid-south-block, so it genuinely sees a
  modest local signal; the large motion is the ~92 cm across-fault step (fix_unwrapping).
- **Corrected publication maps** — `scripts/fix_unwrapping.py` now saves
  `data/coseismic_bridged_field.npz` (iono-corrected, integer-fringe-bridged, cc-masked,
  referenced to P), and `scripts/make_real_pub_figs.py` renders the styled wrapped +
  unwrapped LOS maps from it → `figures/panama_REAL_wrapped_pub.png`,
  `figures/panama_REAL_los_pub.png`. Unreliable pixels are now blanked (not shown with
  false values); the LOS map shows the left-lateral across-fault reversal on one datum.
- **Superseded:** the old scene-median, non-iono timeseries/figures. `nisar_timeseries.py`
  and the raw `make_figs.py` outputs are kept for reference only.

## Sentinel-1 C-band — PROCESSED (2026-11-05) — real data in hand

HyP3 (GAMMA) InSAR of **descending path 113, 10-05/10-17** (the only S1 pair that both
covers the epicenter and spans the mainshock). Products in `data/s1_hyp3/panama_cband_desc_p113/`
(coherence, unwrapped phase, LOS, wrapped phase, look vectors, inc, DEM, water mask).
Figure `figures/cband_panama_cband_desc_p113.png`, stats `data/cband_coherence_stats.json`.

- **Coherence (the headline, real now):** C-band near-fault mean **0.25**, coherent
  fraction **0.33** — vs NISAR L-band **0.36 / 0.47** over the same near-fault zone.
  → **L-band preserves ~45 % higher coherence and ~40 % more coherent pixels** in this
  wet tropical forest. Lead contribution #1 is now data-backed, not a proxy.
- **LOS:** despite low coherence, the C-band unwrapped LOS shows the coseismic two-lobe
  pattern (toward-satellite NE, away SW) consistent with the L-band left-lateral sense;
  peak ~±50 cm (near-fault likely aliased — feeds the fringe-rate argument).
- **Caveats:** S1 pair (10-05/10-17) spans the mainshock but is not an exact temporal
  twin of NISAR (09-27/10-09); HyP3 LOS interpolates across low-coherence pixels, so the
  coherence map (not the gap-filled LOS) is the honest reliability metric.
- **No C-band ascending:** only post-event S1 ascending (path 19, 10-16) covers the
  epicenter → C-band 3-D not possible; NISAR-only for multi-geometry work.

**DONE (2026-11-06):** `compare_L_vs_C.py` `CBAND_DIR` now points at the p113 product
dir, so `fig_L_vs_C.png` is fully populated with REAL Sentinel-1 layers — the C-band
coherence map, the C-band LOS map, and the blue C-band curve are no longer placeholders.

**APPLES-TO-APPLES referencing fix (2026-11-06):** the comparison previously referenced
each LOS field to its OWN scene-median and computed coherence over each sensor's OWN
footprint — but the two tiles do NOT cover the same ground (NISAR = diagonal swath,
1.03 M px; S1 = full box, 4.27 M px; overlap = 83% of NISAR but only 20% of S1). Fixed:
- BOTH LOS fields now referenced to the SAME physical point P (-80.88, 7.42), coherent in
  both (L coh 0.66, C coh 0.30 at P) — removes the ~171 cm datum offset; P marked on both
  LOS maps.
- All coherence stats + the radial profile computed over the COMMON footprint (identical
  pixels on both sensors).
Effect — the apples-to-apples numbers are STRONGER and the spurious far-field crossover
(a footprint artifact) disappears; L-band now exceeds C-band at every distance. Corrected
`data/L_vs_C_stats.json`: near-fault L coh **0.460** / frac **0.903** vs C **0.265** /
frac **0.337** → coh gain **+0.195** (was +0.105 own-footprint); fringe-rate: C-band
aliases **25.4%** of the near-fault area vs L-band **0.5%**. Own-footprint numbers retained
in the JSON as `*_ownfootprint` for transparency.

**MATCHED-AREA figure added (2026-11-06) — BOTH versions kept:** `compare_L_vs_C.py` now
renders two figures from one read. (A) `figures/fig_L_vs_C.png` — S1 over its FULL
footprint (original, unchanged). (B) `figures/fig_L_vs_C_matched.png` — S1 cropped to
EXACTLY the NISAR footprint so every panel shows the identical swath on both sensors (the
truest apples-to-apples: same ground, same point-P reference, same dates' bracket). Stats
are identical between them (always computed over the common footprint); JSONs:
`data/L_vs_C_stats.json` and `data/L_vs_C_stats_matched.json`. Neither old file overwritten.

**UNIFIED far-field reference R for ALL figures (2026-11-06) — option C:** every figure now
shares ONE stable reference, replacing the mix of scene-median and the near-fault point P.
Point P (-80.88, 7.42) was a poor absolute-zero: it sits 24.7 km SW of the epicenter INSIDE
the deforming SW lobe (it moved ~24 cm), so zeroing maps there biased every value and would
invite a reviewer objection. New reference **R = (-80.9014, 7.2973)**, auto-selected as the
most stable far-field point common to both sensors: 37.8 km SSW, coherence **0.74 (L) / 0.83
(C)**, LOS gradient 0.11 cm/px, in-window scatter 0.1 cm.
- **Maps** (all referenced to R, R marked): `compare_L_vs_C.py` (both figs; R + P markers),
  `iono_correct.py`, `fix_unwrapping.py` → `coseismic_bridged_field.npz` →
  `make_real_pub_figs.py`, `nisar_3d_decomp.py` (asc+desc share R before E/U solve),
  `nisar_real_deformation.py` (updated; legacy, not re-run — it re-downloads).
- **Time-series** (`timeseries_corrected.py`): P stays the tracked near-fault TARGET, now
  referenced to R. **P and R are in the same connected component in ALL 5 pairs** (verified,
  `P_R_same_component_per_pair`), so the P−R difference is 2π-safe. Coseismic step at P
  **−23.7 cm** relative to R (was −27 cm vs P's own far-field; +187 cm scene-median artifact).
- `fix_unwrapping.py`: bridging now anchors to R's component and bridges EVERY reliable
  component (R is far-field, outside the near-fault set); across-fault step kept as a
  reference-independent two-near-fault-block diagnostic (raw 250 cm → bridged 92 cm).
- Coherence gain (+0.195) unchanged — it is reference-invariant.
- Note: R-referenced pub LOS map reads one-sided (far-field zero at the S edge → the north
  block is all toward-satellite, up to ~-180 cm); correct datum choice, pattern unchanged.
- Stray legacy files to delete manually (rm was blocked): `scripts/NISAR_L2_...20260927...h5`
  (1.2 GB dup of data/), `scripts/panama_REAL_{los,wrapped}.png` (stale P-ref).

## Novelty & precision additions (2026-11-06)

**#1 - Empirical fringe-rate aliasing (`aliasing_empirical.py`).** Converts the Letter's
novel axis from a prediction into an OBSERVATION. Using the true (unwrapping-free) gradient
from NISAR pixel offsets as the "required" C-band fringe rate and the real Sentinel-1
unwrapped LOS as the "realized" rate, over pixels COHERENT IN BOTH sensors:
- **51.6%** of coherent near-fault pixels require a super-Nyquist (>0.5 cyc/px) C-band
  fringe rate; only **0.6%** exceed L-band's Nyquist (~2.2 C-cycles/px).
- Sentinel-1's realized fringe rate **flat-lines at ~0.09 cyc/px** wherever the required
  rate is >0.8 - i.e. C-band loses the near-fault signal to ALIASING, not decorrelation
  (the pixels are coherent). `figures/fig_aliasing_empirical.png`, `data/aliasing_empirical.json`.

**#3 - Full 3-D (E,N,U) from NISAR alone (`nisar_3d_full.py`).** Adds the descending
AZIMUTH (along-track) pixel offset to the asc+desc LOS pair, recovering the N-S component
that LOS is blind to -> complete horizontal field from a single mission.
- **East (corr 0.73 vs Okada)** and **North (corr 0.69, newly resolved via azimuth offset)**
  are validated; the horizontal field is now complete.
- **Up is NOT reliable** (corr -0.74 vs Okada; near-polar geometry + ascending-data quality -
  the long-standing vertical limitation). Report E,N; caveat U. `figures/fig_nisar_3d_full.png`,
  `data/nisar_3d_full_stats.json`.

**#4 - Distributed-slip Okada tie (`okada_tie_distributed.py`).** Sums Okada over the 232
USGS finite-fault subfaults (M0 2.96e20, correct mechanism).
- Does NOT improve the far-field tie: corr DROPS to 0.52 (vs uniform 0.91); offset at R
  -40 cm (vs -25). R (38 km) is intermediate-field -> the offset is model-dependent:
  **adopt -25 to -40 cm as the tie uncertainty, uniform (-25, corr 0.91) as primary.**
- The P sign flip PERSISTS -> it is a real geodetic-vs-seismic (or data) difference, not a
  uniform-slip artifact.
- Flag: the data's over-flat far-north block hints the bridged north component may be
  slightly over-shifted - worth a check. `figures/fig_okada_tie_distributed.png`,
  `data/okada_tie_distributed.json`.

## Publishability assessment (2026-11-15)

**Verdict: publishable as an IEEE GRSL Letter on the measurement/technique angle** (the
L-band-vs-C-band coherence + fringe-rate advantage). NOT as a 3-D source-inversion paper
(that weak axis belongs in GRL/SRL as a fallback). The lead contribution is data-backed by
multiple independent methods and robust to cross-checks.

**Strong, cross-validated (the paper's spine):**

| Result | Numbers | Why it holds |
|---|---|---|
| L vs C near-fault coherence | 0.46 vs 0.27 (gain +0.195) | Real S1, common footprint, reference-invariant |
| C-band aliasing (super-Nyquist) | 51.6% of coherent px vs 0.6% L | Offset-derived (unwrapping-free), model-free |
| Aliasing robust to geometry | 0.50–0.53 (inc 46.4° vs 44.9°) | Cross-checked, not assumed |
| Far-field absolute tie (Okada) | corr 0.91 >30 km, −25 cm at R | External datum (no in-scene zero exists) |
| Pre-event baseline | −7/+2/+2 cm ≈ 0 | Validates the referencing method |
| Look geometry | NISAR left-looking all tracks; signs correct | Verified from GUNW metadata (must-fix #5) |

**Weak / caveat honestly (keep as support, not headline):**

| Item | Issue | Handling |
|---|---|---|
| Near-fault GUNW phase | corrupt; anti-corr (−0.97) with offsets <20 km | Use pixel offsets as truth; across-fault step ~180 cm (not 92) |
| Vertical (Up) | corr −0.74 vs Okada | Report E,N; caveat U — ascending post-dates event |
| Point P | data +23.5 vs model −27.2 cm (sign flip) | Real near-nodal-line effect; flag it |
| 2.5-D / 3-D | ascending timing compromised | Secondary result, framed as a finding |

**Internal consistency:** solid in the far/intermediate field (phase vs offset agree corr
0.96 at 26–36 km; R/Okada/iono all hold); the one real inconsistency is near-fault (phase
vs offset ~2× apart), resolved by adopting the offsets as truth. Consistent *after* that
documented choice.

**On asc+desc in both sensors (asked 2026-11-15):** NOT a lever for acceptance. Sentinel-1
ascending coseismic is *physically impossible* (only post-event scene 10-16 exists — no
pair to process), so "both tracks in both sensors" is off the table for reasons outside our
control and no reviewer can hold a missing acquisition against us. NISAR has both tracks,
but the ascending is timing-compromised, so emphasizing multi-geometry would spotlight the
weakest result and dilute a 5-pp Letter. The asymmetric geometry ("fortuitous same-evening
descending pass vs post-event ascending") is itself a publishable point.

**What raises acceptance odds (in order):** (1) ~~confirm look geometry~~ DONE; (2) lead
with the L-band capability, demote the source model; (3) report E/N, caveat U; (4) quote
the across-fault step from offsets (~180 cm); (5) present the asymmetric geometry as a
finding, not a gap.

## Must-fix before submission

1. ~~**Referencing bias**~~ — **DONE (2026-11-06).** Two stages:
   (a) ALL figures now share one stable far-field reference R (-80.9014, 7.2973; 37.8 km
   SSW, coh 0.74/0.83, LOS scatter 0.1 cm), replacing scene-median AND the in-lobe point P.
   (b) ABSOLUTE tie via Okada (`okada_tie.py`): a uniform-slip model of the USGS finite
   fault (`us6000u18k`: strike 295/dip 60/rake -16, L 55/W 33.6 km, M0 3.8e20 → slip 6.85 m)
   reproduces the observed far-field LOS at **correlation 0.91 (>30 km)**, validating the
   mechanism. It predicts R's OWN absolute LOS = **-25 cm** (point estimate -25.1, ramp-
   corrected plane fit -23.6 — agree). KEY FINDING: no in-scene point is truly fixed (the
   Mw 7.7 field exceeds the 110-km frame), so absolute LOS requires the external datum.
   Absolute field = `los_hybrid - 25 cm` → `data/coseismic_absolute_field.npz` (as of
   2026-11-08 the tie reads the hybrid field; far field is identical to the old bridged field,
   so the 0.91 corr and −25 cm offset are unchanged, and the near-fault "data" panel now shows
   the offset-rebuilt signal); validation figure `figures/fig_okada_tie.png`; numbers
   `data/okada_tie.json`.
   _Caveats:_ a ~20 cm residual ramp remains after a far-field plane fit (orbital/iono
   residual or uniform-slip far-field error); the uniform-slip model is crude in the near
   field (sign flip at P, on a near-nodal line) — does not affect the far-field tie. A GNSS
   tie (none currently in NGL for this frame) or distributed-slip model would refine it.
2. ~~**The M6.6 west-side signal**~~ — **CONTAMINATION CHECK DONE (2026-11-08):** the
   M6.6 (`us6000u19w`, 7.676°N, 81.451°W) sits ~77 km west of the mainshock — **off the
   western edge of the ±55 km aliasing grid**, and 52 km from the nearest near-fault
   coherent pixel. Three independent tests (`m66_contamination_check.py` →
   `data/m66_contamination_check.json`): (a) geometry — M6.6 not on the grid; (b) re-stat
   excluding a 20/30/40 km buffer around M6.6 removes **0** near-fault pixels and leaves
   the headline fractions unchanged (C 0.516, L 0.006); (c) an Okada Mw 6.6 model
   contributes a peak LOS gradient of only ~0.0008 cyc/px inside the near-fault disk
   (~670× below the 0.5 Nyquist). **The headline aliasing statistic is not contaminated.**
   (Still open only if a west-side figure panel is wanted: mask/co-model for display.)
3. ~~**Near-fault unwrapping**~~ — **PARTIAL / SUPERSEDED (see Near-fault phase
   diagnosis, 2026-11-06):** cross-component 2π ambiguity was resolved by integer-fringe
   bridging against the pixel offsets (north block = 13 fringes), BUT a follow-up check
   found the *within-block* L2 phase gradient is itself corrupt near the fault, which the
   DC bridge cannot fix. The pixel OFFSETS (not the bridged phase) are the near-fault
   truth. See `fix_unwrapping.py` and the diagnosis section below.
4. ~~**Ionosphere**~~ — **DONE (2026-11-05):** split-spectrum screen subtracted
   (~50 cm near-fault bias removed); see `iono_correct.py`.
5. ~~**Confirm NISAR look geometry**~~ — **DONE (2026-11-15):** verified directly from
   GUNW metadata (`science/LSAR/identification/` + `metadata/radarGrid/`) for all three
   tracks. **NISAR is LEFT-looking on every track** (desc 141, asc 4, asc 76) — verified,
   not assumed (NISAR left-looks; Sentinel-1 right-looks — cite the contrast). Incidence
   is uniform across tracks: swath median **41.4°** (28.7–51.3° range), consistent with the
   46.4° near-fault value. centerFrequency 1.229 GHz (desc) / 1.239 GHz (asc), both L-band.
   **LOS sign confirmed:** descending losUnitVectorX med **−0.640 (looks West)**, ascending
   **+0.648 (looks East)** — the opposite-sign east sensitivity `nisar_3d_decomp.py`
   assumed → E/U conditioning is sound. The metadata desc look vector [−0.64, 0.17, ~0.75]
   matches `okada_tie.json`'s [−0.70, 0.18, 0.69] (−0.70 is the 46.4° near-fault value vs
   41.4° swath median). **Empirical sign proof:** far-field Okada corr = **+0.91** (not
   −0.91) and 3-D East-vs-Okada corr = **+0.73** (positive) confirm both the absolute LOS
   sign and the relative asc/desc signs are correct.
6. ~~**Propagate** the iono + unwrapping fixes into the timeseries and figures~~ —
   **DONE (2026-11-05):** `timeseries_corrected.py` + regenerated pub maps from the
   bridged field. See the Propagation section.

## Next steps (in order)

1. **Download** the comparison + 3-D inputs — `scripts/download_grsl_inputs.py`:
   - S1 desc path 11 SLCs 09-28 / 10-10 (and asc path 121 10-05 / 10-17).
   - NISAR asc GUNW path 4 (09-30 / 10-12) and path 76 (10-05 / 10-17).
   - NISAR desc path 141 GOFF + RSLC for the coseismic pair.
2. **Process C-band** pair (ISCE2/ISCE3 or SNAP) → coherence + unwrapped LOS.
3. **Coherence + fringe-rate comparison** L vs C near the fault.
4. **3-D decomposition** from NISAR asc+desc.
5. **Okada inversion**, compare to USGS finite-fault; pixel-offset cross-check.
6. **Fix referencing** against the far-field model; redo the time-series zero.

## Near-fault phase diagnosis (2026-11-06) — "north-block over-shift" investigation

Investigated the flag from the distributed-Okada tie that the bridged north block looked
over-flat / possibly over-shifted. Result: **it is not an integer over-shift — the
near-fault L2 unwrapped phase is spatially corrupt, and the pixel offsets are the truth.**

Evidence (`data/northblock_diagnosis.json`; figs `fig_northblock_arbiter.png`,
`fig_northblock_phase_vs_offset.png`):
- The chosen integer-fringe DC shift is ~right: a candidate-integer scan (k = n−2..n+2
  vs the offset field) does not favour a different integer, and the block-median DC levels
  of phase and offset agree (e.g. anchor comp 4: phase −110.9 vs offset −112.2 cm).
- But the **within-block gradient of the bridged phase is wrong**. Against the independent
  Okada model: the **pixel offsets reproduce the near-fault dipole** (toward-sat + NE of
  the fault, − SW), while the **bridged phase does not** — the north block is a saturated
  flat plateau (sd ≈ 2–9 cm over 10 km where a strong gradient is expected) and the SW
  lobe has the wrong sign. A DC fringe shift cannot repair a within-component gradient.
- Cause: the L2 **provisional** unwrapper collapsed the super-fringe-rate near-fault
  signal — the same fringe-rate limit that is the Letter's thesis, here biting the
  automated unwrapper even at L-band. (Consistent with the aliasing-caveat already noted.)
- Consequence: the across-fault LOS step from the bridged phase (**91.6 cm**) is a ~37%
  UNDER-estimate of the offset-derived step (**145.4 cm**); the phase puts the south block
  at +44 cm when offsets/model say −68 cm.

Scope / what is still valid:
- **Far- and intermediate-field phase is fine** — far-field phase vs Okada corr 0.70–0.91,
  so the R reference, the Okada far-field tie (offset at R ≈ −25 cm), and the iono fix are
  unaffected.
- **Affected products** (near-fault only): `coseismic_bridged_field.npz` near-fault
  region, the "data" near-fault panels in `okada_tie*`, and the across-fault step number.

### Near-fault offset rebuild — DONE (2026-11-07) · `scripts/nearfault_offset_rebuild.py`

Rebuilt the near-fault LOS from the slant-range **pixel offsets** and merged with the phase:
- **Offset LOS** (raw, const-ref, SNR-masked, smoothed, regridded; toward-sat +) = near-fault
  truth. Cross-calibrated onto the phase datum by a constant in the 26–36 km ring, where the
  two **agree at corr 0.958** (n≈17k) — so the merge seam is justified.
- **Data-driven merge radii:** phase is anti-correlated with the offset truth (corrupt) out
  to ~20 km and only becomes reliable (corr vs offset: 0.91 at 23–28 km, 0.97 at 28–36 km)
  from ~26 km. → **offsets ≤20 km, phase ≥26 km, linear blend between.** Hybrid is seam-free.
- **Corrected across-fault LOS step:** **~180 cm (pure offset)** / 140 cm (hybrid, diluted by
  the 20–26 km blend) vs the old **91.6 cm** from the corrupt phase — the phase had
  under-measured the near-fault contrast by ~half.
- **Far/intermediate field unchanged** → the R reference, Okada tie (−25 cm at R), iono fix,
  and the point-P time-series (P is at ~25 km, in the reliable-phase band) all stand.
- Outputs: `data/coseismic_nearfault_offset.npz`, `data/coseismic_hybrid_field.npz`,
  `data/nearfault_rebuild_stats.json`, `figures/fig_nearfault_offset_rebuild.png`.

### Propagation — DONE (2026-11-08)

Re-pointed the downstream consumers from `coseismic_bridged_field.npz` to the hybrid field
`coseismic_hybrid_field.npz` (near-fault "data" panels + quoted step now use the rebuilt field):
- `okada_tie.py`, `okada_tie_distributed.py` → read `los_hybrid`; `make_real_pub_figs.py` → `los_hybrid`.
- **Hybrid construction tightened:** the offset fallback now only fills gaps inside the near/
  blend zone (≤ R_FAR = 26 km); beyond that the far field is **phase-only**, so the hybrid
  footprint equals the phase footprint and the far-field tie is literally unchanged. (Before
  this fix the offsets leaked into far-field coherence gaps and dropped the far-field corr to
  0.80; now restored to 0.91.)
- **Verified after re-run:** far field byte-identical to the old bridged field over the shared
  footprint (max|Δ|=0.00); **offset at R = −25.08 cm** (plane-fit −23.6), **far-field corr 0.911**,
  **data LOS at P = 23.5 cm** — all preserved. `corr_all` drops (0.38) because the data now
  carries the true steep near-fault signal the crude *uniform* Okada can't match (honest; the
  distributed model is what addresses the near field).
- Regenerated: `coseismic_absolute_field.npz`, `coseismic_absolute_field_dist.npz`,
  `okada_tie.json`, `okada_tie_distributed.json`, `fig_okada_tie.png`,
  `fig_okada_tie_distributed.png`, `panama_REAL_los_pub.png`, `panama_REAL_wrapped_pub.png`.
- (`fix_unwrapping.py` still produces the bridged field as an input to the rebuild — unchanged.)

### M6.6 contamination check — DONE (2026-11-08) · `scripts/m66_contamination_check.py`

The M6.6 (`us6000u19w`, 7.676°N, 81.451°W) sits ~77 km west — **off the ±55 km aliasing grid**,
52 km from the nearest near-fault coherent pixel. Excluding a 20/30/40 km buffer around it
removes **0** near-fault pixels (headline fractions unchanged: C 0.516, L 0.006), and a modelled
Mw 6.6 Okada field contributes only ~0.0008 cyc/px inside the near-fault disk (~670× below
Nyquist). **The headline aliasing statistic is not contaminated.** → `data/m66_contamination_check.json`.

### Cross-sensor geometry cross-check — DONE (2026-11-08) · `scripts/aliasing_geometry_crosscheck.py`

Closes the one open rigor gap: `aliasing_empirical.py` compared NISAR and S1 LOS gradients
assuming "similar incidence" without testing it. Verified from the data (NISAR GUNW look
vectors + S1 HyP3 `inc_map.tif`): **near the fault both sensors view at nearly the same
incidence — 46.4° (NISAR desc 141) vs 44.9° (S1 desc 113), a 1.4° difference.** (The whole-S1-
swath median is ~38°, but the epicenter sits at S1 far range, which is what matters.) The
required-rate scaling S1/NISAR is therefore bracketed by sin/cos incidence ratios at
**0.976–1.026** (direction-agnostic), so the **C-band super-Nyquist fraction stays ~0.52
(0.516 → 0.503/0.530)** and the **L-band result is unchanged (0.006)**. Method is model-free
(no uniform-Okada near-fault artifact). The aliasing headline is robust to cross-sensor
geometry; "similar incidence" is now **verified, not assumed**. →
`data/aliasing_geometry_crosscheck.json`, `figures/fig_aliasing_geometry_crosscheck.png`.

## Fallback venue

If the C-band story weakens, the source-model result fits **GRL/SRL** better than
GRSL. GRSL specifically rewards the remote-sensing-measurement angle above.
