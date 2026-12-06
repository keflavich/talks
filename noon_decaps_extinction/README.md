# Dust extinction of the Noon et al. nuclear-wind clouds, measured with DECaPS2

**Question:** How much extinction (A_V) do the HI/molecular clouds of Noon et al. (2023, MNRAS, arXiv:2304.06356; MeerKAT HI + APEX CO) produce? To answer it, correlate A_V from DECaPS2 stars with N(HI), N(H2) and the cloud distances.

## Inputs
| | |
|---|---|
| Clouds | C1 (l,b)=(−1.85°,−3.87°), d=8.7 kpc; C2 (−2.43°,+5.55°), d=9.7 kpc (wind-model distances, Noon+23 App. B; 8.2 kpc also tested). C3 (l=13.25°) is **outside the DECaPS2 footprint**. |
| Gas maps | N(HI) (MeerKAT, 23″) and N(H2) (APEX CO 2–1, X_CO=2e20) recovered from the raster images in Noon+23 Fig. 1 (`extract_maps.py`). The colorbars are inverted and the axes are calibrated from the tick labels. Recovered peaks (C1: 1.7e20 / 1.38e21; C2: 2.2e20 / 1.27e21) match Table 1. Pixels below the paper's 4σ/5σ masks are set to 0. |
| Stars | `decaps_dr2.stellar_inference` (Zhang & Green; per-star posterior distance and A_V from DECaPS2+VVV+2MASS+unWISE+Gaia), NOIRLab Data Lab TAP, 1.2°×1.2° around each cloud (`fetch.sh`). That is 1.65 M stars; 1.53 M remain after chi2<10. |

## Method
1. At |b|≈4–6°, Galactic disk dust lies entirely within about 5 kpc. The median A_V of these stars is flat from 6 to 10 kpc (C1 ≈2.3, C2 ≈2.5 mag). Every star beyond about 5 kpc sees the full foreground, and the cloud adds extinction only to stars beyond 8.7 or 9.7 kpc.
2. **Per-star foreground:** for each star, take the median A_V of its 40 nearest stars on the sky (radius about 0.5–1′) that are beyond the disk dust (d>4.5 kpc) but confidently in front of the cloud (P(behind)<0.1). Then ΔA_V = A_V − foreground. This removes foreground structure down to arcminute scales.
3. **Distance-dependent bias:** A_V and distance are degenerate in the stellar fits. To remove this, subtract the off-cloud median ΔA_V in each 1-kpc distance bin.
4. **Fit:** regress ΔA_V on N_H·P(behind) for stars inside the map footprint at d>5 kpc, with N_H = N_HI (+2N_H2). P(behind) comes from each star's lognormal distance posterior.
5. **Errors:** re-run the fit with the gas map shifted by random offsets of 8–25′ (200 times) and take the scatter. This captures spatially correlated systematics; a bootstrap underestimates them by about 5×.
6. **Injection test:** add A_V = k·(A_V/N_H)_Gal·N_H to stars behind the cloud. The pipeline recovers injected k=1.0 and 0.3 without bias (`inject.py`).

## Results (ratio to the Galactic A_V/N_H = 5.3e-22 mag cm², Bohlin+78, R_V=3.1)

| cloud | N_HI only | N_HI + 2N_H2 (CO, X_CO=2e20) |
|---|---|---|
| C1 (8.7 kpc) | 0.2 ± 1.3 | **0.18 ± 0.15** |
| C1 (8.2 kpc) | 0.4 ± 1.4 | 0.16 ± 0.15 |
| C2 (9.7 kpc) | 1.6 ± 2.3 | **0.04 ± 0.35** |
| C2 (8.2 kpc) | 1.4 ± 1.2 | 0.01 ± 0.20 |
| C1+C2 weighted | — | **0.16 ± 0.14 (2σ upper limit ≈ 0.43)** |

What the numbers mean:
- **HI alone is not detected.** N_HI ≲ 2e20 cm⁻² predicts A_V ≲ 0.1 mag for Galactic dust. The 1σ limit is about 0.07 mag at peak N_HI, roughly 1.3× the Galactic ratio, so the HI-only gas is unconstrained.
- **C1 CO clumps:** stars at d≈9–10 kpc behind the clumps are reddened by +0.12 ± 0.035 mag relative to off-cloud stars (figure, top middle). For Galactic dust and X_CO=2e20, the expected excess is about 0.3–0.5 mag. The clump peak at N_H ≈ 2.9e21 cm⁻² predicts A_V ≈ 1.5 mag; we measure about 0.3 mag.
- **Physical reading:** the dust per H nucleus in the molecular gas is ≲ 0.4× Galactic (2σ). Possible causes: dust destroyed or sputtered in the wind; X_CO overestimated by ≳2.5× (this goes against Di Teodoro+20, who argue 2e20 is a lower limit); or a metallicity or grain deficit. Any of these is notable for clouds Noon+23 interpret as swept-up disk gas.

## Caveats
- The figure gas maps are 8-bit colormap inversions. The colorbar resolution is about 0.005e20 for N_HI and 0.03e20 for N_H2, which is fine. The astrometry is good to about 10″ from the tick-label calibration, which is enough given the 1′ foreground kernel. Use the real MeerKAT/APEX FITS maps if you can get them from the authors.
- The H2 map covers only the APEX field of view. Outside it, N_H2 is set to 0.
- Stellar distances at 8–10 kpc carry about 20% errors, so P(behind) smooths the step. Stars behind the clumps are few: about 100–140 per 1-kpc bin for C1 and about 50 for C2.
- The stellar-inference fits assume a single R_V-family extinction law. A_V excesses of 0.1 mag at A_V≈2.3 sit near the systematic floor: front-distance bins show ±0.03–0.05 scatter.

## Files
`fetch.sh` (Data Lab query), `extract_maps.py`, `analyze.py`/`step.py`/`regress.py`/`inject.py` (analysis), `figs.py` → `noon_decaps_extinction.png`.

Figure panels: (left) ΔA_V of probable background stars, with HI (orange) and H2 (blue) contours; (middle) on − off ΔA_V against stellar distance, with curves for Galactic and 0.2× Galactic dust; (right) ΔA_V against N_H·P(behind).

---

# Part 2: full DECaPS2 object catalogue (red clump, turnoff, upper RGB)

Part 1 used only the per-star fit table (`stellar_inference`), which needs a Gaia match and stops at r ≈ 21. Part 2 uses the full `decaps_dr2.object` catalogue instead: 1.8 M (C1) and 1.1 M (C2) objects with r<23 and z<22.5 in 0.64°×0.64° boxes (`fetch_obj.sh`). Cuts are fracflux>0.6 and S/N>10 in r and z, which leaves about 0.47 M stars per field.

## Method
- **Wesenheit magnitude** W = z − 1.27 (r−z), with R = A_z/E(r−z) from Schlafly & Finkbeiner 2011 (R_V=3.1). W does not change with extinction, so r−z measures reddening and W measures luminosity or distance.
- **Populations** (`rc.py`), chosen from the off-cloud CMD in W against r−z:
  - red clump (RC): W ≈ 14.25 (C1) and 14.28 (C2), σ_W ≈ 0.27–0.32; about 40% RGB contamination at the peak;
  - bulge turnoff and subgiants (TO): W 16.6–19.5, r−z>0.85;
  - upper RGB.
  Each star's colour residual δc is measured from the off-cloud colour ridge at its W.
- **Distances:** RC distances come from W, with an 8% scatter. The RC peak is placed where the line of sight crosses the bar (27°, R0 = 8.2 kpc): 8.72 kpc for C1 and 8.89 kpc for C2. TO and upper-RGB stars get the bulge fraction behind the cloud, taken from the deconvolved RC W distribution.
- **Foreground:** the median δc of the 20 nearest near-side RC stars (W < peak − 0.1, about 0.8′ for C1 and 1.1′ for C2). These stars are excluded from the fit.
- **Fit:** δc − foreground = a_pop + k·N_H·P(behind), with one intercept per population and a single 4σ clip.
- **Errors:** 50 fits with the gas map shifted 8–18′, using only off-cloud stars. The mean of these null fits is subtracted.
- **Injection tests:** C1 recovers 1.0→0.96–1.02 and 0.3→0.23–0.24 for the RC fit. C2 recovers only about 75% (1.0→0.71–0.79, 0.3→0.24), because its near-side reference stars partly sit behind the cloud. C2 values below are corrected by 1/0.75.

## Results: A_V/N_H in units of the Galactic value (`rc_results.json`, `rc_extinction.png`)

| cloud, assumed distance | gas | red clump only | RC + TO + upper RGB |
|---|---|---|---|
| C1, 8.7 kpc (wind model ≈ RC peak) | N_HI+2N_H2 | **0.15 ± 0.10** | 0.19 ± 0.18 |
| C1, 8.2 kpc | N_HI+2N_H2 | 0.15 ± 0.07 | 0.12 ± 0.16 |
| C1, 9.7 kpc | N_HI+2N_H2 | 0.23 ± 0.14 | 0.46 ± 0.44 |
| C2, 9.7 kpc (wind model) | N_HI+2N_H2 | **0.01 ± 0.33** | 0.25 ± 0.42 |
| C2, 8.9 kpc (RC peak) | N_HI+2N_H2 | 0.15 ± 0.20 | 0.14 ± 0.39 |
| C1, 8.7 kpc | N_HI only | 0.7 ± 0.9 | −0.2 ± 2.4 |
| C2, 8.9 kpc | N_HI only | 0.1 ± 1.1 | 0.0 ± 1.4 |

- **Combined at the wind-model distances (RC):** A_V/N_H = 0.14 ± 0.10 × Galactic, giving a 2σ upper limit of about 0.33×. This agrees with Part 1 (0.16 ± 0.14). The two methods share the bright RC giants, so they are not fully independent.
- **Insensitive to cloud distance:** for C1 the RC value stays between 0.12 and 0.27 over assumed distances of 7.5–11 kpc. The 2σ limit is ≲ 0.45× for D ≤ 9.3 kpc and ≲ 0.6× for any D. So the dust deficit does not depend on where the cloud sits in the bulge.
- **Distance profile:** in the middle panels of the figure, RC stars behind the C1 CO clumps (N_H > 5e20) show at most about 0.1–0.17 mag of extra A_V in every distance bin. A Galactic dust-to-gas ratio predicts 0.25–0.55 mag.
- **HI-only gas is still unconstrained** (±1× Galactic), as expected for N_HI ≲ 2e20.
- **Data depth is not the main limitation.** Adding about 0.3 M fainter turnoff stars hardly improves the error, because the foreground-reddening noise from the sparse near-side RC reference dominates, together with the small number of stars behind the 1–2′ CO clumps (about 30 RC per distance bin). Deeper data (LSST) would help mainly by providing denser foreground references.

## Further caveats
- The extinction law is assumed to be R_V=3.1, both for W and for converting E(r−z) to A_V. A different law in the wind-cloud dust would change W slightly and scale A_V/E(r−z).
- The bar geometry sets the RC zero-point, which matters for C2. The C2 field (b = +5.5°) may be broadened by the X-shaped bulge.

---

# Part 3: can the extinction locate the clouds? (`dist_profile.py`, `dist_limits.py`, `dist_profile.png`)

**Method**
- **Foreground removal:** each star's reddening has the median of its 40 nearest same-sample stars at *all* distances subtracted. This cancels the foreground without assuming where the cloud is.
- **Distance profile:** in bins of stellar distance, fit the slope of this residual against the CO column, 2N_H2 (and separately against N_HI). Errors come from 100 shifted-map nulls.
- **Step fit:** a cloud at distance D should produce a step in this profile, smoothed by the distance errors.
- **Samples:** red clump (8% distances, ≥7 kpc only) and per-star fits (20% distances, 1–12 kpc).

**Profile:** no bin shows a significant CO-correlated jump. The largest positive values are:
- C1 red clump: +0.11 ± 0.05 mag per 1e21 cm⁻² at 8.4 kpc and +0.08 ± 0.05 at 9.8 kpc;
- C1 per-star fits: +0.04–0.05 ± 0.03 at 8.6–9.3 kpc.
These are all about 2σ, against 0.53 for a Galactic dust-to-gas ratio. C2 shows nothing; its per-star sample sits about 2σ negative in every bin, which is a residual systematic.

**Best-fit step distance:**
- C1: 8.1 kpc from the red clump (1σ 5–10 kpc) and 7.7 kpc from the per-star fits (1σ 5–12 kpc).
- C2: 8.4 kpc from the red clump (1σ 7.6–9.1, 2σ unbounded).
None of these is a real distance measurement.

**Limits on a CO-correlated step at distance D** (red clump, ≥7 kpc; per-star fits, <7 kpc):

| D (kpc) | 2 | 3 | 5 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|
| C1 per-star fits | 0.26±0.13 | 0.12±0.08 | 0.07±0.06 | 0.09±0.06 | 0.11±0.07 | 0.14±0.09 | 0.19±0.13 | 0.27±0.20 |
| C1 red clump | | | | 0.30±0.37 | 0.17±0.16 | 0.14±0.13 | 0.09±0.15 | 0.02±0.21 |
| C2 per-star fits | −0.15±0.17 | −0.19±0.11 | −0.17±0.08 | −0.16±0.09 | −0.17±0.11 | −0.20±0.15 | −0.28±0.23 | −0.45±0.39 |
| C2 red clump | | | | 0.68±0.49 | 0.42±0.22 | 0.35±0.20 | 0.27±0.23 | 0.24±0.37 |

(Units: × Galactic A_V/N_H.)

**Interpretation**
- Extinction does not measure the distances to these clouds: there is no significant CO-correlated jump.
- It does rule out the CO clumps being ordinary-dust clouds anywhere from about 1.5 to 11 kpc. A Galactic-dust step is excluded at >5σ for C1 at 2–10 kpc and at >4σ for C2 at 2–9 kpc. Below about 1.2 kpc there are too few foreground stars to test.
- Either the dust is depleted (the conclusion of Parts 1–2), or the clumps lie beyond about 11 kpc, which no wind model allows. The +165 and +264 km/s velocities already exclude local gas.

---

# Part 4: WISE and SPHEREx toward the clouds

## WISE (AllWISE Atlas W1/W3/W4 from IRSA; `wise.py`, `wise_corr.py`, `wise_clouds_masked.png`)
- **Processing:** resample the tiles onto a 6″ Galactic grid. Remove point sources with a 54″ median filter and remove structure larger than about 6′. Mask residual bright sources, flagged by >2.5 MAD in W1, W3 or W4 (17–21% of pixels). Smooth both the image and the gas maps to about 56″, then regress I = a + b_HI N_HI + b_H2·2N_H2. Errors come from about 300 shifted-map nulls.

| | W3 (12 μm), per 2N_H2 | W4 (22 μm), per 2N_H2 | W3, per N_HI | W4, per N_HI |
|---|---|---|---|---|
| C1 | +0.016 ± 0.011 | +0.021 ± 0.014 | +0.03 ± 0.06 | +0.01 ± 0.06 |
| C2 | +0.004 ± 0.007 | +0.006 ± 0.008 | −0.02 ± 0.03 | −0.02 ± 0.04 |

(Units: MJy/sr per 1e20 H.)

- **No detection.** Diffuse local ISM emits about 0.03 (W3) and 0.035 (W4) MJy/sr per 1e20 H at χ=1. That comes from I_100/N_H ≈ 0.6 MJy/sr per 1e20 with IRAS 12/100 ≈ 0.05 and 25/100 ≈ 0.06; the values are uncertain by about 50%.
- **Limits on the CO gas (2σ):** χ × (dust/gas) ≲ 1.3–1.4 for C1 and ≲ 0.6 for C2, in local-diffuse units. With dust/gas ≈ 0.15 from extinction, this allows a radiation field χ ≲ 4 (C2) to ≲ 9 (C1).
- **C2 visual:** the masked C2 maps show darker pixels along the CO ridge, but this is not significant against the nulls.

## SPHEREx (DR1 + QR3 level-2 images from IRSA; 337 and 335 exposures covering C1 and C2; `spherex.py`, `spherex_stack.py`, `spherex_clouds.png`)
- **Per exposure** (0.55° cutout):
  - subtract the pipeline zodiacal-light model;
  - mask flagged pixels (all bits except 21, which is set everywhere) and stars (>5 MAD residuals);
  - median-filter (55″), remove >6′ structure, and smooth to 58″;
  - regress on N_HI and 2N_H2, recording the wavelength at the cloud from the WCS-WAVE table.
- **Stacking:** exposures are stacked in 24 log-spaced wavelength bins from 0.75 to 5 μm. **The nulls apply the same 60 map shifts to every exposure.** All exposures see the same sky, so confusion noise is common to them. Per-exposure nulls underestimate the error by 5–10× and gave spurious "detections".
- **Two readouts:**
  1. surface brightness (emission or scattering, including the 3.3 μm PAH feature);
  2. fractional decrement −ΔI/I, an effective optical depth for absorption of the diffuse bulge light behind the cloud. It is compared with f_behind × τ_Galactic(λ).

**Results**
- **3.3 μm PAH (feature bins minus 2.75–3.15 and 3.45–3.9 μm continuum):**
  - C1 CO: 0.0000 ± 0.0012; C2 CO: +0.0001 ± 0.0008 MJy/sr per 1e20.
  - Local diffuse ISM at χ=1 predicts about 0.006 in these 8%-wide bins (0.022 at a single SPHEREx channel peak). So χ_UV × (PAH/gas) ≲ 0.3–0.4 (2σ).
  - The bulge light is old and UV-poor, so a low PAH excitation is expected even before any PAH deficit.
- **Decrement of diffuse light by the CO gas (fit to the Galactic extinction curve):**
  - C1: −0.01 ± 0.14 × Galactic over 0.75–5 μm (f_behind=0.5). It is driven by 0.75–2.6 μm: −0.01 ± 0.16 and +0.02 ± 0.13.
  - C2: −0.24 ± 0.64 × Galactic (f_behind=0.24).
  - These are consistent with the DECaPS2 result (0.14 ± 0.10). The 2σ limit for C1 is ≲ 0.3×. This is a fully independent measurement: it uses integrated light, including unresolved stars, rather than individual stars.
- **HI:**
  - C1 HI shows a 2.8σ *brightening*, which is not a decrement: about +0.03–0.1 MJy/sr per 1e20 at all wavelengths, roughly constant as a fraction of the background from 1.5 to 5 μm.
  - This does not have the λ-dependence of dust scattering or extinction. It coincides with lower foreground reddening at the HI cloud: the near-side red clump gives ΔA_V,fg = −0.20 ± 0.18 per 1e20 N_HI, and the star density is higher there. Interpretation: a chance alignment of the HI cloud with a foreground extinction "hole" or a star-density fluctuation, not emission from the cloud.
  - C2 HI: nothing.

**Bottom line:** neither WISE nor SPHEREx detects the clouds.
- **SPHEREx decrement:** an independent ≲ 0.3× Galactic (2σ) dust/gas limit for C1's molecular gas, agreeing with DECaPS.
- **WISE/SPHEREx emission:** non-detections that limit (radiation field × dust or PAH abundance) to ≲ 0.3–1.4× local-diffuse values.

## Part 5: figures for "is there any dimming?"

- `decaps_dimming.png` (`fig_decaps_dimming.py`): DECaPS2 stars split by inferred distance.
  - Column 1: only d ≥ 8 kpc stars, each a dot coloured by its g/r/i fluxes. Foreground stars are removed.
  - Column 2: 4.5–7.5 kpc stars, for comparison.
  - Column 3: raw ⟨g−i⟩(far) − ⟨g−i⟩(near), with no model fit.
  - Column 4: A_V(far) − A_V(near).
  - Column 5: far-side red-clump colour excess.
- `spherex_dimming_maps.png` (`spherex_maps.py`, `fig_spherex_maps.py`): SPHEREx ΔI/I coadds in four bands. Stars are masked and structure larger than 6′ is removed.
- `dimming_profiles.png` and `.json` (`fig_profiles.py`): on−off profiles in bins of N(H₂) and N(HI). The grey bands are 200 shifted-map nulls.
- Bright Gaia stars are masked (G<7: 2.5′; G<9: 1.5′; G<11: 1′) and circled in the maps (`gaia_C*.csv`).
  - A G=6.4 foreground star (ϖ=0.70 mas) sits on C1's northern CO clump. Before masking, its halo made SPHEREx look *brighter* on the CO.

Results after masking:
- **DECaPS, C1 CO:** background stars show ΔA_V ≈ +0.15 mag at N_H ≈ 8–14×10²⁰. That is z≈3 against the shifted-map nulls, but only ≈0.3–0.5× the Galactic expectation.
  - The red clump gives +0.05 and +0.12 (z≈1.2, 2.5).
  - This is consistent with Parts 1–2 (≈0.15× Galactic). It is a hint, not a robust detection.
- **DECaPS, C2:** nothing.
- **SPHEREx:** nothing in either cloud or any band. C1 CO gives −0.4 ≤ z ≤ +0.3, where Galactic dust would give a 2–5% decrement.
- **By eye:** the d ≥ 8 kpc star image shows no colour change that follows the contours. Colour varies more with the intrinsic stellar population and the foreground screen than with the clouds.

---

# Part 6: free follow-ups (existing data)

## Injection comparison (`fig_injection.py`, `injection_C1.png`, `injection_C2.png`)
- **Layout:** the real maps (left) next to the same data with dust injected at 0.3× and 1× Galactic A_V/N_H.
  - The DECaPS injection is applied at catalogue level, only to stars drawn behind the cloud.
  - The SPHEREx injection is applied at map level, with the bulge fraction behind the cloud.
- **DECaPS:** at 1×, the red-clump map shows the southern CO clump clearly. The per-star map shows it more weakly, because the 70″ smoothing dilutes ~1′ clumps. The observed maps resemble the 0–0.3× panels.
- **SPHEREx:** even 1× is only marginally distinguishable from the noise blobs. The brightest CO clump is lost under the mask of the G=6.4 star. SPHEREx alone does not constrain these clouds strongly once that star is masked.

## Far-IR dust emission
- **AKARI FIS (1′):** unusable. A survey scan gap runs through both clouds; C2 lies entirely inside it (`akari_scan_gap.png`).
- **IRIS (4.3′; `iris_corr.py`):**
  - C1 CO coefficient at 100 μm = 3.0 ± 0.9× the emissivity of the field's foreground dust. At 60 μm it is 2.6 ± 1.4×, and the 60/100 colour matches the field dust.
  - C2: −0.6 ± 2.7×.
- **The C1 excess is foreground cirrus, not the cloud** (`fg_cirrus_test.py`, `fg_step.py`):
  - Regress raw DECaPS A_V (no foreground removal) on the 4.3′-smoothed CO template, slice by slice in star distance.
  - Stars at 0.5–2 kpc show the same CO-correlated reddening (≈3× Galactic) as stars behind C1.
  - The behind-minus-front step is +0.5 ± 0.7× at 4.3′ and **+0.03 ± 0.21× at 70″**.
  - So a disk cirrus patch within ~2 kpc happens to line up with C1. That explains the IRIS signal and part of the raw DECaPS reddening; the per-star foreground subtraction removes it.

## Gaia DR4 (released 2026-12-02; `gaia_dr4.py`, `gtap.sh`, `gcone.sh`)
- **Sources:** 294k (C1) and 118k (C2) sources with G<20.3 within ±0.21°.
  - XP astrophysical parameters: 157k (C1) and 76k (C2).
  - RVS radial velocities: 7.4k (C1) and 5.2k (C2).
- **Bar rotation is detected.** In red-clump giants, μ_l becomes more negative by 0.73 (C1) and 0.52 (C2) mas/yr per magnitude fainter. Far-side stars move differently from near-side stars.
- **The proper-motion split is too weak to be useful.** The fraction of red-clump stars fainter than the cloud distance modulus is 0.56 vs 0.41 (C1) and 0.39 vs 0.30 (C2). XP reddening, far-PM minus near-PM giants, on−off CO: +0.04 ± 0.08 (C1) and +0.05 ± 0.08 (C2) mag. Galactic dust would give only about 0.1 mag at this contrast, so this is not constraining.
- **Spectra on the CO** (`gaia_dr4_rvs_on_CO_C*.csv`):
  - C1 has 57 RVS stars on the CO, 35 of them bulge-like giants not in the foreground (18 with far-side PM; 7 within 1.5′ of a G<9 star).
  - C2 has 72 RVS stars on the CO, 54 of them bulge-like giants (21 with far-side PM).
  - These stars have G = 13–17 and RVs from −250 to +240 km/s. They are natural follow-up targets.
  - Their median RVS S/N is only ≈3.7, so even a stack of the DR4 RVS spectra could not detect DIB 8621 at the cloud velocity at ≲1× Galactic.
  - The DR4 spectrum downloads (ESA data-server, AIP mirror) were unreachable on 2026-12-06.
- DR4 publishes DIB 862 nm only as stacked voxels (HEALPix level 6, ~1°), far coarser than the clouds. There are no per-star DIBs.

## Near-IR
- C1 lies in VVV. CDS/VizieR, which hosts VIRAC2, was down on 2026-12-06.
- C2 at b=+5.6° lies outside VVV but inside VHS DR5 (Data Lab), so J/Ks photometry exists there.
