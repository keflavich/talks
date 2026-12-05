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
