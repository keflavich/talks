# Do W51-E, W51-IRS2 and Sgr B2 N qualify as HFS by the Kumar et al. 2020 criteria?

Checked 2026-11-29 against Kumar et al. 2020 (A&A 642, A87; arXiv:2008.00295, full text), their published HFS table (VizieR J/A+A/642/A87, via the CfA mirror), the Hi-GAL clump catalogues (Elia+ 2017 at VizieR; Elia+ 2021 at IRSA, `higal360clump`) and the Hi-GAL 250 um maps (IRSA Herschel High Level Images). Figure and lookups: `kumar_hfs_criteria_test.py`.

## The criteria (Kumar+ 2020, Sect. 3)

- **Input:** Hi-GAL clumps (Elia+ 2017), restricted to those detected at ≥3σ in all four bands from 160 to 500 um and positionally consistent between bands (34,575 clumps).
- **Skeletons:** DisPerSE on a 10′ × 10′ SPIRE 250 um cut-out (18.2″ beam, 6″ pixels). The persistence threshold is 5σ, where σ is the standard deviation of the pixels below the cut-out's median.
- **Filament:** a skeleton ≥ 55″ long, i.e. aspect ratio ≥ 3 at the beam.
- **Hub:** a clump where ≥ 3 filaments meet. A filament meets the clump if ≥ 18″ of it lies within the clump FWHM, every skeleton pixel is ≥ 3σ, and the skeleton is in the first half of DisPerSE's list.
- **Saturated sources (145):** the core is Gaussian-modelled, and the only requirement is a filament of nonzero length within the FWHM. 144 of the 145 came out as hubs.
- **The published table omits the saturated sources.** It has 3559 rows, which is 3704 HFS minus 145. Its `n_skel` column is one digit wide (maximum 7), while the paper says saturated sources have 6–12 filaments. So absence from the table says nothing about a saturated source.
- **Resolution limit (their Fig. 12):** every clump with L > 1e5 Lsun within 5 kpc is a hub. The luminous clumps that are not hubs all lie beyond 5 kpc, which the authors attribute to the 18″ beam.

At our distances the minimum filament is 3 beams long:

| Region | Distance | Beam (18.2″) | Minimum filament (55″) |
|---|---|---|---|
| W51 | 5.4 kpc | 0.48 pc | 1.4 pc |
| Sgr B2 | 8.2 kpc | 0.72 pc | 2.2 pc |

## W51-E and W51-IRS2: not tested by the pipeline; would very likely pass the saturated-source rule

- **At 250 um they are one source.** Both sit in a single blanked (saturated) region of the Hi-GAL map, about 2.5′ × 1′ (≈ 4 × 1.6 pc). 65 NaN pixels lie within 30″ of each position.
- **There is no Hi-GAL clump at either position.** The nearest Elia+ 2021 clumps are 68–73″ away, on the rim of the blanked region (HIGALBM49.4712-0.3668, L = 3.0e4; HIGALBM49.4828-0.3506, L = 1.8e4). So neither position was an input target as such.
- **The published HFS table has nothing within 7.8′ (≈ 12 pc).** The nearest entries are HF04330, HF04362 and HF04384, at 7.8–8.2′.
- **The saturated-source rule.** If W51 Main/IRS2 was among Kumar's 145 modelled saturated sources (not checkable, because those aren't published), the only test was a filament of nonzero length reaching the hub. Several bright 250 um arms run into the blanked region (N, E, SW, W), so it would almost certainly pass. But that rule passes 144 of 145 saturated sources, so passing means little, and it can't separate W51-E from W51-IRS2.
- **Their own wording.** Kumar+ name W51 as an example of a "very high mass HFS" in their discussion (Sect. 5), as an assertion, not a pipeline result.

## Sgr B2 N: by the criteria as applied, not an HFS

- **It was a normal input clump.** HIGALBM0.6771-0.0282 sits 2.7″ from Sgr B2 N: L = 2.7e5 Lsun at 8.16 kpc, M ≈ 1.1e4 Msun, T = 39 K (Elia+ 2021). It is not blanked at 250 um, and Elia+ 2017 list fluxes in all four bands (F160 = 1572 Jy, F250 = 5281 Jy).
- **It is not in the HFS table.** The nearest entry, HF34299, is 11.9′ (≈ 28 pc) away.
- **So it either failed the quality cuts or failed the hub test.** It fits the luminous, more-than-5-kpc non-hubs of their Fig. 12 exactly. At 18″ (0.72 pc), Sgr B2 is a single N–S ridge with N and M on it, and a filament would need to be ≥ 2.2 pc long.
- **Small caveat:** if it were saturated in some band it would sit in the unpublished saturated set. The full four-band photometry makes that unlikely. Sgr B2 M, by contrast, has no Hi-GAL clump, no 160 um flux, and blanked 250 um pixels, so it is probably saturated.

## What this means for the talk

- **Kumar's HFS definition is tied to Herschel's resolution.** Sgr B2 N's ALMA filaments (Schwörer+ 2019: 8 filaments of 0.1–0.3 pc converging on a ~0.05 pc hub) are 7–20× shorter than the 2.2 pc a filament needs at Herschel resolution and 8.2 kpc. With the same definition scaled to ALMA resolution (aspect ratio ≥ 3, ≥ 3 filaments meeting a hub of enhanced column), Sgr B2 N plainly qualifies.
- **This supports the storyline's first point.** The extreme HFS exist on a different, smaller size scale, and at the resolution of the Galactic-plane HFS census they look like ridges or single clumps.
- **Kumar's "every L > 1e5 Lsun clump is in a hub" doesn't reach these regions.** It is complete only within 5 kpc. W51 (5.1–5.4 kpc) sits at that edge and was saturated; Sgr B2 (8.2 kpc) is beyond it and came out as a non-hub.
- **Not done:** an actual DisPerSE run. The build was blocked in this session, and a watershed stand-in did not reproduce DisPerSE's arcs well enough to count filaments. A count would need DisPerSE on these cut-outs, ideally also at ALMA resolution on the slide-3 data.
