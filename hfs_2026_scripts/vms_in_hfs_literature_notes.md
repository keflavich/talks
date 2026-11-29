# Are stars above 60 Msun found in hub-filament systems? Literature check for the IAUS 412 talk

Compiled 2026-11-28 for `hfs_extreme_2026.html`. Three parallel searches of the arXiv API covered:
(1) a census of stars of about 60 Msun or more, with their natal gas;
(2) the most massive stars forming in identified HFSs, and the dynamical-mass record;
(3) extragalactic and Galactic Center analogues, plus theory.

**How much is verified.** I re-checked the arXiv IDs cited below against their titles (2026-11-28). For the central claims, I also read the abstracts myself: W49nr1, W49A as an HFS, W51 North, G10.6, G17.64, W51 at 20 mas, and the W51d spectral type. Everything else is from the search agents' abstract reads. Items marked [check] were not verified, or are my own inference.

Mass types: (a) luminosity or ionizing-photon estimate, usually a cluster; (b) spectroscopic or HR-diagram mass; (c) dynamical mass.

## Bottom line

1. **One case answers the question: W49A.** W49nr1 is an O2–3.5If* star with an initial mass of 100–180 Msun, or 90–250 Msun depending on the extinction law (type b; Wu+ 2014, 1407.4804). It sits in the dense core of W49's central cluster ("Cluster 1"). Two more Of supergiants above 100 Msun are in the same survey (Wu+ 2016, 1602.05190).
   - W49A was identified as an HFS twice. Galván-Madrid+ 2013 (1309.4129) conclude that the starburst "most likely formed from global gravitational contraction with localized collapse in a 'hub-filament' geometry", with about 2e5 Msun within 6 pc. Zhang+ 2024 (2406.08906) find two HFSs, one blue-shifted and one red-shifted, with velocity gradients toward the hubs.
   - Caveat: the mass comes from single-epoch K-band spectroscopy plus photometry at 11 kpc. Multiplicity is untested, and the mass depends on the extinction law and on distance.
   - Caveat: Cluster 1 is about 1.5–3 Myr old (model-dependent [check]) and lies about 3 pc east of the Welch ring. It is an earlier generation in the same hub structure, not a product of the hub that is accreting today. "Formed in the hub" is therefore an inference.
   - Caveat: the W49A hub also shows signs of a cloud–cloud or hub–hub collision (2406.08906 describes a "bridge" between the two HFSs; agent report), so HFS and collision cannot be separated there.
2. **Every other star above 60 Msun is in a 1–4 Myr cluster with its natal gas gone.** That covers R136, NGC 3603, Westerlund 2, Arches, Quintuplet, Carina, Cyg OB2, Pismis 24 and Danks 1. Their surviving gas shows cloud–cloud-collision signatures, shells, pillars and leftover filaments, but no identified hubs. So "required for stars above 60 Msun" cannot be tested in exposed clusters.
3. **No single star above about 45 Msun has a dynamical mass, inside or outside an HFS.** The record holders are G17.64+0.16 at 45 ± 10 Msun (1906.06548) and G11.92-0.61 MM1a at 40 ± 5 Msun enclosed (1811.05267). Both are described as fairly isolated, not in extreme HFSs. Every dynamical figure above 60 Msun is either a cluster, includes gas, or is unconfirmed (W51 North; see the table below).
4. **In W51 and Sgr B2 the most massive objects are spectral types or ionizing-photon estimates, not weighed stars.** W51d's ionizing star is an O3 (0803.3853); with standard calibrations that is about 50–60 Msun [check], and ionizing-photon estimates are lower limits. Sgr B2's UCHII ionizing stars are B0.5–O6 by photon count (type a). The one dynamical claim above 60 Msun, W51 North at >60 Msun from an SO2 ring model (0904.0325), is unconfirmed, not refuted. ALMA at 20 mas detects no disk or rotation in e2e, e8 or North on 150–2000 au scales, though their outflows imply disks at r ≲ 100–500 au. The luminosity (≳ 1e4 Lsun with no free-free emission) gives only M ≳ 20 Msun (1805.05364). So a star above 60 Msun in W51 North is still possible; there is just no reliable dynamical mass yet.
5. **Kumar+ 2020 (2008.00295) is a luminosity threshold, and it doesn't cover our regions.** Every clump with L > 1e5 Lsun within 5 kpc, and with L > 1e4 Lsun within 2 kpc, sits in a hub.
   - Their headline, "the highest mass stars (>100 Msun) form only in hubs", is a conclusion drawn from that threshold. They measure no stellar masses.
   - 1e5 Lsun is a cluster, not a single star.
   - Beyond about 5 kpc their 18″ beam can't resolve hubs, so W51 (5.4 kpc), Sgr B2 (~8 kpc) and W49 (11 kpc) lie outside the range they actually tested (agent report, full text).
6. **The LMC is the closest extragalactic version of the claim.** Of 30 ALMA protostars at 1e4–1e5.5 Lsun, 14 sit in HFSs, and these appear mainly above about 5e4 Lsun. The authors call massive filaments with hubs possibly "a necessary intermediate product" (Tokuda+ 2023, 2308.05568). Even so, the most massive HFS protostars there are about 35–37 Msun (N159E, N159W-S: 1604.06010, 1503.03540).

**Possible wording for a slide** (conservative, ready for backup slide 20):
- "≥100 Msun stars are found inside an HFS: W49A (W49nr1, O2–3.5If*, 100–180 Msun)."
- "No star above 60 Msun has been weighed dynamically, inside or outside an HFS; the record is ~45 Msun."
- "Every clump above 1e5 Lsun within 5 kpc is in a hub, but W51, Sgr B2 and W49 are beyond the range that survey tested."

## The census (stars of about 60 Msun or more)

| Object | Mass (type) | Age | Natal gas / HFS status | arXiv |
|---|---|---|---|---|
| W49nr1 + 2 more Of supergiants above 100 Msun | 100–180 initial (b) | ~1.5–3 Myr [check] | Still embedded; inside the W49A HFS (see above) | 1407.4804, 1602.05190, 1309.4129, 2406.08906 |
| R136a1/a2/a3 (LMC) | a1 150–200 present-day; ≥250 initial (b) | 1–2 Myr | Core cleared; a "bowtie" of filament networks; filaments in 30Dor-10 point at R136 but show **no** accretion gradient; HI-flow collision proposed | 2009.05136, 2207.13078, 2506.15230, 2206.06528, 1912.11515, 1703.01075 |
| NGC 3603 A1 | 93 ± 11 + 70 ± 9 (c, eclipsing binary) | ~1.5 Myr | Gas-free; cloud–cloud collision proposed | 0710.2882, 1306.2090 (agent) |
| WR 20a (Wd2) | 83 + 82 (c, eclipsing binary) | ~2 Myr | Cloud–cloud collision; [CII] shell | astro-ph/0405338, 0904.0286 (agent) |
| Arches F2; WNh stars | 82 ± 12 + 60 ± 8 (c); ~120 initial (b) | 2–4 Myr | Natal cloud unknown; orbits mildly support formation in collisions between x1 and x2 bar orbits | 2302.04008, 2208.08508 (agent) |
| WR 25 (Carina) | 62 ± 13 + 31 (c) + a tertiary | 1–3 Myr [check] | Cloud–cloud collision proposed; no HFS | 2607.12836 |
| Cyg OB2 #12, Pismis 24-1, Danks 1 WNLh | ~100–110 (b), ≥100 "may" | 1–3 Myr | Gas dispersed or dispersing; Pismis 24 lies on the same 150 pc filament as the NGC 6334 hub network, but not in a hub | 1202.3991, astro-ph/0612012, 2604.15050, 1109.0314 (agent) |

## Dynamical-mass record for forming (proto)stars

| Object | Mass | Notes | arXiv |
|---|---|---|---|
| G10.6-0.4 | 120–200 Msun enclosed | A cluster: "a few massive stars with M = 32 to 60 Msun"; the region is HFS-like (pc-scale filaments converge on it, 1110.1318) | 2212.05633 |
| G28.20-0.05 | ~80 Msun (virial, includes ~30 Msun of gas) | SED gives m* ≈ 40; isolated | 2201.01411 |
| W51 North | >60 Msun (model fit) | Unconfirmed, not refuted: earlier 40 Msun (0711.4941); a NH3 study separates two sources (1411.1075, [check] the "binary" reading); ALMA at 20 mas sees no disk on ≳150 au scales, so it gives no dynamical mass either way (1805.05364); L > 1e5 Lsun (0904.0325) | 0904.0325 |
| G17.64+0.16 | 45 ± 10 Msun | The largest clean Keplerian mass; isolated | 1906.06548 |
| G11.92-0.61 MM1a | 40 ± 5 Msun enclosed | 2–6 Msun of it is disk | 1811.05267 |
| IRAS 16547-4247 | ~20–25 Msun | | 1901.04896 (agent) |
| IRAS 19520+2759 (Pandey, IAUS 412 talk 26) | 10–15 Msun | An HFS-fed "bloated" candidate | abstract booklet |

## What the theory says (agent report; IDs checked)

- **The gas supply limits m_max more than radiation pressure does.**
  - With inflow from >0.1 pc scales, a 95 Msun star grows from a ~240 Msun, 0.24 pc reservoir, and outflows "do not limit stellar mass growth at all" (Kuiper & Hosokawa 2018, 1804.10211).
  - STARFORGE caps stars at m_max ≈ 55 Msun for a full-feedback 2e4 Msun cloud (2201.00882), and finds an IMF truncation at ~28 Msun across 100 runs of 2000 Msun clouds (2307.00052).
  - No simulation found forms a star above 100 Msun from realistic cloud-scale initial conditions with full feedback.
- **The m_max–M_cluster relation is contested** between a deterministic relation (0909.1555, 2211.13244) and random sampling (1302.5006, 2307.00052). On a Kroupa IMF, one star above 100 Msun comes per ~3–6e3 Msun of stars; at 30% efficiency that means a reservoir ≳ 1e4 Msun [my calculation, check].
- **Feedback-triggered formation (collect and collapse) has been documented only up to ~15–30 Msun**: Sh2-212 at ~14 Msun (0803.4152), RCW 120 at 8–10 Msun plus a 27 Msun fragment (1005.1615, 1807.11860). No triggered case above 30 Msun turned up, but that is absence of evidence. This supports the talk's last point.
- **Galactic Center assembly.** The Arches and Quintuplet either formed in collisions where the bar inflow meets the CMZ (Sormani+ 2020, 2004.06731) or in the 100 pc stream (1412.0664). Their measured orbits are not shared, which mildly favors the bar-orbit-collision picture (Hosek+ 2022, 2208.08508).
- **Extragalactic assembly.** Every case is attributed to large-scale flows: tidal HI flows for R136, N159 and NGC 604; collisions between bar orbits for NGC 253; a galaxy merger for the Antennae, where 2602.01616 is the only explicit "hub-filament feeding a super star cluster" paper found. Most of the Magellanic Cloud, M33 and Antennae papers come from one group's cloud–cloud-collision framework [contested; critiques not searched].
- **Anisotropic escape.** Ionization fills pre-existing voids rather than eroding the filaments that host star formation (Dale & Bonnell 2011, 1103.1532). Kumar+ 2020 also has feedback escaping into the voids between filaments. Both support the talk's "release valve" point.

## How this maps onto the deck

- **Backup slide 20** (`20-where-massive-stars-form`): the "[Adam: your other hints]" slot could take the W49 case and the ~45 Msun dynamical record. The slide's notes call the Kumar+ 2020 title a "claim"; add that it is a luminosity threshold, untested beyond 5 kpc.
- **W51 North:** the published literature has no HFS identification for W51-IRS2. But slide 3 shows filamentary systems on the W51-IRS2 field, so the deck may be the first to show one [check the wording].
- **W49:** the deck currently has only the gallery's "w49res" frame. A W49 panel would be the strongest single answer to "where do stars above 100 Msun form in an HFS".

## IAUS 412 talks most relevant to the storyline (talk numbers from the abstract booklet)

- **Scale or mass of HFS:** Peretto (T1, review: every YSO above 1e5 Lsun at an HFS center); Dewangan (T35: 45 compact HFSs in W33, median ~2.4 pc); Rishi (T36: >140 HFSs in Cygnus X, radii 0.4–1.1 pc); Rawat (T37: G148, ~1e5 Msun cloud, modest cluster); Kauffmann (T32: LEGO, includes W49A).
- **Feedback outlets:** Böhm (T25, W33 Main: anisotropic champagne flow escaping through low-density channels while organized inflow continues); Abe (T9: radiation-MHD, dense gas flows into the hub while diffuse gas is expelled).
- **Feedback vs accretion:** Böhm (T25); Walch (T41: accretion is anisotropic, regulated rather than halted); Makarova (T28: ~40% of a future massive star's mass gained in ~10% of the time).
- **Reservoir destruction:** Arzoumanian (T33: flows from the low-density inter-filament gas, both onto filaments and directly onto the hub, i.e. the "lake"); Suin (T42: 1e4 Msun HFS with 20, 34 or 100 Msun ionizing stars; outcomes from flickering to disruptive); Kuhn (T55: super-virial young clusters).
- **What assembles HFS, i.e. views to contrast with:**
  - feedback or local formation: Li (T22, Cygnus X, bubble–filament paradigm); Chaudhary (T44, S104 collect and collapse); Nozaki and Inutsuka (T2, T5, shock–cloud); Kashiwagi (T4, filament collisions, with an upper limit on collision velocity);
  - galactic-scale formation: Gairola (T60, galactic potential, shear and spiral structure set the largest hierarchies).
