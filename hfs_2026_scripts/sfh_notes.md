# Star formation history of W51, Sgr B2 and W49A: accelerating, steady or burst?

Compiled 2026-11-29 from two literature searches (observations; models and tests). Every arXiv ID below was checked against its title. Quotes are from abstracts or texts the searches read. **[mine]** marks my own arithmetic or inference; **[check]** marks items not verified.

## 1. The central degeneracy

Counting objects in each evolutionary stage measures **SFR(t) × stage lifetime**:

- **The lifetimes are usually calibrated by assuming steady state** (Kristensen & Dunham 2018, 1807.11262), so lifetime-based "tests" of steadiness are circular.
- **Short massive-star formation.** W49A: hot-core phase ≈ 6e4 yr, massive-protostar phase ≈ 1.4e5 yr, both "under the hypothesis of constant star-formation" (Nony+ 2024, 2404.02250).
- **Long massive-star formation.** The inertial-inflow model has t95 = 0.67 Myr (M/Msun)^0.54, "mostly in the approximate range 1–6 Myr for stars above 10 Msun" (Padoan+ 2020, 1911.04465). Revisiting the HII-region luminosity function gives "about 4 Myr for a 60 Msun star", and "the lifetime problem turns into evidence for prolonged growth" (Padoan+ 2026, 2602.06196).
- **The consequence [mine].** Slide 2's counts (W51 ≈ 20 formed + ≳ 20 forming; Sgr B2 ≈ 20–55 formed + 30–40 forming) imply a current rate 1.3–35× (W51) and 0.9–60× (Sgr B2) the past average if the forming phase is 0.1–0.3 Myr. If it is Myr-long, the same counts are consistent with a steady rate. So whether these clouds are accelerating and whether massive stars form fast are one question, not two.

## 2. Lifetime-independent statements the data support

1. **Within-cloud contrasts, where the lifetimes cancel.**
   - **Sgr B2** core / HII-region counts (Ginsburg+ 2018, 1801.04941) are 17/47 in M (ratio 0.36), 11/3 in N (3.7), 5/1 in S, and 203/6 in the unassociated, mostly DS, population (~34). That ~100× spread far exceeds any lifetime uncertainty, so the subregions are at different phases. Meng+ 2022 (2208.07796) independently find cores in "SgrB2(N) are more evolved than in SgrB2(DS) but younger than in SgrB2(M)". Ginsburg+ 2018 cannot tell "M collapsed first" from "simultaneous start, faster collapse in M". JWST (Budaiev+ 2026, 2509.11771): "star formation has only just begun", with "no extended population of YSOs".
   - **W51.** The ALMA-IMF classes are W51-E "intermediate" and W51-IRS2 "evolved" (Motte+ 2022, 2112.08182), while the exposed W51 Main/IRS1 OB population supplies most of the luminosity (Ginsburg+ 2016, 1605.09402). "Evolved" W51-IRS2 still has the most high-mass prestellar core candidates of the 14 ALMA-IMF fields (10; Valeille-Manet+ 2025, 2502.09426).
   - **W49A, the contrast case.** Its sub-protoclusters have "a similar 'age'", and "star formation across the W49A cloud started simultaneously, possibly by cloud-cloud collision" (Nony+ 2024). Cluster 1 is "consistent with a 1.5 Myr isochrone" (Wu+ 2016, 1602.05190). That makes W49A a near-coeval burst, whereas Sgr B2 and W51 show internal sequences.
2. **Absolute spans.**
   - **W51:** OB stars "3 Myrs or less", sub-clusters forming "over a time span of at least 3-5 Myrs", "multi seeded", "more complex than a single burst", triggering excluded (Bik+ 2019, 1902.05460). "greater numbers of massive clusters are currently being formed" than more than 9 Myr ago (Clark+ 2009, 0909.3934). That is the only published long-baseline "rising" statement for W51.
   - **Okumura+ 2000's "17 of 22 O stars in the last 0.8 Myr"** is [check]: the paper is not on arXiv and was not read.
   - **Sgr B2:** ≲ 1 Myr. Sgr B1, next door, formed "several 1e5 Msun of young stars ... ∼10 Myr ago" (Nogueras-Lara+ 2022, 2207.02227).
   - **Burst models allow a span of ≲ 1–2 t_ff** (Grudić+ 2018, 1612.05635: T_SF ~ t_ff, never more than ~3 t_ff; Kim+ 2021, 2011.07772: 1.1–1.3 t_ff). For the W51 GMC (~6e5 Msun) t_ff ≈ 1–3 Myr, depending on whether 25 pc is the radius or the diameter [mine]. That makes 3–5 Myr about 1–5 t_ff, so this does not decide the question on its own.
3. **The ionizing population.** In both W51 and Sgr B2 there are already tens of HII regions, and the dense gas is still ≳ 1e5–1e6 Msun. So neither is post-burst.

**Defensible summary.**
- W51: star formation is extended and multi-seeded over several Myr, with the dense protoclusters the latest generation, not one burst.
- Sgr B2: a young (≲ 1 Myr) event with an internal sequence.
- W49A: nearly coeval.
- Whether the rate is rising depends on how long massive stars take to form, and that is contested.

## 3. Model predictions (and what each says about the claims in the talk)

| Model | SFR(t) | Ages in space | Termination | arXiv |
|---|---|---|---|---|
| Global hierarchical collapse (GHC) | "first increasing due to cloud contraction, then decreasing due to feedback, over timespan ∼10 Myr". ≲ 1e4 Msun regions "end their lives with a mini-burst". An HFS without feedback grows exponentially (τ_e ≈ 0.34 Myr) | Youngest in the hub; older stars formed in the filaments and fell in. Massive stars appear "late... only in the central massive clumps" | Feedback "first destroys the filamentary supply to star-forming hubs" | 1903.11247, 1611.00088, 2409.11588, 2003.12711 |
| Collapse power law | M* ∝ t² (SFR ∝ t; Murray & Chang 2015). ε_ff ∝ t², i.e. M* ∝ t³ (Lee+ 2016) | Younger stars concentrated toward the center (Caldwell & Chang 2018) | not modelled | 1407.6373, 1608.05415, 1711.07512 |
| Conveyor belt | Rises because the reservoir grows (best fit Ṁ_acc ∝ t³, constant ε_ff ≈ 0.01) | Extended: 30–50% of stars older than 3 t_ff | Supply stops | 1909.01565, 1812.01615, 1401.4175 |
| Turbulence-regulated | Constant SFR_ff after a transient | No age gradient predicted | External | astro-ph/0505177, 0907.0248, 1209.2856 |
| Inertial inflow | (no cloud SFR) | Massive stars take 1–6 Myr; t95 rises with mass | — | 1911.04465, 2602.06196 |
| STARFORGE | ε_ff "accelerating from 0 to ∼18% before dropping quickly to <1%", ~8 Myr in total | "massive stars finish forming later (∼1 Myr)" | Radiation and winds | 2201.00882, 2509.18322 |
| Feedback-terminated burst | One burst, T_SF ~ 1 t_ff | Spread ≲ 1–2 t_ff | Feedback | 1612.05635, 2011.07772 |
| HFS (Kumar+ 2020) | low-mass stars "form in the filaments slowly (10⁶ yr) and massive stars quickly (10⁵ yr) in the hub" | Filament stars older, hub stars younger | — | 2008.00295 |
| CMZ orbit model | Sgr B2 ~0.74 Myr after pericentre, an "absolute-time sequence". Pericentre raises the SFR by "at most a factor of 2.7"; the sequence is "not strictly monotonic"; Sgr B2 lies "close to apocentre"; "no single orbit is a perfect fit" | Downstream = older | — | 1412.0664, 1903.10617, 2203.11223, 2603.23327 |

**Tensions with the talk:**
- **"The most massive stars stop accreting while others continue" (point 4)** runs against STARFORGE ("massive stars finish forming later") and inertial inflow (formation time ∝ M^0.54). e2w/e2e is consistent with both if e2e ends up the more massive. Safer: "the first to ignite are done; their neighbours are not". e2w is still a direct test of Padoan+ 2026's growth during the ionizing phase. Ginsburg+ 2017 find HC HII sources "accreting substantially less" (one source, no quantitative limit).
- **Spatial order [check the geometry].** GHC, Kumar+ 2020 and Getman+ 2018 (1804.05077; cores younger than outskirts in 80% of 19 clusters) predict the youngest stars at the hub. On the 5–10 pc scale, W51's most evolved population (Main/IRS1) sits between the younger protoclusters. In Sgr B2 the most evolved, M, is central, with N and DS younger. If that holds, the age order is inside-out at cloud scale, the opposite of GHC, unless each protocluster is its own hub and the gradient applies within each. Sharma (IAUS 412 talk 39), NGC 2316: "star formation was initiated in the hub and subsequently progressed toward other filamentary nodes", the same inside-out sense.
- **Sgr B2's SFR values (0.035–0.11 Msun/yr) all assume the 0.74 Myr pericentre clock** (Ginsburg+ 2018; Budaiev+ 2024, 2309.14407). Treat absolute rates as clock-dependent.

## 4. The test to propose (multi-clock SFR ratio)

Compare SFRs from tracers with different windows, all extinction-free:

| Tracer | Window |
|---|---|
| ALMA dense / hot cores (counts × IMF) | ~0.1–0.5 Myr |
| HC/UC HII regions (counts, or free-free) | ~0.1–1 Myr, uncalibrated |
| Total ionizing photon rate + exposed OB census | ~3–5 Myr |

- **Reading the ratios:** rising toward short windows means accelerating; flat means steady; few cores among many HII regions means post-burst.
- **Template:** Barnes+ 2017 (1704.03572) did this for the CMZ, finding the rate "constant to within a factor of a few" over 0.1–5 Myr.
- **Pitfalls:**
  - lifetimes are uncertain at 2–3×, so only bigger ratios count;
  - UCHII regions flicker (Sgr B2: De Pree+ 2014, 1312.7768);
  - with exponential growth, time-averaged SFRs "can produce a serious underestimation of the actual, current SFR" (Zamora-Avilés+ 2024, 2409.11588).
- **The cleanest reading uses within-cloud contrasts:** same lifetimes, different phases. Comparing against synthetic stage counts from simulations, rather than steady-state lifetimes, is the other way out of the degeneracy.

## 5. Suggested slide (one, after "later: the filaments vanish", or before "what assembles these regions")

**"When did these clouds form their stars?"**

| | Oldest population | Span | Within-cloud order | Reading |
|---|---|---|---|---|
| W51 | exposed OB stars ≲ 3 Myr | ≥ 3–5 Myr, multi-seeded | IRS1 exposed → IRS2 evolved → E intermediate | extended; protoclusters are the latest generation |
| Sgr B2 | no extended YSO population | ≲ 1 Myr | M (cores/HII 0.36) → N (3.7) → DS (~34) | young event, sequential inside |
| W49A | Cluster 1, ~1.5 Myr | short | subclusters similar in "age" | near-coeval |

Bottom line for the slide: "Rising or steady? That depends on how long a massive star takes to form: 0.1 Myr (Nony+ 2024) means rising; Myr (Padoan+ 2026) means steady. e2w is a test."

**Link to point 6:** star formation sustained over several Myr and several t_ff in W51 needs a sustained supply from large scales (the conveyor belt), not one collapse. Sgr B2's ≲ 1 Myr event next to a ~10 Myr-old Sgr B1 fits an externally clocked supply, but the pericentre trigger itself is weakly supported.

## IAUS 412 talks on this

- **Rising rates and episodic growth:** Makarova (T28: episodic growth, 40% of mass in 10% of the time); Khullar (T14: time-dependent SFR model).
- **Where star formation starts:** Sharma (T39: hub first, then the filaments); Bhadra (T13: younger vs evolved HFS); Arzoumanian (T33: from weak to strong feedback stages).
- **Clusters and clocks:** Kuhn (T55: no subcluster coalescence, so massive clusters come from one clump); Karam (T38: stellar clumps merge over ~2 Myr); Rawat (T37: primordial mass segregation); Kauffmann (T32: an astrochemical clock).
- **Time-dependent IMF/CMF:** Motte (T19: time-dependent IMF framework; the W43-MM2&MM3 "quiescent to burst to post-burst" CMF evolution of Pouteau+ 2023, 2212.09307).
