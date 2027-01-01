Arav_2023_levodopa <- function() {
  description <- paste(
    "Physiologically based oral-absorption model (QSP-style mechanistic) of",
    "controlled-release levodopa in healthy adults and Parkinson's disease",
    "patients (Arav 2023, final 'model B': uptake along the whole small",
    "intestine). A single-unit controlled-release tablet erodes first-order",
    "into a well-mixed stomach (gastric emptying first-order with a transient",
    "emptying stop) and, after its gastric residence time, moves at the",
    "intestinal transit velocity along a convection-dispersion small",
    "intestine (here 24 finite-volume segments) whose saturable LNAA",
    "transporter uptake scales with fold, villus and microvillus surface",
    "amplification; absorbed levodopa enters a one-compartment body with",
    "first-order elimination. Deterministic: no between-subject or residual",
    "variability was reported.",
    sep = " "
  )
  reference <- paste(
    "Arav Y, Zohar A.",
    "Model-based optimization of controlled release formulation of levodopa",
    "for Parkinson's disease.",
    "Sci Rep. 2023;13:15869.",
    "doi:10.1038/s41598-023-42878-5"
  )
  vignette <- "Arav_2023_levodopa"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("tablet", "stomach")

  # Arav 2023 writes the small intestine (SI) as a partial differential
  # equation (Eq. 4, convection-dispersion-uptake in the distance x from the
  # pylorus) and solved it with the finite volume method in OpenFOAM
  # (deposited solver: github.com/yehudarav/levodopaAbsorption,
  # LevodopaIntestine.C). It is written here by the same finite-volume method
  # of lines: si1..si24 are the levodopa amounts in 24 equal segments of the
  # SI, with central differences for convection and dispersion. With 24
  # segments, a segment boundary falls exactly at L/3 (the 'absorption
  # window' edge of the paper's rejected model A); the blood profile is
  # unchanged to < 0.1% between 12, 24, 47 and 94 segments for model B.
  #
  # The stomach is carried as an amount, so the stomach volume Vst
  # (Table 1, 200 cm^3) cancels: Eq. 2 times Vst gives
  # d(Ast)/dt = -beta * Ast + Release, and Eq. 7 feeds beta * Ast to the
  # first SI segment.
  #
  # Dosing (Methods 'Release from CRF', Eqs. 13-16; Table 1 'Formulation'):
  #   * Sinemet CR, dose D: the burst B = 60 mg dissolves in the stomach at
  #     ingestion (Eq. 15, C_st(0) = B / Vst) and D - B is the tablet
  #     (Eq. 14, A_CRF(0) = D - B). Give two records at the same time:
  #     amt = 60 into `stomach` and amt = D - 60 into `tablet`.
  #     FORM_LEVODOPA_ENTERIC_CR = 0.
  #   * Enteric-coated CR (ECCR, Flashner patent), dose D: no burst
  #     (Table 1, B = 0 mg); amt = D into `tablet` with
  #     FORM_LEVODOPA_ENTERIC_CR = 1, which delays the start of release to
  #     2 h after ingestion (Eq. 16).
  # B = 60 mg was fitted by the authors to the 30-min concentration of
  # Sinemet CR 100/25 in healthy subjects (Methods 'Model parameters') and
  # is used for both the 100 mg and the 200 mg Sinemet CR tablets (Table 1).
  #
  # All gastrointestinal clocks (emptying stop, gastric residence, tablet
  # position, SI emptying) run on time after the most recent dose, tad(),
  # because the paper times them from ingestion. One tablet is in transit at
  # a time: before a repeat dose, reset the previous tablet's unreleased
  # remainder with an evid = 5 (replace) record of amt = 0 on `tablet`.

  paper_specific_parameters <- c(
    "dens_villi",
    "dispersion_small_intestine",
    "dur_ge_lag",
    "fold_max",
    "hvilli_dist",
    "hvilli_prox",
    "duodenum_length",
    "jejunum_length",
    "length_small_intestine",
    "radius_small_intestine",
    "rvilli",
    "tcecum_hv",
    "tcecum_patient",
    "trel_eccr",
    "tres_stomach_hv",
    "tres_stomach_patient",
    "velocity_small_intestine"
  )

  compartmentData <- list(
    tablet = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "undissolved drug in the controlled-release tablet (A_CRF, Eq. 1)",
      verified = TRUE
    ),
    stomach = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "dissolved drug in the stomach (Vst * C_st, Eq. 2)",
      verified = TRUE
    ),
    si1 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 1 of 24 (0.00-11.75 cm from the pylorus)",
      verified = TRUE
    ),
    si2 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 2 of 24 (11.75-23.50 cm from the pylorus)",
      verified = TRUE
    ),
    si3 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 3 of 24 (23.50-35.25 cm from the pylorus)",
      verified = TRUE
    ),
    si4 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 4 of 24 (35.25-47.00 cm from the pylorus)",
      verified = TRUE
    ),
    si5 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 5 of 24 (47.00-58.75 cm from the pylorus)",
      verified = TRUE
    ),
    si6 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 6 of 24 (58.75-70.50 cm from the pylorus)",
      verified = TRUE
    ),
    si7 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 7 of 24 (70.50-82.25 cm from the pylorus)",
      verified = TRUE
    ),
    si8 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 8 of 24 (82.25-94.00 cm from the pylorus)",
      verified = TRUE
    ),
    si9 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 9 of 24 (94.00-105.75 cm from the pylorus)",
      verified = TRUE
    ),
    si10 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 10 of 24 (105.75-117.50 cm from the pylorus)",
      verified = TRUE
    ),
    si11 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 11 of 24 (117.50-129.25 cm from the pylorus)",
      verified = TRUE
    ),
    si12 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 12 of 24 (129.25-141.00 cm from the pylorus)",
      verified = TRUE
    ),
    si13 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 13 of 24 (141.00-152.75 cm from the pylorus)",
      verified = TRUE
    ),
    si14 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 14 of 24 (152.75-164.50 cm from the pylorus)",
      verified = TRUE
    ),
    si15 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 15 of 24 (164.50-176.25 cm from the pylorus)",
      verified = TRUE
    ),
    si16 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 16 of 24 (176.25-188.00 cm from the pylorus)",
      verified = TRUE
    ),
    si17 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 17 of 24 (188.00-199.75 cm from the pylorus)",
      verified = TRUE
    ),
    si18 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 18 of 24 (199.75-211.50 cm from the pylorus)",
      verified = TRUE
    ),
    si19 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 19 of 24 (211.50-223.25 cm from the pylorus)",
      verified = TRUE
    ),
    si20 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 20 of 24 (223.25-235.00 cm from the pylorus)",
      verified = TRUE
    ),
    si21 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 21 of 24 (235.00-246.75 cm from the pylorus)",
      verified = TRUE
    ),
    si22 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 22 of 24 (246.75-258.50 cm from the pylorus)",
      verified = TRUE
    ),
    si23 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 23 of 24 (258.50-270.25 cm from the pylorus)",
      verified = TRUE
    ),
    si24 = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "administration site",
      notes = "small-intestinal lumen, segment 24 of 24 (270.25-282.00 cm from the pylorus)",
      verified = TRUE
    ),
    central = list(
      analyte = "levodopa",
      units = "mg",
      specimen = "whole blood",
      notes = "Vd * C_b, Eq. 12; the paper reports blood concentrations",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator: 1 = healthy adult, 0 = patient with Parkinson's disease",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Parkinson's disease patient)",
      notes = "Selects the gastric and intestinal motility parameters of Table 1: gastric emptying rate constant 8.31 vs 1.38 /h, start of the gastric emptying stop 0.5 vs 1 h, tablet gastric residence 1 vs 1.5 h and SI emptying time 5.5 vs 6 h (healthy vs Parkinson's disease). All other parameters are shared (Methods 'Model parameters': the remaining rate constants are similar in healthy and parkinsonian subjects).",
      source_name = "(population: healthy volunteers vs Parkinsonian patients)"
    ),
    FORM_LEVODOPA_ENTERIC_CR = list(
      description = "Levodopa enteric-coated controlled-release tablet indicator: 1 = the enteric-coated controlled-release (ECCR) tablet of Flashner et al., 0 = Sinemet CR",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Sinemet CR)",
      notes = "Delays the start of tablet release to trel_eccr = 2 h after ingestion (Eq. 16; Table 1 'Release commence 2 h, 1 h after stomach emptying'). Both tablets release first-order at krel = 0.23 /h. The ECCR has no burst (Table 1, B = 0 mg), so dose it wholly into `tablet`; Sinemet CR puts B = 60 mg into `stomach`.",
      source_name = "(formulation: Sinemet CR vs ECCR)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 3L,
    age_range = "18-55 years (healthy Sinemet CR subjects); not reported for the other cohorts",
    sex_female_pct = NA_real_,
    disease_state = "Healthy fasting adults (Sinemet CR 100/25 and 200/50 mg; enteric-coated CR 200 mg) and fasting patients with Parkinson's disease (Sinemet CR 100/25 and 200/50 mg)",
    dose_range = "Single oral dose: Sinemet CR 100 mg or 200 mg levodopa (with carbidopa 25 or 50 mg); enteric-coated controlled-release levodopa 200 mg",
    regions = "Israel (Arav 2008 thesis data); not reported for the published comparator data sets",
    notes = "Not a population fit: parameters were compiled from the physiological and formulation literature (Table 1), with the burst size and the Parkinson's-disease gastric parameters adjusted by the authors to mean concentration-time data. Model checked against mean profiles from 7 + 8 healthy subjects (Sinemet CR 200 and 100 mg; Arav 2008 thesis, supplementary Figs. S1-S2; non-smoking healthy men aged 18-55 fasted 10 h), 12 healthy subjects (ECCR 200 mg; Flashner patent, Fig. S3) and 9 + 9 Parkinson's disease patients (Sinemet CR 200 and 100 mg; Hammerstad 1994). Figure 3 caption gives the cohort sizes."
  )

  ini({
    # Gastric emptying and the tablet's gastric residence (Table 1 'Stomach').
    # The healthy values come from the literature; the Parkinson's disease
    # values were adjusted by the authors to the Sinemet CR 100/25 data
    # (Methods 'Model parameters'; Table 1 comment 'See text'), so they are
    # not wrapped in fixed().
    lkst_hv <- fixed(log(8.31)); label("Gastric emptying rate constant of dissolved levodopa, healthy (1/h)") # Table 1 'Stomach emptying (beta) 8.31 h-1', healthy, t1/2 5 min (Oberle ref 28)
    lkst_patient <- log(1.38); label("Gastric emptying rate constant of dissolved levodopa, Parkinson's disease (1/h)") # Table 1 'Stomach emptying (beta) 1.38 h-1', Parkinsonian, 'See text'
    tlag_ge_hv <- fixed(0.5); label("Start of the gastric emptying stop after ingestion, healthy (h)") # Table 1 'Lag start 0.5 h', healthy (ref 31)
    tlag_ge_patient <- 1; label("Start of the gastric emptying stop after ingestion, Parkinson's disease (h)") # Table 1 'Lag start 1 h', Parkinsonian, 'See text'
    dur_ge_lag <- fixed(0.5); label("Duration of the gastric emptying stop (h)") # Table 1 'Lag duration 0.5 h' (ref 31), both populations
    tres_stomach_hv <- fixed(1); label("Gastric residence time of the controlled-release tablet, healthy (h)") # Table 1 'Stomach residence time 1 h', healthy (refs 25, 52)
    tres_stomach_patient <- 1.5; label("Gastric residence time of the controlled-release tablet, Parkinson's disease (h)") # Table 1 'Stomach residence time 1.5 h', Parkinsonian, 'See text'

    # Small intestine (Table 1 'Small intestine (SI)').
    length_small_intestine <- fixed(282); label("Small-intestine length (cm)") # Table 1 'Length (L_SI) 282 cm' (ref 38)
    radius_small_intestine <- fixed(2.5); label("Small-intestine radius (cm)") # Table 1 'Radius (R_SI) 2.5 cm' (refs 16, 38)
    velocity_small_intestine <- fixed(94); label("Mean intestinal transit (convection) velocity (cm/h)") # Table 1 'Transit velocity (u) 94 cm h-1', transit time 3 h (ref 53)
    dispersion_small_intestine <- fixed(1800); label("Effective longitudinal dispersion (spread) coefficient (cm^2/h)") # Table 1 'Spread coefficient (SP_si) 1800 cm2 h-1' (ref 53)
    tcecum_hv <- fixed(5.5); label("Time after ingestion at which the terminal SI empties into the colon, healthy (h)") # Table 1 'SI emptying time 5.5 h', healthy, terminal residence 1.5 h (ref 29)
    tcecum_patient <- fixed(6); label("Time after ingestion at which the terminal SI empties into the colon, Parkinson's disease (h)") # Table 1 'SI emptying time 6 h', Parkinsonian, terminal residence 1.5 h (ref 29)
    vmax_lnaa <- fixed(5.868); label("Maximal LNAA transporter flux per unit amplified mucosal area (mg/h/cm^2)") # Table 1 'LNAA transport rate (phi_max) 5.868 mg h-1 cm-2' (ref 54)
    km_lnaa <- fixed(1.47); label("LNAA transporter Michaelis constant for levodopa (mg/cm^3)") # Table 1 'LNAA Km 1.47 mg cm-3', 7.5 mM (ref 26)

    # Surface amplification SA_SI(x) (Table 1 cites ref 16; supplementary
    # section 'Surface area of the SI'; the piecewise fold profile is the one
    # coded in the deposited LevodopaIntestine.C).
    duodenum_length <- fixed(20); label("Duodenum length; folds start at its midpoint (cm)") # Methods 'The Small Intestine': Duodenum 20 cm long; LevodopaIntestine.C SI_DuodenumLength
    jejunum_length <- fixed(104); label("Jejunum length; the fold factor starts to decline at half this distance from the pylorus (cm)") # Methods 'The Small Intestine': Jejunum 104 cm long; LevodopaIntestine.C SI_JejunumLength
    fold_max <- fixed(3); label("Surface amplification by the large folds where they are fully developed (unitless)") # Supplement 'Surface area of the SI': fold factor 3 decreasing to 1 at the distal ileum
    rvilli <- fixed(0.005); label("Villus radius (cm)") # Supplement: villus radius approximately 50 um
    hvilli_prox <- fixed(0.08); label("Villus height at the pylorus (cm)") # Supplement: villus height decreases linearly from 800 um (proximal)
    hvilli_dist <- fixed(0.05); label("Villus height at the ileocecal end (cm)") # Supplement: ... to 500 um (distal)
    dens_villi <- fixed(2500); label("Villus density (1/cm^2)") # Supplement: villus density around 25 mm-2
    amp_microvilli <- fixed(25); label("Surface amplification by the microvilli (unitless)") # Supplement: microvilli amplification mean 25 (range 15-40)

    # Body (Table 1 'Body').
    lkel <- fixed(log(0.4608)); label("Elimination rate constant of levodopa (1/h)") # Table 1 'Elimination rate constant (k) 0.4608 h-1', t1/2 1.5 h (ref 27)
    lvc <- fixed(log(63)); label("Volume of distribution of levodopa (L)") # Table 1 'Volume of distribution (Vd) 63,000 cm3', 0.9 L/kg (ref 49)

    # Controlled-release formulations (Table 1 'Formulation').
    krel <- fixed(0.23); label("First-order release (erosion) rate constant of the controlled-release tablet (1/h)") # Table 1 'First order release (alpha_Sinemet) 0.23 h-1' (ref 33) and 'First order release (alpha_ECCR) 0.23 h-1' (ref 32), t1/2 3 h
    trel_eccr <- fixed(2); label("Delay from ingestion to the start of release of the enteric-coated CR tablet (h)") # Table 1 'Release commence (tau_ECCR-delay) 2 h', 1 h after stomach emptying (ref 32)
  })

  model({
    # Population-specific gastrointestinal motility (Table 1)
    kst <- exp(lkst_patient)
    tlag_ge <- tlag_ge_patient
    tres_stomach <- tres_stomach_patient
    tcecum <- tcecum_patient
    if (DIS_HEALTHY == 1) {
      kst <- exp(lkst_hv)
      tlag_ge <- tlag_ge_hv
      tres_stomach <- tres_stomach_hv
      tcecum <- tcecum_hv
    }
    kel <- exp(lkel)
    vc <- exp(lvc)
    trel <- trel_eccr * FORM_LEVODOPA_ENTERIC_CR

    # SI geometry: segment length, lumen cross-section and segment volume
    dx <- length_small_intestine / 24
    xsec <- pi * radius_small_intestine^2
    vseg <- xsec * dx
    fold_on <- duodenum_length / 2
    fold_off <- jejunum_length / 2

    # Tablet release, Eqs. 13 and 16. Release stops when the tablet leaves
    # the SI at the SI emptying time.
    tt <- tad()
    rel <- 0
    if (tt >= trel & tt < tcecum) rel <- krel * tablet

    # Gastric emptying with a transient stop, Eq. 3
    ge <- kst * stomach
    if (tt > tlag_ge & tt <= tlag_ge + dur_ge_lag) ge <- 0

    # The tablet releases into the stomach until its gastric residence time,
    # then into the SI segment that holds it (Eqs. 2, 4 and 5)
    rel_st <- 0
    if (tt < tres_stomach) rel_st <- rel
    rel_si <- rel - rel_st
    xtab <- velocity_small_intestine * (tt - tres_stomach)
    itab <- floor(xtab / dx) + 1
    if (itab > 24) itab <- 24

    # The ileocecal outflow (Eq. 8) is closed until the SI emptying time
    uout <- 0
    if (tt >= tcecum) uout <- velocity_small_intestine

    # Surface amplification at each segment centre: fold factor (1 before
    # the mid-duodenum, fold_max to lje/2, then linear to 1 at the ileocecal
    # end) times villus area per unit mucosa (hemispherical tip plus
    # cylindrical body, height linear from hvilli_prox to hvilli_dist) times
    # the microvillus factor
    x1 <- 0.5 * dx
    fold1 <- 1
    if (x1 >= fold_on & x1 < fold_off) fold1 <- fold_max
    if (x1 >= fold_off) fold1 <- fold_max - (fold_max - 1) * (x1 - fold_off) / (length_small_intestine - fold_off)
    sa1 <- fold1 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x1 / length_small_intestine) * amp_microvilli
    x2 <- 1.5 * dx
    fold2 <- 1
    if (x2 >= fold_on & x2 < fold_off) fold2 <- fold_max
    if (x2 >= fold_off) fold2 <- fold_max - (fold_max - 1) * (x2 - fold_off) / (length_small_intestine - fold_off)
    sa2 <- fold2 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x2 / length_small_intestine) * amp_microvilli
    x3 <- 2.5 * dx
    fold3 <- 1
    if (x3 >= fold_on & x3 < fold_off) fold3 <- fold_max
    if (x3 >= fold_off) fold3 <- fold_max - (fold_max - 1) * (x3 - fold_off) / (length_small_intestine - fold_off)
    sa3 <- fold3 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x3 / length_small_intestine) * amp_microvilli
    x4 <- 3.5 * dx
    fold4 <- 1
    if (x4 >= fold_on & x4 < fold_off) fold4 <- fold_max
    if (x4 >= fold_off) fold4 <- fold_max - (fold_max - 1) * (x4 - fold_off) / (length_small_intestine - fold_off)
    sa4 <- fold4 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x4 / length_small_intestine) * amp_microvilli
    x5 <- 4.5 * dx
    fold5 <- 1
    if (x5 >= fold_on & x5 < fold_off) fold5 <- fold_max
    if (x5 >= fold_off) fold5 <- fold_max - (fold_max - 1) * (x5 - fold_off) / (length_small_intestine - fold_off)
    sa5 <- fold5 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x5 / length_small_intestine) * amp_microvilli
    x6 <- 5.5 * dx
    fold6 <- 1
    if (x6 >= fold_on & x6 < fold_off) fold6 <- fold_max
    if (x6 >= fold_off) fold6 <- fold_max - (fold_max - 1) * (x6 - fold_off) / (length_small_intestine - fold_off)
    sa6 <- fold6 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x6 / length_small_intestine) * amp_microvilli
    x7 <- 6.5 * dx
    fold7 <- 1
    if (x7 >= fold_on & x7 < fold_off) fold7 <- fold_max
    if (x7 >= fold_off) fold7 <- fold_max - (fold_max - 1) * (x7 - fold_off) / (length_small_intestine - fold_off)
    sa7 <- fold7 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x7 / length_small_intestine) * amp_microvilli
    x8 <- 7.5 * dx
    fold8 <- 1
    if (x8 >= fold_on & x8 < fold_off) fold8 <- fold_max
    if (x8 >= fold_off) fold8 <- fold_max - (fold_max - 1) * (x8 - fold_off) / (length_small_intestine - fold_off)
    sa8 <- fold8 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x8 / length_small_intestine) * amp_microvilli
    x9 <- 8.5 * dx
    fold9 <- 1
    if (x9 >= fold_on & x9 < fold_off) fold9 <- fold_max
    if (x9 >= fold_off) fold9 <- fold_max - (fold_max - 1) * (x9 - fold_off) / (length_small_intestine - fold_off)
    sa9 <- fold9 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x9 / length_small_intestine) * amp_microvilli
    x10 <- 9.5 * dx
    fold10 <- 1
    if (x10 >= fold_on & x10 < fold_off) fold10 <- fold_max
    if (x10 >= fold_off) fold10 <- fold_max - (fold_max - 1) * (x10 - fold_off) / (length_small_intestine - fold_off)
    sa10 <- fold10 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x10 / length_small_intestine) * amp_microvilli
    x11 <- 10.5 * dx
    fold11 <- 1
    if (x11 >= fold_on & x11 < fold_off) fold11 <- fold_max
    if (x11 >= fold_off) fold11 <- fold_max - (fold_max - 1) * (x11 - fold_off) / (length_small_intestine - fold_off)
    sa11 <- fold11 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x11 / length_small_intestine) * amp_microvilli
    x12 <- 11.5 * dx
    fold12 <- 1
    if (x12 >= fold_on & x12 < fold_off) fold12 <- fold_max
    if (x12 >= fold_off) fold12 <- fold_max - (fold_max - 1) * (x12 - fold_off) / (length_small_intestine - fold_off)
    sa12 <- fold12 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x12 / length_small_intestine) * amp_microvilli
    x13 <- 12.5 * dx
    fold13 <- 1
    if (x13 >= fold_on & x13 < fold_off) fold13 <- fold_max
    if (x13 >= fold_off) fold13 <- fold_max - (fold_max - 1) * (x13 - fold_off) / (length_small_intestine - fold_off)
    sa13 <- fold13 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x13 / length_small_intestine) * amp_microvilli
    x14 <- 13.5 * dx
    fold14 <- 1
    if (x14 >= fold_on & x14 < fold_off) fold14 <- fold_max
    if (x14 >= fold_off) fold14 <- fold_max - (fold_max - 1) * (x14 - fold_off) / (length_small_intestine - fold_off)
    sa14 <- fold14 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x14 / length_small_intestine) * amp_microvilli
    x15 <- 14.5 * dx
    fold15 <- 1
    if (x15 >= fold_on & x15 < fold_off) fold15 <- fold_max
    if (x15 >= fold_off) fold15 <- fold_max - (fold_max - 1) * (x15 - fold_off) / (length_small_intestine - fold_off)
    sa15 <- fold15 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x15 / length_small_intestine) * amp_microvilli
    x16 <- 15.5 * dx
    fold16 <- 1
    if (x16 >= fold_on & x16 < fold_off) fold16 <- fold_max
    if (x16 >= fold_off) fold16 <- fold_max - (fold_max - 1) * (x16 - fold_off) / (length_small_intestine - fold_off)
    sa16 <- fold16 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x16 / length_small_intestine) * amp_microvilli
    x17 <- 16.5 * dx
    fold17 <- 1
    if (x17 >= fold_on & x17 < fold_off) fold17 <- fold_max
    if (x17 >= fold_off) fold17 <- fold_max - (fold_max - 1) * (x17 - fold_off) / (length_small_intestine - fold_off)
    sa17 <- fold17 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x17 / length_small_intestine) * amp_microvilli
    x18 <- 17.5 * dx
    fold18 <- 1
    if (x18 >= fold_on & x18 < fold_off) fold18 <- fold_max
    if (x18 >= fold_off) fold18 <- fold_max - (fold_max - 1) * (x18 - fold_off) / (length_small_intestine - fold_off)
    sa18 <- fold18 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x18 / length_small_intestine) * amp_microvilli
    x19 <- 18.5 * dx
    fold19 <- 1
    if (x19 >= fold_on & x19 < fold_off) fold19 <- fold_max
    if (x19 >= fold_off) fold19 <- fold_max - (fold_max - 1) * (x19 - fold_off) / (length_small_intestine - fold_off)
    sa19 <- fold19 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x19 / length_small_intestine) * amp_microvilli
    x20 <- 19.5 * dx
    fold20 <- 1
    if (x20 >= fold_on & x20 < fold_off) fold20 <- fold_max
    if (x20 >= fold_off) fold20 <- fold_max - (fold_max - 1) * (x20 - fold_off) / (length_small_intestine - fold_off)
    sa20 <- fold20 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x20 / length_small_intestine) * amp_microvilli
    x21 <- 20.5 * dx
    fold21 <- 1
    if (x21 >= fold_on & x21 < fold_off) fold21 <- fold_max
    if (x21 >= fold_off) fold21 <- fold_max - (fold_max - 1) * (x21 - fold_off) / (length_small_intestine - fold_off)
    sa21 <- fold21 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x21 / length_small_intestine) * amp_microvilli
    x22 <- 21.5 * dx
    fold22 <- 1
    if (x22 >= fold_on & x22 < fold_off) fold22 <- fold_max
    if (x22 >= fold_off) fold22 <- fold_max - (fold_max - 1) * (x22 - fold_off) / (length_small_intestine - fold_off)
    sa22 <- fold22 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x22 / length_small_intestine) * amp_microvilli
    x23 <- 22.5 * dx
    fold23 <- 1
    if (x23 >= fold_on & x23 < fold_off) fold23 <- fold_max
    if (x23 >= fold_off) fold23 <- fold_max - (fold_max - 1) * (x23 - fold_off) / (length_small_intestine - fold_off)
    sa23 <- fold23 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x23 / length_small_intestine) * amp_microvilli
    x24 <- 23.5 * dx
    fold24 <- 1
    if (x24 >= fold_on & x24 < fold_off) fold24 <- fold_max
    if (x24 >= fold_off) fold24 <- fold_max - (fold_max - 1) * (x24 - fold_off) / (length_small_intestine - fold_off)
    sa24 <- fold24 * dens_villi * 2 * pi * rvilli * (rvilli + hvilli_prox - (hvilli_prox - hvilli_dist) * x24 / length_small_intestine) * amp_microvilli

    # Segment concentrations (mg/cm^3)
    c1 <- si1 / vseg
    c2 <- si2 / vseg
    c3 <- si3 / vseg
    c4 <- si4 / vseg
    c5 <- si5 / vseg
    c6 <- si6 / vseg
    c7 <- si7 / vseg
    c8 <- si8 / vseg
    c9 <- si9 / vseg
    c10 <- si10 / vseg
    c11 <- si11 / vseg
    c12 <- si12 / vseg
    c13 <- si13 / vseg
    c14 <- si14 / vseg
    c15 <- si15 / vseg
    c16 <- si16 / vseg
    c17 <- si17 / vseg
    c18 <- si18 / vseg
    c19 <- si19 / vseg
    c20 <- si20 / vseg
    c21 <- si21 / vseg
    c22 <- si22 / vseg
    c23 <- si23 / vseg
    c24 <- si24 / vseg

    # Saturable LNAA uptake per segment, Eqs. 10-11 integrated over the
    # segment: (2 * SA / R) * phimax * C / (Km + C) * (pi * R^2 * dx)
    upt1 <- 2 * pi * radius_small_intestine * dx * sa1 * vmax_lnaa * c1 / (km_lnaa + c1)
    upt2 <- 2 * pi * radius_small_intestine * dx * sa2 * vmax_lnaa * c2 / (km_lnaa + c2)
    upt3 <- 2 * pi * radius_small_intestine * dx * sa3 * vmax_lnaa * c3 / (km_lnaa + c3)
    upt4 <- 2 * pi * radius_small_intestine * dx * sa4 * vmax_lnaa * c4 / (km_lnaa + c4)
    upt5 <- 2 * pi * radius_small_intestine * dx * sa5 * vmax_lnaa * c5 / (km_lnaa + c5)
    upt6 <- 2 * pi * radius_small_intestine * dx * sa6 * vmax_lnaa * c6 / (km_lnaa + c6)
    upt7 <- 2 * pi * radius_small_intestine * dx * sa7 * vmax_lnaa * c7 / (km_lnaa + c7)
    upt8 <- 2 * pi * radius_small_intestine * dx * sa8 * vmax_lnaa * c8 / (km_lnaa + c8)
    upt9 <- 2 * pi * radius_small_intestine * dx * sa9 * vmax_lnaa * c9 / (km_lnaa + c9)
    upt10 <- 2 * pi * radius_small_intestine * dx * sa10 * vmax_lnaa * c10 / (km_lnaa + c10)
    upt11 <- 2 * pi * radius_small_intestine * dx * sa11 * vmax_lnaa * c11 / (km_lnaa + c11)
    upt12 <- 2 * pi * radius_small_intestine * dx * sa12 * vmax_lnaa * c12 / (km_lnaa + c12)
    upt13 <- 2 * pi * radius_small_intestine * dx * sa13 * vmax_lnaa * c13 / (km_lnaa + c13)
    upt14 <- 2 * pi * radius_small_intestine * dx * sa14 * vmax_lnaa * c14 / (km_lnaa + c14)
    upt15 <- 2 * pi * radius_small_intestine * dx * sa15 * vmax_lnaa * c15 / (km_lnaa + c15)
    upt16 <- 2 * pi * radius_small_intestine * dx * sa16 * vmax_lnaa * c16 / (km_lnaa + c16)
    upt17 <- 2 * pi * radius_small_intestine * dx * sa17 * vmax_lnaa * c17 / (km_lnaa + c17)
    upt18 <- 2 * pi * radius_small_intestine * dx * sa18 * vmax_lnaa * c18 / (km_lnaa + c18)
    upt19 <- 2 * pi * radius_small_intestine * dx * sa19 * vmax_lnaa * c19 / (km_lnaa + c19)
    upt20 <- 2 * pi * radius_small_intestine * dx * sa20 * vmax_lnaa * c20 / (km_lnaa + c20)
    upt21 <- 2 * pi * radius_small_intestine * dx * sa21 * vmax_lnaa * c21 / (km_lnaa + c21)
    upt22 <- 2 * pi * radius_small_intestine * dx * sa22 * vmax_lnaa * c22 / (km_lnaa + c22)
    upt23 <- 2 * pi * radius_small_intestine * dx * sa23 * vmax_lnaa * c23 / (km_lnaa + c23)
    upt24 <- 2 * pi * radius_small_intestine * dx * sa24 * vmax_lnaa * c24 / (km_lnaa + c24)

    # Convective plus dispersive mass flux across each interior face, Eq. 6
    fx1 <- xsec * (velocity_small_intestine * (c1 + c2) / 2 - dispersion_small_intestine * (c2 - c1) / dx)
    fx2 <- xsec * (velocity_small_intestine * (c2 + c3) / 2 - dispersion_small_intestine * (c3 - c2) / dx)
    fx3 <- xsec * (velocity_small_intestine * (c3 + c4) / 2 - dispersion_small_intestine * (c4 - c3) / dx)
    fx4 <- xsec * (velocity_small_intestine * (c4 + c5) / 2 - dispersion_small_intestine * (c5 - c4) / dx)
    fx5 <- xsec * (velocity_small_intestine * (c5 + c6) / 2 - dispersion_small_intestine * (c6 - c5) / dx)
    fx6 <- xsec * (velocity_small_intestine * (c6 + c7) / 2 - dispersion_small_intestine * (c7 - c6) / dx)
    fx7 <- xsec * (velocity_small_intestine * (c7 + c8) / 2 - dispersion_small_intestine * (c8 - c7) / dx)
    fx8 <- xsec * (velocity_small_intestine * (c8 + c9) / 2 - dispersion_small_intestine * (c9 - c8) / dx)
    fx9 <- xsec * (velocity_small_intestine * (c9 + c10) / 2 - dispersion_small_intestine * (c10 - c9) / dx)
    fx10 <- xsec * (velocity_small_intestine * (c10 + c11) / 2 - dispersion_small_intestine * (c11 - c10) / dx)
    fx11 <- xsec * (velocity_small_intestine * (c11 + c12) / 2 - dispersion_small_intestine * (c12 - c11) / dx)
    fx12 <- xsec * (velocity_small_intestine * (c12 + c13) / 2 - dispersion_small_intestine * (c13 - c12) / dx)
    fx13 <- xsec * (velocity_small_intestine * (c13 + c14) / 2 - dispersion_small_intestine * (c14 - c13) / dx)
    fx14 <- xsec * (velocity_small_intestine * (c14 + c15) / 2 - dispersion_small_intestine * (c15 - c14) / dx)
    fx15 <- xsec * (velocity_small_intestine * (c15 + c16) / 2 - dispersion_small_intestine * (c16 - c15) / dx)
    fx16 <- xsec * (velocity_small_intestine * (c16 + c17) / 2 - dispersion_small_intestine * (c17 - c16) / dx)
    fx17 <- xsec * (velocity_small_intestine * (c17 + c18) / 2 - dispersion_small_intestine * (c18 - c17) / dx)
    fx18 <- xsec * (velocity_small_intestine * (c18 + c19) / 2 - dispersion_small_intestine * (c19 - c18) / dx)
    fx19 <- xsec * (velocity_small_intestine * (c19 + c20) / 2 - dispersion_small_intestine * (c20 - c19) / dx)
    fx20 <- xsec * (velocity_small_intestine * (c20 + c21) / 2 - dispersion_small_intestine * (c21 - c20) / dx)
    fx21 <- xsec * (velocity_small_intestine * (c21 + c22) / 2 - dispersion_small_intestine * (c22 - c21) / dx)
    fx22 <- xsec * (velocity_small_intestine * (c22 + c23) / 2 - dispersion_small_intestine * (c23 - c22) / dx)
    fx23 <- xsec * (velocity_small_intestine * (c23 + c24) / 2 - dispersion_small_intestine * (c24 - c23) / dx)

    d/dt(tablet) <- -rel
    d/dt(stomach) <- -ge + rel_st
    d/dt(si1) <- ge - fx1 - upt1 + rel_si * (itab == 1)
    d/dt(si2) <- fx1 - fx2 - upt2 + rel_si * (itab == 2)
    d/dt(si3) <- fx2 - fx3 - upt3 + rel_si * (itab == 3)
    d/dt(si4) <- fx3 - fx4 - upt4 + rel_si * (itab == 4)
    d/dt(si5) <- fx4 - fx5 - upt5 + rel_si * (itab == 5)
    d/dt(si6) <- fx5 - fx6 - upt6 + rel_si * (itab == 6)
    d/dt(si7) <- fx6 - fx7 - upt7 + rel_si * (itab == 7)
    d/dt(si8) <- fx7 - fx8 - upt8 + rel_si * (itab == 8)
    d/dt(si9) <- fx8 - fx9 - upt9 + rel_si * (itab == 9)
    d/dt(si10) <- fx9 - fx10 - upt10 + rel_si * (itab == 10)
    d/dt(si11) <- fx10 - fx11 - upt11 + rel_si * (itab == 11)
    d/dt(si12) <- fx11 - fx12 - upt12 + rel_si * (itab == 12)
    d/dt(si13) <- fx12 - fx13 - upt13 + rel_si * (itab == 13)
    d/dt(si14) <- fx13 - fx14 - upt14 + rel_si * (itab == 14)
    d/dt(si15) <- fx14 - fx15 - upt15 + rel_si * (itab == 15)
    d/dt(si16) <- fx15 - fx16 - upt16 + rel_si * (itab == 16)
    d/dt(si17) <- fx16 - fx17 - upt17 + rel_si * (itab == 17)
    d/dt(si18) <- fx17 - fx18 - upt18 + rel_si * (itab == 18)
    d/dt(si19) <- fx18 - fx19 - upt19 + rel_si * (itab == 19)
    d/dt(si20) <- fx19 - fx20 - upt20 + rel_si * (itab == 20)
    d/dt(si21) <- fx20 - fx21 - upt21 + rel_si * (itab == 21)
    d/dt(si22) <- fx21 - fx22 - upt22 + rel_si * (itab == 22)
    d/dt(si23) <- fx22 - fx23 - upt23 + rel_si * (itab == 23)
    d/dt(si24) <- fx23 - uout * xsec * c24 - upt24 + rel_si * (itab == 24)

    # Blood, Eq. 12
    uptake <- upt1 + upt2 + upt3 + upt4 + upt5 + upt6 + upt7 + upt8 +
      upt9 + upt10 + upt11 + upt12 + upt13 + upt14 + upt15 + upt16 +
      upt17 + upt18 + upt19 + upt20 + upt21 + upt22 + upt23 + upt24
    d/dt(central) <- uptake - kel * central

    # mg/L to ng/mL
    Cc <- 1000 * central / vc
  })
}
