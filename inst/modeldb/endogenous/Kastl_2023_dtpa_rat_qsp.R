Kastl_2023_dtpa_rat_qsp <- function() {
  description <- paste(
    "Preclinical (rat). QSP / biokinetic model of DTPA",
    "(diethylenetriaminepentaacetic acid) chelation therapy following",
    "americium-241 (Am) contamination, built on the CONRAD approach",
    "(Breustedt et al. 2009). Three coupled compartmental substructures",
    "are solved simultaneously: the systemic biokinetics of incorporated",
    "Am (blood x2, liver x2, skeleton x2, kidney, two soft-tissue pools,",
    "urinary path), of DTPA (blood, fast- and slow-exchanging",
    "extracellular fluid, hepatocytes, urinary bladder), and of the",
    "Am-DTPA chelate (same structure as DTPA). Chelation is a",
    "second-order process: in each identified chelation site the Am and",
    "DTPA contents are consumed at rate kR * (Am content) * (DTPA",
    "content) and an equal amount of Am-DTPA chelate appears in the",
    "corresponding DTPA site. Three chelation sites were retained: DTPA",
    "in slow-exchange ECF chelating Am in liver (kR1), DTPA in blood",
    "chelating Am in kidney (kR2), and DTPA in hepatocytes chelating Am",
    "in liver (kR3). The chelate is eliminated by the DTPA routes (urine",
    "via bladder, faeces via bile from hepatocytes), so DTPA enhances",
    "both urinary and faecal Am excretion and reduces liver retention.",
    "Deterministic: parameters were estimated in SAAM II by extended",
    "least squares; no between-subject variability or residual-error",
    "model is reported. The model reproduces urinary/faecal excretion",
    "and liver retention but, as the authors note, cannot reproduce the",
    "observed reduction of Am in the skeleton.",
    sep = " "
  )
  reference <- paste(
    "Kastl M, Gremy O, Lamart S, Giussani A, Li WB, Hoeschen C. Modelling",
    "DTPA therapy following Am contamination in rats. Radiat Environ",
    "Biophys. 2023;62(4):435-448. doi:10.1007/s00411-023-01046-z.",
    "PMID: 37831188. PMCID: PMC10628027.",
    "DTPA model structure and transfer coefficients: Fig. 1 and Table 1.",
    "Am model structure and transfer coefficients: Fig. 4 and Table 2.",
    "Chelation rate constants and sites: Table 3. General coupled ODE",
    "system (second-order chelation term f(x,y)=x*y): main-text Eqs. for",
    "dz/dt, dy/dt, dx/dt. Model implemented and fit in SAAM II.",
    sep = " "
  )
  vignette <- "Kastl_2023_dtpa_americium"
  units <- list(
    time = paste(
      "d (days). Am-citrate is administered at t = 0; DTPA treatment is a",
      "single i.v. dose given on day 1 (Experiment A), day 3 (Experiment",
      "B) or day 7 (Experiment C) after contamination."
    ),
    dosing = paste(
      "Contents are tracked as the percentage of injected activity (% IA)",
      "of each species: dose 100 into am_blood1 for Am-citrate and 100",
      "into dtpa_blood for the DTPA treatment. The experimental doses were",
      "9.42 kBq Am-citrate and 300 umol/kg DTPA. The second-order",
      "chelation term kR*(Am content)*(DTPA content) (Table 3) is printed",
      "with kR in 1/(d*mol) for contents in moles, but the fitted kR",
      "magnitudes correspond instead to contents on the % IA scale (both",
      "species injected = 100): that scale reproduces the control liver",
      "retention (7.06% IA) and the Table 4 / Table 5 decorporation model",
      "columns; absolute moles (Am a ~0.3 nmol tracer, DTPA ~75 umol)",
      "understate the chelation by several orders of magnitude. The exact",
      "content units/normalisation of the chelation term are the subject",
      "of an author query (see the validation vignette)."
    ),
    concentration = paste(
      "ODE states and the _pct outputs are in % of injected activity",
      "(% IA): plasma, liver, skeleton and kidney Am retention and",
      "cumulative urinary/faecal Am and DTPA excretion."
    )
  )

  # Am-citrate enters the first blood compartment; the DTPA treatment
  # dose enters the DTPA blood compartment. All other states start at 0.
  dosing <- c("am_blood1", "dtpa_blood")

  compartmentData <- list(
    am_blood1 = list(
      analyte = "Americium in fast blood-plasma pool (Blood1)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    am_blood2 = list(
      analyte = "Americium in slow blood-plasma pool (Blood2)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    am_liver1 = list(
      analyte = "Americium in liver exchange pool (Liver1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_liver2 = list(
      analyte = "Americium in liver retention pool (Liver2); feeds faeces",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_st0 = list(
      analyte = "Americium in fast soft-tissue pool (ST0)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_st1 = list(
      analyte = "Americium in slow soft-tissue pool (ST1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_skeleton1 = list(
      analyte = "Americium in skeleton exchange pool (Skeleton1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_skeleton2 = list(
      analyte = "Americium in skeleton retention pool (Skeleton2)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_kidney = list(
      analyte = "Americium in kidney",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    am_upath = list(
      analyte = "Americium in the urinary path (transit to urine)",
      units = "% injected activity (Am)",
      specimen = "not applicable",
      verified = TRUE
    ),
    am_urine = list(
      analyte = "Americium cumulatively excreted in urine as free Am",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    am_faeces = list(
      analyte = "Americium cumulatively excreted in faeces as free Am",
      units = "% injected activity (Am)",
      specimen = "faeces",
      verified = TRUE
    ),
    dtpa_blood = list(
      analyte = "DTPA in blood",
      units = "% injected activity (DTPA)",
      specimen = "plasma",
      verified = TRUE
    ),
    dtpa_ecf_fast = list(
      analyte = "DTPA in fast-exchanging extracellular fluid (ECF-Fast)",
      units = "% injected activity (DTPA)",
      specimen = "lymph",
      verified = TRUE
    ),
    dtpa_ecf_slow = list(
      analyte = "DTPA in slow-exchanging extracellular fluid (ECF-Slow)",
      units = "% injected activity (DTPA)",
      specimen = "lymph",
      verified = TRUE
    ),
    dtpa_hep = list(
      analyte = "DTPA in hepatocytes; feeds faeces via bile",
      units = "% injected activity (DTPA)",
      specimen = "tissue",
      verified = TRUE
    ),
    dtpa_ubladder = list(
      analyte = "DTPA in the urinary bladder",
      units = "% injected activity (DTPA)",
      specimen = "urine",
      verified = TRUE
    ),
    dtpa_urine = list(
      analyte = "DTPA cumulatively excreted in urine",
      units = "% injected activity (DTPA)",
      specimen = "urine",
      verified = TRUE
    ),
    dtpa_faeces = list(
      analyte = "DTPA cumulatively excreted in faeces",
      units = "% injected activity (DTPA)",
      specimen = "faeces",
      verified = TRUE
    ),
    chel_blood = list(
      analyte = "Am-DTPA chelate in blood (carries Am)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    chel_ecf_fast = list(
      analyte = "Am-DTPA chelate in fast-exchanging ECF",
      units = "% injected activity (Am)",
      specimen = "lymph",
      verified = TRUE
    ),
    chel_ecf_slow = list(
      analyte = "Am-DTPA chelate in slow-exchanging ECF",
      units = "% injected activity (Am)",
      specimen = "lymph",
      verified = TRUE
    ),
    chel_hep = list(
      analyte = "Am-DTPA chelate in hepatocytes; feeds faeces via bile",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    chel_ubladder = list(
      analyte = "Am-DTPA chelate in the urinary bladder",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    chel_urine = list(
      analyte = "Am cumulatively excreted in urine as Am-DTPA chelate",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    chel_faeces = list(
      analyte = "Am cumulatively excreted in faeces as Am-DTPA chelate",
      units = "% injected activity (Am)",
      specimen = "faeces",
      verified = TRUE
    )
  )

  # Every ODE state is a paper-specific mechanistic compartment (anatomical
  # pools of the radiation-protection biokinetic model); none is a canonical
  # PK compartment. Same mechanism as Lehmann_2023_retrorsine_rat_pbtk.
  paper_specific_compartments <- c(
    "am_blood1",
    "am_blood2",
    "am_liver1",
    "am_liver2",
    "am_st0",
    "am_st1",
    "am_skeleton1",
    "am_skeleton2",
    "am_kidney",
    "am_upath",
    "am_urine",
    "am_faeces",
    "dtpa_blood",
    "dtpa_ecf_fast",
    "dtpa_ecf_slow",
    "dtpa_hep",
    "dtpa_ubladder",
    "dtpa_urine",
    "dtpa_faeces",
    "chel_blood",
    "chel_ecf_fast",
    "chel_ecf_slow",
    "chel_hep",
    "chel_ubladder",
    "chel_urine",
    "chel_faeces"
  )

  # All transfer coefficients (k_am_*, k_dtpa_*) and chelation rate
  # constants (kr1/kr2/kr3) are model-specific mechanistic constants.
  paper_specific_parameters <- c(
    "k_am_b1_liv1",
    "k_am_b1_b2",
    "k_am_b1_st0",
    "k_am_b1_sk1",
    "k_am_b1_kidney",
    "k_am_b1_up",
    "k_am_b2_b1",
    "k_am_b2_liv1",
    "k_am_b2_st0",
    "k_am_b2_sk1",
    "k_am_b2_up",
    "k_am_liv1_b1",
    "k_am_liv1_liv2",
    "k_am_liv2_fae",
    "k_am_st0_b1",
    "k_am_st0_b2",
    "k_am_st0_st1",
    "k_am_st1_b2",
    "k_am_sk1_b1",
    "k_am_sk1_sk2",
    "k_am_kidney_b1",
    "k_am_kidney_b2",
    "k_am_up_ur",
    "k_dtpa_bl_ub",
    "k_dtpa_bl_eff",
    "k_dtpa_eff_bl",
    "k_dtpa_eff_esl",
    "k_dtpa_eff_hepatic",
    "k_dtpa_esl_bl",
    "k_dtpa_hepatic_fae",
    "k_dtpa_ub_ur",
    "kr1",
    "kr2",
    "kr3"
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 4L,
    disease_state = "healthy; radionuclide-decorporation model",
    age_range = "adult",
    weight_range = NA_character_,
    sex_female_pct = 0,
    dose_range = "9.42 kBq Am-citrate i.v.; 300 umol/kg DTPA i.v. (single treatment)",
    regions = "CEA/LRT studies (EURADOS collaboration)",
    notes = paste(
      "NOT a population fit -- a deterministic radiation-protection",
      "biokinetic model fit by extended least squares in SAAM II to",
      "controlled rat studies conducted at CEA/LRT (n = 4 per group)",
      "plus literature data (Turner and Taylor 1968 for early Am plasma;",
      "Wedeking et al. 1990 Tc/Gd-DTPA for model checking). The Am and",
      "DTPA substructures were each fit to their own control data, then",
      "the transfer coefficients were fixed and only the chelation rate",
      "constants kR were fit simultaneously to the three decorporation",
      "experiments (DTPA on day 1, 3 or 7 after contamination). kR2",
      "(kidney/blood site) could not be given a single value across the",
      "three experiments; the default is the Experiment A value, with the",
      "Experiment B and C values given in the kr2 comment and exercised",
      "in the vignette."
    )
  )

  ini({
    # =====================================================================
    # All parameters are fixed() -- the packaged model reproduces the
    # published SAAM II fit at its final values. Transfer coefficients are
    # in 1/d; chelation rate constants kR are in 1/d per model content
    # unit (the paper writes them as 1/(d*mol) for contents "in moles",
    # but their magnitudes correspond to contents normalised to injected
    # amount; see the vignette). Values are best-fit estimates +/- 1 SD.
    # =====================================================================

    # ---- Am model transfer coefficients (1/d); Table 2 ------------------
    k_am_b1_liv1 <- fixed(7.1e4)
    label("Am Blood1 -> Liver1 (1/day)") # Table 2 'Blood1 -> Liver1' = (7.1 +/- 0.2) * 10^4
    k_am_b1_b2 <- fixed(5.4e4)
    label("Am Blood1 -> Blood2 (1/day)") # Table 2 'Blood1 -> Blood2' = (5.4 +/- 0.3) * 10^4
    k_am_b1_st0 <- fixed(2.5e-2)
    label("Am Blood1 -> ST0 (1/day)") # Table 2 'Blood1 -> ST0' = (2.5 +/- 0.2) * 10^-2
    k_am_b1_sk1 <- fixed(1.7e-1)
    label("Am Blood1 -> Skeleton1 (1/day)") # Table 2 'Blood1 -> Skeleton1' = (1.7 +/- 1.4) * 10^-1
    k_am_b1_kidney <- fixed(3.6e4)
    label("Am Blood1 -> Kidney (1/day)") # Table 2 'Blood1 -> Kidney' = (3.6 +/- 0.4) * 10^4
    k_am_b1_up <- fixed(1.73e4)
    label("Am Blood1 -> Urinary Path (1/day)") # Table 2 'Blood1 -> Urinary Path' = (1.73 +/- 0.17) * 10^4
    k_am_b2_b1 <- fixed(5.4)
    label("Am Blood2 -> Blood1 (1/day)") # Table 2 'Blood2 -> Blood1' = 5.4 +/- 0.6
    k_am_b2_liv1 <- fixed(6.7e-1)
    label("Am Blood2 -> Liver1 (1/day)") # Table 2 'Blood2 -> Liver1' = (6.7 +/- 0.5) * 10^-1
    k_am_b2_st0 <- fixed(6.0e1)
    label("Am Blood2 -> ST0 (1/day)") # Table 2 'Blood2 -> ST0' = (6.0 +/- 0.2) * 10^1
    k_am_b2_sk1 <- fixed(4.26e1)
    label("Am Blood2 -> Skeleton1 (1/day)") # Table 2 'Blood2 -> Skeleton1' = (4.26 +/- 0.02) * 10^1
    k_am_b2_up <- fixed(5e-1)
    label("Am Blood2 -> Urinary Path (1/day)") # Table 2 'Blood2 -> Urinary Path' = (5 +/- 3) * 10^-1
    k_am_liv1_b1 <- fixed(7.0e-2)
    label("Am Liver1 -> Blood1 (1/day)") # Table 2 'Liver1 -> Blood1' = (7.0 +/- 0.9) * 10^-2
    k_am_liv1_liv2 <- fixed(1.35e-1)
    label("Am Liver1 -> Liver2 (1/day)") # Table 2 'Liver1 -> Liver2' = (1.35 +/- 0.05) * 10^-1
    k_am_liv2_fae <- fixed(5.1e-1)
    label("Am Liver2 -> Faeces (1/day)") # Table 2 'Liver2 -> Faeces' = (5.1 +/- 0.2) * 10^-1
    k_am_st0_b1 <- fixed(3.6e-3)
    label("Am ST0 -> Blood1 (1/day)") # Table 2 'ST0 -> Blood1' = (3.6 +/- 5.3) * 10^-3
    k_am_st0_b2 <- fixed(18.1)
    label("Am ST0 -> Blood2 (1/day)") # Table 2 'ST0 -> Blood2' = 18.1 +/- 1.8
    k_am_st0_st1 <- fixed(9.4)
    label("Am ST0 -> ST1 (1/day)") # Table 2 'ST0 -> ST1' = 9.4 +/- 1.0
    k_am_st1_b2 <- fixed(2.81)
    label("Am ST1 -> Blood2 (1/day)") # Table 2 'ST1 -> Blood2' = 2.81 +/- 0.02
    k_am_sk1_b1 <- fixed(2.18e-1)
    label("Am Skeleton1 -> Blood1 (1/day)") # Table 2 'Skeleton1 -> Blood1' = (2.18 +/- 0.11) * 10^-1
    k_am_sk1_sk2 <- fixed(1.1)
    label("Am Skeleton1 -> Skeleton2 (1/day)") # Table 2 'Skeleton1 -> Skeleton2' = 1.1 +/- 0.2
    k_am_kidney_b1 <- fixed(2.93e-2)
    label("Am Kidney -> Blood1 (1/day)") # Table 2 'Kidney -> Blood1' = (2.93 +/- 0.17) * 10^-2
    k_am_kidney_b2 <- fixed(6.3e-2)
    label("Am Kidney -> Blood2 (1/day)") # Table 2 'Kidney -> Blood2' = (6.3 +/- 0.4) * 10^-2
    k_am_up_ur <- fixed(2.32)
    label("Am Urinary Path -> Urine (1/day)") # Table 2 'Urinary Path -> Urine' = 2.32 +/- 0.15

    # ---- DTPA model transfer coefficients (1/d); Table 1 ----------------
    # The same coefficients govern the Am-DTPA chelate (identical structure).
    k_dtpa_bl_ub <- fixed(2.85e2)
    label("DTPA Blood -> Urinary Bladder (1/day)") # Table 1 'Blood -> Urinary Bladder' = (2.85 +/- 0.06) * 10^2
    k_dtpa_bl_eff <- fixed(1.15e3)
    label("DTPA Blood -> ECF-Fast (1/day)") # Table 1 'Blood -> ECF-Fast exchange' = (1.15 +/- 0.05) * 10^3
    k_dtpa_eff_bl <- fixed(3.1e2)
    label("DTPA ECF-Fast -> Blood (1/day)") # Table 1 'ECF-Fast exchange -> Blood' = (3.1 +/- 0.2) * 10^2
    k_dtpa_eff_esl <- fixed(1.20e1)
    label("DTPA ECF-Fast -> ECF-Slow (1/day)") # Table 1 'ECF-Fast exchange -> ECF-Slow exchange' = (1.20 +/- 0.08) * 10^1
    k_dtpa_eff_hepatic <- fixed(9.7e-2)
    label("DTPA ECF-Fast -> Hepatocytes (1/day)") # Table 1 'ECF-Fast exchange -> Hepatocytes' = (9.7 +/- 1.0) * 10^-2
    k_dtpa_esl_bl <- fixed(8.0e-1)
    label("DTPA ECF-Slow -> Blood (1/day)") # Table 1 'ECF-Slow exchange -> Blood' = (8.0 +/- 0.5) * 10^-1
    k_dtpa_hepatic_fae <- fixed(9.48e-1)
    label("DTPA Hepatocytes -> Faeces (1/day)") # Table 1 'Hepatocytes -> Faeces' = (9.48 +/- 0.22) * 10^-1
    k_dtpa_ub_ur <- fixed(1.5e2)
    label("DTPA Urinary Bladder -> Urine (1/day)") # Table 1 'Urinary Bladder -> Urine' = (1.5 +/- 0.4) * 10^2

    # ---- Chelation rate constants (1/d per content unit); Table 3 -------
    kr1 <- fixed(7.2e-2)
    label("Chelation kR1: DTPA ECF-Slow chelates Am Liver1 (1/day)") # Table 3 kR1 = (7.2 +/- 0.08) * 10^-2, Exp A,B,C
    kr2 <- fixed(2.02)
    label("Chelation kR2: DTPA Blood chelates Am Kidney (1/day)") # Table 3 kR2 = 2.02 +/- 0.06 (Exp A); 2.43 (B); 3.34 (C)
    kr3 <- fixed(16.04)
    label("Chelation kR3: DTPA Hepatocytes chelates Am Liver1 (1/day)") # Table 3 kR3 = 16.04 +/- 0.31, Exp A,B,C
  })

  model({
    # Second-order chelation fluxes (Table 3 sites); f(x,y) = x * y (main
    # text). Each flux removes Am from its site and creates an equal amount
    # of Am-DTPA chelate in the corresponding DTPA site. Am is a tracer
    # (~0.3 nmol) in vast molar excess of DTPA (~75 umol, ratio ~1:250000),
    # so the equal and opposite consumption of DTPA by chelation is
    # negligible and is omitted (tracer approximation): the DTPA ODEs below
    # carry no -kR*x*y term. This makes the Am decorporation independent of
    # the (tracer) Am amount, so both species are dosed at 100 (% IA). See
    # the vignette for the confirmation against Table 4 / Table 5.
    chel1 <- kr1 * am_liver1 * dtpa_ecf_slow # DTPA[ECF-Slow] chelates Am[Liver1]
    chel2 <- kr2 * am_kidney * dtpa_blood # DTPA[Blood] chelates Am[Kidney]
    chel3 <- kr3 * am_liver1 * dtpa_hep # DTPA[Hepatocytes] chelates Am[Liver1]

    # ---- Americium model (Fig. 4 / Table 2) -----------------------------
    d/dt(am_blood1) <- -(k_am_b1_liv1 + k_am_b1_b2 + k_am_b1_st0 + k_am_b1_sk1 +
      k_am_b1_kidney + k_am_b1_up) * am_blood1 +
      k_am_b2_b1 * am_blood2 + k_am_liv1_b1 * am_liver1 +
      k_am_st0_b1 * am_st0 + k_am_sk1_b1 * am_skeleton1 + k_am_kidney_b1 * am_kidney
    d/dt(am_blood2) <- -(k_am_b2_b1 + k_am_b2_liv1 + k_am_b2_st0 + k_am_b2_sk1 +
      k_am_b2_up) * am_blood2 +
      k_am_b1_b2 * am_blood1 + k_am_st0_b2 * am_st0 + k_am_st1_b2 * am_st1 +
      k_am_kidney_b2 * am_kidney
    d/dt(am_liver1) <- -(k_am_liv1_b1 + k_am_liv1_liv2) * am_liver1 +
      k_am_b1_liv1 * am_blood1 + k_am_b2_liv1 * am_blood2 - chel1 - chel3
    d/dt(am_liver2) <- -k_am_liv2_fae * am_liver2 + k_am_liv1_liv2 * am_liver1
    d/dt(am_st0) <- -(k_am_st0_b1 + k_am_st0_b2 + k_am_st0_st1) * am_st0 +
      k_am_b1_st0 * am_blood1 + k_am_b2_st0 * am_blood2
    d/dt(am_st1) <- -k_am_st1_b2 * am_st1 + k_am_st0_st1 * am_st0
    d/dt(am_skeleton1) <- -(k_am_sk1_b1 + k_am_sk1_sk2) * am_skeleton1 +
      k_am_b1_sk1 * am_blood1 + k_am_b2_sk1 * am_blood2
    d/dt(am_skeleton2) <- k_am_sk1_sk2 * am_skeleton1 # terminal retention
    d/dt(am_kidney) <- -(k_am_kidney_b1 + k_am_kidney_b2) * am_kidney +
      k_am_b1_kidney * am_blood1 - chel2
    d/dt(am_upath) <- -k_am_up_ur * am_upath +
      k_am_b1_up * am_blood1 + k_am_b2_up * am_blood2
    d/dt(am_urine) <- k_am_up_ur * am_upath # cumulative free-Am urine
    d/dt(am_faeces) <- k_am_liv2_fae * am_liver2 # cumulative free-Am faeces

    # ---- DTPA model (Fig. 1 / Table 1) ----------------------------------
    # DTPA carries no chelation-loss term (tracer approximation, see above).
    d/dt(dtpa_blood) <- -(k_dtpa_bl_ub + k_dtpa_bl_eff) * dtpa_blood +
      k_dtpa_eff_bl * dtpa_ecf_fast + k_dtpa_esl_bl * dtpa_ecf_slow
    d/dt(dtpa_ecf_fast) <- -(k_dtpa_eff_bl + k_dtpa_eff_esl + k_dtpa_eff_hepatic) * dtpa_ecf_fast +
      k_dtpa_bl_eff * dtpa_blood
    d/dt(dtpa_ecf_slow) <- -k_dtpa_esl_bl * dtpa_ecf_slow +
      k_dtpa_eff_esl * dtpa_ecf_fast
    d/dt(dtpa_hep) <- -k_dtpa_hepatic_fae * dtpa_hep +
      k_dtpa_eff_hepatic * dtpa_ecf_fast
    d/dt(dtpa_ubladder) <- -k_dtpa_ub_ur * dtpa_ubladder + k_dtpa_bl_ub * dtpa_blood
    d/dt(dtpa_urine) <- k_dtpa_ub_ur * dtpa_ubladder # cumulative DTPA urine
    d/dt(dtpa_faeces) <- k_dtpa_hepatic_fae * dtpa_hep # cumulative DTPA faeces

    # ---- Am-DTPA chelate model (same structure as DTPA; carries Am) -----
    # The chelate is created in the DTPA site where chelation occurred:
    # chel2 -> blood, chel1 -> ECF-Slow, chel3 -> hepatocytes.
    d/dt(chel_blood) <- -(k_dtpa_bl_ub + k_dtpa_bl_eff) * chel_blood +
      k_dtpa_eff_bl * chel_ecf_fast + k_dtpa_esl_bl * chel_ecf_slow + chel2
    d/dt(chel_ecf_fast) <- -(k_dtpa_eff_bl + k_dtpa_eff_esl + k_dtpa_eff_hepatic) * chel_ecf_fast +
      k_dtpa_bl_eff * chel_blood
    d/dt(chel_ecf_slow) <- -k_dtpa_esl_bl * chel_ecf_slow +
      k_dtpa_eff_esl * chel_ecf_fast + chel1
    d/dt(chel_hep) <- -k_dtpa_hepatic_fae * chel_hep +
      k_dtpa_eff_hepatic * chel_ecf_fast + chel3
    d/dt(chel_ubladder) <- -k_dtpa_ub_ur * chel_ubladder + k_dtpa_bl_ub * chel_blood
    d/dt(chel_urine) <- k_dtpa_ub_ur * chel_ubladder # cumulative chelate urine
    d/dt(chel_faeces) <- k_dtpa_hepatic_fae * chel_hep # cumulative chelate faeces

    # ---- Outputs (% of injected activity) -------------------------------
    # States are tracked in % of injected activity (each species dosed at
    # 100 into its entry compartment), so these outputs are already % IA.
    # Total excreted/retained Am counts free Am plus Am carried as chelate.
    am_plasma_pct <- am_blood1 + am_blood2
    am_liver_pct <- am_liver1 + am_liver2
    am_skeleton_pct <- am_skeleton1 + am_skeleton2
    am_kidney_pct <- am_kidney
    am_urine_pct <- am_urine + chel_urine
    am_faeces_pct <- am_faeces + chel_faeces
    dtpa_urine_pct <- dtpa_urine
    dtpa_blood_pct <- dtpa_blood
  })
}
