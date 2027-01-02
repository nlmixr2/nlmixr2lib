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
      "of each species: dose 100 into blood1_americium for Am-citrate and 100",
      "into blood_dtpa for the DTPA treatment. The experimental doses were",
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
  dosing <- c("blood1_americium", "blood_dtpa")

  compartmentData <- list(
    blood1_americium = list(
      analyte = "Americium in fast blood-plasma pool (Blood1)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    blood2_americium = list(
      analyte = "Americium in slow blood-plasma pool (Blood2)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    liver1_americium = list(
      analyte = "Americium in liver exchange pool (Liver1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    liver2_americium = list(
      analyte = "Americium in liver retention pool (Liver2); feeds faeces",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    soft_tissue0_americium = list(
      analyte = "Americium in fast soft-tissue pool (ST0)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    soft_tissue1_americium = list(
      analyte = "Americium in slow soft-tissue pool (ST1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    skeleton1_americium = list(
      analyte = "Americium in skeleton exchange pool (Skeleton1)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    skeleton2_americium = list(
      analyte = "Americium in skeleton retention pool (Skeleton2)",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_americium = list(
      analyte = "Americium in kidney",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    urinary_path_americium = list(
      analyte = "Americium in the urinary path (transit to urine)",
      units = "% injected activity (Am)",
      specimen = "not applicable",
      verified = TRUE
    ),
    urine_americium = list(
      analyte = "Americium cumulatively excreted in urine as free Am",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    faeces_americium = list(
      analyte = "Americium cumulatively excreted in faeces as free Am",
      units = "% injected activity (Am)",
      specimen = "faeces",
      verified = TRUE
    ),
    blood_dtpa = list(
      analyte = "DTPA in blood",
      units = "% injected activity (DTPA)",
      specimen = "plasma",
      verified = TRUE
    ),
    ecf_fast_dtpa = list(
      analyte = "DTPA in fast-exchanging extracellular fluid (ECF-Fast)",
      units = "% injected activity (DTPA)",
      specimen = "lymph",
      verified = TRUE
    ),
    ecf_slow_dtpa = list(
      analyte = "DTPA in slow-exchanging extracellular fluid (ECF-Slow)",
      units = "% injected activity (DTPA)",
      specimen = "lymph",
      verified = TRUE
    ),
    hepatocytes_dtpa = list(
      analyte = "DTPA in hepatocytes; feeds faeces via bile",
      units = "% injected activity (DTPA)",
      specimen = "tissue",
      verified = TRUE
    ),
    urinary_bladder_dtpa = list(
      analyte = "DTPA in the urinary bladder",
      units = "% injected activity (DTPA)",
      specimen = "urine",
      verified = TRUE
    ),
    urine_dtpa = list(
      analyte = "DTPA cumulatively excreted in urine",
      units = "% injected activity (DTPA)",
      specimen = "urine",
      verified = TRUE
    ),
    faeces_dtpa = list(
      analyte = "DTPA cumulatively excreted in faeces",
      units = "% injected activity (DTPA)",
      specimen = "faeces",
      verified = TRUE
    ),
    blood_chelate = list(
      analyte = "Am-DTPA chelate in blood (carries Am)",
      units = "% injected activity (Am)",
      specimen = "plasma",
      verified = TRUE
    ),
    ecf_fast_chelate = list(
      analyte = "Am-DTPA chelate in fast-exchanging ECF",
      units = "% injected activity (Am)",
      specimen = "lymph",
      verified = TRUE
    ),
    ecf_slow_chelate = list(
      analyte = "Am-DTPA chelate in slow-exchanging ECF",
      units = "% injected activity (Am)",
      specimen = "lymph",
      verified = TRUE
    ),
    hepatocytes_chelate = list(
      analyte = "Am-DTPA chelate in hepatocytes; feeds faeces via bile",
      units = "% injected activity (Am)",
      specimen = "tissue",
      verified = TRUE
    ),
    urinary_bladder_chelate = list(
      analyte = "Am-DTPA chelate in the urinary bladder",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    urine_chelate = list(
      analyte = "Am cumulatively excreted in urine as Am-DTPA chelate",
      units = "% injected activity (Am)",
      specimen = "urine",
      verified = TRUE
    ),
    faeces_chelate = list(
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
    "blood1_americium",
    "blood2_americium",
    "liver1_americium",
    "liver2_americium",
    "soft_tissue0_americium",
    "soft_tissue1_americium",
    "skeleton1_americium",
    "skeleton2_americium",
    "kidney_americium",
    "urinary_path_americium",
    "urine_americium",
    "faeces_americium",
    "blood_dtpa",
    "ecf_fast_dtpa",
    "ecf_slow_dtpa",
    "hepatocytes_dtpa",
    "urinary_bladder_dtpa",
    "urine_dtpa",
    "faeces_dtpa",
    "blood_chelate",
    "ecf_fast_chelate",
    "ecf_slow_chelate",
    "hepatocytes_chelate",
    "urinary_bladder_chelate",
    "urine_chelate",
    "faeces_chelate"
  )

  # All transfer coefficients (k_<from>_<to>_americium, k_<from>_<to>_dtpa) and chelation rate
  # constants (kchelation_*) are model-specific mechanistic constants.
  paper_specific_parameters <- c(
    "k_blood1_liver1_americium",
    "k_blood1_blood2_americium",
    "k_blood1_soft_tissue0_americium",
    "k_blood1_skeleton1_americium",
    "k_blood1_kidney_americium",
    "k_blood1_urinary_path_americium",
    "k_blood2_blood1_americium",
    "k_blood2_liver1_americium",
    "k_blood2_soft_tissue0_americium",
    "k_blood2_skeleton1_americium",
    "k_blood2_urinary_path_americium",
    "k_liver1_blood1_americium",
    "k_liver1_liver2_americium",
    "k_liver2_faeces_americium",
    "k_soft_tissue0_blood1_americium",
    "k_soft_tissue0_blood2_americium",
    "k_soft_tissue0_soft_tissue1_americium",
    "k_soft_tissue1_blood2_americium",
    "k_skeleton1_blood1_americium",
    "k_skeleton1_skeleton2_americium",
    "k_kidney_blood1_americium",
    "k_kidney_blood2_americium",
    "k_urinary_path_urine_americium",
    "k_blood_urinary_bladder_dtpa",
    "k_blood_ecf_fast_dtpa",
    "k_ecf_fast_blood_dtpa",
    "k_ecf_fast_ecf_slow_dtpa",
    "k_ecf_fast_hepatocytes_dtpa",
    "k_ecf_slow_blood_dtpa",
    "k_hepatocytes_faeces_dtpa",
    "k_urinary_bladder_urine_dtpa",
    "kchelation_liver1_ecf_slow",
    "kchelation_kidney_blood",
    "kchelation_liver1_hepatocytes"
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
      "Experiment B and C values given in the kchelation_kidney_blood comment and exercised",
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
    k_blood1_liver1_americium <- fixed(7.1e4)
    label("Am Blood1 -> Liver1 (1/day)") # Table 2 'Blood1 -> Liver1' = (7.1 +/- 0.2) * 10^4
    k_blood1_blood2_americium <- fixed(5.4e4)
    label("Am Blood1 -> Blood2 (1/day)") # Table 2 'Blood1 -> Blood2' = (5.4 +/- 0.3) * 10^4
    k_blood1_soft_tissue0_americium <- fixed(2.5e-2)
    label("Am Blood1 -> ST0 (1/day)") # Table 2 'Blood1 -> ST0' = (2.5 +/- 0.2) * 10^-2
    k_blood1_skeleton1_americium <- fixed(1.7e-1)
    label("Am Blood1 -> Skeleton1 (1/day)") # Table 2 'Blood1 -> Skeleton1' = (1.7 +/- 1.4) * 10^-1
    k_blood1_kidney_americium <- fixed(3.6e4)
    label("Am Blood1 -> Kidney (1/day)") # Table 2 'Blood1 -> Kidney' = (3.6 +/- 0.4) * 10^4
    k_blood1_urinary_path_americium <- fixed(1.73e4)
    label("Am Blood1 -> Urinary Path (1/day)") # Table 2 'Blood1 -> Urinary Path' = (1.73 +/- 0.17) * 10^4
    k_blood2_blood1_americium <- fixed(5.4)
    label("Am Blood2 -> Blood1 (1/day)") # Table 2 'Blood2 -> Blood1' = 5.4 +/- 0.6
    k_blood2_liver1_americium <- fixed(6.7e-1)
    label("Am Blood2 -> Liver1 (1/day)") # Table 2 'Blood2 -> Liver1' = (6.7 +/- 0.5) * 10^-1
    k_blood2_soft_tissue0_americium <- fixed(6.0e1)
    label("Am Blood2 -> ST0 (1/day)") # Table 2 'Blood2 -> ST0' = (6.0 +/- 0.2) * 10^1
    k_blood2_skeleton1_americium <- fixed(4.26e1)
    label("Am Blood2 -> Skeleton1 (1/day)") # Table 2 'Blood2 -> Skeleton1' = (4.26 +/- 0.02) * 10^1
    k_blood2_urinary_path_americium <- fixed(5e-1)
    label("Am Blood2 -> Urinary Path (1/day)") # Table 2 'Blood2 -> Urinary Path' = (5 +/- 3) * 10^-1
    k_liver1_blood1_americium <- fixed(7.0e-2)
    label("Am Liver1 -> Blood1 (1/day)") # Table 2 'Liver1 -> Blood1' = (7.0 +/- 0.9) * 10^-2
    k_liver1_liver2_americium <- fixed(1.35e-1)
    label("Am Liver1 -> Liver2 (1/day)") # Table 2 'Liver1 -> Liver2' = (1.35 +/- 0.05) * 10^-1
    k_liver2_faeces_americium <- fixed(5.1e-1)
    label("Am Liver2 -> Faeces (1/day)") # Table 2 'Liver2 -> Faeces' = (5.1 +/- 0.2) * 10^-1
    k_soft_tissue0_blood1_americium <- fixed(3.6e-3)
    label("Am ST0 -> Blood1 (1/day)") # Table 2 'ST0 -> Blood1' = (3.6 +/- 5.3) * 10^-3
    k_soft_tissue0_blood2_americium <- fixed(18.1)
    label("Am ST0 -> Blood2 (1/day)") # Table 2 'ST0 -> Blood2' = 18.1 +/- 1.8
    k_soft_tissue0_soft_tissue1_americium <- fixed(9.4)
    label("Am ST0 -> ST1 (1/day)") # Table 2 'ST0 -> ST1' = 9.4 +/- 1.0
    k_soft_tissue1_blood2_americium <- fixed(2.81)
    label("Am ST1 -> Blood2 (1/day)") # Table 2 'ST1 -> Blood2' = 2.81 +/- 0.02
    k_skeleton1_blood1_americium <- fixed(2.18e-1)
    label("Am Skeleton1 -> Blood1 (1/day)") # Table 2 'Skeleton1 -> Blood1' = (2.18 +/- 0.11) * 10^-1
    k_skeleton1_skeleton2_americium <- fixed(1.1)
    label("Am Skeleton1 -> Skeleton2 (1/day)") # Table 2 'Skeleton1 -> Skeleton2' = 1.1 +/- 0.2
    k_kidney_blood1_americium <- fixed(2.93e-2)
    label("Am Kidney -> Blood1 (1/day)") # Table 2 'Kidney -> Blood1' = (2.93 +/- 0.17) * 10^-2
    k_kidney_blood2_americium <- fixed(6.3e-2)
    label("Am Kidney -> Blood2 (1/day)") # Table 2 'Kidney -> Blood2' = (6.3 +/- 0.4) * 10^-2
    k_urinary_path_urine_americium <- fixed(2.32)
    label("Am Urinary Path -> Urine (1/day)") # Table 2 'Urinary Path -> Urine' = 2.32 +/- 0.15

    # ---- DTPA model transfer coefficients (1/d); Table 1 ----------------
    # The same coefficients govern the Am-DTPA chelate (identical structure).
    k_blood_urinary_bladder_dtpa <- fixed(2.85e2)
    label("DTPA Blood -> Urinary Bladder (1/day)") # Table 1 'Blood -> Urinary Bladder' = (2.85 +/- 0.06) * 10^2
    k_blood_ecf_fast_dtpa <- fixed(1.15e3)
    label("DTPA Blood -> ECF-Fast (1/day)") # Table 1 'Blood -> ECF-Fast exchange' = (1.15 +/- 0.05) * 10^3
    k_ecf_fast_blood_dtpa <- fixed(3.1e2)
    label("DTPA ECF-Fast -> Blood (1/day)") # Table 1 'ECF-Fast exchange -> Blood' = (3.1 +/- 0.2) * 10^2
    k_ecf_fast_ecf_slow_dtpa <- fixed(1.20e1)
    label("DTPA ECF-Fast -> ECF-Slow (1/day)") # Table 1 'ECF-Fast exchange -> ECF-Slow exchange' = (1.20 +/- 0.08) * 10^1
    k_ecf_fast_hepatocytes_dtpa <- fixed(9.7e-2)
    label("DTPA ECF-Fast -> Hepatocytes (1/day)") # Table 1 'ECF-Fast exchange -> Hepatocytes' = (9.7 +/- 1.0) * 10^-2
    k_ecf_slow_blood_dtpa <- fixed(8.0e-1)
    label("DTPA ECF-Slow -> Blood (1/day)") # Table 1 'ECF-Slow exchange -> Blood' = (8.0 +/- 0.5) * 10^-1
    k_hepatocytes_faeces_dtpa <- fixed(9.48e-1)
    label("DTPA Hepatocytes -> Faeces (1/day)") # Table 1 'Hepatocytes -> Faeces' = (9.48 +/- 0.22) * 10^-1
    k_urinary_bladder_urine_dtpa <- fixed(1.5e2)
    label("DTPA Urinary Bladder -> Urine (1/day)") # Table 1 'Urinary Bladder -> Urine' = (1.5 +/- 0.4) * 10^2

    # ---- Chelation rate constants (1/d per content unit); Table 3 -------
    kchelation_liver1_ecf_slow <- fixed(7.2e-2)
    label("Chelation kR1: DTPA ECF-Slow chelates Am Liver1 (1/day)") # Table 3 kR1 = (7.2 +/- 0.08) * 10^-2, Exp A,B,C
    kchelation_kidney_blood <- fixed(2.02)
    label("Chelation kR2: DTPA Blood chelates Am Kidney (1/day)") # Table 3 kR2 = 2.02 +/- 0.06 (Exp A); 2.43 (B); 3.34 (C)
    kchelation_liver1_hepatocytes <- fixed(16.04)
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
    chel1 <- kchelation_liver1_ecf_slow * liver1_americium * ecf_slow_dtpa # DTPA[ECF-Slow] chelates Am[Liver1]
    chel2 <- kchelation_kidney_blood * kidney_americium * blood_dtpa # DTPA[Blood] chelates Am[Kidney]
    chel3 <- kchelation_liver1_hepatocytes * liver1_americium * hepatocytes_dtpa # DTPA[Hepatocytes] chelates Am[Liver1]

    # ---- Americium model (Fig. 4 / Table 2) -----------------------------
    d/dt(blood1_americium) <- -(k_blood1_liver1_americium + k_blood1_blood2_americium + k_blood1_soft_tissue0_americium + k_blood1_skeleton1_americium +
      k_blood1_kidney_americium + k_blood1_urinary_path_americium) * blood1_americium +
      k_blood2_blood1_americium * blood2_americium + k_liver1_blood1_americium * liver1_americium +
      k_soft_tissue0_blood1_americium * soft_tissue0_americium + k_skeleton1_blood1_americium * skeleton1_americium + k_kidney_blood1_americium * kidney_americium
    d/dt(blood2_americium) <- -(k_blood2_blood1_americium + k_blood2_liver1_americium + k_blood2_soft_tissue0_americium + k_blood2_skeleton1_americium +
      k_blood2_urinary_path_americium) * blood2_americium +
      k_blood1_blood2_americium * blood1_americium + k_soft_tissue0_blood2_americium * soft_tissue0_americium + k_soft_tissue1_blood2_americium * soft_tissue1_americium +
      k_kidney_blood2_americium * kidney_americium
    d/dt(liver1_americium) <- -(k_liver1_blood1_americium + k_liver1_liver2_americium) * liver1_americium +
      k_blood1_liver1_americium * blood1_americium + k_blood2_liver1_americium * blood2_americium - chel1 - chel3
    d/dt(liver2_americium) <- -k_liver2_faeces_americium * liver2_americium + k_liver1_liver2_americium * liver1_americium
    d/dt(soft_tissue0_americium) <- -(k_soft_tissue0_blood1_americium + k_soft_tissue0_blood2_americium + k_soft_tissue0_soft_tissue1_americium) * soft_tissue0_americium +
      k_blood1_soft_tissue0_americium * blood1_americium + k_blood2_soft_tissue0_americium * blood2_americium
    d/dt(soft_tissue1_americium) <- -k_soft_tissue1_blood2_americium * soft_tissue1_americium + k_soft_tissue0_soft_tissue1_americium * soft_tissue0_americium
    d/dt(skeleton1_americium) <- -(k_skeleton1_blood1_americium + k_skeleton1_skeleton2_americium) * skeleton1_americium +
      k_blood1_skeleton1_americium * blood1_americium + k_blood2_skeleton1_americium * blood2_americium
    d/dt(skeleton2_americium) <- k_skeleton1_skeleton2_americium * skeleton1_americium # terminal retention
    d/dt(kidney_americium) <- -(k_kidney_blood1_americium + k_kidney_blood2_americium) * kidney_americium +
      k_blood1_kidney_americium * blood1_americium - chel2
    d/dt(urinary_path_americium) <- -k_urinary_path_urine_americium * urinary_path_americium +
      k_blood1_urinary_path_americium * blood1_americium + k_blood2_urinary_path_americium * blood2_americium
    d/dt(urine_americium) <- k_urinary_path_urine_americium * urinary_path_americium # cumulative free-Am urine
    d/dt(faeces_americium) <- k_liver2_faeces_americium * liver2_americium # cumulative free-Am faeces

    # ---- DTPA model (Fig. 1 / Table 1) ----------------------------------
    # DTPA carries no chelation-loss term (tracer approximation, see above).
    d/dt(blood_dtpa) <- -(k_blood_urinary_bladder_dtpa + k_blood_ecf_fast_dtpa) * blood_dtpa +
      k_ecf_fast_blood_dtpa * ecf_fast_dtpa + k_ecf_slow_blood_dtpa * ecf_slow_dtpa
    d/dt(ecf_fast_dtpa) <- -(k_ecf_fast_blood_dtpa + k_ecf_fast_ecf_slow_dtpa + k_ecf_fast_hepatocytes_dtpa) * ecf_fast_dtpa +
      k_blood_ecf_fast_dtpa * blood_dtpa
    d/dt(ecf_slow_dtpa) <- -k_ecf_slow_blood_dtpa * ecf_slow_dtpa +
      k_ecf_fast_ecf_slow_dtpa * ecf_fast_dtpa
    d/dt(hepatocytes_dtpa) <- -k_hepatocytes_faeces_dtpa * hepatocytes_dtpa +
      k_ecf_fast_hepatocytes_dtpa * ecf_fast_dtpa
    d/dt(urinary_bladder_dtpa) <- -k_urinary_bladder_urine_dtpa * urinary_bladder_dtpa + k_blood_urinary_bladder_dtpa * blood_dtpa
    d/dt(urine_dtpa) <- k_urinary_bladder_urine_dtpa * urinary_bladder_dtpa # cumulative DTPA urine
    d/dt(faeces_dtpa) <- k_hepatocytes_faeces_dtpa * hepatocytes_dtpa # cumulative DTPA faeces

    # ---- Am-DTPA chelate model (same structure as DTPA; carries Am) -----
    # The chelate is created in the DTPA site where chelation occurred:
    # chel2 -> blood, chel1 -> ECF-Slow, chel3 -> hepatocytes.
    d/dt(blood_chelate) <- -(k_blood_urinary_bladder_dtpa + k_blood_ecf_fast_dtpa) * blood_chelate +
      k_ecf_fast_blood_dtpa * ecf_fast_chelate + k_ecf_slow_blood_dtpa * ecf_slow_chelate + chel2
    d/dt(ecf_fast_chelate) <- -(k_ecf_fast_blood_dtpa + k_ecf_fast_ecf_slow_dtpa + k_ecf_fast_hepatocytes_dtpa) * ecf_fast_chelate +
      k_blood_ecf_fast_dtpa * blood_chelate
    d/dt(ecf_slow_chelate) <- -k_ecf_slow_blood_dtpa * ecf_slow_chelate +
      k_ecf_fast_ecf_slow_dtpa * ecf_fast_chelate + chel1
    d/dt(hepatocytes_chelate) <- -k_hepatocytes_faeces_dtpa * hepatocytes_chelate +
      k_ecf_fast_hepatocytes_dtpa * ecf_fast_chelate + chel3
    d/dt(urinary_bladder_chelate) <- -k_urinary_bladder_urine_dtpa * urinary_bladder_chelate + k_blood_urinary_bladder_dtpa * blood_chelate
    d/dt(urine_chelate) <- k_urinary_bladder_urine_dtpa * urinary_bladder_chelate # cumulative chelate urine
    d/dt(faeces_chelate) <- k_hepatocytes_faeces_dtpa * hepatocytes_chelate # cumulative chelate faeces

    # ---- Outputs (% of injected activity) -------------------------------
    # States are tracked in % of injected activity (each species dosed at
    # 100 into its entry compartment), so these outputs are already % IA.
    # Total excreted/retained Am counts free Am plus Am carried as chelate.
    plasma_americium_pct <- blood1_americium + blood2_americium
    liver_americium_pct <- liver1_americium + liver2_americium
    skeleton_americium_pct <- skeleton1_americium + skeleton2_americium
    kidney_americium_pct <- kidney_americium
    urine_americium_pct <- urine_americium + urine_chelate
    faeces_americium_pct <- faeces_americium + faeces_chelate
    urine_dtpa_pct <- urine_dtpa
    blood_dtpa_pct <- blood_dtpa
  })
}
