Gauderat_2017_bisphenolA_human <- function() {
  description <- paste(
    "Semi-physiological toxicokinetic (humanized feto-maternal) model for",
    "bisphenol A (BPA) and its glucuronide (BPAG) predicting human prenatal",
    "exposure. The adult (maternal) part of the ovine model was",
    "re-parameterized against human oral BPA-d6 data (Thayer 2015) and an",
    "oral absorption sub-model added: a dietary BPA dose enters an absorption",
    "compartment (depot, 0) and splits into systemically bioavailable BPA",
    "(K04, 7.3%) and directly glucuronoconjugated BPAG (K06, first-pass,",
    "92.7%). The full ovine fetal model (fetal BPA central 1; fetal BPAG",
    "central 2 and peripheral 3) and the placental-linking rate constants",
    "(K14, K41, K42, K26) are grafted onto the human adult model. Maternal",
    "BPAG elimination is K60; the maternal BPA conjugation rate K46 is defined",
    "a priori as an allometrically scaled BPA clearance (1.536 L/kg/h) divided",
    "by the maternal central volume V4. Used to simulate maternal and fetal",
    "BPA/BPAG plasma concentrations under EFSA dietary-exposure scenarios",
    "(Figure 6) and validated against rhesus-monkey fetal data (Figure 5).",
    sep = " "
  )
  reference <- paste(
    "Gauderat G, Picard-Hagen N, Toutain PL, Servien R, Viguie C, Puel S,",
    "Lacroix MZ, Corbel T, Bousquet-Melou A, Gayrard V. Prediction of human",
    "prenatal exposure to bisphenol A and bisphenol A glucuronide from an",
    "ovine semi-physiological toxicokinetic model. Sci Rep. 2017;7(1):15330.",
    "doi:10.1038/s41598-017-15646-5. PMCID: PMC5681680. Human adult",
    "parameters: Supplementary Table S4 (human oral BPA-d6 fit, Thayer 2015",
    "raw data). Grafted fetal and placental-linking parameters: Supplementary",
    "Table S3 (pregnant sheep). Model schematic: Figure 1 and Supplementary",
    "Figure S6.",
    sep = " "
  )
  vignette <- "Gauderat_2017_bisphenolA"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "uM"
  )

  # Oral dietary BPA enters the absorption compartment.
  dosing <- c("depot")

  covariateData <- list(
    WT = list(
      description = "Maternal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the maternal central volumes (V4, V6), which are estimated",
        "per kg. Reference body weight 70 kg (EFSA exposure scenario). Fetal",
        "volumes (V1, V2) are absolute (per fetus), carried from the sheep",
        "model, and are not weight-scaled."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "bisphenol A",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    fetal_bpa = list(
      analyte = "bisphenol A",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    fetal_bpag = list(
      analyte = "bisphenol A glucuronide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    fetal_bpag_peripheral = list(
      analyte = "bisphenol A glucuronide",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    maternal_bpa = list(
      analyte = "bisphenol A",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    maternal_bpa_peripheral = list(
      analyte = "bisphenol A",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    maternal_bpag = list(
      analyte = "bisphenol A glucuronide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    maternal_bpag_peripheral = list(
      analyte = "bisphenol A glucuronide",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "fetal_bpa",
    "fetal_bpag",
    "fetal_bpag_peripheral",
    "maternal_bpa",
    "maternal_bpa_peripheral",
    "maternal_bpag",
    "maternal_bpag_peripheral"
  )

  paper_specific_parameters <- c(
    "lvol_fetal_bpa",
    "lvol_fetal_bpag",
    "lvol_maternal_bpa",
    "lvol_maternal_bpag",
    "allometric_clearance_maternal_bpa",
    "lk_absorption_bpa",
    "lk_absorption_conjugation",
    "lk_fetal_conjugation",
    "lk_fetal_hydrolysis_central",
    "lk_fetal_hydrolysis_peripheral",
    "lk_fetal_bpag_peripheral",
    "lk_fetal_bpag_central",
    "lk_fetal_to_maternal_bpa",
    "lk_maternal_to_fetal_bpa",
    "lk_maternal_to_fetal_conjugation",
    "lk_fetal_to_maternal_bpag",
    "lk_maternal_bpag_elimination",
    "lk_maternal_bpag_peripheral",
    "lk_maternal_bpag_central",
    "lk_maternal_bpa_peripheral",
    "lk_maternal_bpa_central"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    weight_median = "70 kg (reference)",
    disease_state = "pregnant women (late gestation), prediction model",
    dose_range = paste(
      "EFSA mean dietary BPA exposure 36 ng/kg/d (11.05 nmol/d for 70 kg)",
      "split into 3 meals; a single 95th-percentile dose (182 ng/kg/d,",
      "55.85 nmol) after 3 weeks (Figure 6)."
    ),
    notes = paste(
      "NOT a human population fit for the fetal part. Maternal parameters were",
      "estimated from human oral BPA-d6 plasma data (Thayer 2015; Supplementary",
      "Table S4). Fetal and placental-linking parameters are frozen from the",
      "pregnant-sheep fit (Supplementary Table S3). The maternal BPA clearance",
      "was fixed by allometry (1.536 L/kg/h) and the maternal BPAG central",
      "volume V6 frozen at the ovine value (0.0945 L/kg). Residual error from",
      "the human BPA-d6/BPAG-d6 fit is applied to all outputs."
    )
  )

  ini({
    # =====================================================================
    # Oral absorption sub-model (estimated; Supplementary Table S4).
    # The dietary dose splits into systemic BPA (K04) and first-pass BPAG
    # (K06). Bioavailability K04/(K04+K06) = 0.065/0.891 = 7.3%; first-pass
    # fraction K06/(K04+K06) = 0.826/0.891 = 92.7% (Results). Table S4 prints
    # the first-pass rate under the label 'K42'; the 7.3%/92.7% split
    # identifies it as K06 (0 -> maternal BPAG), not the fetal K42.
    # =====================================================================
    lk_absorption_bpa <- log(0.065)
    label("Absorption rate, depot to maternal BPA (bioavailability) K04 (1/h)") # Table S4, K04 = 0.065
    lk_absorption_conjugation <- log(0.826)
    label("Absorption rate, depot to maternal BPAG (first-pass conjugation) K06 (1/h)") # Table S4, first-pass rate (printed as 'K42') = 0.826

    # =====================================================================
    # Maternal structural parameters (human; Supplementary Table S4).
    # Maternal volumes are per kg (scaled by WT).
    # =====================================================================
    lvol_maternal_bpa <- log(2.803)
    label("Maternal BPA central volume V4 (L/kg)") # Table S4, V4 = 2.803 L/kg
    lvol_maternal_bpag <- fixed(log(0.0945))
    label("Maternal BPAG central volume V6 (L/kg)") # Table S4, V6 = 0.095 L/kg (frozen at ovine value)
    allometric_clearance_maternal_bpa <- fixed(1.536)
    label("Allometrically scaled maternal BPA clearance, used to define K46 (L/kg/h)") # Results and Table S4 note; CL = 1.536 L/kg/h (allometric)
    lk_maternal_bpag_elimination <- log(1.903)
    label("Maternal BPAG elimination rate K60 (1/h)") # Table S4, K60 = 1.903
    lk_maternal_bpag_peripheral <- log(0.337)
    label("Maternal BPAG central-to-peripheral distribution rate K67 (1/h)") # Table S4, K67 = 0.337
    lk_maternal_bpag_central <- log(0.129)
    label("Maternal BPAG peripheral-to-central distribution rate K76 (1/h)") # Table S4, K76 = 0.129
    lk_maternal_bpa_peripheral <- log(0.208)
    label("Maternal BPA central-to-peripheral distribution rate K45 (1/h)") # Table S4, K45 = 0.208
    lk_maternal_bpa_central <- log(0.184)
    label("Maternal BPA peripheral-to-central distribution rate K54 (1/h)") # Table S4, K54 = 0.184

    # =====================================================================
    # Fetal structural parameters (frozen from sheep; Supplementary Table S3).
    # Fetal volumes are ABSOLUTE (per fetus, L), not weight-scaled.
    # =====================================================================
    # Table S3 prints V1 = 0.9153 L, but Results states K12*V1 = 7.0 L/h, which
    # with K12 = 0.7637 requires V1 ~ 9.15 L (decimal typo in Table S3); the
    # text-corroborated value is used (see the sheep model and vignette Errata).
    lvol_fetal_bpa <- fixed(log(9.153))
    label("Fetal BPA central volume V1 (L)") # Results, K12*V1 = 7.0 L/h -> V1 = 9.153 L (Table S3 prints 0.9153; decimal typo); grafted from sheep
    lvol_fetal_bpag <- fixed(log(1.166))
    label("Fetal BPAG central volume V2 (L)") # Table S3, V2 = 1.166 L (grafted from sheep)
    lk_fetal_conjugation <- fixed(log(0.7637))
    label("Fetal BPA conjugation rate K12 (1/h)") # Table S3, K12 = 0.7637 (grafted from sheep)
    lk_fetal_hydrolysis_central <- fixed(log(0.0019))
    label("Fetal BPAG hydrolysis rate from the central compartment K21 (1/h)") # Table S3, K21 = 0.0019 (grafted from sheep)
    lk_fetal_hydrolysis_peripheral <- fixed(log(0.0019))
    label("Fetal BPAG hydrolysis rate from the peripheral compartment K31 (1/h)") # Table S3, K31 = 0.0019 (grafted from sheep)
    lk_fetal_bpag_peripheral <- fixed(log(0.0190))
    label("Fetal BPAG central-to-peripheral distribution rate K23 (1/h)") # Table S3, K23 = 0.0190 (grafted from sheep)
    lk_fetal_bpag_central <- fixed(log(0.0034))
    label("Fetal BPAG peripheral-to-central distribution rate K32 (1/h)") # Table S3, K32 = 0.0034 (grafted from sheep)

    # =====================================================================
    # Placental-linking parameters (frozen from sheep; Supplementary Table S3).
    # =====================================================================
    lk_fetal_to_maternal_bpa <- fixed(log(2.2218))
    label("Fetal-to-maternal BPA transfer rate K14 (1/h)") # Table S3, K14 = 2.2218 (grafted from sheep)
    lk_maternal_to_fetal_bpa <- fixed(log(0.0868))
    label("Maternal-to-fetal BPA transfer rate K41 (1/h)") # Table S3, K41 = 0.0868 (grafted from sheep)
    lk_maternal_to_fetal_conjugation <- fixed(log(0.0491))
    label("Maternal-to-fetal BPA placental first-pass conjugation rate K42 (1/h)") # Table S3, K42 = 0.0491 (grafted from sheep)
    lk_fetal_to_maternal_bpag <- fixed(log(0.0044))
    label("Fetal-to-maternal BPAG transfer rate K26 (1/h)") # Table S3, K26 = 0.0044 (grafted from sheep)

    # =====================================================================
    # Between-subject variability (exponential, uncorrelated).
    # omega^2 = log(1 + CV^2). Maternal CVs from Table S4; fetal CVs carried
    # from the ovine fit (Table S3).
    # =====================================================================
    etalk_absorption_bpa ~ 0.1040 # Table S4, K04 BSV CV 33.1%
    etalk_absorption_conjugation ~ 0.00614 # Table S4, first-pass rate ('K42') BSV CV 7.85%
    etalvol_maternal_bpa ~ 0.1526 # Table S4, V4 BSV CV 40.6%
    etalk_maternal_bpag_elimination ~ 0.00448 # Table S4, K60 BSV CV 6.7%
    etalk_maternal_bpag_peripheral ~ 0.0542 # Table S4, K67 BSV CV 23.6%
    etalk_maternal_bpag_central ~ 0.0412 # Table S4, K76 BSV CV 20.5%
    etalk_maternal_bpa_peripheral ~ 0.4253 # Table S4, K45 BSV CV 72.8%
    etalk_maternal_bpa_central ~ 0.0026 # Table S4, K54 BSV CV 5.10%
    etalvol_fetal_bpa ~ 0.5104 # Table S3, V1 BSV CV 81.6% (grafted from sheep)
    etalvol_fetal_bpag ~ 0.2493 # Table S3, V2 BSV CV 53.2% (grafted from sheep)
    etalk_fetal_bpag_peripheral ~ 0.4598 # Table S3, K23 BSV CV 76.4% (grafted from sheep)

    # =====================================================================
    # Residual error: combined additive + proportional. The human fit (Table
    # S4) reports one error pair per analyte (BPA-d6, BPAG-d6); nlmixr2 needs
    # a separate pair per endpoint, so the maternal and fetal outputs of an
    # analyte carry the same values. Fetal outputs reuse the maternal (human
    # BPA-d6/BPAG-d6) error because there are no human fetal data.
    # =====================================================================
    propSd_Cc_maternal_bpa <- 0.357
    label("Proportional residual error for maternal BPA plasma (fraction)") # Table S4, BPA-d6MultStdev = 35.7% CV
    addSd_Cc_maternal_bpa <- 0.001
    label("Additive residual error for maternal BPA plasma (uM)") # Table S4, stdevBPA-d6 = 0.001 uM
    propSd_Cc_fetal_bpa <- 0.357
    label("Proportional residual error for fetal BPA plasma (fraction)") # Table S4, BPA-d6MultStdev = 35.7% CV (reused; no human fetal data)
    addSd_Cc_fetal_bpa <- 0.001
    label("Additive residual error for fetal BPA plasma (uM)") # Table S4, stdevBPA-d6 = 0.001 uM (reused; no human fetal data)
    propSd_Cc_maternal_bpag <- 0.423
    label("Proportional residual error for maternal BPAG plasma (fraction)") # Table S4, BPAG-d6MultStdev = 42.3% CV
    addSd_Cc_maternal_bpag <- 0.059
    label("Additive residual error for maternal BPAG plasma (uM)") # Table S4, stdevBPAG-d6 = 0.059 uM
    propSd_Cc_fetal_bpag <- 0.423
    label("Proportional residual error for fetal BPAG plasma (fraction)") # Table S4, BPAG-d6MultStdev = 42.3% CV (reused; no human fetal data)
    addSd_Cc_fetal_bpag <- 0.059
    label("Additive residual error for fetal BPAG plasma (uM)") # Table S4, stdevBPAG-d6 = 0.059 uM (reused; no human fetal data)
  })

  model({
    # ---- individual parameters ------------------------------------------
    vol_fetal_bpa <- exp(lvol_fetal_bpa + etalvol_fetal_bpa)
    vol_fetal_bpag <- exp(lvol_fetal_bpag + etalvol_fetal_bpag)
    vol_maternal_bpa <- exp(lvol_maternal_bpa + etalvol_maternal_bpa) * WT
    vol_maternal_bpag <- exp(lvol_maternal_bpag) * WT

    k_absorption_bpa <- exp(lk_absorption_bpa + etalk_absorption_bpa)
    k_absorption_conjugation <- exp(lk_absorption_conjugation + etalk_absorption_conjugation)

    # K46 is defined a priori as the allometric BPA clearance (per kg)
    # divided by the per-kg central volume, so maternal conjugation clearance
    # is held at 1.536 L/kg/h and only V4 varies between subjects.
    k_maternal_conjugation <-
      allometric_clearance_maternal_bpa / (exp(lvol_maternal_bpa + etalvol_maternal_bpa))

    k_fetal_conjugation <- exp(lk_fetal_conjugation)
    k_fetal_hydrolysis_central <- exp(lk_fetal_hydrolysis_central)
    k_fetal_hydrolysis_peripheral <- exp(lk_fetal_hydrolysis_peripheral)
    k_fetal_bpag_peripheral <- exp(lk_fetal_bpag_peripheral + etalk_fetal_bpag_peripheral)
    k_fetal_bpag_central <- exp(lk_fetal_bpag_central)

    k_fetal_to_maternal_bpa <- exp(lk_fetal_to_maternal_bpa)
    k_maternal_to_fetal_bpa <- exp(lk_maternal_to_fetal_bpa)
    k_maternal_to_fetal_conjugation <- exp(lk_maternal_to_fetal_conjugation)
    k_fetal_to_maternal_bpag <- exp(lk_fetal_to_maternal_bpag)

    k_maternal_bpag_elimination <- exp(lk_maternal_bpag_elimination + etalk_maternal_bpag_elimination)
    k_maternal_bpag_peripheral <- exp(lk_maternal_bpag_peripheral + etalk_maternal_bpag_peripheral)
    k_maternal_bpag_central <- exp(lk_maternal_bpag_central + etalk_maternal_bpag_central)
    k_maternal_bpa_peripheral <- exp(lk_maternal_bpa_peripheral + etalk_maternal_bpa_peripheral)
    k_maternal_bpa_central <- exp(lk_maternal_bpa_central + etalk_maternal_bpa_central)

    # ---- ODE system (amounts, umol) -------------------------------------
    # Oral absorption: dietary BPA splits into systemic BPA and first-pass BPAG.
    d/dt(depot) <- -k_absorption_bpa * depot - k_absorption_conjugation * depot
    # Fetal BPA central (1).
    d/dt(fetal_bpa) <-
      k_maternal_to_fetal_bpa * maternal_bpa -
      k_fetal_to_maternal_bpa * fetal_bpa +
      k_fetal_hydrolysis_central * fetal_bpag +
      k_fetal_hydrolysis_peripheral * fetal_bpag_peripheral -
      k_fetal_conjugation * fetal_bpa
    # Fetal BPAG central (2).
    d/dt(fetal_bpag) <-
      k_fetal_conjugation * fetal_bpa +
      k_maternal_to_fetal_conjugation * maternal_bpa -
      k_fetal_hydrolysis_central * fetal_bpag -
      k_fetal_bpag_peripheral * fetal_bpag +
      k_fetal_bpag_central * fetal_bpag_peripheral -
      k_fetal_to_maternal_bpag * fetal_bpag
    # Fetal BPAG peripheral (3).
    d/dt(fetal_bpag_peripheral) <-
      k_fetal_bpag_peripheral * fetal_bpag -
      k_fetal_bpag_central * fetal_bpag_peripheral -
      k_fetal_hydrolysis_peripheral * fetal_bpag_peripheral
    # Maternal BPA central (4): absorption in.
    d/dt(maternal_bpa) <-
      k_absorption_bpa * depot +
      k_fetal_to_maternal_bpa * fetal_bpa -
      k_maternal_to_fetal_bpa * maternal_bpa -
      k_maternal_to_fetal_conjugation * maternal_bpa -
      k_maternal_conjugation * maternal_bpa -
      k_maternal_bpa_peripheral * maternal_bpa +
      k_maternal_bpa_central * maternal_bpa_peripheral
    # Maternal BPA peripheral (5).
    d/dt(maternal_bpa_peripheral) <-
      k_maternal_bpa_peripheral * maternal_bpa -
      k_maternal_bpa_central * maternal_bpa_peripheral
    # Maternal BPAG central (6): first-pass conjugation in.
    d/dt(maternal_bpag) <-
      k_absorption_conjugation * depot +
      k_maternal_conjugation * maternal_bpa +
      k_fetal_to_maternal_bpag * fetal_bpag -
      k_maternal_bpag_elimination * maternal_bpag -
      k_maternal_bpag_peripheral * maternal_bpag +
      k_maternal_bpag_central * maternal_bpag_peripheral
    # Maternal BPAG peripheral (7).
    d/dt(maternal_bpag_peripheral) <-
      k_maternal_bpag_peripheral * maternal_bpag -
      k_maternal_bpag_central * maternal_bpag_peripheral

    # ---- observations (plasma concentrations, uM) -----------------------
    Cc_fetal_bpa <- fetal_bpa / vol_fetal_bpa
    Cc_fetal_bpag <- fetal_bpag / vol_fetal_bpag
    Cc_maternal_bpa <- maternal_bpa / vol_maternal_bpa
    Cc_maternal_bpag <- maternal_bpag / vol_maternal_bpag

    Cc_fetal_bpa ~ add(addSd_Cc_fetal_bpa) + prop(propSd_Cc_fetal_bpa)
    Cc_fetal_bpag ~ add(addSd_Cc_fetal_bpag) + prop(propSd_Cc_fetal_bpag)
    Cc_maternal_bpa ~ add(addSd_Cc_maternal_bpa) + prop(propSd_Cc_maternal_bpa)
    Cc_maternal_bpag ~ add(addSd_Cc_maternal_bpag) + prop(propSd_Cc_maternal_bpag)
  })
}
