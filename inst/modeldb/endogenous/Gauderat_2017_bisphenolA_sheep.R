Gauderat_2017_bisphenolA_sheep <- function() {
  description <- paste(
    "Semi-physiological toxicokinetic (semi-mechanistic feto-maternal) model",
    "for bisphenol A (BPA) and its glucuronide (BPAG) in the pregnant ewe",
    "(Lacaune). Seven microconstant-parameterized compartments: a maternal",
    "central and peripheral compartment for BPA (4, 5) and for BPAG (6, 7),",
    "a fetal central compartment for BPA (1), and a fetal central and",
    "peripheral compartment for BPAG (2, 3). Maternal BPA is conjugated to",
    "BPAG (K46) and BPAG is eliminated maternally (K60); the fetal and",
    "maternal BPA central compartments exchange directly (K14, K41), the",
    "maternal BPA compartment feeds the fetal BPAG compartment by placental",
    "first-pass conjugation (K42), and fetal BPAG returns to the mother",
    "(K26). Fetal BPAG is hydrolysed back to BPA from both the central (K21)",
    "and peripheral (K31) fetal compartments. Fitted simultaneously to BPA,",
    "BPAG, BPA-d6 and BPAG-d6 plasma concentrations after maternal and fetal",
    "IV bolus/infusion dosing in 54 paired mother-fetus units. The maternal",
    "structural parameters are frozen from a prior adult-sheep fit; the fetal",
    "and placental-linking parameters are estimated here.",
    sep = " "
  )
  reference <- paste(
    "Gauderat G, Picard-Hagen N, Toutain PL, Servien R, Viguie C, Puel S,",
    "Lacroix MZ, Corbel T, Bousquet-Melou A, Gayrard V. Prediction of human",
    "prenatal exposure to bisphenol A and bisphenol A glucuronide from an",
    "ovine semi-physiological toxicokinetic model. Sci Rep. 2017;7(1):15330.",
    "doi:10.1038/s41598-017-15646-5. PMCID: PMC5681680. Feto-maternal sheep",
    "parameter estimates: Supplementary Table S3 (fetal and placental-linking",
    "parameters) and Supplementary Table S2 (frozen adult-sheep maternal",
    "parameters). Model schematic: Figure 1 and Supplementary Figure S5.",
    sep = " "
  )
  vignette <- "Gauderat_2017_bisphenolA"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "uM"
  )

  # IV dose sites used in the ovine experiments: maternal and fetal BPA and
  # BPAG central compartments (maternal/fetal boluses and infusions).
  dosing <- c("maternal_bpa", "maternal_bpag", "fetal_bpa", "fetal_bpag")

  covariateData <- list(
    WT = list(
      description = "Maternal (ewe) body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the maternal central volumes (V4, V6), which are estimated",
        "per kg. Mean ewe body weight 74 kg (Methods, Animals). Fetal",
        "volumes (V1, V2) are absolute (per fetus), not weight-scaled."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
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

  # Microconstant feto-maternal states; none map to the canonical
  # central/peripheral register because the model carries two analytes in two
  # physiological units (mother, fetus) simultaneously.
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
    "lk_fetal_conjugation",
    "lk_fetal_hydrolysis_central",
    "lk_fetal_hydrolysis_peripheral",
    "lk_fetal_bpag_peripheral",
    "lk_fetal_bpag_central",
    "lk_fetal_to_maternal_bpa",
    "lk_maternal_to_fetal_bpa",
    "lk_maternal_to_fetal_conjugation",
    "lk_fetal_to_maternal_bpag",
    "lk_maternal_conjugation",
    "lk_maternal_bpag_elimination",
    "lk_maternal_bpag_peripheral",
    "lk_maternal_bpag_central",
    "lk_maternal_bpa_peripheral",
    "lk_maternal_bpa_central"
  )

  population <- list(
    species = "sheep (Lacaune, pregnant ewe + late-gestation fetus)",
    n_subjects = 54L,
    n_studies = 3L,
    weight_median = "74 kg (ewe); fetal 2.3-2.5 kg",
    disease_state = "healthy pregnant ewes, 105-128 days gestation",
    dose_range = paste(
      "Maternal and fetal IV BPA and BPAG boluses/infusions; BPAG-d6 fetal",
      "bolus. Dose-proportionality established 10 ug/kg.d to 100 mg/kg.d (BPA)."
    ),
    notes = paste(
      "Pooled from the present experiment and two prior pregnant-sheep BPA TK",
      "studies (Corbel 2015, Gauderat 2016); 54 paired mother-fetus units.",
      "Fitted in Phoenix NLME 6.4 with microconstant parameterization; BLQ",
      "handled by the Beal M4 method. BSV exponential (uncorrelated); residual",
      "error combined additive + proportional, one pair per analyte."
    )
  )

  ini({
    # =====================================================================
    # Fetal structural parameters (estimated; Supplementary Table S3)
    # Fetal volumes are ABSOLUTE (per fetus, L), not weight-scaled.
    # =====================================================================
    # Table S3 prints V1 = 0.9153 L, but the Results text states the fetal BPA
    # conjugation clearance K12*V1 = 7.0 L/h; with K12 = 0.7637 that requires
    # V1 ~ 9.15 L (an apparent decimal-point typo in Table S3). The
    # text-corroborated value is used: it also gives a total fetal BPA
    # clearance (K12+K14)*V1 ~ 27 L/h, matching the empirical 22.5 L/h (Results).
    lvol_fetal_bpa <- log(9.153)
    label("Fetal BPA central volume V1 (L)") # Results, K12*V1 = 7.0 L/h -> V1 = 9.153 L (Table S3 prints 0.9153 L; decimal typo)
    lvol_fetal_bpag <- log(1.166)
    label("Fetal BPAG central volume V2 (L)") # Table S3, V2 = 1.166 L
    lk_fetal_conjugation <- log(0.7637)
    label("Fetal BPA conjugation rate K12 (1/h)") # Table S3, K12 = 0.7637
    lk_fetal_hydrolysis_central <- log(0.0019)
    label("Fetal BPAG hydrolysis rate from the central compartment K21 (1/h)") # Table S3, K21 = 0.0019
    lk_fetal_hydrolysis_peripheral <- log(0.0019)
    label("Fetal BPAG hydrolysis rate from the peripheral compartment K31 (1/h)") # Table S3, K31 = 0.0019
    lk_fetal_bpag_peripheral <- log(0.0190)
    label("Fetal BPAG central-to-peripheral distribution rate K23 (1/h)") # Table S3, K23 = 0.0190
    lk_fetal_bpag_central <- log(0.0034)
    label("Fetal BPAG peripheral-to-central distribution rate K32 (1/h)") # Table S3, K32 = 0.0034

    # =====================================================================
    # Placental-linking parameters (estimated; Supplementary Table S3)
    # =====================================================================
    lk_fetal_to_maternal_bpa <- log(2.2218)
    label("Fetal-to-maternal BPA transfer rate K14 (1/h)") # Table S3, K14 = 2.2218
    lk_maternal_to_fetal_bpa <- log(0.0868)
    label("Maternal-to-fetal BPA transfer rate K41 (1/h)") # Table S3, K41 = 0.0868
    lk_maternal_to_fetal_conjugation <- log(0.0491)
    label("Maternal-to-fetal BPA placental first-pass conjugation rate K42 (1/h)") # Table S3, K42 = 0.0491
    lk_fetal_to_maternal_bpag <- log(0.0044)
    label("Fetal-to-maternal BPAG transfer rate K26 (1/h)") # Table S3, K26 = 0.0044

    # =====================================================================
    # Maternal structural parameters (frozen from the adult-sheep fit,
    # Supplementary Table S2). Maternal volumes are per kg (scaled by WT).
    # =====================================================================
    lvol_maternal_bpa <- fixed(log(0.8148))
    label("Maternal BPA central volume V4 (L/kg)") # Table S2, V4 = 0.8148 L/kg (frozen)
    lvol_maternal_bpag <- fixed(log(0.0945))
    label("Maternal BPAG central volume V6 (L/kg)") # Table S2, V6 = 0.0945 L/kg (frozen)
    lk_maternal_conjugation <- fixed(log(2.1533))
    label("Maternal BPA conjugation rate K46 (1/h)") # Table S2, K46 = 2.1533 (frozen)
    lk_maternal_bpag_elimination <- fixed(log(3.1394))
    label("Maternal BPAG elimination rate K60 (1/h)") # Table S2, K60 = 3.1394 (frozen)
    lk_maternal_bpag_peripheral <- fixed(log(0.7558))
    label("Maternal BPAG central-to-peripheral distribution rate K67 (1/h)") # Table S2, K67 = 0.7558 (frozen)
    lk_maternal_bpag_central <- fixed(log(0.4253))
    label("Maternal BPAG peripheral-to-central distribution rate K76 (1/h)") # Table S2, K76 = 0.4253 (frozen)
    lk_maternal_bpa_peripheral <- fixed(log(0.3279))
    label("Maternal BPA central-to-peripheral distribution rate K45 (1/h)") # Table S2, K45 = 0.3279 (frozen)
    lk_maternal_bpa_central <- fixed(log(0.6051))
    label("Maternal BPA peripheral-to-central distribution rate K54 (1/h)") # Table S2, K54 = 0.6051 (frozen)

    # =====================================================================
    # Between-subject variability (exponential, uncorrelated; Table S3).
    # omega^2 = log(1 + CV^2) from the reported CV%.
    # =====================================================================
    etalvol_fetal_bpa ~ 0.5104 # Table S3, V1 BSV CV 81.6%
    etalvol_fetal_bpag ~ 0.2493 # Table S3, V2 BSV CV 53.2%
    etalk_fetal_bpag_peripheral ~ 0.4598 # Table S3, K23 BSV CV 76.4%
    etalk_maternal_conjugation ~ 0.3802 # Table S3, K46 BSV CV 68.0%
    etalk_maternal_bpag_elimination ~ 0.3709 # Table S3, K60 BSV CV 67.0%

    # =====================================================================
    # Residual error: combined additive + proportional. The paper fit one
    # error pair per analyte (BPA, BPAG); nlmixr2 needs a separate pair per
    # endpoint, so the maternal and fetal outputs of an analyte carry the
    # same values (Table S3, non-labeled BPA and BPAG terms).
    # =====================================================================
    propSd_Cc_maternal_bpa <- 0.4004
    label("Proportional residual error for maternal BPA plasma (fraction)") # Table S3, BPAMultStdev = 40.04% CV
    addSd_Cc_maternal_bpa <- 0.0040
    label("Additive residual error for maternal BPA plasma (uM)") # Table S3, stdevBPA = 0.0040 uM
    propSd_Cc_fetal_bpa <- 0.4004
    label("Proportional residual error for fetal BPA plasma (fraction)") # Table S3, BPAMultStdev = 40.04% CV (shared BPA term)
    addSd_Cc_fetal_bpa <- 0.0040
    label("Additive residual error for fetal BPA plasma (uM)") # Table S3, stdevBPA = 0.0040 uM (shared BPA term)
    propSd_Cc_maternal_bpag <- 0.3315
    label("Proportional residual error for maternal BPAG plasma (fraction)") # Table S3, BPAGMultStdev = 33.15% CV
    addSd_Cc_maternal_bpag <- 0.0196
    label("Additive residual error for maternal BPAG plasma (uM)") # Table S3, stdevBPAG = 0.0196 uM
    propSd_Cc_fetal_bpag <- 0.3315
    label("Proportional residual error for fetal BPAG plasma (fraction)") # Table S3, BPAGMultStdev = 33.15% CV (shared BPAG term)
    addSd_Cc_fetal_bpag <- 0.0196
    label("Additive residual error for fetal BPAG plasma (uM)") # Table S3, stdevBPAG = 0.0196 uM (shared BPAG term)
  })

  model({
    # ---- individual parameters ------------------------------------------
    # Fetal (absolute volumes); maternal (per-kg volumes scaled by WT).
    vol_fetal_bpa <- exp(lvol_fetal_bpa + etalvol_fetal_bpa)
    vol_fetal_bpag <- exp(lvol_fetal_bpag + etalvol_fetal_bpag)
    vol_maternal_bpa <- exp(lvol_maternal_bpa) * WT
    vol_maternal_bpag <- exp(lvol_maternal_bpag) * WT

    k_fetal_conjugation <- exp(lk_fetal_conjugation)
    k_fetal_hydrolysis_central <- exp(lk_fetal_hydrolysis_central)
    k_fetal_hydrolysis_peripheral <- exp(lk_fetal_hydrolysis_peripheral)
    k_fetal_bpag_peripheral <- exp(lk_fetal_bpag_peripheral + etalk_fetal_bpag_peripheral)
    k_fetal_bpag_central <- exp(lk_fetal_bpag_central)

    k_fetal_to_maternal_bpa <- exp(lk_fetal_to_maternal_bpa)
    k_maternal_to_fetal_bpa <- exp(lk_maternal_to_fetal_bpa)
    k_maternal_to_fetal_conjugation <- exp(lk_maternal_to_fetal_conjugation)
    k_fetal_to_maternal_bpag <- exp(lk_fetal_to_maternal_bpag)

    k_maternal_conjugation <- exp(lk_maternal_conjugation + etalk_maternal_conjugation)
    k_maternal_bpag_elimination <- exp(lk_maternal_bpag_elimination + etalk_maternal_bpag_elimination)
    k_maternal_bpag_peripheral <- exp(lk_maternal_bpag_peripheral)
    k_maternal_bpag_central <- exp(lk_maternal_bpag_central)
    k_maternal_bpa_peripheral <- exp(lk_maternal_bpa_peripheral)
    k_maternal_bpa_central <- exp(lk_maternal_bpa_central)

    # ---- ODE system (amounts, umol) -------------------------------------
    # Fetal BPA central (1): placental exchange with mother, hydrolysis in,
    # conjugation out.
    d/dt(fetal_bpa) <-
      k_maternal_to_fetal_bpa * maternal_bpa -
      k_fetal_to_maternal_bpa * fetal_bpa +
      k_fetal_hydrolysis_central * fetal_bpag +
      k_fetal_hydrolysis_peripheral * fetal_bpag_peripheral -
      k_fetal_conjugation * fetal_bpa
    # Fetal BPAG central (2): fetal conjugation in, placental first-pass
    # conjugation in, hydrolysis out, peripheral exchange, transfer to mother.
    d/dt(fetal_bpag) <-
      k_fetal_conjugation * fetal_bpa +
      k_maternal_to_fetal_conjugation * maternal_bpa -
      k_fetal_hydrolysis_central * fetal_bpag -
      k_fetal_bpag_peripheral * fetal_bpag +
      k_fetal_bpag_central * fetal_bpag_peripheral -
      k_fetal_to_maternal_bpag * fetal_bpag
    # Fetal BPAG peripheral (3): distribution plus peripheral hydrolysis out.
    d/dt(fetal_bpag_peripheral) <-
      k_fetal_bpag_peripheral * fetal_bpag -
      k_fetal_bpag_central * fetal_bpag_peripheral -
      k_fetal_hydrolysis_peripheral * fetal_bpag_peripheral
    # Maternal BPA central (4): placental exchange, placental first-pass
    # conjugation to fetus, maternal conjugation, peripheral distribution.
    d/dt(maternal_bpa) <-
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
    # Maternal BPAG central (6): maternal conjugation in, fetal BPAG in,
    # elimination out, peripheral distribution.
    d/dt(maternal_bpag) <-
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
