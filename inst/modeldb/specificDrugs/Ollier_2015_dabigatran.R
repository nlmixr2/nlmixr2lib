Ollier_2015_dabigatran <- function() {
  description <- paste(
    "One-compartment population PK/PD model for oral dabigatran etexilate",
    "(150 mg single dose) in healthy male volunteers, with an inverse-Gaussian",
    "absorption input and a linear direct-effect relationship between dabigatran",
    "plasma concentration and the Hemoclot plasma-diluted thrombin time (Ollier",
    "2015). Because the drug has no intravenous reference data, the disposition",
    "parameters were estimated under lognormal priors from literature IV data.",
    "Absorption is highly variable: a between-subject model mixture (BSMM) with",
    "interoccasion variability clusters each PK profile (subject x period) into a",
    "normal-absorption class, whose bioavailability FN follows a generalised",
    "logit-normal distribution bounded between 2% and 100%, or a poor-absorption",
    "class, whose bioavailability FL follows a generalised logit-normal",
    "distribution bounded between 0% and 2%; 30% of profiles are poor-absorption.",
    "The two classes share the same CV, MAT, V and Cl. Proton pump inhibitor",
    "(rabeprazole, omeprazole) coadministration and all clinical covariates were",
    "non-significant and are not in the final model."
  )
  reference <- paste(
    "Ollier E, Hodin S, Basset T, Accassat S, Bertoletti L, Mismetti P,",
    "Delavenne X. In vitro and in vivo evaluation of drug-drug interaction",
    "between dabigatran and proton pump inhibitors.",
    "Fundam Clin Pharmacol. 2015;29(6):604-614. doi:10.1111/fcp.12154.",
    "Structural model from the Subjects/Methods equations (p. 607) and the",
    "parameter estimates from Table II (p. 610).",
    sep = " "
  )
  vignette <- "Ollier_2015_dabigatran"
  # Dose of dabigatran etexilate in mg; the bioavailability F folds in both the
  # prodrug-to-dabigatran conversion and the absorbed fraction, so central
  # carries mg of dabigatran. central / vc is then mg/L; the x1000 reports
  # ng/mL, the units of the plasma assay (Methods 'Sample collection and
  # analysis', LLOQ 2 ug/L). The PD output is the Hemoclot diluted thrombin
  # time in seconds.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "dabigatran etexilate", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    MIX_LOW_BIOAVAILABILITY = list(
      description = paste(
        "Per-occasion latent between-subject-model-mixture (BSMM) class",
        "indicator for dabigatran absorption: 1 = poor-absorption /",
        "low-bioavailability class (FL on 0-2%), 0 = normal-absorption",
        "reference class (FN on 2-100%).",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal-absorption class)",
      source_name = "BSMM latent class",
      notes = paste(
        "Not a measured covariate: the class is the per-profile posterior",
        "assignment from the MONOLIX BSMM (Results 'Population PK/PD model',",
        "p. 609). MONOLIX cannot combine a distribution mixture with IOV, so",
        "the two absorption groups were encoded as a between-subject model",
        "mixture evaluated per PK profile (subject x treatment period), and",
        "Figure 5 shows four of nine subjects switching class across their",
        "three periods. Time-varying per occasion. 30% of the PK profiles were",
        "clustered in the poor-absorption group (Results p. 609; Discussion",
        "p. 612 '30% of PK profiles classified in the poor absorption group').",
        "For population simulation draw MIX_LOW_BIOAVAILABILITY ~ Bernoulli(0.30)",
        "per occasion; set it to 0 for a typical normal-absorption profile and",
        "to 1 for a poor-absorption profile.",
        sep = " "
      )
    ),
    OCC = list(
      description = "Dose occasion (treatment period) index for the interoccasion variability on the normal-absorption bioavailability and on the mean absorption time.",
      units = "(categorical)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax",
        "'etaiov_logitfdepot_normabs ~ ... | OCC' and",
        "'etaiov_lmat_invgauss ~ ... | OCC', not by a model() expression. Each",
        "subject received DE on three randomised treatment periods (DE alone,",
        "DE + rabeprazole, DE + omeprazole) separated by a washout of at least",
        "six days (Methods 'Study design'; Figure S1), so OCC = 1, 2, 3 indexes",
        "the period. rxode2 draws the occasion effects only when at least one",
        "subject has two or more OCC levels. Units: integer.",
        sep = " "
      ),
      source_name = "treatment period"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as a continuous covariate and not retained (Results p. 609, 'None of the continuous (weight, body mass index, creatinine clearance) ... covariates tested was associated with a significant decrease in the objective function'). Median 73 kg, range 60-83 kg (Results 'Population description')."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested as a continuous covariate and not retained (Results p. 609)."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Tested as a continuous covariate and not retained (Results p. 609). Median plasma creatinine 82 uM, range 64-95 uM (Results 'Population description')."
    ),
    GASTRIN = list(
      description = "Baseline plasma gastrin concentration",
      units = "ng/L",
      type = "continuous",
      notes = "Gastrin, and the gastrin-by-treatment interaction, were tested on the absorption parameters and did not improve the objective function (Results p. 609). Median gastrin 22 ng/L, range 10-55 ng/L."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor (rabeprazole 20 mg or omeprazole 20 mg once daily)",
      units = "(categorical)",
      type = "categorical",
      notes = "PPI treatment was tested as a categorical covariate on FN and gave a statistically non-significant decrease in the objective function (dOFV = 0.1; LRT P = 0.99), corresponding to an increase in normal-group bioavailability from 4.86% without PPI to 5.03% with rabeprazole and 5.44% with omeprazole (Results 'Test of interaction', p. 611). Not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    n_administrations = 27L,
    age_range = "19-30 years",
    age_median = "23 years",
    weight_range = "60-83 kg",
    weight_median = "73 kg",
    sex_female_pct = 0,
    disease_state = "healthy male Caucasian volunteers",
    dose_range = "dabigatran etexilate (Pradaxa) 150 mg single oral dose per treatment period",
    regions = "France (CHU Saint-Etienne)",
    notes = paste(
      "Single-centre, randomised, open-label study with an incomplete Latin",
      "square design (Methods 'Study design'). Nine healthy male Caucasian",
      "volunteers each received a 150 mg oral DE dose on three treatment",
      "periods (DE alone, DE + rabeprazole 20 mg/day x5 days, DE + omeprazole",
      "20 mg/day x5 days), giving 27 PK/PD profiles. Blood sampled at 0, 0.25,",
      "0.5, 1, 1.5, 2, 3, 6, 8, 10 and 23.5 h after DE. Dabigatran plasma",
      "concentration by LC-MS/MS (LLOQ 2 ug/L); anticoagulant effect by",
      "Hemoclot plasma-diluted thrombin time. Median height 184 cm.",
      sep = " "
    )
  )

  ini({
    # ---- Absorption: inverse-Gaussian input (Methods eq., p. 607; Table II) ----
    # The two mixture classes share CV, MAT, V and Cl and differ only in the
    # bioavailability F (Results p. 609). Both class bioavailabilities follow a
    # generalised logit-normal distribution (Mead 1965) over a bounded interval:
    # FN over (0.02, 1.00) and FL over (0, 0.02), so FN = 0.02 + 0.98 * expit(.)
    # and FL = 0.02 * expit(.). The normal-class typical value (0.0565) matches
    # the Discussion's 5.65% and the poor-class typical value (0.0114) the 1.14%.
    # logit((0.0565 - 0.02) / 0.98) = logit(0.037245) = -3.2518.
    logitfdepot_normabs <- -3.2518
    label("Generalised-logit location of the normal-absorption bioavailability FN, bounded between 2 and 100 percent (unitless)") # Table II FN = 0.0565 (10% RSE); 0.02 + 0.98*expit(-3.2518) = 0.0565
    lfdepot_poorabs <- fixed(log(0.0114))
    label("Poor-absorption bioavailability FL (fraction)") # Table II FL = 0.0114 (6% RSE); no IOV, held
    lmat_invgauss <- log(1.04)
    label("Mean absorption time MAT of the inverse-Gaussian input (h)") # Table II MAT = 1.04 h (8% RSE)
    lcv_invgauss <- fixed(log(0.329))
    label("Relative dispersion CV of the inverse-Gaussian input; squared in the density (unitless)") # Table II CV = 0.329 (4% RSE); no IIV/IOV, held

    # ---- Disposition (Table II; priors from Weiss 2012 / Blech 2008 IV data) ----
    lcl <- log(13.7)
    label("Dabigatran clearance Cl (L/h)") # Table II Cl = 13.7 L/h (10% RSE)
    lvc <- fixed(log(69.5))
    label("Dabigatran volume of distribution V (L)") # Table II V = 69.5 L (6% RSE); no IIV/IOV, held

    # ---- Pharmacodynamics: linear direct effect on diluted thrombin time ----
    lrbase <- log(33.1)
    label("Baseline Hemoclot diluted thrombin time E0 (s)") # Table II E0 = 33.1 s (<1% RSE)
    lslope <- log(0.115)
    label("Linear slope EDIR of diluted thrombin time on dabigatran concentration (s*mL/ng)") # Table II EDIR = 0.115 s per ng/mL (3% RSE)

    # ---- Interindividual variability (Table II interpatient column) ----
    etalcl ~ 0.024336 # Table II Cl IIV 0.156 (32% RSE); variance 0.156^2
    etalslope ~ 0.0049 # Table II EDIR IIV 0.07 (31% RSE); variance 0.07^2

    # ---- Interoccasion variability (Table II interoccasion column, | OCC) ----
    # FN carries its IOV on the generalised-logit scale; MAT on the log scale.
    etaiov_logitfdepot_normabs ~ 0.334084 | OCC # Table II FN IOV 0.578 (19% RSE); variance 0.578^2
    etaiov_lmat_invgauss ~ 0.0625 | OCC # Table II MAT IOV 0.25 (15% RSE); variance 0.25^2

    # ---- Residual error (Table II; combined for PK, proportional for PD) ----
    addSd <- 2.09
    label("Additive residual error on dabigatran concentration (ng/mL)") # Table II sigma PK,additive = 2.09 ng/mL (11% RSE)
    propSd <- 0.105
    label("Proportional residual error on dabigatran concentration (fraction)") # Table II sigma PK,proportional = 0.105 (7% RSE)
    propSd_dTT <- 0.0227
    label("Proportional residual error on diluted thrombin time (fraction)") # Table II sigma PD,proportional = 0.0227 (4% RSE)
  })

  model({
    # Normal-absorption bioavailability FN: generalised logit-normal on
    # (0.02, 1.00); the IOV eta acts on the generalised-logit scale.
    fn <- 0.02 + 0.98 * expit(logitfdepot_normabs + etaiov_logitfdepot_normabs)
    # Poor-absorption bioavailability FL: generalised logit-normal on (0, 0.02)
    # in the paper, but with no random effect the typical value 0.0114 stands,
    # well inside the bound, so it is kept as a plain log-scale fraction.
    fl <- exp(lfdepot_poorabs)
    # BSMM class selection: MIX_LOW_BIOAVAILABILITY = 1 picks the poor class.
    f_bioavail <- (1 - MIX_LOW_BIOAVAILABILITY) * fn + MIX_LOW_BIOAVAILABILITY * fl

    mat_invgauss <- exp(lmat_invgauss + etaiov_lmat_invgauss)
    cv_invgauss <- exp(lcv_invgauss)

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    kel <- cl / vc

    rbase <- exp(lrbase)
    slope <- exp(lslope + etalslope)

    # Inverse-Gaussian absorption input (Methods eq., p. 607):
    #   IG(t) = Dose * F * sqrt(MAT / (2 pi CV^2 t^3)) *
    #           exp(-(t - MAT)^2 / (2 CV^2 MAT t))
    # delivered straight into central as a time-dependent rate. tad(depot) is
    # the time after the dose and podo(depot) the dose amount; both are NA
    # before any dose and the density is singular at tad = 0, so the input is
    # zeroed there. Depleting depot by the same rate conserves mass: depot
    # retains the non-bioavailable fraction Dose * (1 - F).
    tad_de <- tad(depot)
    if (is.na(tad_de)) {
      tad_de <- 0
    }
    dose_de <- podo(depot)
    if (is.na(dose_de)) {
      dose_de <- 0
    }
    input_invgauss <- 0
    if (tad_de > 0) {
      input_invgauss <- dose_de * f_bioavail *
        sqrt(mat_invgauss / (2 * pi * cv_invgauss^2 * tad_de^3)) *
        exp(-(tad_de - mat_invgauss)^2 / (2 * cv_invgauss^2 * mat_invgauss * tad_de))
    }

    d/dt(depot) <- -input_invgauss
    d/dt(central) <- input_invgauss - kel * central

    # Dabigatran plasma concentration (ng/mL): central is mg, vc is L.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)

    # Linear direct effect on the Hemoclot diluted thrombin time (s).
    dTT <- rbase + slope * Cc
    dTT ~ prop(propSd_dTT)
  })
}
