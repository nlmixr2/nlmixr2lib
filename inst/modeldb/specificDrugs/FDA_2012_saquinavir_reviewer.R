FDA_2012_saquinavir_reviewer <- function() {
  description <- paste(
    "FDA reviewer one-compartment population PK model for oral",
    "ritonavir-boosted saquinavir in HIV-1-infected adults and children 2 to",
    "5 years of age, from the FDA Office of Clinical Pharmacology pediatric",
    "review of NDA 20-628 S-034 / NDA 21-785 (Invirase, 2012). First-order",
    "absorption with a lag time; apparent clearance and volume scale with",
    "body weight (power, 40 kg reference) and with the subject's ritonavir",
    "12 h AUC (power, 8.9 mg*h/L reference). Relative bioavailability is 1",
    "for a low- or medium-fat meal and is modified by a high-fat meal and by",
    "fasting. Log-normal IIV on CL/F (correlated with V/F), V/F and ka,",
    "inter-occasion variability on CL/F and V/F, combined additive and",
    "proportional residual error. Fitted by the FDA reviewer in NONMEM 7.2;",
    "the sponsor's paediatric-only model is FDA_2012_saquinavir_sponsor."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Florian J, Wang Y, Seo S). Office of Clinical Pharmacology Review:",
    "NDA 21-785/S-034 (tablet) and NDA 20-628/S-011 (capsule), Invirase",
    "(saquinavir mesylate; Roche), pediatric submission dated 2012-06-01,",
    "signed 2012-11-29. Pediatric Clinical Pharmacology Review posted under",
    "Drugs@FDA NDA020628 (submission NDA020628 SUPPL-34, action date",
    "2012-11-30). Section 4.4.1.1 'Population PK Model for SQV', Table 13",
    "(review p. 23). Reference ID 3223120. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020628%20saquinavir%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2012_saquinavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "saquinavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "saquinavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F and V/F as power functions normalised to 40 kg",
        "(Table 13: 'Normalized bodyweight (40 kg) on clearance' = 0.69,",
        "'... on volume' = 0.46). Analysis cohort range 11-108 kg",
        "(Table 7: adults 45-108 kg, children 11-21 kg)."
      ),
      source_name = "WT"
    ),
    CONMED_RTV_AUC_12H = list(
      description = "Per-subject ritonavir AUC over the 12 h dosing interval (BID ritonavir)",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F and V/F as power functions normalised to 8.9 mg*h/L",
        "(Table 13 equations CL = TVCL*(WT/40)^0.69*(RTV AUC/8.9)^-0.89 and",
        "V = TVV*(WT/40)^0.46*(RTV AUC/8.9)^-0.72). Table 7 medians (range):",
        "adults 9.03 (1.56-22.53), children 8.84 (0.65-15.80) mg*h/L. For",
        "children the AUC from the intensive sampling day was carried to the",
        "sparse sampling days (Section 3.2.2). For simulation without",
        "observed ritonavir data, the reviewer generated it as ritonavir dose /",
        "CL/F with CL/F = 8.2 L/h * (WT/40)^0.55 and 30% IIV (Section 4.3.3.4)."
      ),
      source_name = "RTV AUC"
    ),
    FED = list(
      description = "Fed-vs-fasted dose-record indicator (1 = dose taken with a meal, 0 = fasting)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (fed; a low- or medium-fat meal is the F = 1 reference)",
      notes = paste(
        "Adult doses were taken after a meal of 20 g, 40 g or 66 g fat or",
        "fasting, depending on the study (Section 3.2.1); paediatric meals",
        "were assumed to approximate the 20 g fat meal (Section 3.2.2).",
        "Fasting (FED = 0) changes relative bioavailability by the fraction",
        "cov_fast_fdepot = -0.19 relative to a low-fat meal (Table 13). The",
        "medium-fat (40 g) meal effect, a 4% decrease, was removed from the",
        "final model, so 20 g and 40 g fat meals share F = 1."
      ),
      source_name = "food type (fasting)"
    ),
    FED_HIGHFAT = list(
      description = "High-fat-meal-at-dosing indicator (1 = 66 g fat meal)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (low- or medium-fat meal, or fasting)",
      notes = paste(
        "Table 13 'Meal with fat (relative to low fat meal)' = 1.28. Taken",
        "as a fractional change in relative bioavailability, the same form as",
        "the fasting row: F = 1 + 1.28 = 2.28 relative to a low-fat meal.",
        "Applies only to fed records (set FED = 1 when FED_HIGHFAT = 1)."
      ),
      source_name = "food type (66 g fat)"
    ),
    OCC = list(
      description = "Integer pharmacokinetic-profile occasion index, 1-6",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Adults contributed 1-6 pharmacokinetic profiles and children 1-2",
        "(Section 3.2.1); each profile is one occasion for the",
        "inter-occasion variability on CL/F and V/F. Occasions 2-6 repeat",
        "occasion 1's variance (NONMEM $OMEGA BLOCK(1) SAME analogue). Set",
        "OCC = 1 throughout for a single steady-state profile."
      ),
      source_name = "occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 61L,
    n_studies = NA_integer_,
    age_range = "2-63 years (adults 22-63, children 2-5)",
    weight_range = "11-108 kg (adults 45-108, children 11-21)",
    sex_female_pct = 29.5,
    race_ethnicity = "not reported",
    disease_state = "HIV-1 infection",
    dose_range = paste(
      "Adults: saquinavir 1000 mg (2 x 500 mg film-coated tablets) with",
      "ritonavir 100 mg BID. Children (NV20911): saquinavir 50 mg/kg BID",
      "(maximum 1000 mg) with ritonavir 3 mg/kg BID (5 to <15 kg) or",
      "2.5 mg/kg BID (15-40 kg; maximum 100 mg)."
    ),
    regions = "not reported",
    notes = paste(
      "Pooled sponsor data set (Table 7): 48 adults (1309 concentrations,",
      "1-6 steady-state profiles each; 10 female) and 13 children aged 2 to",
      "<6 years from NV20911 (134 concentrations, 1-2 profiles plus sparse",
      "samples; 8 female). Five children under 2 years were excluded. The",
      "reviewer started from the sponsor's adult model, removed its",
      "zero-order absorption component and limited covariates to ritonavir",
      "AUC and body weight (Section 4.3.3.1)."
    )
  )

  ini({
    # Table 13 (review p. 23), 'Fixed-Effects Parameters'. Typical values at
    # WT = 40 kg, ritonavir AUC = 8.9 mg*h/L and a low-fat meal.
    lcl <- log(42.5)
    label("Apparent oral clearance CL/F at 40 kg and ritonavir AUC 8.9 mg*h/L (L/h)") # Table 13: 'Typical CL (Clearance)' = 42.5 (RSE 7.6%, CI95 36.1-48.9)
    lvc <- log(106)
    label("Apparent volume of distribution V/F at 40 kg and ritonavir AUC 8.9 mg*h/L (L)") # Table 13: 'V (Central volume)' = 106 (RSE 14.9%, CI95 75.0-137.0)
    lka <- log(0.24)
    label("First-order absorption rate constant ka (1/h)") # Table 13: 'KA (Oral Absorption)' = 0.24 (RSE 8.6%, CI95 0.19-0.28)
    ltlag <- log(0.84)
    label("Absorption lag time ALAG1 (h)") # Table 13: 'ALAG1 (Time Delay)' = 0.84 (RSE 2.2%, CI95 0.81-0.88)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F1 for a low- or medium-fat meal (unitless)") # Table 13: 'F1 (Bioavailability for low or medium meal)' = 1, no RSE (fixed reference)

    cov_wt_cl <- 0.69
    label("Power exponent of body weight (WT/40) on CL/F (unitless)") # Table 13: 'Normalized bodyweight (40 kg) on clearance' = 0.69 (RSE 15.7%, CI95 0.48-0.90)
    cov_rtv_auc_12h_cl <- -0.89
    label("Power exponent of ritonavir AUC (AUC/8.9) on CL/F (unitless)") # Table 13: 'Normalized RTV AUC on clearance' = -0.89 (RSE 9.1%, CI95 -1.04 to -0.73)
    cov_wt_vc <- 0.46
    label("Power exponent of body weight (WT/40) on V/F (unitless)") # Table 13: 'Normalized bodyweight (40 kg) on volume' = 0.46 (RSE 31%, CI95 0.18-0.74)
    cov_rtv_auc_12h_vc <- -0.72
    label("Power exponent of ritonavir AUC (AUC/8.9) on V/F (unitless)") # Table 13: 'Normalized RTV AUC on volume' = -0.72 (RSE 13.1%, CI95 -0.90 to -0.54)

    cov_highfat_fdepot <- 1.28
    label("Fractional change in F1 with a high-fat meal relative to a low-fat meal (unitless)") # Table 13: 'Meal with fat (relative to low fat meal)' = 1.28 (RSE 24.5%, CI95 0.66-1.90)
    cov_fast_fdepot <- -0.19
    label("Fractional change in F1 when fasting relative to a low-fat meal (unitless)") # Table 13: 'Fasting (relative to low fat meal)' = -0.19 (RSE 65.9%, CI95 -0.44 to 0.06)

    # Table 13 'Inter-Individual Variability Parameters (CV%)', exponential
    # random effects (Section 3.2.2), omega^2 = log(1 + CV^2). The CL-V
    # covariance is Corr(CL-V) * sqrt(omega2_CL * omega2_V) =
    # 0.8 * sqrt(0.19194 * 0.10939) = 0.11592.
    etalcl + etalvc ~ c(0.19194, 0.11592, 0.10939) # Table 13: CL 46% CV (RSE 10.3%), Corr(CL-V) 0.8 (RSE 15.5%), V 34% CV (RSE 22.9%)
    etalka ~ 0.02849 # Table 13: KA 17% CV (RSE 28.9%); log(1 + 0.17^2)

    # Table 13 inter-occasion variability, one slot per pharmacokinetic
    # profile; occasions after the first repeat the variance and are fixed.
    etaiov_lcl_1 ~ 0.25588 # Table 13: 'Interoccasion variability - CL' 54% CV (RSE 9.5%); log(1 + 0.54^2)
    etaiov_lcl_2 ~ fixed(0.25588)
    etaiov_lcl_3 ~ fixed(0.25588)
    etaiov_lcl_4 ~ fixed(0.25588)
    etaiov_lcl_5 ~ fixed(0.25588)
    etaiov_lcl_6 ~ fixed(0.25588)
    etaiov_lvc_1 ~ 0.41766 # Table 13: 'Interoccasion variability - V' 72% CV (RSE 8.1%); log(1 + 0.72^2)
    etaiov_lvc_2 ~ fixed(0.41766)
    etaiov_lvc_3 ~ fixed(0.41766)
    etaiov_lvc_4 ~ fixed(0.41766)
    etaiov_lvc_5 ~ fixed(0.41766)
    etaiov_lvc_6 ~ fixed(0.41766)

    # Table 13 'Intra-Individual Variability Parameters', read as SDs (see
    # the vignette: the 2.5% RSE of the proportional term is below the
    # sqrt(2/N) floor a variance estimate from 1443 observations would have).
    addSd <- 0.011
    label("Additive residual SD (mg/L)") # Table 13: 'Additive Error' = 0.011 (RSE 117%)
    propSd <- 0.38
    label("Proportional residual SD (fraction)") # Table 13: 'Proportional Error' = 0.38 (RSE 2.5%)
  })

  model({
    # Occasion selection for the inter-occasion random effects.
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)
    occ4 <- (OCC == 4)
    occ5 <- (OCC == 5)
    occ6 <- (OCC == 6)
    iov_cl <- occ1 * etaiov_lcl_1 + occ2 * etaiov_lcl_2 + occ3 * etaiov_lcl_3 +
      occ4 * etaiov_lcl_4 + occ5 * etaiov_lcl_5 + occ6 * etaiov_lcl_6
    iov_vc <- occ1 * etaiov_lvc_1 + occ2 * etaiov_lvc_2 + occ3 * etaiov_lvc_3 +
      occ4 * etaiov_lvc_4 + occ5 * etaiov_lvc_5 + occ6 * etaiov_lvc_6

    # Table 13 covariate equations.
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 40)^cov_wt_cl *
      (CONMED_RTV_AUC_12H / 8.9)^cov_rtv_auc_12h_cl
    vc <- exp(lvc + etalvc + iov_vc) * (WT / 40)^cov_wt_vc *
      (CONMED_RTV_AUC_12H / 8.9)^cov_rtv_auc_12h_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    kel <- cl / vc

    # Food effects on relative bioavailability, fractional changes from the
    # low-fat-meal reference F1 = 1.
    fdepot <- exp(lfdepot) * (1 + cov_highfat_fdepot * FED_HIGHFAT) *
      (1 + cov_fast_fdepot * (1 - FED))

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
