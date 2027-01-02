Dosne_2022_erdafitinib <- function() {
  description <- "Three-compartment population PK and effect-compartment serum phosphate PK-PD model for oral erdafitinib in patients with cancer and healthy subjects"
  reference <- paste(
    "Dosne AG, Valade E, Stuyckens K, De Porre P, Avadhani A, O'Hagan A,",
    "Li LY, Ouellet D, Faelens R, Leirens Q, Poggesi I, Perez Ruixo JJ.",
    "Erdafitinib's effect on serum phosphate justifies its pharmacodynamically",
    "guided dosing in patients with cancer.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(5):569-580.",
    "doi:10.1002/psp4.12727.",
    "Parameter estimates from US FDA NDA 212018 Multi-disciplinary Review",
    "and Evaluation (Balversa, Reference ID 4418085, 2019), Tables 127 and 130."
  )
  vignette <- "Dosne_2022_erdafitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    FU = list(
      description = "Fraction unbound of erdafitinib in plasma",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Unitless fraction (e.g., 0.0024 for 0.24% typical cancer patient;",
        "FDA review mean 0.0032 [CV 64.0%] in cancer patients and 0.0051 [CV 39.4%]",
        "in healthy subjects; Table 126 pooled mean 0.356%, range 0.070-1.50%).",
        "Structural covariate converting total to free central concentration",
        "(Cfree = FU * Ctot)."
      ),
      source_name = "FU"
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on V2,tot/F: (AAG / 1.2)^cov_aag_vc, where 1.2 g/L is",
        "the PK dataset mean (FDA Table 126: mean 1.20 g/L, SD 0.604,",
        "range 0.249-3.15 g/L)."
      ),
      source_name = "AGP"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Proportional covariate on CLfree/F (-18.8%), V2,tot/F (-16.4%),",
        "and pre-treatment serum phosphate baseline [PO4]0 (+12.4%)."
      ),
      source_name = "SEX"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Categorized on V2,tot/F relative to 60-80 kg reference:",
        "WT < 60 kg (-9.82%, WT1-V2) and WT > 80 kg (+19.8%, WT2-V2);",
        "FDA Table 127 and p. 223."
      ),
      source_name = "WT"
    ),
    RENALIMP_MILD = list(
      description = "Mild renal impairment indicator (1 = mild, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function when both RENALIMP_MILD and RENALIMP_MOD are 0)",
      notes = paste(
        "Classification based on eGFR-MDRD (mL/min/1.73 m^2);",
        "+21.1% effect on CLfree/F (FDA Table 127, IMPREN2-CL)."
      ),
      source_name = "IMPREN2"
    ),
    RENALIMP_MOD = list(
      description = "Moderate renal impairment indicator (1 = moderate, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function when both RENALIMP_MILD and RENALIMP_MOD are 0)",
      notes = paste(
        "Classification based on eGFR-MDRD (mL/min/1.73 m^2);",
        "+21.9% effect on CLfree/F (FDA Table 127, IMPREN3-CL)."
      ),
      source_name = "IMPREN3"
    ),
    FORM_ERDAFITINIB_SOLUTION = list(
      description = "Erdafitinib oral solution formulation indicator (1 = oral solution, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (film-coated tablet when both FORM_ERDAFITINIB_SOLUTION and FORM_ERDAFITINIB_CAPSULE are 0)",
      notes = "Selects ka = 2.71 1/h and tlag = 0.198 h (FDA Table 127).",
      source_name = "solution"
    ),
    FORM_ERDAFITINIB_CAPSULE = list(
      description = "Erdafitinib oral capsule formulation indicator (1 = capsule, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (film-coated tablet when both FORM_ERDAFITINIB_SOLUTION and FORM_ERDAFITINIB_CAPSULE are 0)",
      notes = "Selects ka = 1.49 1/h and tlag = 0.244 h (FDA Table 127).",
      source_name = "capsules"
    ),
    STUDY_GAC1001 = list(
      description = "Study GAC1001 (Japanese Phase 1) indicator (1 = GAC1001, 0 = other study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-GAC1001 studies)",
      notes = "Overrides formulation-specific lag time with tlag = 0.415 h (FDA Table 127).",
      source_name = "GAC1001"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in PK full-covariate model and PD stepwise covariate analysis; not retained in final PK or PK-PD model."
    ),
    RACE = list(
      description = "Race/ethnicity",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in PK full-covariate model (Hispanic, Asian vs White) and PD covariate analysis; not retained."
    ),
    HEPIMP = list(
      description = "NCI hepatic impairment category",
      units = "(categorical)",
      type = "categorical",
      notes = "Mild hepatic impairment screened in PK full-covariate model; not statistically significant and not retained."
    ),
    HGB = list(
      description = "Baseline hemoglobin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in PD covariate analysis (Dosne 2022 Methods, Table 2); not retained."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "erdafitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "erdafitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "erdafitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "erdafitinib", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "erdafitinib", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    moderator1 = list(
      analyte = "phosphate attenuation state",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 373L,
    n_studies = 6L,
    age_range = "21-88 years",
    age_mean = "60.1 years (PK, N=373) / 61.1 years (PK-PD, N=345)",
    weight_range = "36.2-132 kg",
    weight_mean = "71.6 kg (SD 16.6 kg, PK dataset)",
    sex_female_pct = 44.9,
    race_ethnicity = c(White = 78.3, Black = 1.74, Asian = 10.7, Other = 9.28),
    disease_state = paste(
      "Patients with advanced or metastatic solid tumors including urothelial",
      "carcinoma (N = 345 in PK-PD: 44.3% urothelial, 55.7% nonurothelial,",
      "71.9% FGFR-positive) plus 28 healthy subjects in the PK dataset"
    ),
    dose_range = "0.5-12 mg PO QD continuous or 10-12 mg intermittent (7 days on / 7 days off); 10-12 mg single dose in healthy subjects",
    notes = paste(
      "PK dataset (N = 373 across 6 studies: EDI1001, EDI1002, EDI1003, EDI1005,",
      "BLC2001, GAC1001; 5060 total and 650 free plasma concentrations) summarized",
      "in FDA NDA 212018 Multi-disciplinary Review Table 126.",
      "PK-PD dataset (N = 345 cancer patients across EDI1001, BLC2001, GAC1001;",
      "4639 serum phosphate concentrations, mean baseline 3.31 mg/dL, range",
      "1.49-5.20 mg/dL, follow-up up to 104 weeks) summarized in Dosne 2022 Table 2."
    )
  )

  paper_specific_parameters <- c("pow_erdafitinib_phosphate")

  ini({
    # PK structural parameters (FDA NDA 212018 Review Table 127, Covariance matrix Estimate)
    lcl <- log(83.2); label("Apparent clearance of free erdafitinib CLfree/F (L/h)") # FDA Table 127: 83.2 L/h (RSE 5.6%)
    lvc <- log(18.9); label("Apparent central volume of total erdafitinib V2,tot/F (L)") # FDA Table 127: 18.9 L (RSE 2.8%)
    lvp <- log(2480); label("Apparent peripheral 1 volume of free erdafitinib V3/F (L)") # FDA Table 127: 2480 L (RSE 8.8%)
    lq <- log(129); label("Apparent peripheral 1 inter-compartmental clearance Q3,free/F (L/h)") # FDA Table 127: 129 L/h (RSE 26.0%)
    lvp2 <- log(767); label("Apparent peripheral 2 volume of free erdafitinib V4/F (L)") # FDA Table 127: 767 L (RSE 11.1%)
    lq2 <- log(2.72); label("Apparent peripheral 2 inter-compartmental clearance Q4,free/F (L/h)") # FDA Table 127: 2.72 L/h (RSE 22.2%)
    lka <- log(2.34); label("First-order absorption rate constant for tablets ka (1/h)") # FDA Table 127: ka tablets = 2.34 1/h (RSE 10.0%)
    lka_solution <- log(2.71); label("First-order absorption rate constant for oral solution ka (1/h)") # FDA Table 127: ka solution = 2.71 1/h (RSE 17.1%)
    lka_capsule <- log(1.49); label("First-order absorption rate constant for capsules ka (1/h)") # FDA Table 127: ka capsules = 1.49 1/h (RSE 13.1%)
    ltlag <- log(0.232); label("Absorption lag time for tablets tlag (h)") # FDA Table 127: tlag tablets = 0.232 h (RSE 1.6%)
    ltlag_solution <- log(0.198); label("Absorption lag time for oral solution tlag (h)") # FDA Table 127: tlag solution = 0.198 h (RSE 6.1%)
    ltlag_capsule <- log(0.244); label("Absorption lag time for capsules tlag (h)") # FDA Table 127: tlag capsules = 0.244 h (RSE 0.4%)
    ltlag_gac1001 <- log(0.415); label("Absorption lag time in study GAC1001 tlag (h)") # FDA Table 127: tlag GAC1001 = 0.415 h (RSE 0.4%)

    # PK covariate effects (FDA NDA 212018 Review Table 127)
    cov_aag_vc <- -0.473; label("Power exponent of AGP on V2,tot/F (unitless)") # FDA Table 127: Power AGP on V2,tot = -0.473 (RSE 9.3%)
    cov_sexf_cl <- -0.188; label("Fractional change in CLfree/F for female sex (fraction)") # FDA Table 127: SEX-CL = -18.8% (RSE 29.0%)
    cov_renalimp_mild_cl <- 0.211; label("Fractional change in CLfree/F for mild renal impairment (fraction)") # FDA Table 127: IMPREN2-CL = 21.1% (RSE 29.4%)
    cov_renalimp_mod_cl <- 0.219; label("Fractional change in CLfree/F for moderate renal impairment (fraction)") # FDA Table 127: IMPREN3-CL = 21.9% (RSE 31.6%)
    cov_wtlow_vc <- -0.0982; label("Fractional change in V2,tot/F for body weight below 60 kg (fraction)") # FDA Table 127: WT1-V2 = -9.82% (RSE 38.4%)
    cov_wthigh_vc <- 0.198; label("Fractional change in V2,tot/F for body weight above 80 kg (fraction)") # FDA Table 127: WT2-V2 = 19.8% (RSE 17.2%)
    cov_sexf_vc <- -0.164; label("Fractional change in V2,tot/F for female sex (fraction)") # FDA Table 127: SEX-V2 = -16.4% (RSE 19.5%)

    # PD structural parameters (FDA NDA 212018 Review Table 130; Dosne 2022 Eqs 1-6)
    rbase <- 3.08; label("Pre-treatment serum phosphate baseline [PO4]0 in males (mg/dL)") # FDA Table 130 & Dosne 2022 Results: 3.08 mg/dL (RSE 1.4%)
    lslope <- log(0.869); label("Initial slope of free erdafitinib effect on serum phosphate m (mg/dL/(ng/mL))") # FDA Table 130: m = 0.869 mg/dL/(ng/mL) (RSE 5.5%)
    pow_erdafitinib_phosphate <- 0.860; label("Power exponent of free erdafitinib biophase concentration on phosphate (unitless)") # FDA Table 130 & Dosne 2022 Results: gamma = 0.860 (RSE 4.7%)
    lke0 <- log(0.0199); label("Effect-compartment equilibration rate constant ke0 (1/h)") # FDA Table 130: ke0 = 0.0199 1/h (RSE 2.9%)
    lktol <- log(0.000102); label("Rate constant of time-dependent drug-effect attenuation kin (1/h)") # FDA Table 130: kin = 0.000102 1/h (RSE 1.5%)
    cov_sexf_rbase <- 0.124; label("Fractional change in pre-treatment phosphate baseline for female sex (fraction)") # FDA Table 130 & Dosne 2022 Results: +12.4% (RSE 14.8%)
    rbase_post <- 2.67; label("Post-treatment interruption serum phosphate baseline plateau [PO4]P (mg/dL)") # FDA Table 130 & Dosne 2022 Results: 2.67 mg/dL (RSE 2.1%)
    lrbase_post_kdes <- log(0.0101); label("Rate constant of post-treatment phosphate baseline decline kbase (1/h)") # FDA Table 130: kbase = 0.0101 1/h (RSE 13.0%)
    lrbase_post_tlag <- log(143); label("Post-treatment interruption lag time before phosphate baseline decline tlag (h)") # FDA Table 130: tlag = 143 h (RSE 1.0%)

    # PK inter-individual variability (FDA Table 127; exponential IIV: log(1 + CV^2))
    etalcl ~ 0.189668 # FDA Table 127: IIV CLfree/F = 45.7% CV (RSE 6.2%), log(1 + 0.457^2)
    etalvc ~ 0.051548 # FDA Table 127: IIV V2,tot/F = 23.0% CV (RSE 8.2%), log(1 + 0.230^2)
    etalvp ~ 0.743127 # FDA Table 127: IIV V3/F = 105% CV (RSE 10.6%), log(1 + 1.05^2)
    etalka ~ 0.842646 # FDA Table 127: IIV ka/F = 115% CV (RSE 10.7%), log(1 + 1.15^2)

    # PD inter-individual variability (FDA Table 130; additive for baselines, exponential for m/ke0/kin)
    etarbase ~ 0.214369 # FDA Table 130: IIV [PO4]0 = 0.463 mg/dL additive SD (RSE 6.0%), 0.463^2
    etalslope ~ 0.144304 # FDA Table 130: IIV m = 39.4% CV (RSE 7.4%), log(1 + 0.394^2)
    etalke0 + etalktol ~ c(
      0.602282, # FDA Table 130: IIV ke0 = 90.9% CV (RSE 14.6%), log(1 + 0.909^2)
      0.411033, # FDA Table 130: corr(ke0, kin) = 0.577 (RSE 15.8%), 0.577 * sqrt(0.602282 * 0.842646)
      0.842646 # FDA Table 130: IIV kin = 115% CV (RSE 12.8%), log(1 + 1.15^2)
    )
    etarbase_post ~ 0.248004 # FDA Table 130: IIV [PO4]P = 0.498 mg/dL additive SD (RSE 18.0%), 0.498^2

    # Residual unexplained variability (FDA Tables 127 and 130; additive on natural log scale)
    expSd <- 0.272; label("Log-scale residual SD for total erdafitinib plasma concentration Cc (unitless)") # FDA Table 127: RUV total = 27.2% CV (RSE 6.4%)
    expSd_Cc_unbound <- 0.0764; label("Log-scale residual SD for free erdafitinib plasma concentration Cu (unitless)") # FDA Table 127: RUV free = 7.64% CV (RSE 14.1%)
    expSd_serum_phosphorus <- 0.119; label("Log-scale residual SD for serum phosphate concentration (unitless)") # FDA Table 130 & Dosne 2022 Methods: RUV phosphate = 11.9% CV (RSE 2.7%)
  })

  model({
    # 1. Derived covariate terms and individual PK parameters
    ka_tv <- exp(lka) * (1 - FORM_ERDAFITINIB_SOLUTION - FORM_ERDAFITINIB_CAPSULE) +
      exp(lka_solution) * FORM_ERDAFITINIB_SOLUTION +
      exp(lka_capsule) * FORM_ERDAFITINIB_CAPSULE
    ka <- ka_tv * exp(etalka)

    tlag_form <- exp(ltlag) * (1 - FORM_ERDAFITINIB_SOLUTION - FORM_ERDAFITINIB_CAPSULE) +
      exp(ltlag_solution) * FORM_ERDAFITINIB_SOLUTION +
      exp(ltlag_capsule) * FORM_ERDAFITINIB_CAPSULE
    tlag <- tlag_form * (1 - STUDY_GAC1001) + exp(ltlag_gac1001) * STUDY_GAC1001

    cl <- exp(lcl + etalcl) *
      (1 + cov_sexf_cl * SEXF) *
      (1 + cov_renalimp_mild_cl * RENALIMP_MILD + cov_renalimp_mod_cl * RENALIMP_MOD)

    wt_vc <- 1
    if (WT < 60) {
      wt_vc <- 1 + cov_wtlow_vc
    }
    if (WT > 80) {
      wt_vc <- 1 + cov_wthigh_vc
    }
    vc <- exp(lvc + etalvc) * (AAG / 1.2)^cov_aag_vc * wt_vc * (1 + cov_sexf_vc * SEXF)

    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    vp2 <- exp(lvp2)
    q2 <- exp(lq2)

    # 2. Individual PD parameters
    rbase_i <- rbase * (1 + cov_sexf_rbase * SEXF) + etarbase
    rbase_post_i <- rbase_post + etarbase_post
    rbase_post_kdes <- exp(lrbase_post_kdes)
    rbase_post_tlag <- exp(lrbase_post_tlag)
    slope <- exp(lslope + etalslope)
    ke0 <- exp(lke0 + etalke0)
    ktol <- exp(lktol + etalktol)

    # 3. PK ODEs (amounts in mg, volumes in L, concentrations in mg/L internally)
    Cc_total_mgl <- central / vc
    Cc_unbound_mgl <- FU * Cc_total_mgl

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      cl * Cc_unbound_mgl -
      q * (Cc_unbound_mgl - peripheral1 / vp) -
      q2 * (Cc_unbound_mgl - peripheral2 / vp2)
    d/dt(peripheral1) <- q * (Cc_unbound_mgl - peripheral1 / vp)
    d/dt(peripheral2) <- q2 * (Cc_unbound_mgl - peripheral2 / vp2)
    alag(depot) <- tlag

    # Total and free plasma erdafitinib concentrations (ng/mL)
    Cc <- Cc_total_mgl * 1000
    Cc_unbound <- Cc_unbound_mgl * 1000

    # 4. PD ODEs: effect compartment (ng/mL) and time-dependent attenuation (unitless)
    d/dt(effect) <- ke0 * (Cc_unbound - effect)
    effect(0) <- 0

    d/dt(moderator1) <- ktol * (1 - moderator1)
    moderator1(0) <- 0

    # 5. Post-treatment phosphate baseline decline (Dosne 2022 Eqs 5-6)
    tsld <- tad(depot)
    rbase_t <- rbase_i
    if (tsld > rbase_post_tlag) {
      rbase_t <- rbase_post_i -
        (rbase_post_i - rbase_i) * exp(-rbase_post_kdes * (tsld - rbase_post_tlag))
    }

    ce_pos <- 0
    if (effect > 0) {
      ce_pos <- effect
    }
    serum_phosphorus <- rbase_t + slope * (1 - moderator1) * (ce_pos^pow_erdafitinib_phosphate)

    # 6. Observations and log-normal residual error
    Cc ~ lnorm(expSd)
    Cc_unbound ~ lnorm(expSd_Cc_unbound)
    serum_phosphorus ~ lnorm(expSd_serum_phosphorus)
  })
}
