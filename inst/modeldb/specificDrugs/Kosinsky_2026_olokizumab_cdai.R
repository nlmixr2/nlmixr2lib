Kosinsky_2026_olokizumab_cdai <- function() {
  description <- "Population PK/PD model of olokizumab (anti-IL-6 monoclonal antibody) on the Clinical Disease Activity Index (CDAI) in methotrexate-inadequate-responder adults with rheumatoid arthritis on background methotrexate (Kosinsky 2026, CREDO 1 and CREDO 2). Two-compartment PK with first-order SC absorption and linear clearance (Zhudenkov 2026 popPK, as reparameterized in Kosinsky 2026 Table S6) drives an indirect-response (turnover) model with Imax inhibition of the production of the square root of CDAI; the observed CDAI is the square of that state. The inhibition driver is the olokizumab concentration plus a concentration-equivalent background-methotrexate term; adalimumab 40 mg q2w + methotrexate arms replace the driver with a separate concentration-equivalent term (ADALIMUMAB = 1), fixed at 10 x IC50, and adalimumab additionally shifts the logit of Imax. The maximal inhibition rises empirically with time since the first dose, Imax / (1 + w1 * exp(-beta1 * t)). Baseline CRP acts on the baseline score and a Latin America region indicator on the logit of Imax."
  reference <- "Kosinsky Y, Zhudenkov K, Azarov I, Peskov K, Grishin S, Egorova A, Lemak M, Samsonov M. Population PK/PD Modeling and Simulation to Predict the Comparative Long-Term Efficacy of Olokizumab in Rheumatoid Arthritis Patients. J Clin Med. 2026;15(19):7660. doi:10.3390/jcm15197660. PK model from Zhudenkov K, Azarov I, Kosinsky Y, Peskov K, Grishin S, Egorova A, Lemak M, Samsonov M. Population Pharmacokinetics of Olokizumab in Healthy Volunteers and Rheumatoid Arthritis Subjects. PAGE 34 (2026), Dubrovnik, Croatia."
  vignette <- "Kosinsky_2026_olokizumab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL",
    response = "CDAI score (unitless, 0-76)"
  )

  compartmentData <- list(
    depot = list(analyte = "olokizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olokizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "olokizumab", units = "mg", specimen = "plasma", verified = TRUE),
    sqrt_cdai_ra = list(
      analyte = "square root of the CDAI score",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Power effects on CL and V1, normalized to 73 kg. The upstream popPK model normalizes each log-transformed covariate to its dataset median (Zhudenkov 2026 PAGE abstract, Methods) but does not print the medians; 73 kg is the median of the CREDO 1 + CREDO 2 PK/PD dataset (Kosinsky 2026 Table S2, Total column).",
      source_name = "BWGT (logBWGT)"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Power effect on CL normalized to 42 g/L, the CREDO 1 + CREDO 2 median (Kosinsky 2026 Table S2); see WT notes for the centering assumption.",
      source_name = "BALB (logBALB)"
    ),
    HDLC = list(
      description = "Baseline high-density lipoprotein cholesterol",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Power effect on CL normalized to 54.83 mg/dL, the CREDO 1 + CREDO 2 median (Kosinsky 2026 Table S2); see WT notes for the centering assumption.",
      source_name = "BHDLC (logBHDLC)"
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Power effect on V1 normalized to 17 U/L, the CREDO 1 + CREDO 2 median (Kosinsky 2026 Table S2); see WT notes for the centering assumption.",
      source_name = "BALT (logBALT)"
    ),
    CRP = list(
      description = "Baseline C-reactive protein (standard clinical assay); time-fixed per subject",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the square-root CDAI baseline (log-transformed covariate logBCRP on a log-normal R0), normalized to 12.5 mg/L, the CREDO 1 + CREDO 2 median (Kosinsky 2026 Table S2). The paper does not print the centering value; the median is used because the authors evaluated covariate effects relative to the median (Section 2.2) and the base-model R0 (6.21, Table S9) is unchanged by adding the covariate (6.21, Table 4), which is only true for a centered covariate.",
      source_name = "BCRP (logBCRP)"
    ),
    REGION_LATINAMERICA = list(
      description = "Study site in Latin America (1) versus elsewhere (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Eastern Europe, United States / Western Europe or Asia)",
      notes = "Paper covariate RGN2 (1 = Latin America; Kosinsky 2026 Table S2: 372 of 1314 subjects, 28.3%). Additive shift on the logit of Imax.",
      source_name = "RGN2"
    ),
    ADALIMUMAB = list(
      description = "Adalimumab 40 mg SC q2w + methotrexate treatment arm (1) versus olokizumab or placebo + methotrexate (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (olokizumab or placebo arm)",
      notes = "Selects Kosinsky 2026 Equation (2): in an adalimumab arm the inhibition driver is the concentration-equivalent term PADLM = fPADLM * IC50 instead of (DMARD + olokizumab concentration), and Imax is shifted on the logit scale (Table 4 betaImax_ADLMTRTc=1). Adalimumab PK is not modelled; adalimumab arms receive no olokizumab dose. The paper's ADLMTRTc covariate.",
      source_name = "ADLMTRTc"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1314L,
    n_studies = 2L,
    age_range = "19-88 years",
    age_median = "54 years",
    weight_range = "40-173.7 kg",
    weight_median = "73 kg",
    sex_female_pct = 79.8,
    race_ethnicity = c(White = 84.0, AmericanIndianAlaskaNative = 4.5, Asian = 4.4, Black = 1.6, Other = 5.4),
    disease_state = "Moderately to severely active rheumatoid arthritis with inadequate response to methotrexate (MTX-IR), all on background methotrexate.",
    dose_range = "Olokizumab 64 mg SC q2w or q4w, adalimumab 40 mg SC q2w, or placebo, each with methotrexate, for 24 weeks.",
    regions = "Eastern Europe 54.4%, Latin America 28.3%, United States / Western Europe 16.0%, Asia 1.3%.",
    notes = "CREDO 1 (NCT02760368, n = 258) and CREDO 2 (NCT02760407, n = 1056); analysis set 227 olokizumab q2w, 249 olokizumab q4w, 378 placebo, 460 adalimumab (Kosinsky 2026 Tables 1-2, Supplement Tables S1-S2). Median baseline CRP 12.5 mg/L, albumin 42 g/L, HDL cholesterol 54.83 mg/dL, ALT 17 U/L. The PK sub-model was estimated on a larger pooled phase I-III dataset (N = 1115, healthy volunteers and RA) and held fixed for the PK/PD fit."
  )

  paper_specific_compartments <- c("sqrt_cdai_ra")

  paper_specific_parameters <- c("lceq_mtx", "fceq_adalimumab_ic50")

  ini({
    # --- Olokizumab PK (Kosinsky 2026 Supplement Table S6, reparameterized final popPK) ---
    lka <- log(0.22); label("SC absorption rate constant ka (1/day)") # Table S6 ka = 0.22 1/d
    lvc <- 1.44; label("Central volume V1 at reference covariates (L)") # Table S6 'log(V1)' = 1.44 (V1 = 4.22 L)
    lcl <- -1.73; label("Clearance CL at reference covariates (L/day)") # Table S6 'log(CL)' = -1.73 (CL = 0.177 L/d)
    lq <- log(0.58); label("Intercompartmental clearance Q (L/day)") # Table S6 Q = 0.58 L/d
    lvp <- log(2.32); label("Peripheral volume V2 (L)") # Table S6 V2 = 2.32 L
    lfdepot <- fixed(log(0.88)); label("SC bioavailability F (fraction)") # Table S6 F = 0.88 (Fixed)

    cov_alt_vc <- -0.22; label("Power exponent of ALT/17 on V1 (unitless)") # Table S6 'betaV1_logBALT' = -0.22
    cov_wt_vc <- 1.16; label("Power exponent of WT/73 on V1 (unitless)") # Table S6 'betaV1_logBWGT' = 1.16
    cov_alb_cl <- -1.02; label("Power exponent of ALB/42 on CL (unitless)") # Table S6 'betaCl_logBALB' = -1.02
    cov_hdlc_cl <- -0.34; label("Power exponent of HDLC/54.83 on CL (unitless)") # Table S6 'betaCl_logBHDLC' = -0.34
    cov_wt_cl <- 0.49; label("Power exponent of WT/73 on CL (unitless)") # Table S6 'betaCl_logBWGT' = 0.49

    # --- CDAI turnover model on the square-root scale (Kosinsky 2026 Table 4 = Supplement Table S10, final model) ---
    lrbase <- log(6.21); label("Square root of the CDAI baseline R0 at CRP = 12.5 mg/L (unitless)") # Table 4 R0 = 6.21
    cov_crp_rbase <- 0.0204; label("Power exponent of CRP/12.5 on R0 (unitless)") # Table 4 'betaR0_logBCRP' = 0.0204
    lkout <- log(0.0911); label("CDAI turnover rate constant kout (1/day)") # Table 4 kout = 0.0911 1/d
    logitimax <- logit(0.438); label("Logit of the asymptotic maximal inhibition Imax (unitless)") # Table 4 Imax = 0.438 (logit-normal; see vignette)
    cov_adalimumab_imax <- 0.418; label("Shift in logit(Imax) for an adalimumab arm (unitless)") # Table 4 'betaImax_ADLMTRTc=1' = 0.418
    cov_region_latinamerica_imax <- 0.347; label("Shift in logit(Imax) for a Latin America site (unitless)") # Table 4 'betaImax_RGN2=1' = 0.347
    lic50 <- log(0.992); label("Olokizumab concentration at half-maximal inhibition IC50 (ug/mL)") # Table 4 IC50 = 0.992 ug/mL
    lceq_mtx <- log(2.07); label("Concentration-equivalent of the background methotrexate effect, DMARD (ug/mL)") # Table 4 DMARD = 2.07 ug/mL
    fceq_adalimumab_ic50 <- fixed(10); label("Adalimumab concentration-equivalent as a multiple of IC50, fPADLM (unitless)") # Table 4 fPADLM = 10 (no SE; fixed, Section 3.2)
    imax_onset_w <- 1.18; label("Weight w1 of the time-dependent part of Imax (unitless)") # Table 4 w1 = 1.18
    limax_onset_k <- log(0.0244); label("Rate coefficient beta1 of Imax growth (1/day)") # Table 4 beta1 = 0.0244 1/d

    # --- IIV ---
    # PK: Table S6 shares a scaled fraction of the V1 random effect with CL,
    # log(CL_i) = log(CL) + scale * eta_V1 + eta_CL, with omega_V1 = 0.72,
    # omega_CL = 0.42, scale = 0.13 (all SDs). This is the same joint distribution
    # as a correlated block: var(V1) = 0.72^2 = 0.5184;
    # cov = 0.13 * 0.72^2 = 0.067392; var(CL) = 0.42^2 + 0.13^2 * 0.72^2 = 0.185161.
    etalvc + etalcl ~ c(0.5184, 0.067392, 0.185161) # Table S6 omega_V1 0.72, omega_Cl 0.42, scale 0.13
    # PD: Table 4 omega_R0 = 0.134 and omega_Imax = 1.05 (SDs), Corr(R0, Imax) = -0.289:
    # var(R0) = 0.017956; var(logit Imax) = 1.1025; cov = -0.289 * 0.134 * 1.05 = -0.0406623.
    etalrbase + etalogitimax ~ c(0.017956, -0.0406623, 1.1025) # Table 4 omega_R0 0.134, omega_Imax 1.05, Corr -0.289

    # --- Residual error ---
    addSd <- 0.091; label("Additive residual error on olokizumab concentration (ug/mL)") # Table S6 a = 0.091 ug/mL
    propSd <- 0.23; label("Proportional residual error on olokizumab concentration (fraction)") # Table S6 b = 0.23
    # CDAI: combined error on the back-transformed CDAI scale (see vignette).
    addSd_cdai_ra <- 2.14; label("Additive residual error on CDAI (unitless)") # Table 4 a = 2.14
    propSd_cdai_ra <- 0.21; label("Proportional residual error on CDAI (fraction)") # Table 4 b = 0.21
  })

  model({
    # Individual PK parameters; continuous covariates are power functions of
    # the covariate normalized to the CREDO 1 + 2 median (log-transformed
    # covariates on log-normal parameters in Monolix).
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (ALB / 42)^cov_alb_cl * (HDLC / 54.83)^cov_hdlc_cl * (WT / 73)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (ALT / 17)^cov_alt_vc * (WT / 73)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Individual PD parameters. Imax is logit-normal: the region and adalimumab
    # shifts and the random effect add on the logit scale.
    rbase <- exp(lrbase + etalrbase) * (CRP / 12.5)^cov_crp_rbase
    kout <- exp(lkout)
    imax <- expit(logitimax + cov_region_latinamerica_imax * REGION_LATINAMERICA + cov_adalimumab_imax * ADALIMUMAB + etalogitimax)
    ic50 <- exp(lic50)
    ceq_mtx <- exp(lceq_mtx)
    ceq_adalimumab <- fceq_adalimumab_ic50 * ic50
    imax_onset_k <- exp(limax_onset_k)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)

    Cc <- central / vc

    # Kosinsky 2026 Equation (3): Imax grows from Imax / (1 + w1) at the first
    # dose (t = 0) to Imax.
    imax_eff <- imax / (1 + imax_onset_w * exp(-imax_onset_k * t))

    # Equations (1) and (2), on the square-root scale of Supplement (s6)-(s7):
    # olokizumab / placebo arms are driven by DMARD + olokizumab
    # concentration; adalimumab arms by PADLM = fPADLM * IC50 alone.
    drive <- (1 - ADALIMUMAB) * (ceq_mtx + Cc) + ADALIMUMAB * ceq_adalimumab
    inh <- imax_eff * drive / (ic50 + drive)

    sqrt_cdai_ra(0) <- rbase
    d/dt(sqrt_cdai_ra) <- kout * rbase * (1 - inh) - kout * sqrt_cdai_ra

    # Supplement Equation (s8): CDAI is the square of the modelled state.
    cdai_ra <- sqrt_cdai_ra^2

    Cc ~ add(addSd) + prop(propSd) + combined1()
    cdai_ra ~ add(addSd_cdai_ra) + prop(propSd_cdai_ra) + combined1()
  })
}
