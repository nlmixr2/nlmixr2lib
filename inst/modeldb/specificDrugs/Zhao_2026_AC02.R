Zhao_2026_AC02 <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for AC02 (a synthetic",
    "Asn25->Asp25 analog of human ACTH1-39 for infantile spasms) coupled to an",
    "indirect-response stimulation-of-production PD model for baseline-adjusted",
    "plasma free cortisol in healthy adult volunteers (Zhao 2026). Fitted in",
    "Monolix 24R1 (SAEM) to pooled single-ascending-dose (0.02-0.16 mg/kg)",
    "and multiple-ascending-dose (0.04 and 0.08 mg/kg once daily for 5 days)",
    "2-hour intravenous infusion data from 52 AC02-treated subjects. Typical",
    "structural PK/PD parameters and eta shrinkages are published in Table S6,",
    "while IIV variances and residual-error parameters are not reported and",
    "are held at zero.",
    sep = " "
  )
  reference <- paste(
    "Zhao S, Wu B, Shen H, Zhou Q, Cheng M, Shu C, Ding L.",
    "Pharmacokinetics, Pharmacodynamics and Immunogenicity of AC02, a Novel",
    "Synthetic Derivate Peptide of Human Adrenocorticotropic Hormone for",
    "Infantile Spasms. Pharmaceutics. 2026;18(7):860.",
    "doi:10.3390/pharmaceutics18070860. PMID: 42514938. PMCID: PMC13414577.",
    "Model structure: Section 2.5 (Equation 3) and Figure S1; parameter",
    "estimates: Supplementary Table S6.",
    sep = " "
  )
  vignette <- "Zhao_2026_AC02"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "AC02",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "free cortisol (baseline-adjusted)",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    age_range = "18-44 years (full trial n = 74; AC02 cohort means 26.9-37.2 years)",
    weight_range = "AC02 cohort means 60.6-69.3 kg (overall weighted mean 65.2 kg)",
    bmi_range = "18.9-25.8 kg/m^2 (full trial n = 74)",
    sex_female_pct = 19.2,
    disease_state = "Healthy adult volunteers (intended indication: infantile spasms)",
    dose_range = paste(
      "0.02, 0.04, 0.08, and 0.16 mg/kg single 2-h IV infusion (SAD, n = 32);",
      "0.04 and 0.08 mg/kg once daily 2-h IV infusion for 5 days (MAD, n = 20)"
    ),
    regions = "China (Shandong Provincial Qianfoshan Hospital, Jinan)",
    notes = paste(
      "Single-center randomized double-blind placebo- and positive-controlled",
      "Phase 1 trial enrolling 74 healthy volunteers total (61 male, 13 female;",
      "Supplementary Table S2), including 12 placebo and 10 porcine ACTH1-39",
      "positive-control subjects. The population PK/PD model was developed on",
      "the 52 AC02-treated subjects (42 male, 10 female) from the SAD (n = 32)",
      "and MAD (n = 20) cohorts (Section 2.5 and Section 3.6). Doses were",
      "administered per kg body weight (0.02-0.16 mg/kg; ~1.3-10.5 mg per",
      "subject), while the population PK model uses unscaled typical V and CL.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Supplementary Table S6 ('Typical Values (RSE%)').
    # One-compartment IV infusion model with linear elimination (Section 2.5).
    lcl <- log(22.48); label("Systemic clearance of AC02 CL (L/h)") # Table S6 'Cl(L/h)' = 22.48 (RSE 3.53%)
    lvc <- log(3.92); label("Central volume of distribution of AC02 V (L)") # Table S6 'V(L)' = 3.92 (RSE 2.96%)

    # Structural PD parameters -- Supplementary Table S6 and Section 2.5 (Eq. 3).
    # Monolix 24R1 built-in indirect-response stimulation-of-production model:
    #   kin = rbase * kout, effect(0) = rbase,
    #   d/dt(effect) = kin * (1 + emax * Cc^hill / (ec50^hill + Cc^hill)) - kout * effect.
    # Note on Table S6 units and Eq. 3: Table S6 lists R0 = 0.32 (unitless in
    # table; ng/mL in model) and prints Emax(ng/mL) = 103.58, while Eq. 3 omits
    # the '1 +' baseline term. Quantitative verification against Figure S1(C)
    # confirms Monolix evaluated the standard turnover form above with
    # dimensionless fractional Emax = 103.58: baseline predictions sit at
    # 0.32 ng/mL, stimulated predictions reach ~33.0 ng/mL (~R0*(1+Emax)), and
    # intermediate timepoints (0.5, 1, 1.5, 2, 3, 6 h) match the vertical
    # population-prediction columns of Figure S1(C). EC50 is converted from
    # 0.55 pg/mL (Table S6) to 0.00055 ng/mL to match Cc in ng/mL.
    lrbase <- log(0.32); label("Baseline-adjusted free cortisol steady-state level R0 (ng/mL)") # Table S6 'R0' = 0.32 (RSE 14.73%)
    lkout <- log(1.29); label("First-order elimination rate constant of free cortisol Kout (1/h)") # Table S6 'Kout(1/h)' = 1.29 (RSE 4.71%)
    lemax <- log(103.58); label("Maximum fractional stimulation of free cortisol production Emax (unitless)") # Table S6 'Emax(ng/mL)' = 103.58 (RSE 14.89%); dimensionless in Monolix turnover ODE
    lec50 <- log(0.00055); label("AC02 plasma concentration at half-maximal stimulation EC50 (ng/mL)") # Table S6 'EC50(pg/mL)' = 0.55 (RSE 79.08%); 0.55 pg/mL = 0.00055 ng/mL
    hill <- fixed(1); label("Hill coefficient gamma (unitless)") # Section 2.5: gamma fixed to 1 in the model

    # Between-subject variability -- Table S6 reports shrinkage (%) for all six
    # estimated parameters (confirming random effects were estimated in Monolix),
    # but the IIV variances/SDs are not reported anywhere in the paper or
    # supplement. Held at zero rather than inventing variances; see vignette Errata.
    etalcl ~ fixed(0) # Table S6 'Cl(L/h)' shrinkage = 2.9%; IIV variance not reported
    etalvc ~ fixed(0) # Table S6 'V(L)' shrinkage = 13.11%; IIV variance not reported
    etalrbase ~ fixed(0) # Table S6 'R0' shrinkage = 21.62%; IIV variance not reported
    etalkout ~ fixed(0) # Table S6 'Kout(1/h)' shrinkage = 39.92%; IIV variance not reported
    etalemax ~ fixed(0) # Table S6 'Emax(ng/mL)' shrinkage = 28.18%; IIV variance not reported
    etalec50 ~ fixed(0) # Table S6 'EC50(pg/mL)' shrinkage = 26.67%; IIV variance not reported

    # Residual unexplained variability -- neither the error model structure nor
    # residual-error parameter estimates are reported in the paper or supplement.
    # Held at zero; see vignette Errata.
    propSd <- fixed(0); label("Proportional residual error on plasma AC02; not reported in source (fraction)") # not reported in paper or supplement
    propSd_effect <- fixed(0); label("Proportional residual error on baseline-adjusted free cortisol; not reported in source (fraction)") # not reported in paper or supplement
  })

  model({
    # 1. Individual PK and PD parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout + etalkout)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    # 2. Micro-constants and turnover production rate
    kel <- cl / vc
    kin <- rbase * kout

    # 3. PK ODE (IV infusion into central; dose in mg, V in L -> Cc in ng/mL)
    d/dt(central) <- -kel * central
    Cc <- 1000 * central / vc

    # 4. Indirect-response PD ODE for baseline-adjusted free cortisol (ng/mL)
    # Guard against tiny negative integration noise past washout
    cc_pos <- max(Cc, 0)
    stim <- emax * cc_pos^hill / (ec50^hill + cc_pos^hill)
    d/dt(effect) <- kin * (1 + stim) - kout * effect
    effect(0) <- rbase

    # 5. Observations and residual error
    Cc ~ prop(propSd)
    effect ~ prop(propSd_effect)
  })
}
