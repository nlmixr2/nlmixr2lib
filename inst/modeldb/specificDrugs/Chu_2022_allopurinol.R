Chu_2022_allopurinol <- function() {
  description <- paste(
    "Joint parent-metabolite population PK/PD model for intravenous",
    "allopurinol, its active metabolite oxypurinol, and the purine",
    "biomarkers hypoxanthine, xanthine and uric acid in 46 neonates with",
    "hypoxic-ischemic encephalopathy (HIE) dosed on the first day of life",
    "(ALBINO PK substudy pooled with two historical cohorts; Chu 2022).",
    "PK: one-compartment allopurinol converted entirely (formation fraction",
    "fixed to 1) into a one-compartment oxypurinol, with the conversion",
    "auto-inhibited by oxypurinol (Imax fixed to 1). No covariates on PK.",
    "PD: hypoxanthine -> xanthine -> uric acid turnover chain in which both",
    "xanthine-oxidase steps are inhibited by the summed allopurinol plus",
    "oxypurinol concentration (Imax fixed to 1). Each biomarker starts at",
    "its turnover baseline plus an estimated disease-related initial excess",
    "that decays after birth. Residual errors of the two historical cohorts",
    "are inflated by study-specific factors."
  )
  reference <- paste(
    "Chu WY, Annink KV, Nijstad AL, Maiwald CA, Schroth M, el Bakkali L,",
    "van Bel F, Benders MJNL, van Weissenbruch MM, Hagen A, Franz AR,",
    "Dorlo TPC, Allegaert K, Huitema ADR; ALBINO Study Group.",
    "Pharmacokinetic/Pharmacodynamic Modelling of Allopurinol, its Active",
    "Metabolite Oxypurinol, and Biomarkers Hypoxanthine, Xanthine and Uric",
    "Acid in Hypoxic-Ischemic Encephalopathy Neonates.",
    "Clin Pharmacokinet. 2022;61(2):321-333.",
    "doi:10.1007/s40262-021-01068-0",
    sep = " "
  )
  vignette <- "Chu_2022_allopurinol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # K45 is not an estimated THETA: Eq. 5 derives its typical value from K34,
  # EBASE3 and the fixed EBASE4 (Table 3 footnote d), yet Table 3C reports an
  # IIV on it, so its eta has no `lk_urate_form` partner in ini().
  paper_specific_etas <- c("etalk_urate_form")

  # Chu 2022 Eqs. 1-3 write the biomarker ODEs directly in concentration
  # ("A(n) describes the concentration in the nth compartment"), so the three
  # turnover states hold mg/L, while the two drug states hold amounts.
  compartmentData <- list(
    central = list(analyte = "allopurinol", units = "mg", specimen = "plasma", verified = TRUE),
    central_oxy = list(analyte = "oxypurinol", units = "mg", specimen = "plasma", verified = TRUE),
    hypoxanthine = list(analyte = "hypoxanthine", units = "mg/L", specimen = "plasma", verified = TRUE),
    xanthine = list(analyte = "xanthine", units = "mg/L", specimen = "plasma", verified = TRUE),
    urate = list(analyte = "uric acid", units = "mg/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    STUDY_VANBEL_BENDERS = list(
      description = "Historical-cohort indicator: 1 = subject from van Bel 1998 or Benders 2006, 0 = ALBINO PK substudy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ALBINO PK substudy)",
      notes = "Acts on the residual error only (Chu 2022 Table 3D: residual error in a historical study 1.51-fold for allopurinol and 4.3-fold for oxypurinol relative to ALBINO). The historical cohorts measured allopurinol and oxypurinol only, so the factor never touches the biomarker outputs. Set to 0 to simulate a new population.",
      source_name = "historical study"
    )
  )

  # Screened in the covariate step (Chu 2022 Methods 'second step' and
  # Results 'PK Modelling') but not retained: no OFV improvement, so the
  # final PK model carries no covariate. Therapeutic hypothermia was also
  # tested on both clearances and not retained; it is described in
  # population$notes because no canonical column for it exists.
  covariatesDataExcluded <- list(
    WT_BIRTH = list(
      description = "Birth weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested with fixed allometric exponents (0.75 on CL, 1 on V); no OFV improvement, excluded because the data were informative only within 24 h of birth.",
      source_name = "BW"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a fixed sigmoidal maturation function (TM50 54.2 weeks, Hill 3.92, from Favie et al.); no OFV improvement.",
      source_name = "GA"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a fixed organ-recovery effect on clearance (1.23 %/h or 0.54 %/h of life); insignificant change in OFV.",
      source_name = "PNA"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested on allopurinol and oxypurinol clearance; no significant difference.",
      source_name = "sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 3L,
    age_range = "(Near-)term neonates; gestational age mean 39.2 weeks (SD 1.56). All doses given on the first day of life; sampling up to about 7 days after birth.",
    weight_range = "Birth weight mean 3452 g (SD 630).",
    sex_female_pct = 43.5,
    race_ethnicity = NA_character_,
    disease_state = "Perinatal asphyxia with early signs of evolving hypoxic-ischemic encephalopathy; 13 of 46 (28.3%, all ALBINO) treated with therapeutic hypothermia.",
    dose_range = "Intravenous allopurinol over 10-30 min. ALBINO: 20 mg/kg within 45 min of birth, plus 10 mg/kg 12 h later if treated with therapeutic hypothermia. Historical cohorts: 20 mg/kg within 4 h of birth and 20 mg/kg 12 h later.",
    regions = "The Netherlands and Germany.",
    n_observations = "192 allopurinol, 164 oxypurinol, 97 hypoxanthine, 91 xanthine and 97 uric acid plasma observations; biomarkers measured in ALBINO only.",
    notes = "Pooled ALBINO PK substudy (n = 20; NCT03162653) with the historical cohorts of van Bel 1998 (n = 11) and Benders 2006 (n = 15). Therapeutic hypothermia, sex, birth weight, gestational age and postnatal age were screened and not retained. Demographics from Chu 2022 Table 2."
  )

  ini({
    # Allopurinol (parent). Chu 2022 Table 3A; no body-size scaling.
    lcl <- log(0.83); label("Allopurinol clearance to oxypurinol, uninhibited (L/h)") # Table 3A: CL1 = 0.83 L/h (95% CI 0.62-1.09)
    lvc <- log(2.43); label("Allopurinol volume of distribution (L)") # Table 3A: V1 = 2.43 L (95% CI 2.25-2.63)

    # Oxypurinol (metabolite), relative to the formation fraction
    # (Table 3 footnote a).
    lcl_oxy <- log(0.26); label("Oxypurinol clearance relative to fm (L/h)") # Table 3A: CL2 = 0.26 L/h (95% CI 0.23-0.3)
    lvc_oxy <- log(11); label("Oxypurinol volume of distribution relative to fm (L)") # Table 3A: V2 = 11 L (95% CI 9.9-12.2)
    fm <- fixed(1); label("Fraction of allopurinol converted to oxypurinol (unitless)") # Methods: fm 'fixed to 1, assuming a complete conversion'

    # Auto-inhibition of allopurinol metabolism, driven by oxypurinol alone.
    lic50_oxy <- log(2); label("Oxypurinol concentration at half-maximal auto-inhibition of allopurinol conversion (mg/L)") # Table 3A: IC50auto = 2 mg/L (95% CI 1.1-3.2)
    limax_oxy <- fixed(log(1)); label("Maximum auto-inhibition of allopurinol conversion (fraction)") # Table 3A: Emaxauto = 1, footnote b 'fixed to 1 assuming full inhibition'

    # Xanthine-oxidase inhibition by allopurinol + oxypurinol (EFF).
    lic50 <- log(0.36); label("Summed allopurinol + oxypurinol concentration at half-maximal XO inhibition (mg/L)") # Table 3B: IC50 = 0.36 mg/L (95% CI 0.31-0.42)
    limax <- fixed(log(1)); label("Maximum XO inhibition (fraction)") # Table 3B: Emax = 1, footnote b 'fixed to 1 assuming full inhibition'

    # Purine turnover chain (Eqs. 1-6). EBASE4 is fixed; K45 and EBASE5 are
    # derived from the others by Eqs. 5-6 (Table 3 footnote d).
    lrbase_hypoxanthine <- log(0.036); label("Hypoxanthine turnover baseline EBASE3 (mg/L)") # Table 3B: EBASE3 = 0.036 mg/L (95% CI 0.029-0.043)
    lrbase_xanthine <- fixed(log(0.1)); label("Xanthine turnover baseline EBASE4 (mg/L)") # Table 3B: EBASE4 = 0.1 mg/L, footnote c 'fixed based on the concentration-time curve (Fig. 2)'
    lk_xanthine_form <- log(15.9); label("Hypoxanthine-to-xanthine conversion rate constant K34 (1/h)") # Table 3B: K34 = 15.9 (95% CI 11.8-19.6); printed unit 'mg/L x h' is a typo for 1/h
    lkout_urate <- log(0.035); label("Uric acid elimination rate constant Kout5 (1/h)") # Table 3B: Kout5 = 0.035 (95% CI 0.031-0.039); Discussion '0.035 h-1'

    lrexcess_hypoxanthine <- log(2.17); label("Disease-related initial excess of hypoxanthine Init3D (mg/L)") # Table 3B: Init3D = 2.17 mg/L (95% CI 1.57-2.92)
    lrexcess_xanthine <- log(1.61); label("Disease-related initial excess of xanthine Init4D (mg/L)") # Table 3B: Init4D = 1.61 mg/L (95% CI 1.34-1.94)
    lrexcess_urate <- log(52.5); label("Disease-related initial excess of uric acid Init5D (mg/L)") # Table 3B: Init5D = 52.5 mg/L (95% CI 47.9-57.9)

    # IIV, Table 3C (%CV) and 3E (correlations); omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.611^2) # Table 3C: IIV CL1 61.1%
    etalvc ~ log(1 + 0.254^2) # Table 3C: IIV V1 25.4%
    etalvc_oxy ~ log(1 + 0.339^2) # Table 3C: IIV V2 33.9%
    # Block CL2 / K45 / Kout5; covariance = r * sqrt(var_i * var_j).
    # r(CL2, Kout5) = 0.90, r(K45, CL2) = 0.75, r(K45, Kout5) = 0.76.
    etalcl_oxy + etalk_urate_form + etalkout_urate ~ c(
      log(1 + 0.39^2),
      0.75 * sqrt(log(1 + 0.39^2) * log(1 + 0.35^2)), log(1 + 0.35^2),
      0.90 * sqrt(log(1 + 0.39^2) * log(1 + 0.265^2)), 0.76 * sqrt(log(1 + 0.35^2) * log(1 + 0.265^2)), log(1 + 0.265^2)
    ) # Table 3C: CL2 39.0%, K45 35%, Kout5 26.5%; Table 3E correlations
    etalk_xanthine_form ~ log(1 + 0.195^2) # Table 3C: IIV K34 19.5%
    etalrexcess_hypoxanthine ~ log(1 + 0.778^2) # Table 3C: IIV Init3D 77.8%
    etalrexcess_urate ~ log(1 + 0.326^2) # Table 3C: IIV Init5D 32.6%

    # Residual error, Table 3D.
    propSd <- 0.293; label("Allopurinol proportional residual SD (fraction)") # Table 3D: allopurinol proportional error 29.3%
    addSd <- fixed(0.05); label("Allopurinol additive residual SD (mg/L)") # Table 3D: allopurinol additive error 0.05 mg/L; Results: fixed to LLOQ/2
    addSd_oxy <- 0.61; label("Oxypurinol additive residual SD (mg/L)") # Table 3D: oxypurinol additive error 0.61 mg/L (95% CI 0.53-0.69)
    e_study_vanbel_benders_ruv <- 1.51; label("Allopurinol residual SD multiplier in the historical cohorts (unitless)") # Table 3D: 1.51 (95% CI 1.23-1.85)
    e_study_vanbel_benders_ruv_oxy <- 4.3; label("Oxypurinol residual SD multiplier in the historical cohorts (unitless)") # Table 3D: 4.3 (95% CI 3.5-5.2)
    propSd_hypoxanthine <- 0.915; label("Hypoxanthine proportional residual SD (fraction)") # Table 3D: hypoxanthine proportional error 91.5%
    propSd_xanthine <- 0.357; label("Xanthine proportional residual SD (fraction)") # Table 3D: xanthine proportional error 35.7%
    propSd_urate <- 0.102; label("Uric acid proportional residual SD (fraction)") # Table 3D: uric acid proportional error 10.2%
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    cl_oxy <- exp(lcl_oxy + etalcl_oxy)
    vc_oxy <- exp(lvc_oxy + etalvc_oxy)
    ic50_oxy <- exp(lic50_oxy)
    imax_oxy <- exp(limax_oxy)
    ic50 <- exp(lic50)
    imax <- exp(limax)

    Cc <- central / vc
    Cc_oxy <- central_oxy / vc_oxy

    # Oxypurinol auto-inhibits the allopurinol -> oxypurinol conversion.
    autoi <- imax_oxy * Cc_oxy / (ic50_oxy + Cc_oxy)
    d/dt(central) <- -cl * (1 - autoi) * Cc
    d/dt(central_oxy) <- fm * cl * (1 - autoi) * Cc - cl_oxy * Cc_oxy

    # Xanthine-oxidase activity remaining under inhibition by the summed
    # parent + metabolite concentration (EFF of Eqs. 1-3).
    ctot <- Cc + Cc_oxy
    eff <- 1 - imax * ctot / (ic50 + ctot)

    # Turnover rate constants. K45 is pinned by Eq. 5 at the typical values
    # (K34 * EBASE3 / EBASE4 = 15.9 * 0.036 / 0.1 = 5.72 1/h, Table 3B) and
    # carries its own eta; kin3 follows Eq. 4.
    rbase_hypoxanthine <- exp(lrbase_hypoxanthine)
    rbase_xanthine_typ <- exp(lrbase_xanthine)
    k_xanthine_form <- exp(lk_xanthine_form + etalk_xanthine_form)
    k_urate_form <- exp(lk_xanthine_form) * rbase_hypoxanthine / rbase_xanthine_typ * exp(etalk_urate_form)
    kout_urate <- exp(lkout_urate + etalkout_urate)
    kin_hypoxanthine <- rbase_hypoxanthine * k_xanthine_form

    # Individual turnover baselines, Eqs. 4-6.
    rbase_xanthine <- k_xanthine_form * rbase_hypoxanthine / k_urate_form
    rbase_urate <- k_urate_form * rbase_xanthine / kout_urate

    d/dt(hypoxanthine) <- kin_hypoxanthine - k_xanthine_form * hypoxanthine * eff
    d/dt(xanthine) <- k_xanthine_form * hypoxanthine * eff - k_urate_form * xanthine * eff
    d/dt(urate) <- k_urate_form * xanthine * eff - kout_urate * urate

    # Eq. 11: initial condition = turnover baseline + disease-related excess.
    rexcess_hypoxanthine <- exp(lrexcess_hypoxanthine + etalrexcess_hypoxanthine)
    rexcess_xanthine <- exp(lrexcess_xanthine)
    rexcess_urate <- exp(lrexcess_urate + etalrexcess_urate)
    hypoxanthine(0) <- rbase_hypoxanthine + rexcess_hypoxanthine
    xanthine(0) <- rbase_xanthine + rexcess_xanthine
    urate(0) <- rbase_urate + rexcess_urate

    ruv_fac <- e_study_vanbel_benders_ruv^STUDY_VANBEL_BENDERS
    ruv_fac_oxy <- e_study_vanbel_benders_ruv_oxy^STUDY_VANBEL_BENDERS
    propSd_i <- propSd * ruv_fac
    addSd_i <- addSd * ruv_fac
    addSd_oxy_i <- addSd_oxy * ruv_fac_oxy

    Cc ~ add(addSd_i) + prop(propSd_i)
    Cc_oxy ~ add(addSd_oxy_i)
    hypoxanthine ~ prop(propSd_hypoxanthine)
    xanthine ~ prop(propSd_xanthine)
    urate ~ prop(propSd_urate)
  })
}
