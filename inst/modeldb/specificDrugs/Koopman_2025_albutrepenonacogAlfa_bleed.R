Koopman_2025_albutrepenonacogAlfa_bleed <- function() {
  description <- paste(
    "Repeated time-to-event (RTTE) model for all bleeds in children,",
    "adolescents and adults with severe hemophilia B on intravenous",
    "albutrepenonacog alfa (rIX-FP, Idelvion) prophylaxis (Koopman 2025,",
    "Table 3 'All bleeds'). Constant (exponential) baseline hazard lambda =",
    "7.34 bleeds/year at zero FIX activity with log-normal IIV (182% CV) and",
    "Imax inhibition by central-compartment FIX activity (IC50 = 12.0 IU/dL):",
    "h_i(t) = lambda * (1 - C_i(t) / (C_i(t) + IC50)) * exp(eta_i). Successive",
    "bleeds are independent (no Markov term). FIX activity C_i(t) (including",
    "the Eq. 1 endogenous baseline) is driven by the embedded two-compartment",
    "PopPK model of the same paper. The cumulative hazard is an ODE state and",
    "the survivor function is exposed. Sister models from the same paper:",
    "modellib('Koopman_2025_albutrepenonacogAlfa') (PopPK),",
    "modellib('Koopman_2025_albutrepenonacogAlfa_bleed_damageCausing') and",
    "modellib('Koopman_2025_albutrepenonacogAlfa_bleed_nuisance').",
    sep = " "
  )
  reference <- paste(
    "Koopman SF, Cnossen MH, Mathot RAA; the OPTI-CLOT study group and SYMPHONY",
    "consortium. Relationship between Dose, Factor IX Activity Levels and",
    "Bleeding Probability for rIX-FP Prophylaxis in Hemophilia B: A Repeated",
    "Time-to-Event Analysis. Clin Pharmacol Ther. 2025;118(4):831-840.",
    "doi:10.1002/cpt.3724. PMID:40386832. PMCID:PMC12439015.",
    "RTTE all-bleeds estimates in Table 3 and hazard in Equation 2;",
    "embedded PopPK estimates in Table 2 and Equation 1.",
    "Sister PopPK model: modellib('Koopman_2025_albutrepenonacogAlfa').",
    sep = " "
  )
  vignette <- "Koopman_2025_albutrepenonacogAlfa"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")

  # Equation 1 models endogenous baseline FIX activity without trainable
  # parameters as BASE_i = 2 / (1 + exp(-eta_i * 1.55)) with eta_i ~ N(0, 1).
  paper_specific_etas <- "etarbase"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Acts on the EMBEDDED PopPK model only (power exponents 0.588 on CL and shared 0.780 on V1 and V2, centred at 70 kg; Table 2), and thereby on the bleeding hazard through FIX activity. Body weight was also screened as a direct covariate on the bleeding hazard and was not significant (Methods/Results, Repeated time-to-event model). Cohort median 64.0 kg (range 11-130 kg; Table 1).",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at study inclusion",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a covariate on the bleeding hazard and not significant (Methods/Results, Repeated time-to-event model). Median 26 years (range 1-61; Table 1)."
    ),
    ABR_PRESTUDY = list(
      description = "Pre-study annual bleeding rate",
      units = "bleeds/year",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a covariate on the bleeding hazard and not significant (Methods/Results, Repeated time-to-event model). Median 3 bleeds/year (range 0-50; Table 1)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "albutrepenonacog alfa (FIX activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "albutrepenonacog alfa (FIX activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "Cumulative hazard of any bleed",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 5L,
    age_range = "1-61 years",
    age_median = "26 years",
    weight_range = "11-130 kg",
    weight_median = "64.0 kg",
    sex_female_pct = NULL,
    race_ethnicity = NULL,
    disease_state = "Severe hemophilia B (endogenous FIX activity <= 2 IU/dL) on intravenous rIX-FP prophylaxis.",
    dose_range = "Intravenous rIX-FP prophylaxis: median weekly dose 38.0 IU/kg (range 6.5-71.4 IU/kg; Table 1).",
    regions = "Europe 63%, Middle East 16%, Asia 9%, North America 6%, Oceania 4%, Africa 2% (Table 1).",
    bleeding_summary = "514 bleeds (306 [60%] damage-causing, 208 [40%] nuisance; 46% joint, 52% trauma-related, 39% spontaneous) over median follow-up 416 days (range 6-1,233); 31/114 (27%) patients without bleeding; median 3 bleeds/patient (range 0-33); median during-study ABR 3 (range 0-52) (Table 1).",
    notes = "Pooled from five clinical trials (CSL654_2001, CSL654_2004, CSL654_3001, CSL654_3002, CSL654_3003). Sequential PK-RTTE analysis in NONMEM 7.4.1: empirical Bayes estimates from the Table 2 PopPK model drove central-compartment FIX activity in the RTTE model; right censoring applied at the end of each individual observation period. Location of treatment centre was also screened on the bleeding hazard and was not significant."
  )

  ini({
    # ------------------------------------------------------------------
    # Embedded PopPK -- identical to modellib('Koopman_2025_albutrepenonacogAlfa')
    # (Table 2 and Eq. 1). PK residual error is not part of the RTTE model.
    # ------------------------------------------------------------------
    lcl <- log(0.509); label("Clearance at the 70 kg reference (dL/h)")                    # Table 2: CL = 0.509 dL/h (RSE 2%)
    lvc <- log(60.0);  label("Central volume of distribution at the 70 kg reference (dL)") # Table 2: V1 = 60.0 dL (RSE 3%)
    lq  <- log(0.354); label("Intercompartmental clearance (dL/h)")                        # Table 2: Q = 0.354 dL/h (RSE 19%)
    lvp <- log(33.3);  label("Peripheral volume of distribution at the 70 kg reference (dL)") # Table 2: V2 = 33.3 dL (RSE 12%)
    cov_wt_cl    <- 0.588; label("Power exponent of (WT / 70) on CL (unitless)")             # Table 2: WT exponent on CL = 0.588 (RSE 5%)
    cov_wt_vc_vp <- 0.780; label("Shared power exponent of (WT / 70) on V1 and V2 (unitless)") # Table 2: WT exponent on V1 (and V2) = 0.780 (RSE 4%)

    etalcl + etalvc + etalvp ~ c(
      0.034011,
      0.021842, 0.037696,
      fixed(0), 0.098692, 0.993406
    ) # Table 2: IIV CL 18.6%, V1 19.6%, V2 130.4%; corr CL-V1 61%, corr V1-V2 51%
    etarbase ~ fixed(1) # Eq. 1 and Figure S1: eta_i ~ N(0, 1), no trainable parameters

    # ------------------------------------------------------------------
    # RTTE -- Table 3 'All bleeds' and Eq. 2. Scale lambda is stored in
    # the published 1/year units and converted to 1/h inside model() by
    # dividing by 8760 (24 * 365 h/year) to match the PK time unit (h).
    # ------------------------------------------------------------------
    lhaz_rate <- log(7.34); label("Baseline exponential hazard of any bleed at zero FIX activity, lambda (1/year)") # Table 3 'All bleeds': Scale, lambda = 7.34 year^-1 (RSE 24%)
    lic50    <- log(12.0); label("Central FIX activity halving the all-bleed hazard, IC50 (IU/dL)")                # Table 3 'All bleeds': IC50 = 12.0 IU/dL (RSE 30%)

    # IIV on bleeding hazard (Table 3 'All bleeds': 182 CV%, RSE 10%, Shr 20%).
    # Log-normal variance omega^2 = log(1.82^2 + 1) = 1.461493 (Table 2 note a).
    etalhaz_rate ~ 1.461493 # Table 3 'All bleeds': IIV Hazard = 182 CV% (RSE 10%) [Shr 20%]; log(1.82^2 + 1)

    # The source fits the RTTE survival likelihood directly, so there is no
    # observation-error model to translate. This placeholder additive residual
    # on the survivor function lets nlmixr2 accept the model for forward
    # simulation; it is not paper-derived.
    addSd <- fixed(0.001); label("Placeholder additive residual error on the survivor-function output sur; not paper-derived (unitless)")
  })

  model({
    # --- embedded PopPK -------------------------------------------------
    ws <- WT / 70
    cl <- exp(lcl + etalcl) * ws^cov_wt_cl
    vc <- exp(lvc + etalvc) * ws^cov_wt_vc_vp
    q  <- exp(lq)
    vp <- exp(lvp + etalvp) * ws^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Central-compartment FIX activity including endogenous baseline (Eq. 1).
    rbase <- 2 / (1 + exp(-1.55 * etarbase))
    Cc    <- central / vc + rbase

    # --- bleeding hazard (Eq. 2) ----------------------------------------
    lam  <- exp(lhaz_rate + etalhaz_rate)
    ic50 <- exp(lic50)

    # Convert instantaneous hazard from 1/year to 1/h to match PK time (h).
    hazard_year <- lam * (1 - Cc / (Cc + ic50))
    hazard      <- hazard_year / 8760

    d/dt(cumhaz) <- hazard
    cumhaz(0)    <- 0

    # Probability of no bleed since the start of the integration window (Eq. 6,
    # Supplementary Methods).
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
