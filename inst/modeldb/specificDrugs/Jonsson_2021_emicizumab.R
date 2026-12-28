Jonsson_2021_emicizumab <- function() {
  description <- "Exposure-bleeding count model for emicizumab, a bispecific anti-FIXa/FX humanized monoclonal antibody, in persons with hemophilia A with or without factor VIII inhibitors (Jonsson 2021; pooled Japanese phase I/II, HAVEN 1-4 and a non-intervention study). The daily treated-bleed count follows a generalized Poisson distribution whose rate is the individual baseline daily bleed count (log-normal IIV) reduced by an inhibitory Emax (Imax fixed to 1) function of the daily emicizumab plasma concentration, with ongoing factor VIII prophylaxis acting additively to the emicizumab effect. Emicizumab concentrations come from the upstream one-compartment SC population PK model of Retout 2020 (modellib('Retout_2020_emicizumab')), carried here with its published values fixed."
  reference <- paste(
    "Jonsson F, Schmitt C, Petry C, Mercier F, Frey N, Retout S.",
    "Exposure-Bleeding Count Modeling of Emicizumab for the Prophylaxis of",
    "Bleeding in Persons with Hemophilia A with/Without Inhibitors Against",
    "Factor VIII. Clin Pharmacokinet. 2021;60(7):931-941.",
    "doi:10.1007/s40262-021-01006-0.",
    "PK model from Retout S, Schmitt C, Petry C, Mercier F, Frey N. Population",
    "Pharmacokinetic Analysis and Exploratory Exposure-Bleeding Rate",
    "Relationship of Emicizumab in Adult and Pediatric Persons with Hemophilia A.",
    "Clin Pharmacokinet. 2020;59(12):1611-1625. doi:10.1007/s40262-020-00904-z;",
    "see modellib('Retout_2020_emicizumab').",
    sep = " "
  )
  vignette <- "Jonsson_2021_emicizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "PK covariate only (upstream Retout 2020 model): power effect on CL/F (exponent 0.911) and V/F (exponent 1.00) normalized to 70 kg. Body weight was also screened on the exposure-response parameters and not retained (Jonsson 2021 Section 2.3.3 and Results). Exposure-response population median 68.5 kg, range 9.5-156 kg (Jonsson 2021 Table 1).",
      source_name = "BW"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "PK covariate only (upstream Retout 2020 model): CL/F multiplied by (1 - 0.0157 * (ALB - 45)). Not reported in Jonsson 2021 Table 1; Retout 2020 Table 2 gives a median of 45.0 g/L.",
      source_name = "ALB"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "PK covariate only (upstream Retout 2020 model): apparent bioavailability F = 1 for AGE <= 30 years, else 1 - 0.00651 * (AGE - 30). Exposure-response population median 29 years, range 1.22-77 years (Jonsson 2021 Table 1).",
      source_name = "AGE"
    ),
    RACE_BLACK = list(
      description = "Black race indicator: 1 = Black, 0 = any other race.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = "PK covariate only (upstream Retout 2020 model): V/F multiplied by (1 - 0.215 * BLK). Ethnicity (Asian/white/black/other) was also screened on the exposure-response parameters and not retained (Jonsson 2021 Section 2.3.3).",
      source_name = "BLK"
    ),
    CONMED_FVIII = list(
      description = "Ongoing factor VIII prophylaxis indicator on the day of the record: 1 = FVIII prophylaxis given that day, 0 = no FVIII prophylaxis (episodic FVIII given only to treat a bleed does not count).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no FVIII prophylaxis)",
      notes = "Time-varying. Jonsson 2021 Eq. 5 term PLX(i,t): 'the status of ongoing/no use of FVIII treatment at time t for individual i, taking the value 1 on days where FVIII treatment was given, 0 otherwise'. Applies to PwHA without FVIII inhibitors: FVIII prophylaxis was allowed only during the non-intervention periods and the first week of emicizumab treatment (Section 2.3.3 and ESM 'Possible impact of FVIII prophylaxis'). Included a priori, adapted from the earlier emicizumab exposure-RTTE model (Results 3.3).",
      source_name = "PLX"
    )
  )

  covariatesDataExcluded <- list(
    FVIII_INH = list(
      description = "Factor VIII inhibitor status (1 = with FVIII inhibitors)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (without FVIII inhibitors)",
      notes = "Screened on the exposure-response parameters and not retained ('None of the covariates tested was found to be significant', Jonsson 2021 Results 3.3). 227/445 (51%) had FVIII inhibitors (Table 1)."
    ),
    DOSE_REGIMEN = list(
      description = "Emicizumab maintenance dosing regimen (QW, Q2W or Q4W)",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened on IC50 and not retained: 'no statistically significant effect of treatment under Q2W and Q4W regimens was found on IC50' (Jonsson 2021 Discussion). Other screened and not retained covariates: prior prophylaxis with bypassing agents, FIX and FX antigen at baseline, baseline ABR in the 6 months before enrollment (Section 2.3.3)."
    )
  )

  paper_specific_parameters <- c("dispersion_gp")

  compartmentData <- list(
    depot = list(analyte = "emicizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "emicizumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 445L,
    n_emicizumab_treated = 385L,
    n_studies = 6L,
    age_range = "1.22-77 years",
    age_median = "29 years",
    weight_range = "9.5-156 kg",
    weight_median = "68.5 kg",
    fviii_inhibitor_pct = 51.0,
    disease_state = "Hemophilia A with (227/445) or without (218/445) factor VIII inhibitors; pediatric (HAVEN 2), adolescent and adult persons with hemophilia A (PwHA). Treated bleeds only.",
    dose_range = "Subcutaneous emicizumab: 3 mg/kg QW for 4 weeks then 1.5 mg/kg QW, 3 mg/kg Q2W or 6 mg/kg Q4W (HAVEN 1-4); 6 mg/kg Q4W without loading (HAVEN 4 run-in); 1 mg/kg then 0.3 mg/kg QW, 3 mg/kg then 1 mg/kg QW, or 3 mg/kg QW (Japanese phase I/II); non-intervention study and pre-emicizumab periods with no emicizumab.",
    regions = "Multinational (HAVEN 1-4, non-intervention study) and Japan (phase I/II).",
    studies = "Japanese phase I/II (JapicCTI-121934 / JapicCTI-132195, n = 16), HAVEN 1 (NCT02622321, n = 109), non-intervention study (NCT02476942, n = 60 plus 64 who later entered HAVEN 1), HAVEN 2 (NCT02795767, n = 61), HAVEN 3 (NCT02847637, n = 151), HAVEN 4 (NCT03020160, n = 48).",
    notes = "Demographics from Jonsson 2021 Table 1. Median non-intervention ABR 9.03 (range 0-97); median intervention duration 210 days (range 0-1570). Sex is not tabulated (hemophilia A is X-linked; the cohort is expected to be male). Daily emicizumab concentrations were predicted every 24 h from individual post-hoc estimates of the Retout 2020 PK model."
  )

  ini({
    # ---- Upstream PK (Retout 2020 Table 4 final model), fixed ----
    # Jonsson 2021 Section 2.2: concentrations 'were derived using recorded
    # dosing, covariate, and individual post-hoc PK estimates' from the
    # previously developed population PK model [29] (Retout 2020). The PK
    # values below are Retout 2020's final estimates, fixed because they were
    # not re-estimated in the exposure-response analysis.
    lka <- fixed(log(0.536)); label("First-order SC absorption rate constant ka (1/day)") # Retout 2020 Table 4: KA = 0.536 1/day
    lcl <- fixed(log(0.272)); label("Apparent clearance CL/F (L/day)") # Retout 2020 Table 4: CL/F = 0.272 L/day
    lvc <- fixed(log(10.4)); label("Apparent volume of distribution V/F (L)") # Retout 2020 Table 4: V/F = 10.4 L
    cov_wt_cl <- fixed(0.911); label("Power exponent of (WT/70) on CL/F (unitless)") # Retout 2020 Table 4: Effect of BW on CL/F = 0.911
    cov_alb_cl <- fixed(0.0157); label("Fractional decrease in CL/F per g/L of albumin above 45 g/L (1/(g/L))") # Retout 2020 Table 4: Effect of ALB on CL/F = 1.57e-2; sign from Retout 2020 Section 3.1 '(1 - 0.0157 x (ALB - 45))'
    cov_wt_vc <- fixed(1.00); label("Power exponent of (WT/70) on V/F (unitless)") # Retout 2020 Table 4: Effect of BW on V/F = 1.00
    cov_race_black_vc <- fixed(-0.215); label("Fractional change in V/F for Black race (unitless)") # Retout 2020 Table 4: Effect of Black on V/F = -0.215
    cov_age_fdepot <- fixed(0.00651); label("Fractional decrease in bioavailability F per year of age above 30 years (1/year)") # Retout 2020 Table 4: Effect of AGE>30 years on F = 6.51e-3; sign from Retout 2020 Section 3.1 'F = 1 - 0.00651 x (AGE - 30)'

    # ---- Exposure-response model (Jonsson 2021 Table 2) ----
    lrbase <- log(0.0238); label("Baseline expected daily bleed count lambda0 without emicizumab or FVIII prophylaxis (events/day)") # Jonsson 2021 Table 2: lambda0 = 0.0238 event/day (95% CI 0.0206-0.0270)
    lic50 <- log(3.58); label("Emicizumab concentration reducing the daily bleed rate by half, IC50 (ug/mL)") # Jonsson 2021 Table 2: IC50 = 3.58 ug/mL (95% CI 3.03-4.14)
    imax <- fixed(1); label("Maximum fractional inhibition of the daily bleed rate, Imax (unitless)") # Jonsson 2021 Results 3.3: 'Imax relationship ... with Imax fixed to 1'
    cov_conmed_fviii_rbase <- 0.811; label("Effect of ongoing FVIII prophylaxis, added to the emicizumab effect term in the inhibition of the daily bleed rate (unitless)") # Jonsson 2021 Table 2: theta_PLX = 0.811 (95% CI 0.757-0.865)
    dispersion_gp <- 0.0244; label("Dispersion factor delta of the generalized Poisson distribution (unitless)") # Jonsson 2021 Table 2: delta = 0.0244 (95% CI 0.0164-0.0324)

    # ---- Upstream PK between-person variability (Retout 2020 Table 4), fixed ----
    # omega^2 = log(1 + CV^2); cov = r * sqrt(omega_i^2 * omega_j^2).
    #   CL/F CV 28.7% -> 0.079152; V/F CV 25.9% -> 0.064927; KA CV 72.5% -> 0.422404
    #   r(CL/F, V/F) = 0.217 -> 0.015556; r(CL/F, KA) = -0.341 -> -0.062352;
    #   r(V/F, KA) not reported -> 0.
    etalcl + etalvc + etalka ~ fixed(c(
      0.079152,
      0.015556, 0.064927,
      -0.062352, 0, 0.422404
    )) # Retout 2020 Table 4: BPV CL/F 28.7%, V/F 25.9%, KA 72.5% CV; correlations CL/F-V/F 0.217, CL/F-KA -0.341

    # ---- Exposure-response IIV (Jonsson 2021 Table 2) ----
    etalrbase ~ 1.73 # Jonsson 2021 Table 2: omega^2, variance of lambda = 1.73 (95% CI 1.37-2.09); Eq. 1 lambda0,i = lambda0 * exp(eta_i)

    # ---- Upstream PK residual error (Retout 2020 Table 4), fixed ----
    addSd <- fixed(0.025); label("Additive residual error on emicizumab concentration (ug/mL)") # Retout 2020 Table 4: sigma1 (additive) = 0.025 ug/mL Fix
    propSd <- fixed(0.146); label("Proportional residual error on emicizumab concentration (fraction)") # Retout 2020 Table 4: sigma2 (proportional) = 14.6%
  })

  model({
    # ---- Upstream PK (Retout 2020 Section 3.1 equations) ----
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 - cov_alb_cl * (ALB - 45))
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (1 + cov_race_black_vc * RACE_BLACK)
    fdepot <- 1 - cov_age_fdepot * (AGE > 30) * (AGE - 30)
    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # mg / L = ug/mL
    Cc <- central / vc

    # ---- Exposure-response (Jonsson 2021 Eqs. 1, 5 and 6) ----
    # Eq. 1: individual baseline daily bleed count.
    rbase <- exp(lrbase + etalrbase)
    ic50 <- exp(lic50)
    # Eq. 5: E = C / IC50; lambda = lambda0 * (1 - Imax * (E + PLX * theta) /
    # (1 + E + PLX * theta)). With Imax = 1 this is lambda0 / (1 + E +
    # PLX * theta): theta_PLX = 0.811 gives 1 - 1 / 1.811 = 44.8% reduction,
    # the '44.7% reduction in bleeding hazard' of Results 3.3.
    eff_emi <- Cc / ic50
    inh_term <- eff_emi + CONMED_FVIII * cov_conmed_fviii_rbase
    lambda <- rbase * (1 - imax * inh_term / (1 + inh_term))

    # Mean and variance of the generalized Poisson count (Consul form of
    # Eq. 6): mean = lambda / (1 - delta), variance = lambda / (1 - delta)^3.
    bleed_mean <- lambda / (1 - dispersion_gp)

    # Eq. 6: P(Y = y) = lambda * (lambda + y * delta)^(y - 1) *
    # exp(-lambda - y * delta) / y!, with y the observed daily treated-bleed
    # count supplied as DV on daily observation records.
    ll_bleed_count <- log(lambda) + (DV - 1) * log(lambda + DV * dispersion_gp) - lambda - DV * dispersion_gp - lgamma(DV + 1)
    ll(bleed_count) ~ ll_bleed_count

    Cc ~ add(addSd) + prop(propSd)
  })
}
