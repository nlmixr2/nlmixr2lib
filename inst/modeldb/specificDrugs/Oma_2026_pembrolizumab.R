Oma_2026_pembrolizumab <- function() {
  description <- "One-compartment population PK model for intravenous pembrolizumab (humanized anti-PD-1 IgG4) with sigmoid time-dependent decrease in clearance and allometric body-weight scaling on clearance and volume, in 28 Norwegian adults with advanced non-small cell lung cancer on standard dosing (Oma 2026, PAGE abstract)"
  reference <- "Oma AK, Dreesen E, Hallin EI, Roblitz S, Serkland TT, Aanerud M, Tilseth RH, Skrede S. Population pharmacokinetics supports pembrolizumab de-escalation while meeting target exposure in advanced non-small cell lung cancer. PAGE 34 (2026) Abstr 12135 [www.page-meeting.org/?abstract=12135]."
  vignette <- "Oma_2026_pembrolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Pembrolizumab was measured in serum (Oma 2026 Methods: 'Serum
  # concentrations, dosing histories and clinical covariates').
  compartmentData <- list(
    central = list(analyte = "pembrolizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling (WT / 70)^0.75 on clearance and (WT / 70)^1 on volume of distribution. The abstract states that 'allometric scaling (body weight) was instead included on clearance and volume of distribution' but prints neither the exponents nor the reference weight; the theory-based exponents 0.75 / 1 and a 70 kg reference are assumed (see the vignette Errata). The cohort mean weight was 76.4 kg (SD 15.2).",
      source_name = "body weight"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Stepwise covariate modelling identified BSA as a covariate on Imax, but the authors did not retain it, choosing allometric body-weight scaling on CL and V instead 'to aid interpretability' (Oma 2026 Results). No coefficient is reported.",
      source_name = "body surface area"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    n_observations = 91L,
    weight_mean_sd = "76.4 +/- 15.2 kg",
    sex_female_pct = 43,
    disease_state = "Advanced non-small cell lung cancer receiving standard pembrolizumab therapy (prospective observational study)",
    dose_range = "Standard intravenous pembrolizumab, mostly 200 mg Q3W (n = 20); other standard regimens (e.g. 400 mg Q6W) in the remainder",
    regions = "Norway (Haukeland University Hospital, Bergen; Forde Hospital)",
    notes = "91 serum concentrations (median 4 per patient, range 1-6); 46 troughs with median 35.9 ug/mL (range 14.3-80). Covariates screened by SCM: body weight, BSA, BMI, sex, ECOG performance status, serum albumin and LDH. Age range, race and baseline laboratory values are not reported in the abstract."
  )

  ini({
    # Structural parameters for a 70 kg patient (reference weight assumed; see
    # covariateData$WT). Pembrolizumab dose in mg and volume in L give
    # concentrations in mg/L = ug/mL.
    lcl <- log(0.187); label("Initial clearance at t = 0 for a 70 kg patient (L/day)") # Oma 2026 Results: 'typical value of the initial clearance was 0.187 L/day (4% RSE)'
    lvc <- log(2.86); label("Volume of distribution for a 70 kg patient (L)") # Oma 2026 Results: 'volume of distribution was 2.86 L (5%)'

    # Sigmoid time-dependent clearance in the form of the cited Li 2017
    # pembrolizumab model (Oma 2026 reference 6, from which the Hill
    # coefficient is taken):
    #   CL(t) = CL0 * exp(Imax * t^gamma / (TI50^gamma + t^gamma))
    # with t the time since the first dose. The abstract does not print the
    # equation; the exponential form is used because the linear-fractional
    # alternative CL0 * (1 + Imax * f(t)) drives clearance negative for about
    # 10% of virtual patients under the reported Imax variability, while the
    # exponential form reproduces the six simulated 5th-percentile Cmin values
    # the abstract reports. See the vignette Errata.
    cl_time_max <- -0.614; label("Imax; maximal change in log-clearance as t >> TI50 (unitless)") # Oma 2026 Results: 'Estimated Imax ... -0.614 (12%)'
    lcl_t50 <- log(61.7); label("TI50; time since first dose to half of the maximal clearance change (day)") # Oma 2026 Results: 'TI50 ... 61.7 days (12%)'
    cl_time_hill <- fixed(3.07); label("Hill coefficient of the time-dependent clearance change (unitless)") # Oma 2026 Results: 'the Hill coefficient was fixed to 3.07[6]' (Li 2017)

    # Allometric exponents: not printed in the abstract; theory-based values
    # assumed and fixed (see covariateData$WT and the vignette Errata).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)") # assumed theory-based value; abstract states allometric scaling on CL without printing the exponent
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on volume (unitless)") # assumed theory-based value; abstract states allometric scaling on V without printing the exponent

    # IIV. Log-normal on V: omega^2 = log(1 + CV^2). Additive (normal) eta on
    # the natural-scale Imax, as in Li 2017; the reported 29.9% CV is
    # converted with the same log(1 + CV^2) rule (omega SD 0.293).
    etalvc ~ 0.04156 # Oma 2026 Results: 'Interindividual variability was 20.6% (coefficient of variation; CV) on volume of distribution'; log(1 + 0.206^2)
    etacl_time_max ~ 0.08563 # Oma 2026 Results: '29.9% on Imax'; log(1 + 0.299^2)

    propSd <- 0.106; label("Proportional residual error (fraction)") # Oma 2026 Results: 'A proportional error model (10.6%)'
  })

  model({
    # Allometric body-weight scaling (reference 70 kg).
    wt_cl <- (WT / 70)^cov_wt_cl
    wt_vc <- (WT / 70)^cov_wt_vc

    # Time-dependent clearance; t is time since the first dose (day). The
    # multiplier is 1 at t = 0 and tends to exp(Imax_i) for t >> TI50.
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_t50 <- exp(lcl_t50)
    td_cl <- exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    cl <- exp(lcl) * wt_cl * td_cl
    vc <- exp(lvc + etalvc) * wt_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
