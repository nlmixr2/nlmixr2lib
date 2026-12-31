Sun_2026_enrofloxacin_chicken <- function() {
  description <- paste(
    "Preclinical (chicken). Joint parent + metabolite population PK model for",
    "oral enrofloxacin and its active metabolite ciprofloxacin in yellow-feather",
    "roosters, fitted in Phoenix NLME (FOCE-ELS) to 44 published literature PK",
    "data sets (Sun 2026 Figure 8A, Supplementary eqs S1-S4 and Table S5).",
    "Enrofloxacin is a two-compartment model whose only elimination route is",
    "first-order conversion to ciprofloxacin (CL); the oral depot drains both",
    "into enrofloxacin central (Ka) and directly into ciprofloxacin (KCL,",
    "pre-systemic formation); ciprofloxacin is a one-compartment model",
    "eliminated by CL3. Volumes and clearances are per kg body weight, so doses",
    "are entered in mg/kg. The final model retained body weight on the",
    "ciprofloxacin volume (V2) and health status on the ciprofloxacin clearance",
    "(CL3), but neither coefficient nor any between-subject variance is",
    "published: both covariate coefficients and every eta are fixed(0), so the",
    "model gives typical-value profiles for the 55 g reference bird. The",
    "published ciprofloxacin half-life implied by CL3 / V2 is about 400 h",
    "(the paper's own NCA gives 4.5 h); see the vignette Errata before use.",
    sep = " "
  )
  reference <- paste(
    "Sun L, Zhang C, Huo M, Wang H, Pan Y, Tao Y, Huang L. (2026).",
    "Population pharmacokinetic model-based determination of enrofloxacin",
    "susceptibility breakpoints and dosing regimens for Salmonella in chickens.",
    "Poultry Science 105:107767. doi:10.1016/j.psj.2026.107767.",
    sep = " "
  )
  vignette <- "Sun_2026_enrofloxacin_chicken"
  paper_specific_parameters <- c("lk_cipro_form")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  # What each ODE state holds. Amounts are per kg body weight because Table S5
  # reports every volume and clearance per kg (unit 'mg*mL/(kg*ug)' = L/kg).
  compartmentData <- list(
    depot = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "enrofloxacin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_cipro = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Retained in the final model as a power covariate on the ciprofloxacin",
        "volume (V2): Supplementary eq S2 'tvV2*(weight/55)^dvdweight', with weight",
        "in grams centred on the 55 g data-set median (Table S3). In kg the term is",
        "(WT / 0.055)^cov_wt_vc_cipro. The exponent dvdweight is NOT reported anywhere",
        "in the paper or supplement, so it is fixed(0) here: the model is valid for",
        "the 55 g reference bird and V2 does not change with weight unless the user",
        "supplies an exponent. Data-set range 45-936.15 g.",
        sep = " "
      ),
      source_name = "weight (g)"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Salmonella-infected bird)",
      notes = paste(
        "Retained in the final model on the ciprofloxacin elimination clearance",
        "(CL3): Supplementary eq S2 'tvCL3*e^(gamma + nCL3)'. Neither the value of",
        "gamma nor which health status is the reference is reported; the effect is",
        "applied here to healthy birds (DIS_HEALTHY = 1) with infected birds as the",
        "reference because 30 of the 44 data sets were infected and the paper's own",
        "simulations are of infected chicks. gamma is fixed(0), so health status has",
        "no effect unless the user supplies a value. Data sets: 14 healthy, 30",
        "infected (Table S3).",
        sep = " "
      ),
      source_name = "health status (Healthy / Infected)"
    )
  )

  # Screened in the stepwise covariate search (Methods, 'Potential covariates
  # -- including body weight, breed, age, and health status') but not retained.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "days",
      type = "continuous",
      notes = "Screened; not retained. Data-set median 7 d, range 7-75 d (Table S3). No point estimate published."
    )
  )

  population <- list(
    species = "chicken (yellow-feather rooster)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    n_datasets = 44L,
    age_range = "7-75 days (median 7 days)",
    weight_range = "45-936.15 g (median 55 g)",
    weight_median = "55 g",
    sex_female_pct = 0,
    disease_state = "14 data sets from healthy birds and 30 from Salmonella-infected birds",
    dose_range = "Oral enrofloxacin; the doses of the 44 literature data sets are not tabulated",
    regions = "China (literature from PubMed, CNKI, Wanfang Data and Web of Science)",
    notes = paste(
      "Sun 2026 Results ('A total of 44 sets of pharmacokinetic data meeting the",
      "inclusion criteria were collected from published studies') and Table S3.",
      "The number of birds and studies behind the 44 data sets is not reported.",
      "All birds were yellow-feather roosters. The paper's own in vivo study (78",
      "infected and 78 healthy three-week-old white-feathered broilers, single 10",
      "mg/kg oral dose, Table S1) was NOT used to build the model.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Sun 2026 Table S5 (final POP-PK model).
    # Volume unit 'mg*mL/(kg*ug)' = L/kg; clearance unit 'mg*mL/(kg*ug*h)' =
    # L/h/kg.
    lka <- log(0.39); label("Absorption rate constant, depot to enrofloxacin central (1/h)") # Table S5: Ka = 0.39 1/h (CV% 29.83)
    lk_cipro_form <- log(0.59); label("Pre-systemic formation rate constant, depot to ciprofloxacin central (1/h)") # Table S5: 'KCI' = 0.59 1/h (CV% 25.36); the KCL arrow of Figure 8A
    lvc <- log(4.35); label("Enrofloxacin central volume of distribution (L/kg)") # Table S5: V = 4.35 (CV% 26.00); 'tvVPa' in eq S1
    lvp <- log(89.76); label("Enrofloxacin peripheral volume of distribution (L/kg)") # Table S5: V3 = 89.76 (CV% 21.94); paired with CL2 in eq S1
    lq <- log(1.33); label("Enrofloxacin intercompartmental clearance (L/h/kg)") # Table S5: CL2 = 1.33 (CV% 15.97)
    lcl <- log(0.33); label("Enrofloxacin clearance, all of it forming ciprofloxacin (L/h/kg)") # Table S5: CL = 0.33 (CV% 31.56); the only enrofloxacin elimination term in eq S1, and the ENR-to-CIP flux in eq S2
    lvc_cipro <- log(63.10); label("Ciprofloxacin volume of distribution for a 55 g bird (L/kg)") # Table S5: V2 = 63.10 (CV% 30.00); paired with CL3 in eq S2
    lcl_cipro <- log(0.11); label("Ciprofloxacin elimination clearance, reference (infected) bird (L/h/kg)") # Table S5: CL3 = 0.11 (CV% 117.17)

    # Covariate coefficients -- retained in the final model (Results; eq S2)
    # but not reported anywhere in the paper or supplement; fixed(0) so the
    # model reproduces the reference subject only.
    cov_wt_vc_cipro <- fixed(0); label("Power exponent of body weight on the ciprofloxacin volume; not published (unitless)") # eq S2 'dvdweight'; no value reported
    cov_dis_healthy_cl_cipro <- fixed(0); label("Log-scale health-status shift on the ciprofloxacin clearance; not published (unitless)") # eq S2 'gamma'; no value reported

    # Between-subject variability. eq S1/S2 carry exponential etas on Ka, V,
    # V3, CL2, CL, V2 and CL3, and Results report eta-shrinkage for V2, V, Ka,
    # CL, CL3 and CL2, with an estimated covariance between random effects.
    # No omega, CV or covariance value is published, so every eta is fixed(0).
    etalka ~ fixed(0)
    etalvc ~ fixed(0)
    etalvp ~ fixed(0)
    etalq ~ fixed(0)
    etalcl ~ fixed(0)
    etalvc_cipro ~ fixed(0)
    etalcl_cipro ~ fixed(0)

    # Residual error -- eqs S3/S4: multiplicative, C_obs = C * (1 + eps), one
    # each for enrofloxacin (eps_p) and ciprofloxacin (eps_m). Table S5 prints a
    # single 'Stdev' = 0.31 (CV% 3.92), applied to both analytes.
    propSd <- 0.31; label("Proportional residual error, enrofloxacin (fraction)") # Table S5: Stdev = 0.31
    propSd_cipro <- 0.31; label("Proportional residual error, ciprofloxacin (fraction)") # Table S5: Stdev = 0.31 (single printed value, shared)
  })

  model({
    # 1. Individual parameters (exponential IIV, Phoenix NLME form of eqs S1/S2).
    #    Body weight enters V2 as a power of weight / 55 g; health status enters
    #    CL3 as a log-scale shift for healthy birds.
    ka <- exp(lka + etalka)
    k_cipro_form <- exp(lk_cipro_form)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    cl <- exp(lcl + etalcl)
    vc_cipro <- exp(lvc_cipro + etalvc_cipro) * (WT / 0.055)^cov_wt_vc_cipro
    cl_cipro <- exp(lcl_cipro + cov_dis_healthy_cl_cipro * DIS_HEALTHY + etalcl_cipro)

    # 2. ODEs (Figure 8A). The oral depot drains into enrofloxacin central at ka
    #    and directly into ciprofloxacin at k_cipro_form. Enrofloxacin exchanges
    #    with its peripheral compartment through q and is cleared only by
    #    conversion to ciprofloxacin (cl); ciprofloxacin is eliminated by
    #    cl_cipro. No molecular-weight correction is applied to either
    #    conversion, as in the source.
    d/dt(depot) <- -(ka + k_cipro_form) * depot
    d/dt(central) <- ka * depot - (cl + q) / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(central_cipro) <- k_cipro_form * depot + cl / vc * central - cl_cipro / vc_cipro * central_cipro

    # 3. Observations: mg/kg divided by L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc_cipro <- central_cipro / vc_cipro

    Cc ~ prop(propSd)
    Cc_cipro ~ prop(propSd_cipro)
  })
}
