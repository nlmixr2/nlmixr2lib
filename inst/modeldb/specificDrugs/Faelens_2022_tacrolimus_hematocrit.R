Faelens_2022_tacrolimus_hematocrit <- function() {
  description <- paste(
    "Joint hematocrit-standardised population PK and hematocrit time-course",
    "model for oral tacrolimus in de novo adult kidney transplant recipients",
    "during days 0-14 after transplantation (Faelens 2022 'joint model').",
    "One-compartment disposition with first-order absorption (ka fixed at",
    "4.5 1/h) of the hematocrit-standardised concentration; time-dependent",
    "apparent clearance CL0/F * (1 - exp(log(0.5) / T50 * TSFD)); the",
    "whole-blood concentration is the standardised concentration times",
    "hct / 0.45. Hematocrit (volume fraction) falls from its baseline as",
    "base - Emax * TSFD / (ET50 + TSFD). TSFD is the time since the first",
    "tacrolimus dose. Lognormal IIV on all six parameters with correlations",
    "V/F-CL0/F, T50-hct baseline, T50-hct ET50 and hct baseline-hct ET50;",
    "proportional residual error on both outputs."
  )
  reference <- paste(
    "Faelens R, Luyckx N, Kuypers D, Bouillon T, Annaert P (2022).",
    "Predicting model-informed precision dosing: A test-case in tacrolimus",
    "dose adaptation for kidney transplant recipients.",
    "CPT Pharmacometrics Syst Pharmacol 11(3):348-361.",
    "doi:10.1002/psp4.12758."
  )
  vignette <- "Faelens_2022_tacrolimus"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL whole-blood tacrolimus (Cc); hematocrit (hct) is a unitless volume FRACTION, 0-1"
  )

  paper_specific_parameters <- c("let50_hct")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    # Holds the amount behind the hematocrit-standardised (45%) whole-blood
    # concentration; Cc rescales it to the subject's own hematocrit.
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    HCT = list(
      description = "Hematocrit",
      units = "% (volume fraction times 100)",
      type = "continuous",
      notes = paste(
        "Not a covariate in this model: hematocrit is a second modelled",
        "OUTPUT (hct, a fraction) so that future hematocrit can be",
        "predicted during precision dosing. The authors moved to the joint",
        "model because carrying the last observed hematocrit forward biased",
        "prospective predictions (Results 'Predictive performance')."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 315L,
    n_studies = 1L,
    age_range = "adults (median age 56.2 years)",
    weight_range = "33.5-125 kg (Discussion)",
    disease_state = "De novo kidney allograft recipients transplanted 2004-2014, standard-of-care tacrolimus dosing targeting troughs of 12-15 ng/mL",
    dose_range = "Oral loading dose then daily (Advagraf) or twice-daily (Prograft) doses adapted by transplant physicians",
    regions = "Belgium (UZ Leuven)",
    sampling_design = "Routine whole-blood trough concentrations and hematocrit measurements on days 0-14 after transplantation",
    notes = "Retrospective cohort of Vanhove et al. (Br J Clin Pharmacol 2017) repurposed for modelling."
  )

  ini({
    # Faelens 2022 Table 1, 'Joint model' column (OFV 1594.6, includes
    # hematocrit observations); Supplementary GOF document, model 011.
    lka <- fixed(log(4.5)); label("Absorption rate constant ka (1/h)") # Table 1: Ka 4.5 /h, fix
    lcl <- log(17.8); label("Asymptotic apparent clearance CL0/F of the hematocrit-standardised concentration (L/h)") # Table 1 joint model: CL0 17.8 L/h (RSE 2.5%)
    lvc <- log(562); label("Apparent volume of distribution V/F of the hematocrit-standardised concentration (L)") # Table 1 joint model: V 562 L (RSE 2.9%)
    lcl_t50 <- log(19.5); label("Time to 50% of maximum clearance, T50 (h)") # Table 1 joint model: T50 19.5 h (RSE 6.7%)

    lrbase_hct <- log(0.467); label("Hematocrit at the first dose (fraction)") # Table 1 joint model: Hct baseline 0.467 (RSE 0.49%); printed unit '%' but the value is a fraction (Monolix init 0.45)
    lemax_hct <- log(0.188); label("Maximum fall in hematocrit (fraction)") # Table 1 joint model: Hct Emax 0.188 (RSE 0.71%)
    let50_hct <- log(1.23); label("Time to half of the maximum hematocrit fall (h)") # Table 1 joint model: Hct T50 1.23 h (RSE 20%)

    # IIV variance = log(1 + CV)^2 (Table 1 footnote: CV% = exp(omega) - 1);
    # covariance = rho * omega_i * omega_j.
    etalvc + etalcl ~ c(
      0.205771,
      0.139622, 0.185316
    ) # Table 1 joint model: V 57.4%, CL0 53.8%, corr V-CL0 0.715
    etalcl_t50 + etalrbase_hct + etalet50_hct ~ c(
      0.737300,
      -0.023467, 0.005311,
      0.898102, -0.105192, 4.375895
    ) # Table 1 joint model: T50 136%, Hct baseline 7.56%, Hct T50 710%; corr T50-HctBaseline -0.375, corr T50-HctT50 0.5, corr HctT50-HctBaseline -0.69
    etalemax_hct ~ 0.003073 # Table 1 joint model: Hct Emax 5.7% -> log(1.057)^2

    propSd <- 0.183; label("Proportional residual error on whole-blood tacrolimus (fraction)") # Table 1 joint model: proportional 0.183 (RSE 1.3%)
    propSd_hct <- fixed(0); label("Proportional residual error on hematocrit; not reported (fraction)") # Not reported in Table 1 or the supplements (estimated in Monolix as b1); fixed to 0 here
  })
  model({
    # Supplementary Monolix model: TSFD = t - FirstDose. tafd() is NA until
    # the first dose; 0 there keeps the ODE right-hand side finite (CL/F is
    # 0 at TSFD = 0 and nothing is absorbed before the first dose).
    tsfd <- tafd()
    if (is.na(tsfd)) {
      tsfd <- 0
    }

    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    cl_t50 <- exp(lcl_t50 + etalcl_t50)
    cl <- exp(lcl + etalcl) * (1 - exp(log(0.5) / cl_t50 * tsfd))
    kel <- cl / vc

    rbase_hct <- exp(lrbase_hct + etalrbase_hct)
    emax_hct <- exp(lemax_hct + etalemax_hct)
    et50_hct <- exp(let50_hct + etalet50_hct)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Eq. 3
    hct <- rbase_hct - emax_hct * tsfd / (et50_hct + tsfd)

    # Eqs. 1-2 with the concentration-dependent binding removed (R = 1):
    # Cwb = Cstd * Hct / 0.45 (Monolix: Ccnorm = Cc * 1000 * Hc / 0.45)
    Cstd <- central / vc * 1000
    Cc <- Cstd * hct / 0.45

    Cc ~ prop(propSd)
    hct ~ prop(propSd_hct)
  })
}
