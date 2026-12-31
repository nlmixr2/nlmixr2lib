Cao_2021_covid19_ivdm <- function() {
  description <- paste(
    "Immune-viral dynamics model (IVDM) of nasal / nasopharyngeal SARS-CoV-2",
    "viral load in untreated COVID-19 patients (Cao et al. 2021). A",
    "target-cell-limited model with three ODE states, uninfected target cells",
    "'target' (T; cells/mL), infected cells 'infected' (I; cells/mL) and free",
    "virus 'virus' (V; copies/mL), with a time-dependent adaptive-immune",
    "multiplier on the infected-cell death rate,",
    "(1 + Imax * t^n / (T50^n + t^n)) * delta, where t is days since symptom",
    "onset. Disease severity (mild WHO 1-3 = reference; moderate WHO 4-5;",
    "severe WHO 6-9) scales delta by exp(beta_moderate) or exp(beta_severe).",
    "Log-normal IIV on delta, p, c and T50; additive residual error on log10",
    "viral load. The antiviral effect epsilon acts on viral production,",
    "(1 - epsilon) * p, and defaults to 0 (natural history); supply",
    "imax_rho as a parameter or as a time-varying data column to simulate a",
    "treatment window. Infected-cell death and viral clearance decay towards",
    "1e-200 rather than 0, which keeps long simulations inside double",
    "precision without changing any value above the model's 1e-10 copies/mL",
    "output floor.",
    sep = " "
  )

  reference <- paste(
    "Cao Y, Gao W, Caro L, Stone JA. (2021).",
    "Immune-viral dynamics modeling for SARS-CoV-2 drug development.",
    "Clin Transl Sci 14(6):2348-2359. doi:10.1111/cts.13099.",
    "Structure and initial conditions from the authors' Monolix model file",
    "model_22.txt (Supporting Information data and code archive).",
    sep = " "
  )
  vignette <- "Cao_2021_covid19_ivdm"

  units <- list(
    time = "day (since symptom onset)",
    dosing = "no dosing (drug effect supplied through imax_rho)",
    concentration = "virus copies/mL; target and infected cells cells/mL; output log10 copies/mL"
  )

  paper_specific_parameters <- c("lk_production_virus")

  compartmentData <- list(
    target = list(
      analyte = "uninfected SARS-CoV-2-susceptible target cells (lung epithelium)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2-infected, virus-producing cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 RNA (nasal / nasopharyngeal swab)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_COVID19_MOD = list(
      description = "Moderate COVID-19 (WHO ordinal scale 4-5: hospitalised, no oxygen or oxygen by mask / nasal prongs)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild, WHO 1-3, when DIS_COVID19_SEV is also 0)",
      notes = "Cao 2021 Table S2 / S3 consolidated severity 'Moderate'. Mutually exclusive with DIS_COVID19_SEV.",
      source_name = "Severity / SeverityN (dataset All5_VL_noTRT.csv)"
    ),
    DIS_COVID19_SEV = list(
      description = "Severe COVID-19 (WHO ordinal scale 6-9: NIV / high-flow oxygen, mechanical ventilation, vasopressors, dialysis or ECMO)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild, WHO 1-3, when DIS_COVID19_MOD is also 0)",
      notes = "Cao 2021 Table S2 / S3 consolidated severity 'Severe'. Mutually exclusive with DIS_COVID19_MOD.",
      source_name = "Severity / SeverityN (dataset All5_VL_noTRT.csv)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 5L,
    age_range = "Not reported (individual demographics unavailable for most patients).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated SARS-CoV-2 infection: 5 mild (WHO 1-3), 36 moderate (WHO 4-5)",
      "and 19 severe (WHO 6-9) COVID-19 cases; no deaths (Table S2)."
    ),
    dose_range = "No antiviral treatment (lopinavir-ritonavir and hydroxychloroquine recipients excluded).",
    regions = "Singapore (Young), China (Huang, Zou), France (Gautret), Germany (Wolfel).",
    notes = paste(
      "Individual viral-load data pooled from five published 2020 studies",
      "(Table S1: Young n = 13, Huang n = 16, Gautret n = 6, Zou n = 16,",
      "Wolfel n = 9). Ct values converted with VL = 10^(14.11 - 0.323 * Ct);",
      "LLOQ Ct 40 = 15.49 copies/mL. Only nasal / nasopharyngeal samples",
      "were fitted. Time is days since symptom onset."
    )
  )

  ini({
    ltarget0 <- log(5.76e3)
    label("Initial target-cell density T0, lambda (cells/mL)") # Table 1 'lambda_pop' = 5.76e+3; SI Methods T0 = lambda_pop
    lvirus0 <- fixed(log(10))
    label("Initial free-virus concentration V0 (copies/mL)") # SI Methods V0 = 10 copies/mL; model_22.txt VL_0 = 10
    lkinfect <- log(5.97e-5)
    label("Viral infectivity beta (mL/virion/day)") # Table 1 'beta_pop' = 5.97e-5
    lkdeath_infected <- log(0.994)
    label("Infected-cell death rate delta in mild cases (1/day)") # Table 1 'delta_pop' = 0.994
    lk_production_virus <- log(3.84e3)
    label("Viral production rate p (virions/cell/day)") # Table 1 'p_pop' = 3.84e+3
    lkel_virus <- log(25.4)
    label("Viral clearance rate c (1/day)") # Table 1 'c_pop' = 25.4
    lkdeath_infected_t50 <- log(32.6)
    label("Time to half-maximal adaptive-immune killing T50 (day)") # Table 1 'T50_pop' = 32.6
    kdeath_infected_time_hill <- 8.18
    label("Hill exponent of the time-dependent immune effect n (unitless)") # Table 1 'n_pop' = 8.18
    kdeath_infected_time_max <- 175
    label("Maximal immune-induced fold increase in delta, Imax (unitless)") # Table 1 'Imax_pop' = 175 (printed unit day-1; SI Results '175-fold')

    cov_dis_covid19_mod_kdeath_infected <- -0.294
    label("Log-scale effect of moderate COVID-19 on delta (unitless)") # Table 1 'delta_moderate beta' = -0.294; SI Results delta_moderate = delta_pop*exp(beta_moderate)
    cov_dis_covid19_sev_kdeath_infected <- -0.942
    label("Log-scale effect of severe COVID-19 on delta (unitless)") # Table 1 'delta_severe beta' = -0.942; SI Results delta_severe = delta_pop*exp(beta_severe)

    imax_rho <- fixed(0)
    label("Antiviral efficacy epsilon: fractional inhibition of viral production; 0 = untreated (fraction)") # Eq. 1 (1 - epsilon)*p; model_22.txt DEFF = 0.0

    etalkdeath_infected ~ 0.171396 # Table 1 omega_delta = 0.414 (SD); variance 0.414^2
    etalk_production_virus ~ 2.9584 # Table 1 omega_p = 1.72 (SD); variance 1.72^2
    etalkel_virus ~ 1.5129 # Table 1 omega_c = 1.23 (SD); variance 1.23^2
    etalkdeath_infected_t50 ~ 0.470596 # Table 1 omega_T50 = 0.686 (SD); variance 0.686^2

    addSd <- 1.65
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Table 1 'a' = 1.65; SI Methods log10(VLobs) - log10(VLpred) ~ a*N(0,1)
  })

  model({
    T0 <- exp(ltarget0)
    V0 <- exp(lvirus0)
    kinfect <- exp(lkinfect)
    # SI Results: delta_moderate = delta_pop*exp(beta_moderate),
    # delta_severe = delta_pop*exp(beta_severe); mild is the reference.
    kdeath_infected <- exp(lkdeath_infected + cov_dis_covid19_mod_kdeath_infected * DIS_COVID19_MOD +
      cov_dis_covid19_sev_kdeath_infected * DIS_COVID19_SEV + etalkdeath_infected)
    k_production_virus <- exp(lk_production_virus + etalk_production_virus)
    kel_virus <- exp(lkel_virus + etalkel_virus)
    kdeath_infected_t50 <- exp(lkdeath_infected_t50 + etalkdeath_infected_t50)

    # Eq. 1 / model_22.txt: time-dependent adaptive-immune multiplier on the
    # infected-cell death rate, t = days since symptom onset.
    immune_effect <- 1 + kdeath_infected_time_max * t^kdeath_infected_time_hill /
      (kdeath_infected_t50^kdeath_infected_time_hill + t^kdeath_infected_time_hill)
    delta_eff <- immune_effect * kdeath_infected

    # Eq. 1 / model_22.txt, with two numerical safeguards that leave every
    # non-negative solution unchanged above the 1e-10 copies/mL output floor:
    # 1. Infection is driven by the non-negative part of V. After the virus is
    #    cleared with target cells to spare (early immunity, or a treatment
    #    course that stops), the infection-free state is unstable, and solver
    #    round-off of order -1e-11 in V would otherwise grow exponentially
    #    into a negative "rebound".
    # 2. Infected-cell death and viral clearance decay towards 1e-200 instead
    #    of 0. Once the immune multiplier nears 1 + Imax (~175-fold) both
    #    states would otherwise fall below double precision (~1e-320), where
    #    every rxode2 solver aborts.
    virus_pos <- max(virus, 0)
    d/dt(target) <- -kinfect * virus_pos * target
    d/dt(infected) <- kinfect * virus_pos * target - delta_eff * (infected - 1e-200)
    d/dt(virus) <- (1 - imax_rho) * k_production_virus * infected - kel_virus * (virus - 1e-200)

    # SI Methods / model_22.txt: T(0) = lambda_pop, I(0) = 1 cell/mL,
    # V(0) = 10 copies/mL at symptom onset.
    target(0) <- T0
    infected(0) <- 1
    virus(0) <- V0

    # model_22.txt: LVL = max(log10(VL), -10), written with the floor inside
    # the log so that solver round-off below zero cannot give NaN.
    log10_viral_load <- log10(max(virus, 1e-10))
    log10_viral_load ~ add(addSd)
  })
}
