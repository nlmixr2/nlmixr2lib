Canini_2017_daclatasvir_asunaprevir <- function() {
  description <- paste0(
    "Biphasic HCV viral-kinetic ODE model (Neumann 1998 constant-target-cell form) ",
    "for combined oral therapy with daclatasvir 60 mg once daily plus asunaprevir ",
    "200 mg twice daily in Japanese adults with chronic HCV genotype 1b infection ",
    "(Canini 2017, n = 68 modeled of 95 consecutively treated patients). ",
    "Tracks productively infected hepatocytes (`infected`) and free plasma virions ",
    "(`virus`) with uninfected target cells held at pre-treatment steady state ",
    "T0 = c*delta/(beta*p) (with virion production rate p normalized to 1, so ",
    "I(0) = c*V0 and beta*T0 = delta*c). Constant antiviral effectiveness eps in ",
    "(0, 1) blocks virion production after an individual pharmacological delay tau ",
    "(encoded via mtime(t_on) <- tau so the ODE solver stops exactly at treatment onset). ",
    "Patient age enters exponentially on plasma virion clearance rate c ",
    "(c_i = c_pop * exp(cov_age_c * AGE) * exp(etalc), S2 Table footnote). ",
    "No drug PK is modeled; time 0 is the start of dual DCV/ASV therapy. ",
    "Suitable for simulating on-treatment biphasic HCV RNA trajectories (log10 IU/mL) ",
    "and time-to-cure projections (<1 virus copy in 13.5 L extracellular fluid, ",
    "7e-5 IU/mL) over 6-24 weeks; not suitable for modeling resistance-associated ",
    "variant emergence or post-treatment relapse."
  )

  reference <- paste(
    "Canini L, Imamura M, Kawakami Y, Uprichard SL, Cotler SJ, Dahari H, Chayama K.",
    "(2017). HCV kinetic and modeling analyses project shorter durations to cure",
    "under combined therapy with daclatasvir and asunaprevir in chronic HCV-infected",
    "patients. PLoS ONE 12(12):e0187409. doi:10.1371/journal.pone.0187409.",
    "PMID 29216198, PMCID PMC5720697.",
    "Model equations from Methods Eq (1); final population estimates from S2 Table;",
    "covariate selection from S4 Table; individual parameters and dataset from S3 and S7 Tables.",
    sep = " "
  )

  vignette <- "Canini_2017_daclatasvir_asunaprevir"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; constant combination therapy effectiveness starts at time tau after treatment initiation)",
    concentration = "log10(IU/mL)"
  )

  compartmentData <- list(
    infected = list(
      analyte = "HCV-infected hepatocytes",
      units = "IU/mL/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HCV RNA",
      units = "IU/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Patient age at treatment initiation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed baseline age in years. Enters uncentred exponentially on plasma ",
        "virion clearance rate c: c_i = c_pop * exp(cov_age_c * AGE) * exp(etalc) ",
        "(Canini 2017 S2 Table footnote; Wald test P = 0.038; selected by lowest BIC = 355 ",
        "in S4 Table). Modeled cohort (n = 68, S7 Table): mean 71.4 +/- 8.4 years, ",
        "median 73 years, range 52-88 years. Note: Results and Discussion prose erroneously ",
        "describe c as inversely associated with age, whereas both the S2 Table equation ",
        "(gamma = +0.00596) and the S3 Table individual estimates (c increasing from 13.15 /day ",
        "at age 52 to 16.74 /day at age 84, r = 0.87) confirm a positive exponent."
      ),
      source_name = "age"
    )
  )

  covariatesDataExcluded <- list(
    DIS_CIRRHOSIS = list(
      description = "Liver cirrhosis indicator: 1 = cirrhosis present (by liver biopsy or laboratory algorithm), 0 = no cirrhosis.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-cirrhotic; 44 of 68 modeled patients, 64.7 percent; 62 of 95 overall, 65.3 percent)",
      notes = paste0(
        "Screened via Wald test and BIC on tau (P = 0.00059, BIC = 369), c (P = 0.013, ",
        "BIC = 366), eps (P = 0.11, BIC = 370), V0 (P = 0.72, BIC = 379), and combined models ",
        "in S4 Table; not retained in the final lowest-BIC model (c x age, BIC = 355)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_subjects_enrolled = 95L,
    n_studies = 1L,
    age_range = "52-88 years (modeled n = 68, mean 71.4 +/- 8.4 years, S7 Table; full cohort n = 95 mean 72 +/- 10 years, Methods)",
    weight_range = "30.1-88.6 kg (modeled n = 68, mean 56.5 +/- 10.9 kg, S7 Table)",
    bmi_range = "14.7-34.2 kg/m^2 (modeled n = 68, mean 23.3 +/- 3.7 kg/m^2, S7 Table; full cohort n = 95 mean 23 +/- 4 kg/m^2)",
    sex_female_pct = 67.6,
    race_ethnicity = "Japanese (100 percent, single center at Hiroshima University, Japan)",
    disease_state = paste0(
      "Chronic HCV genotype 1b infection; 35.3 percent (24/68) cirrhotic in the modeled ",
      "subset (35 percent, 33/95 overall); 73.5 percent (50/68) prior interferon-experienced ",
      "(72 percent, 68/95 overall); mean baseline HCV RNA 6.06 +/- 0.55 log10 IU/mL in modeled ",
      "subset vs 5.17 +/- 1.00 log10 IU/mL in the 27 excluded rapid responders (S1 Information)."
    ),
    dose_range = "Daclatasvir (Daklinza) 60 mg orally once daily plus asunaprevir (Sunvepra) 200 mg orally twice daily for 24 weeks",
    regions = "Japan (Hiroshima University)",
    notes = paste0(
      "95 consecutive chronic HCV genotype 1b patients enrolled; 89 (94 percent) achieved SVR12, ",
      "3 (3 percent) relapsed with treatment-emergent NS5A-Y93 and NS3-D168 RAVs (S1 Table), ",
      "and 3 (3 percent) were lost to follow-up. 27 patients with HCV RNA <15 IU/mL at week 1 ",
      "were excluded from primary NLME modeling due to insufficient quantifiable data points ",
      "(speculative fixed-delta sensitivity fit in S5-S6 Tables), leaving n = 68 patients ",
      "(468 HCV RNA observations at baseline, 4 h, 8 h, 48 h, 96 h, week 1, and week 4 in ",
      "S7 Table; Roche Cobas TaqMan v2.0, LLOQ 15 IU/mL). Sex distribution: 46/68 (67.6 percent) ",
      "female in the modeled cohort (S7 Table) vs 58/95 (61.1 percent) female overall (Methods). ",
      "Previous interferon-alpha therapy was also screened as a covariate in S4 Table (c x IFN ",
      "P = 0.064, tau x IFN P = 0.96, eps x IFN P = 0.51, V0 x IFN P = 0.14) and not retained."
    )
  )

  ini({
    # =========================================================================
    # Viral-kinetic typical values (Canini 2017 S2 Table, n = 68, Monolix 2016R1).
    # Time axis is in days; pharmacological delay tau (reported as 15.4 min in
    # S2 Table) is converted inline to days (15.4 / 1440).
    # =========================================================================

    lrbase <- log(6.03)
    label("Baseline HCV viral load on log10 scale V0 (log10 IU/mL)")           # Canini 2017 S2 Table: V0 = 6.03 log10 IU/mL (RSE 1%); main text reports 6.05 (see vignette Errata)

    lkdeath_infected <- log(0.391)
    label("Loss rate constant of HCV-infected hepatocytes delta (1/day)")      # Canini 2017 S2 Table: delta = 0.391 /day (RSE 5%), corresponding to t1/2 = 1.77 days

    lkel_virus <- log(9.73)
    label("Reference plasma virion clearance rate c at age 0 (1/day)")         # Canini 2017 S2 Table: c_pop = 9.73 /day (RSE 21%); individual c_i = c_pop * exp(gamma * age) * exp(eta_c)

    cov_age_kel_virus <- 0.00596
    label("Exponential effect of age on plasma virion clearance rate c (1/year)") # Canini 2017 S2 Table: gamma = 0.00596 /year (RSE 48%, Wald P = 0.038); verified positive against S3 Table

    ltlag_effect <- log(15.4 / 1440)
    label("Pharmacological delay tau before therapy onset; 15.4 min (day)")    # Canini 2017 S2 Table: tau = 15.4 min (RSE 26%) = 15.4 / 1440 day = 0.01069 day

    logitefficacy <- logit(0.999)
    label("Antiviral effectiveness in blocking viral production eps (fraction)") # Canini 2017 S2 Table: eps = 0.999 (RSE ~0%); logit-transformed to constrain individual eps strictly in (0, 1)

    # =========================================================================
    # Inter-individual variability (Canini 2017 S2 Table 'IIV % (rse %)' row).
    # - Log-normal parameters (V0 on log10 scale, delta, c, tau): omega^2 =
    #   log(1 + CV^2). S3 Table confirms V0 IIV (8%) acts on the log10 IU/mL
    #   scale (empirical SD = 0.44 log10 IU/mL, CV = 7.2%).
    # - Infected-cell loss rate delta IIV is held constant at 20% per Methods/
    #   Results ('with a fixed IIV = 20%') and S2 Table ('20 (-)').
    # - Effectiveness eps is bounded in (0, 1); on the logit scale, delta-method
    #   conversion from natural-scale CV = 0.05% (S2 Table, RSE 22%) gives
    #   omega_logit = CV / (1 - eps) = 0.0005 / 0.001 = 0.50 (omega^2 = 0.25),
    #   matching both S3 Table empirical CV (0.0503%) and the main text's '0.5%'
    #   (logit-scale SD 0.50).
    # =========================================================================
    etalrbase   ~ log(1 + 0.08^2)             # Canini 2017 S2 Table: V0 IIV = 8% (RSE 8%) on log10 IU/mL scale -> omega^2 = 0.00638
    etalkdeath_infected   ~ fixed(log(1 + 0.20^2))      # Canini 2017 S2 Table: delta IIV = 20% (-), held constant per Results text -> omega^2 = 0.03922
    etalkel_virus       ~ log(1 + 0.073^2)            # Canini 2017 S2 Table: c IIV = 7.3% (RSE 87%; text rounds to 7%) -> omega^2 = 0.00531
    etaltlag_effect     ~ log(1 + 1.23^2)             # Canini 2017 S2 Table: tau IIV = 123% (RSE 14%) -> omega^2 = 0.9214
    etalogitefficacy ~ (0.0005 / (1 - 0.999))^2    # Canini 2017 S2 Table: eps IIV = 0.05% CV (RSE 22%; text '0.5%') -> logit-scale SD 0.50, omega^2 = 0.25

    # =========================================================================
    # Residual error (Canini 2017 S2 Table footnote & S1 Information).
    # Additive Gaussian error on log10(HCV RNA IU/mL).
    # =========================================================================
    addSd_log10_viral_load <- 0.259
    label("Additive residual error SD on log10 HCV RNA (log10 IU/mL)")         # Canini 2017 S2 Table footnote: a = 0.259 (RSE 4%)
  })

  model({
    # =========================================================================
    # 1. Individual viral-kinetic parameters (all rates in 1/day, delay in day).
    # =========================================================================
    v0_log10 <- exp(lrbase + etalrbase)
    v0       <- 10^v0_log10
    kdeath_infected    <- exp(lkdeath_infected + etalkdeath_infected)
    c_rate   <- exp(lkel_virus + cov_age_kel_virus * AGE + etalkel_virus)
    tlag_effect      <- exp(ltlag_effect + etaltlag_effect)
    efficacy      <- expit(logitefficacy + etalogitefficacy)

    # =========================================================================
    # 2. Pharmacological delay onset via model time event mtime().
    # Therapy effectiveness switches from 0 to eps at t = tau; mtime(t_on)
    # forces the ODE integrator to stop exactly at t = tau so no step crosses
    # the discontinuity.
    # =========================================================================
    mtime(t_on) <- tlag_effect
    eps_eff     <- efficacy * (t >= t_on)

    # =========================================================================
    # 3. Biphasic HCV viral-kinetic ODE system (Canini 2017 Methods Eq 1).
    # Standard Neumann 1998 model with constant uninfected target cells at
    # pre-treatment steady state T0 = c * delta / (beta * p). Because p and
    # beta are not separately identifiable from viral load alone, p is
    # normalized to 1 (matching Canini_2015_danoprevir and Canini_2018_setrobuvir),
    # giving beta * T0 = delta * c and steady-state initial condition I(0) = c * V0.
    # =========================================================================
    d/dt(infected) <- kdeath_infected * c_rate * virus - kdeath_infected * infected
    d/dt(virus)    <- (1 - eps_eff) * infected - c_rate * virus

    infected(0) <- c_rate * v0
    virus(0)    <- v0

    # =========================================================================
    # 4. Observation output and residual error.
    # Model fitted to log10(HCV RNA IU/mL) with additive residual error
    # (S1 Information; S2 Table footnote). max(virus, 0) + 1e-30 guards against
    # NaN if late-time integration noise takes virus slightly negative far
    # below the cure threshold.
    # =========================================================================
    log10_viral_load <- log10(max(virus, 0) + 1e-30)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
