Brown_2017_sofosbuvir_ledipasvir <- function() {
  description <- paste0(
    "In vitro (genotype 1b HCV replicon, 2209-23 cell line, BelloCell system). ",
    "Semi-mechanistic viral-dynamics / drug-interaction model of the direct-acting ",
    "antivirals sofosbuvir (SOF) and ledipasvir (LDV) in combination against a ",
    "hepatitis C virus genotype 1b subgenomic replicon. Two replicon subpopulations ",
    "each carry a Renilla-luciferase (RLU) state that grows by a first-order turnover ",
    "rate kturn modulated by a logistic carrying function G and a combined drug-effect ",
    "multiplier M = 1 - E, and is lost at first-order rate kloss: a susceptible ",
    "population (states driven by both drugs) and an LDV-resistant subpopulation that ",
    "is 4.5-fold less susceptible to LDV (shifted EC50 and Hill) but remains fully ",
    "susceptible to SOF. The combined effect E of the two constant drug concentrations ",
    "is obtained from the Greco Universal Response Surface Approach (URSA), an implicit ",
    "equation in E that carries a single drug-interaction term alpha (alpha CI crossing ",
    "zero = additivity); because rxode2 has no in-RHS root finder the URSA is solved by ",
    "an unrolled Newton iteration inside model(). Drug concentrations are supplied as ",
    "constant covariates (the BelloCell continuous-infusion system holds them fixed), ",
    "not as dosing events. Fitted in Pmetrics/NPAG to the total and LDV-resistant ",
    "replicon RLU time courses; parameters are the nonparametric population medians."
  )
  reference <- paste(
    "Brown AN, Liu L, Rodriquez JL, Zhao L, Schuster L, Li E, Wang GP, Neely MN,",
    "Yamada W, Drusano GL. Sofosbuvir (SOF) Suppresses Ledipasvir (LDV)-resistant",
    "Mutants during SOF/LDV Combination Therapy against Genotype 1b Hepatitis C Virus",
    "(HCV). Sci Rep. 2017;7:14421. doi:10.1038/s41598-017-15007-2. PMID: 29089577.",
    "PMCID: PMC5663921. Structural ODEs: Methods, 'Mathematical Modeling of",
    "Combination Therapy', equations 1-2 and the carrying function G. Greco URSA",
    "effect equation and the definition M = 1 - E: same section, equation 3 and the",
    "sentence 'M = (1 - E) from the Greco URSA model'. Parameter estimates (population",
    "medians): Table 2. Simulation initial conditions (500,000 RLU baseline, 0.2%",
    "LDV-resistant): Figure 5 caption.",
    sep = " "
  )
  vignette <- "Brown_2017_sofosbuvir_ledipasvir"
  paper_specific_parameters <- c(
    "fracres0",
    "lec50d1r",
    "lec50d1s",
    "lec50d2s",
    "lklossr1",
    "lklosss",
    "lkturnr1",
    "lkturns"
  )
  units <- list(
    time = "day",
    dosing = "pg/mL or ng/mL (constant drug concentration covariate)",
    concentration = "log10 RLU (Renilla luciferase relative light units)"
  )

  # No dosing events: the two replicon states are initialised from the
  # Figure 5 simulation scenario (n0, fracres0) and evolve under the constant
  # drug concentrations carried as covariates, following the in-vitro
  # CONC_<drug>_<units> convention.
  dosing <- character(0)

  paper_specific_compartments <- c("replicon_sus", "replicon_res")

  compartmentData <- list(
    replicon_sus = list(
      analyte = "genotype 1b HCV replicon, LDV-susceptible subpopulation, Renilla luciferase signal",
      units = "RLU",
      specimen = "not applicable",
      verified = TRUE
    ),
    replicon_res = list(
      analyte = "genotype 1b HCV replicon, LDV-resistant subpopulation (NS5A L31 and/or Y93 RAVs), Renilla luciferase signal",
      units = "RLU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_LEDIPASVIR_PGML = list(
      description = "Constant ledipasvir (LDV) concentration in the BelloCell assay medium (drug 1 in the Greco URSA).",
      units = "pg/mL",
      type = "continuous",
      source_name = "[Ledipasvir]",
      notes = paste(
        "Held constant by continuous infusion in the BelloCell system (Methods, 'Antiviral Evaluations in the BelloCell System').",
        "The three experimental levels were the plate-assay EC25/EC50/EC95: 0.67, 1.42 and 9.97 pg/mL (Table 1, Results).",
        "Enters the model directly in pg/mL, matching EC50_D1 (also pg/mL)."
      )
    ),
    CONC_SOFOSBUVIR_NGML = list(
      description = "Constant sofosbuvir (SOF) concentration in the BelloCell assay medium (drug 2 in the Greco URSA).",
      units = "ng/mL",
      type = "continuous",
      source_name = "[Sofosbuvir]",
      notes = paste(
        "Held constant by continuous infusion in the BelloCell system (Methods, 'Antiviral Evaluations in the BelloCell System').",
        "The three experimental levels were the plate-assay EC25/EC50/EC95: 22.64, 45.52 and 295.9 ng/mL (Table 1, Results).",
        "Reported in ng/mL; model() multiplies by 1000 to pg/mL to match EC50_D2 (pg/mL)."
      )
    )
  )

  population <- list(
    species = "in vitro (genotype 1b HCV subgenomic replicon, 2209-23 cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Hepatitis C virus genotype 1b subgenomic replicon stably expressed in the 2209-23 (Huh-7-derived) cell line",
    system = paste(
      "BelloCell-500P bottles seeded with 6e7 cells per 500 mL of assay medium;",
      "SOF and/or LDV administered by continuous infusion, medium refreshed every 48 h;",
      "Renilla luciferase (RLU) sampled over 14 days; resistance-associated variants",
      "quantified by single-variant sequencing at days 0, 7 and 14"
    ),
    design = "Fully factorial: SOF and LDV each at EC25/EC50/EC95 as mono- and combination therapy plus a no-treatment control (Table 1, 16 bottles)",
    duration = "14 days",
    estimation = "Pmetrics/NPAG nonparametric population modelling; parameters are the population medians (Table 2)",
    notes = paste(
      "No between-subject variability or residual-error standard deviation is reported in Table 2,",
      "so the model is encoded as a deterministic typical-value (median) system.",
      "RAVs associated with SOF resistance were not detected, so only an LDV-resistant subpopulation is modelled."
    )
  )

  ini({
    # ---- Susceptible replicon population (Table 2) ----
    lkturns <- log(0.650)
    label("Log first-order replicon turnover rate, susceptible population, Kturn-s (1/day)") # Table 2: Kturn-s 0.650 /day
    lklosss <- log(0.670)
    label("Log first-order rate of replicon loss, susceptible population, Kloss-s (1/day)") # Table 2: Kloss-s 0.670 /day
    lec50d1s <- log(4.147)
    label("Log EC50 of LDV for the susceptible population, EC50-D1s (pg/mL)") # Table 2: EC50-D1s 4.147 pg/ml
    lec50d2s <- log(57356)
    label("Log EC50 of SOF for the susceptible population, EC50-D2s (pg/mL)") # Table 2: EC50-D2s 57,356 pg/ml
    lhill_ldv_susceptible <- log(0.997)
    label("Log Hill coefficient of LDV for the susceptible population, HD1-s (unitless)") # Table 2: HD1-s 0.997
    lhill_sof_susceptible <- log(2.985)
    label("Log Hill coefficient of SOF for the susceptible population, HD2-s (unitless)") # Table 2: HD2-s 2.985
    greco_int_susceptible <- 0.315
    label("Greco URSA drug-interaction term for the susceptible population, alpha-s (unitless)") # Table 2: alpha-s 0.315 (95% CI -0.15 to 2.4; CI crosses 0 = additive)

    # ---- LDV-resistant subpopulation (Table 2) ----
    lkturnr1 <- log(0.815)
    label("Log first-order replicon turnover rate, LDV-resistant population, Kturn-R1 (1/day)") # Table 2: Kturn-R1 0.815 /day
    lklossr1 <- log(0.793)
    label("Log first-order rate of replicon loss, LDV-resistant population, Kloss-R1 (1/day)") # Table 2: Kloss-R1 0.793 /day
    lec50d1r <- log(18.625)
    label("Log EC50 of LDV for the LDV-resistant population, EC50-D1R (pg/mL)") # Table 2: EC50-D1R 18.625 pg/ml (4.5-fold higher than EC50-D1s)
    lhill_ldv_resistant <- log(3.253)
    label("Log Hill coefficient of LDV for the LDV-resistant population, HD1-R (unitless)") # Table 2: HD1-R 3.253
    greco_int_resistant <- 0.334
    label("Greco URSA drug-interaction term for the LDV-resistant population, alpha-D1r (unitless)") # Table 2: alpha-D1r 0.334 (95% CI -2.6 to 0.63; CI crosses 0 = additive)

    # ---- Shared carrying capacity (Table 2) ----
    popmax_log10 <- 21.446
    label("Maximal replicon level in the logistic carrying function, POPMAX (log10 RLU)") # Table 2: POPMAX 21.446 log10 RLU; model uses 10^popmax_log10 in G

    # ---- Simulation initial conditions (Figure 5 scenario; override per arm) ----
    rbase_replicon <- fixed(5e5)
    label("Baseline total replicon level at time 0 (RLU)") # Figure 5 caption: baseline replicon level of 500,000 RLU
    fracres0 <- fixed(0.002)
    label("Baseline fraction of replicons that are LDV-resistant at time 0 (unitless)") # Figure 5 caption: 0.2% of the population harbouring RAVs to LDV

    # ---- Residual error (not reported in Table 2) ----
    addSd_log_rlu_total <- fixed(0)
    label("Additive residual SD on log10 total replicon RLU; not reported (log10 RLU)") # Table 2 reports no residual-error SD (NPAG median fit); held at 0
    addSd_log_rlu_res <- fixed(0)
    label("Additive residual SD on log10 LDV-resistant replicon RLU; not reported (log10 RLU)") # Table 2 reports no residual-error SD (NPAG median fit); held at 0
  })
  model({
    kturns <- exp(lkturns)
    klosss <- exp(lklosss)
    ec50d1s <- exp(lec50d1s)
    ec50d2s <- exp(lec50d2s)
    hill_ldv_susceptible <- exp(lhill_ldv_susceptible)
    hill_sof_susceptible <- exp(lhill_sof_susceptible)
    kturnr1 <- exp(lkturnr1)
    klossr1 <- exp(lklossr1)
    ec50d1r <- exp(lec50d1r)
    hill_ldv_resistant <- exp(lhill_ldv_resistant)

    # Drug concentrations in pg/mL (LDV already pg/mL; SOF covariate is ng/mL).
    d1 <- CONC_LEDIPASVIR_PGML
    d2 <- CONC_SOFOSBUVIR_NGML * 1000

    # --- Greco URSA combined drug effect, susceptible population ---
    # The URSA (Methods eq. 3) is implicit in the effect E:
    #   1 = c1*u^(-a1) + c2*u^(-a2) + c3*u^(-a3),  u = E/(1-E),  M = 1 - E,
    # with c1 = D1/EC50_D1, c2 = D2/EC50_D2, c3 = alpha*c1*c2,
    # a1 = 1/H1, a2 = 1/H2, a3 = 1/(2H1)+1/(2H2). rxode2 has no in-RHS root
    # finder, so w = log(u) is found by an unrolled Newton iteration (8 steps
    # reach machine precision from the dominant-single-drug seed; see vignette).
    c1s <- d1 / ec50d1s
    c2s <- d2 / ec50d2s
    c3s <- greco_int_susceptible * c1s * c2s
    a1s <- 1 / hill_ldv_susceptible
    a2s <- 1 / hill_sof_susceptible
    a3s <- 0.5 / hill_ldv_susceptible + 0.5 / hill_sof_susceptible
    ms <- 1
    if (c1s + c2s + c3s > 0) {
      ws <- max(hill_ldv_susceptible * log(c1s + 1e-99), hill_sof_susceptible * log(c2s + 1e-99))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      es1 <- c1s * exp(-a1s * ws)
      es2 <- c2s * exp(-a2s * ws)
      es3 <- c3s * exp(-a3s * ws)
      ws <- ws - (es1 + es2 + es3 - 1) / (-(a1s * es1 + a2s * es2 + a3s * es3))
      ms <- 1 - expit(ws)
    }

    # --- Greco URSA combined drug effect, LDV-resistant population ---
    # Same structure; the resistant population uses the LDV-resistant EC50/Hill
    # and alpha but the shared SOF EC50/Hill (it stays fully SOF-susceptible).
    c1r <- d1 / ec50d1r
    c2r <- d2 / ec50d2s
    c3r <- greco_int_resistant * c1r * c2r
    a1r <- 1 / hill_ldv_resistant
    a2r <- 1 / hill_sof_susceptible
    a3r <- 0.5 / hill_ldv_resistant + 0.5 / hill_sof_susceptible
    mr <- 1
    if (c1r + c2r + c3r > 0) {
      wr <- max(hill_ldv_resistant * log(c1r + 1e-99), hill_sof_susceptible * log(c2r + 1e-99))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      er1 <- c1r * exp(-a1r * wr)
      er2 <- c2r * exp(-a2r * wr)
      er3 <- c3r * exp(-a3r * wr)
      wr <- wr - (er1 + er2 + er3 - 1) / (-(a1r * er1 + a2r * er2 + a3r * er3))
      mr <- 1 - expit(wr)
    }

    # Logistic carrying function (Methods, equation for G); POPMAX is reported
    # on the log10 scale, so the linear cap is 10^popmax_log10.
    g <- 1 - (replicon_sus + replicon_res) / (10^popmax_log10)

    # Replication-inhibition-loss ODEs (Methods, equations 1 and 2).
    d/dt(replicon_sus) <- replicon_sus * (kturns * ms * g - klosss)
    d/dt(replicon_res) <- replicon_res * (kturnr1 * mr * g - klossr1)

    replicon_sus(0) <- rbase_replicon * (1 - fracres0)
    replicon_res(0) <- rbase_replicon * fracres0

    # System outputs are log10 RLU. Fig 4A validates the total replicon
    # population and Fig 4B the LDV-resistant subpopulation; the susceptible
    # output of the Methods ('System outputs') equals the total minus the
    # resistant and is recoverable as log10(replicon_sus).
    log_rlu_total <- log10(replicon_sus + replicon_res + 1e-12)
    log_rlu_res <- log10(replicon_res + 1e-12)
    log_rlu_total ~ add(addSd_log_rlu_total)
    log_rlu_res ~ add(addSd_log_rlu_res)
  })
}
