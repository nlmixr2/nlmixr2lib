Nguyen_2014_ciprofloxacin_piglet <- function() {
  description <- paste(
    "Preclinical (pig). Joint one-compartment fecal pharmacokinetic and",
    "semi-mechanistic bacterial kinetic pharmacodynamic model of ciprofloxacin",
    "and ciprofloxacin-susceptible and -resistant Enterobacteriaceae in the",
    "feces of piglets treated orally with placebo, 1.5, or 15 mg/kg/day for",
    "5 days. Colonic ciprofloxacin enters at a constant zero-order rate over",
    "the treatment duration and is eliminated first-order. Susceptible and",
    "resistant enterobacteria follow logistic growth toward a shared biphasic",
    "time-varying carrying capacity Nmax(t), receive constant zero-order",
    "exogenous inputs, undergo natural first-order fecal loss, and susceptible",
    "bacteria experience saturable Emax killing by fecal ciprofloxacin (no",
    "drug effect on resistant bacteria in the final model, C50R/C50S = infinity)."
  )
  reference <- paste(
    "Nguyen TT, Guedj J, Chachaty E, de Gunzburg J, Andremont A, Mentre F.",
    "Mathematical modeling of bacterial kinetics to predict the impact of",
    "antibiotic colonic exposure and treatment duration on the amount of",
    "resistant enterobacteria excreted. PLoS Comput Biol. 2014;10(9):e1003840.",
    "doi:10.1371/journal.pcbi.1003840. PMID: 25210849. PMCID: PMC4161292.",
    "Structural equations: Methods Eqs 1-3 and Text S2 (MONOLIX 4.2.0 code,",
    "supplement6.doc). Final population parameter estimates: Table 1."
  )
  vignette <- "Nguyen_2014_ciprofloxacin_piglet"
  paper_specific_parameters <- c("llog10n0", "lkinc_cfumax")
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/g")

  compartmentData <- list(
    central = list(
      analyte = "ciprofloxacin",
      units = "mg/kg",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Enterobacteriaceae (ciprofloxacin-susceptible)",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Enterobacteriaceae (ciprofloxacin-resistant)",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "pig (piglet, 4 weeks old)",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "4 weeks at study inclusion",
    disease_state = "Healthy piglets from a single farm housed in individual cages",
    dose_range = paste(
      "Placebo (n = 9), ciprofloxacin 1.5 mg/kg/day (n = 10), or",
      "ciprofloxacin 15 mg/kg/day (n = 10) orally once daily for 5 days (D1-D5)"
    ),
    sampling_schedule = paste(
      "Fecal samples collected pre-dose on D1, D3, D5 and post-treatment on",
      "D7, D9, D12, D16, and D27. Free active ciprofloxacin assayed by",
      "microbiological inhibition of Bacillus subtilis ATCC6633 (LOD 0.1 ug/g);",
      "total and resistant enterobacteria plated on Drigalski agar without or",
      "with 2 mg/L ciprofloxacin (EUCAST breakpoint; LOD 10^2 CFU/g)."
    ),
    notes = paste(
      "Data from a previously published prospective randomized study (ref 15).",
      "25 of 29 piglets had detectable ciprofloxacin-resistant enterobacteria",
      "(> 10^2 CFU/g) at baseline. Fitted simultaneously in MONOLIX 4.2.0 using",
      "SAEM with left-censored (below-LOD) likelihood handling. In the authors'",
      "forward simulations (Figures 3-4 and Table 3), carrying capacity was",
      "held constant at N0 by setting a = b = 0."
    )
  )

  ini({
    # ---- Fecal ciprofloxacin pharmacokinetics (Table 1; Eq 1; Text S2) -----
    # Dosing is a constant zero-order infusion at rate D (mg/kg/day) into
    # central over the treatment duration (e.g., 5 days for D1-D5, giving
    # Css = D / (ke * V) in mg/L = ug/g assuming 1 g/mL fecal density).
    lvc  <- log(0.088); label("Apparent volume of distribution of intestinal ciprofloxacin (L/kg)")  # Table 1: V = 0.088 L/kg (RSE 11%); Text S2: V
    lkel <- log(1.97);  label("Elimination rate constant of intestinal ciprofloxacin (1/day)")       # Table 1: ke = 1.97 day^-1 (RSE 8%); Text S2: k

    # ---- Biphasic maximal enterobacteria density Nmax(t) (Table 1; Eq 3) ---
    # Eq 3: Nmax(t) = N0 * (exp(-a * t) - exp(-b * t) + 1), with t = 0 at
    # treatment initiation (Study Day 1; Text S2 shifts t - 1 because t0 = 1).
    llog10n0 <- log(6.56);  label("Initial maximal enterobacteria density on log10 scale (log10 CFU/g)")    # Table 1: log10 N0 = 6.56 logCFU/g (RSE 2%); Text S2: lN0
    lkdec_cfumax       <- log(0.56);  label("Decreasing rate constant of maximal enterobacteria density Nmax (1/day)") # Table 1: a = 0.56 (RSE 13%); Eq 3 & Text S2: a
    lkinc_cfumax       <- log(0.002); label("Increasing rate constant of maximal enterobacteria density Nmax (1/day)") # Table 1: b = 0.02 x 10^-1 = 0.002 (RSE 38%); Eq 3 & Text S2: b

    # ---- Enterobacteria growth, exogenous source, and loss (Table 1; Eq 2) -
    lkgrow_susceptible <- log(13.66); label("Replication rate constant of susceptible enterobacteria (1/day)")          # Table 1: alpha_S = 13.66 day^-1 (RSE 16%); Text S2: alpha_s
    lkgrow_resistant <- log(1.90);  label("Replication rate constant of resistant enterobacteria (1/day)")            # Table 1: alpha_R = 1.90 day^-1 (RSE 21%); Text S2: alpha_r
    lkin_susceptible     <- log(14067); label("Zero-order exogenous input rate of susceptible enterobacteria (CFU/g/day)") # Table 1: g_S = 14067 CFU/g/day (RSE 82%); Text S2: g_s
    lkin_resistant     <- log(10);    label("Zero-order exogenous input rate of resistant enterobacteria (CFU/g/day)")   # Table 1: g_R = 10 CFU/g/day (RSE 22%); Text S2: g_r
    lkdeath_bacteria     <- log(0.11);  label("Loss rate constant of enterobacteria in absence of treatment (1/day)")     # Table 1: k_T = 0.11 day^-1 (RSE 33%); Text S2: k_t

    # ---- Ciprofloxacin killing effect on susceptible bacteria (Table 1; Eq 2)
    # Final model selected C50R/C50S = infinity (BIC 1954 vs 1976-1984,
    # Table 2), i.e., no ciprofloxacin killing effect on resistant bacteria.
    lemax <- log(27.14); label("Maximal killing rate constant of susceptible enterobacteria by ciprofloxacin (1/day)") # Table 1: delta_max = 27.14 day^-1 (RSE 14%); Text S2: delta_m
    lec50 <- log(4.91);  label("Fecal ciprofloxacin concentration for 50% maximal killing of susceptible enterobacteria (ug/g)") # Table 1: C_50S = 4.91 ug/g (RSE 16%); Text S2: C50s
    hill  <- fixed(1);   label("Hill coefficient for ciprofloxacin killing of susceptible enterobacteria (unitless)") # Eq 2 (exponent = 1) and Text S2: C^h/(C^h + C50s^h) with h not estimated

    # ---- Inter-individual variability (Table 1; MONOLIX omega = SD) --------
    # Methods: theta_i = theta * exp(eta_i), eta_i ~ N(0, omega_i^2) for all
    # parameters; nlmixr2 ini() takes variances (omega^2). BSV on alpha_S,
    # g_S, g_R, and C_50S was fixed to 0 during model selection.
    etalvc      ~ 0.30^2  # Table 1: omega_V = 0.30 (RSE 32%), variance = 0.09
    etalkel     ~ 0.26^2  # Table 1: omega_ke = 0.26 (RSE 30%), variance = 0.0676
    etallog10n0 ~ 0.08^2  # Table 1: omega_log10N0 = 0.08 (RSE 21%), variance = 0.0064
    etalkdec_cfumax       ~ 0.52^2  # Table 1: omega_a = 0.52 (RSE 21%), variance = 0.2704
    etalkinc_cfumax       ~ 0.36^2  # Table 1: omega_b = 0.36 (RSE 277%), variance = 0.1296
    etalkgrow_resistant ~ 0.93^2  # Table 1: omega_alphaR = 0.93 (RSE 14%), variance = 0.8649
    etalkdeath_bacteria     ~ 1.28^2  # Table 1: omega_kT = 1.28 (RSE 29%), variance = 1.6384
    etalemax    ~ 0.19^2  # Table 1: omega_deltamax = 0.19 (RSE 84%), variance = 0.0361

    # ---- Residual unexplained variability (Table 1; Methods) ---------------
    # Combined error on linear fecal ciprofloxacin concentration; constant
    # additive error on log10 resistant and log10 total enterobacteria counts.
    addSd          <- 0.04; label("Additive residual SD for fecal ciprofloxacin concentration (ug/g)")           # Table 1: sigma_add^CIP = 0.04 ug/g (RSE 26%)
    propSd         <- 0.84; label("Proportional residual SD for fecal ciprofloxacin concentration (fraction)")   # Table 1: sigma_prop^CIP = 0.84 (RSE 11%)
    addSd_CFUres   <- 1.04; label("Additive residual SD for log10 resistant enterobacteria count (log10 CFU/g)") # Table 1: sigma_add^RES = 1.04 log10CFU/g (RSE 6%)
    addSd_CFU_total <- 1.01; label("Additive residual SD for log10 total enterobacteria count (log10 CFU/g)")     # Table 1: sigma_add^TOT = 1.01 log10CFU/g (RSE 5%)
  })

  model({
    # Guard against log10() of a non-positive numerical excursion.
    eps <- 1e-30

    # 1. Individual parameters (Methods: theta_i = theta * exp(eta_i))
    vc      <- exp(lvc + etalvc)
    kel     <- exp(lkel + etalkel)
    log10n0 <- exp(llog10n0 + etallog10n0)
    kdec_cfumax       <- exp(lkdec_cfumax + etalkdec_cfumax)
    kinc_cfumax       <- exp(lkinc_cfumax + etalkinc_cfumax)
    kgrow_susceptible <- exp(lkgrow_susceptible)
    kgrow_resistant <- exp(lkgrow_resistant + etalkgrow_resistant)
    kin_susceptible     <- exp(lkin_susceptible)
    kin_resistant     <- exp(lkin_resistant)
    kdeath_bacteria     <- exp(lkdeath_bacteria + etalkdeath_bacteria)
    emax    <- exp(lemax + etalemax)
    ec50    <- exp(lec50)

    # 2. Carrying capacity Nmax(t) (Eq 3; Text S2 shifted to t0 = 0)
    n0   <- 10^log10n0
    nmax <- n0 * (exp(-kdec_cfumax * t) - exp(-kinc_cfumax * t) + 1)

    # 3. Pre-treatment equilibrium initial conditions (Methods Eq; Text S2)
    # In the ~1.7% upper tail of etalalpha_r where alpha_r approaches or
    # exceeds alpha_s, the S0 >> R0 equilibrium denominator
    # k_t - alpha_r * (1 - s0 / n0) can become non-positive; falling back to
    # the paper's Eq 5 approximation g_r / k_t keeps R(0) positive and leaves
    # all typical and >98% of stochastic subjects identical to Text S2.
    disc  <- (kdeath_bacteria - kgrow_susceptible)^2 + 4 * kgrow_susceptible * kin_susceptible / n0
    s0    <- n0 * (kgrow_susceptible - kdeath_bacteria + sqrt(disc)) / (2 * kgrow_susceptible)
    denom <- kdeath_bacteria - kgrow_resistant * (1 - s0 / n0)
    if (denom > 0.01 * kdeath_bacteria) {
      r0 <- kin_resistant / denom
    } else {
      r0 <- kin_resistant / kdeath_bacteria
    }

    # 4. Fecal ciprofloxacin PK (Eq 1; Text S2: C = pkmodel(V, k))
    d/dt(central) <- -kel * central
    Cc <- central / vc
    Cc_pos <- max(Cc, 0)

    # 5. Bacterial kinetics ODEs (Eq 2 with C50R/C50S = infinity; Text S2)
    kill_s <- emax * Cc_pos^hill / (Cc_pos^hill + ec50^hill)
    crowd  <- 1 - (bact_susceptible + bact_resistant) / nmax

    d/dt(bact_susceptible) <- kgrow_susceptible * bact_susceptible * crowd + kin_susceptible -
      kdeath_bacteria * bact_susceptible - kill_s * bact_susceptible
    d/dt(bact_resistant)   <- kgrow_resistant * bact_resistant   * crowd + kin_resistant -
      kdeath_bacteria * bact_resistant

    # 6. Initial conditions (at t = 0, corresponding to Study Day 1)
    bact_susceptible(0) <- s0
    bact_resistant(0)   <- r0

    # 7. Observations and residual error (Text S2: output = {Conc, logR, logtot})
    CFUsusc  <- log10(max(bact_susceptible, eps))
    CFUres   <- log10(max(bact_resistant, eps))
    CFU_total <- log10(max(bact_susceptible + bact_resistant, eps))

    Cc       ~ add(addSd) + prop(propSd)
    CFUres   ~ add(addSd_CFUres)
    CFU_total ~ add(addSd_CFU_total)
  })
}
