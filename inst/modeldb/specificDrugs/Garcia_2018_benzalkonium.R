Garcia_2018_benzalkonium <- function() {
  description <- "In vitro (Escherichia coli CECT 4622). Kinetic model of chemical disinfection of E. coli by the quaternary ammonium compound benzalkonium chloride (BAC) under disinfectant-demanding conditions, with an inoculum effect. Viable cells are inactivated by the generalized differential rate law of Gyurek and Finch with order m = 1, dN/dt = -kkill * N^x * C^n, and each inactivated cell takes up a quantity alpha of BAC from the medium, dC/dt = alpha * dN/dt. The specific BAC uptake alpha = 10^-a * (C0/N0)^b is fixed by the initial BAC dose C0 and the inoculum N0, so it rises with the dose and falls with the inoculum. The viable-count output is floored at the 2 log10 CFU/mL detection limit, as in the authors' fit. Static 2 mL vials at 25 C, 7-9 log10 CFU/mL inocula and 75-300 ppm BAC over 20 min of contact."
  reference <- paste(
    "Garcia MR, Cabo ML. Optimization of E. coli inactivation by benzalkonium",
    "chloride reveals the importance of quantifying the inoculum effect on",
    "chemical disinfection. Front Microbiol. 2018;9:1259.",
    "doi:10.3389/fmicb.2018.01259. PMID: 29997577. PMCID: PMC6028699.",
    "Model: Equations 1, 5 and 6; parameter estimates: Table 1 ('Proposed",
    "model (6)'). Model code and data: Garcia MR. Kinetics of E. coli",
    "inactivation by benzalkonium chloride, v1.0. Zenodo 2018,",
    "doi:10.5281/zenodo.1207617 (BAC_Ecoli_model.m; the deposit's README",
    "records the erratum that the inactivation rate constant in Equation 6 is",
    "10^-k, not k).",
    sep = " "
  )
  vignette <- "Garcia_2018_benzalkonium"
  units <- list(
    time = "min",
    dosing = "mg/L (initial bath concentration)",
    concentration = "mg/L"
  )

  # `benzalkonium` holds the extracellular BAC concentration of the static
  # vial in mg/L (ppm), following the in-vitro bath-state convention of
  # HernandezLozano_2025_apramycin_invitro.R. It is not a plasma `central`
  # compartment: there is no volume and no clearance, and the only loss is
  # uptake by the bacteria.
  paper_specific_compartments <- c("benzalkonium")

  # x, n, a and b are the paper's own symbols for the generalized-rate-law
  # exponents and the specific-uptake regression (Equations 1, 5 and 6), and
  # conc_benzalkonium_initial is the experiment's initial BAC dose C0. None
  # is a concept another paper's model shares, so they are declared here.
  paper_specific_parameters <- c(
    "rational_x",
    "dilution_n",
    "uptake_a",
    "uptake_b",
    "conc_benzalkonium_initial"
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "Escherichia coli CECT 4622, viable cultivable cells",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    benzalkonium = list(
      analyte = "benzalkonium chloride (extracellular, in the filtered medium)",
      units = "mg/L",
      specimen = "administration site",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Escherichia coli CECT 4622)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli CECT 4622 (Spanish Type Culture Collection)",
    system = "Static batch disinfection: 1 mL of BAC solution added to 1 mL of E. coli suspension in 0.85% NaCl in sterile glass vials, left without shaking; viable counts (triplicate plating on TSA) and extracellular BAC (Scott 1968 method on the 0.2 um filtrate) sampled at 0.5-20 min after neutralization",
    temperature = "25 C",
    duration = "20 min contact",
    starting_inoculum = "about 7 and 9 log10 CFU/mL in the six model-building experiments; about 8 log10 CFU/mL in the two validation experiments",
    concentration_range = "100, 200 and 300 ppm BAC (model building); 75 and 250 ppm (validation)",
    limit_of_detection = "100 CFU/mL (2 log10 CFU/mL); values below it are reported as <= 2 log10",
    disease_state = "not applicable (in vitro disinfection)",
    notes = paste(
      "Six fit experiments (Figure 2 / Figure 4): 9 and 7 log10 CFU/mL crossed with 100, 200 and 300 ppm BAC.",
      "Two validation experiments (Figure 5, top row): 8 log10 CFU/mL with 250 ppm (interpolation) and 75 ppm (extrapolation).",
      "Parameters were estimated by maximum likelihood with fixed measurement standard deviations in the AMIGO2 Matlab toolbox (CVODES solver, enhanced scatter search)."
    )
  )

  ini({
    # ---- Experimental design inputs ---------------------------------------
    # Each experiment starts from a measured inoculum N0 and BAC dose C0. They
    # set the initial conditions AND the specific BAC uptake alpha, so they
    # are carried as fixed ini() entries that a user overrides per experiment
    # (rxSolve(params = data.frame(id, linoc, conc_benzalkonium_initial))).
    # The defaults are the nominal design of the paper's Experiment 1.
    linoculum <- fixed(log(1e9)); label("Log initial viable E. coli density, the inoculum N0 (CFU/mL)") # Results 3.1.1: inocula log10(N0) of about 9 and 7 logs; default = 9 logs (Experiment 1)
    conc_benzalkonium_initial <- fixed(100); label("Initial BAC concentration in the vial, the dose C0 (mg/L)") # Results 3.1.1: C0 = 100, 200, 300 ppm; default = 100 ppm (Experiment 1)

    # ---- Inactivation kinetics (Equation 6 with the Zenodo erratum) ---------
    # Table 1 prints k = 3.75. The deposited code (BAC_Ecoli_model.m:
    # 'dNN=-10^(-k)*NN^x*BB^n') and its README erratum show that this k is the
    # negative base-10 logarithm of the rate constant, so kkill = 10^-k. The
    # estimates below are the deposit's unrounded final values
    # (inputs.model.par); Table 1 prints them rounded. They are used because
    # they reproduce Table 1's own goodness of fit (RMSE 0.54 log10 CFU/mL and
    # 9.70 ppm) whereas the rounded values do not, b being multiplied by
    # log10(C0/N0) of about -7; see the vignette.
    lkkill <- log(10^-3.75787); label("Log inactivation rate constant of the generalized rate law; units (CFU/mL)^(1 - x) * (mg/L)^(-n) / min (not stated)") # Table 1: k = 3.75 +/- 0.13; unrounded 3.75787 in BAC_Ecoli_model.m; kkill = 10^-k per the Zenodo README erratum
    rational_x <- 1.25036; label("Exponent x on the viable-cell density in the inactivation rate (unitless)") # Table 1: x = 1.25 +/- 0.15; unrounded 1.25036 in BAC_Ecoli_model.m
    dilution_n <- 1.69638; label("Coefficient of dilution n, the exponent on the BAC concentration in the inactivation rate (unitless)") # Table 1: n = 1.69 +/- 0.20; unrounded 1.69638 in BAC_Ecoli_model.m

    # ---- Specific BAC uptake (Equation 5) ----------------------------------
    uptake_a <- 1.17631; label("Intercept a of the specific BAC uptake, alpha = 10^-a * (C0/N0)^b (unitless)") # Table 1: a = 1.18 +/- 0.04; unrounded 1.17631 in BAC_Ecoli_model.m
    uptake_b <- 0.833426; label("Exponent b of the dose-to-inoculum ratio in the specific BAC uptake (unitless)") # Table 1: b = 0.83 +/- 0.01; unrounded 0.833426 in BAC_Ecoli_model.m

    # ---- Residual error -----------------------------------------------------
    # The fit weighted each response by a standard deviation estimated
    # beforehand from replicates and held fixed (Methods 2.2.2). The paper does
    # not print the two values; BAC_Ecoli_model.m computes them: sigma_C is the
    # mean of the 18 tabulated BAC replicate SDs, and sigma_N the mean over the
    # 33 sampling times of Experiments 1-6 of the replicate SD of log10 counts
    # (floored at 2), recomputed from the deposited counts.
    addSd_log_cfu <- fixed(0.17628); label("Additive residual SD on the log10 viable count (log10 CFU/mL)") # Methods 2.2.2 sigma_N; value = stdN computed in BAC_Ecoli_model.m from the deposited replicates
    addSd_benzalkonium <- fixed(5.108333); label("Additive residual SD on the extracellular BAC concentration (mg/L)") # Methods 2.2.2 sigma_C; value = mean(C_stds) in BAC_Ecoli_model.m
  })

  model({
    # ---- 1. Design inputs and specific BAC uptake --------------------------
    inoculum <- exp(linoculum)
    kkill <- exp(lkkill)
    # Equation 5: alpha = 10^-a * (C0/N0)^b, in mg/L of BAC per CFU/mL killed.
    # Equation 4 prints log10(alpha) = a + b*log10(C0/N0); the sign of a there
    # is a typesetting slip, since Equation 5, the b = 0 column of Table 1
    # (alpha = 10^-a) and the deposited code ('alpha=(B0/N0)^b/10^a') all use
    # -a.
    alpha <- 10^(-uptake_a) * (conc_benzalkonium_initial / inoculum)^uptake_b

    # ---- 2. Coupled inactivation and BAC depletion (Equation 6) -------------
    # Equation 6 prints dC/dt = +alpha*k*N^x*C^n; Equation 1 and the code
    # ('dBB=+alpha*dNN' with dNN < 0) make BAC fall as cells are inactivated.
    # Both states stay positive analytically (with x, n > 1 they decay as
    # power laws and never reach zero), but at high C0/N0 the viable count
    # falls to ~1e-9 CFU/mL, inside the integrator's absolute tolerance, and
    # an undershoot below zero makes the non-integer powers NaN. The max(, 0)
    # guards change nothing while the states are positive.
    inactivation <- kkill * max(bacteria, 0)^rational_x *
      max(benzalkonium, 0)^dilution_n
    d/dt(bacteria) <- -inactivation
    d/dt(benzalkonium) <- -alpha * inactivation

    bacteria(0) <- inoculum
    benzalkonium(0) <- conc_benzalkonium_initial

    # ---- 3. Observations ---------------------------------------------------
    # The fitted observation (BAC_Ecoli_model.m, inputs.exps.obs) is log10 of
    # the viable count with every value below the 2 log10 CFU/mL detection
    # limit set to 2; the data were floored the same way. log10(max(N, 100))
    # is that floor, written so an integrator undershoot of N below zero
    # cannot reach log10().
    log_cfu <- log10(max(bacteria, 100))
    log_cfu ~ add(addSd_log_cfu)
    benzalkonium ~ add(addSd_benzalkonium)
  })
}
