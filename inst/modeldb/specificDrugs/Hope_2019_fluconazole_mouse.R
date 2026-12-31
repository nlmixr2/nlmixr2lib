Hope_2019_fluconazole_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Linked pharmacokinetic-pharmacodynamic model of",
    "fluconazole against Cryptococcus neoformans in a murine model of",
    "cryptococcal meningoencephalitis (Hope 2019). A four-compartment PK",
    "model (gut, plasma, peripheral, cerebrum) with apparent oral-gavage",
    "parameters drives a two-subpopulation fungal model in the cerebrum: a",
    "fluconazole-susceptible and a resistant Cryptococcus subpopulation, each",
    "with logistic growth capped at a shared carrying capacity and sigmoidal",
    "killing by cerebral fluconazole. Fitted by nonparametric Bayesian",
    "estimation (Pmetrics NPAG) to cohorts of CD1 mice.",
    sep = " "
  )
  reference <- paste(
    "Hope, Stone, Johnson, McEntee, Farrington, Santoro-Castelazo, Liu,",
    "Lucaci, Hughes, Oliver, Giamberardino, Mfinanga, Harrison, Perfect,",
    "Bicanic. Fluconazole monotherapy is a suboptimal option for initial",
    "treatment of cryptococcal meningitis because of emergence of resistance.",
    "mBio. 2019;10(6):e02575-19. doi:10.1128/mBio.02575-19.",
    "Typical values: Table 1 'Mean' column (medians recorded in each comment);",
    "PK equations: Materials and Methods, 'PK-PD modeling' (Eqs 1-6); the",
    "murine PD growth/kill structure follows the clinical Eqs 7-8 with a",
    "susceptible growth term added (see the model comments).",
    sep = " "
  )
  vignette <- "Hope_2019_fluconazole"
  paper_specific_parameters <- c("lc50k_r", "lc50k_s", "lkgmax_r", "lkgmax_s", "lkkmax_r", "lkkmax_s")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_compartments <- c("cerebrum", "fungal_s", "fungal_r")

  compartmentData <- list(
    depot = list(analyte = "fluconazole", units = "mg", specimen = "not applicable", verified = TRUE),
    central = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    cerebrum = list(analyte = "fluconazole", units = "mg", specimen = "tissue", verified = TRUE),
    fungal_s = list(
      analyte = "Cryptococcus neoformans H99, fluconazole-susceptible subpopulation",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    ),
    fungal_r = list(
      analyte = "Cryptococcus neoformans H99, fluconazole-resistant subpopulation (grows on agar containing 32 mg/liter fluconazole)",
      units = "CFU/g",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (CD1, male)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "approximately 25 g at the time of the experiment",
    disease_state = paste(
      "Disseminated cryptococcosis with meningoencephalitis after intravenous",
      "inoculation of 6e7 CFU Cryptococcus neoformans var. grubii H99 per",
      "mouse; no immunosuppression (mice are intrinsically susceptible)."
    ),
    dose_range = "Fluconazole 25-250 mg/kg/day by oral gavage, starting 24 h postinoculation",
    notes = paste(
      "PK sampled by serial sacrifice (3 mice per time point) at 125 and 250",
      "mg/kg/day; PD (total and resistant cerebral fungal burden) over 24-240",
      "h. Fitting used the nonparametric adaptive grid (NPAG) algorithm of",
      "Pmetrics; the Bayesian posterior values from each cohort were used to",
      "fit the mathematical model. Typical values are the Table 1 MEANS",
      "(sibling convention, Le_2019_amphotericinB_deoxycholate); the medians",
      "are in each comment. PK parameters are apparent (SCL/F, V/F, Vcns/f):",
      "bioavailability is not separately identifiable from oral-only data, so",
      "it is folded into the apparent parameters and no explicit F is applied.",
      "The murine PD ODEs are not printed in the paper; Table 1 reports a",
      "susceptible growth rate (Kgmax_s) in addition to the resistant one, so",
      "both subpopulations are given logistic growth sharing the single",
      "carrying capacity popmax (the 'maximum theoretical fungal density'),",
      "with the clinical sigmoidal-kill form (Eqs 7-8)."
    )
  )

  ini({
    # --- Pharmacokinetics: Hope 2019 Table 1 (murine). Apparent oral-gavage
    # parameters (SCL/F, V/F, Vcns/f). MEANS are the typical values (sibling
    # convention, Le_2019_amphotericinB_deoxycholate); medians in comments.
    lka <- log(0.974)
    label("First-order absorption rate constant from gut to plasma (1/h)") # Table 1, Ka mean = 0.974 (median 0.974, SD 0.052)
    lcl <- log(0.006)
    label("Apparent clearance of fluconazole from the central compartment, SCL/F (L/h)") # Table 1, SCL/F mean = 0.006 (median 0.006, SD 0.000)
    lvc <- log(0.008)
    label("Apparent volume of the central compartment, V/F (L)") # Table 1, V/F mean = 0.008 (median 0.008, SD 0.001)
    lk12 <- log(2.391)
    label("Central-to-peripheral first-order rate constant Kcp (1/h)") # Table 1, Kcp mean = 2.391 (median 2.391, SD 0.026)
    lk21 <- log(15.667)
    label("Peripheral-to-central first-order rate constant Kpc (1/h)") # Table 1, Kpc mean = 15.667 (median 15.667, SD 4.741)
    lk_central_cerebrum <- log(18.853)
    label("Central-to-cerebrum first-order rate constant Kcs (1/h)") # Table 1, Kcs mean = 18.853 (median 18.853, SD 5.959)
    lk_cerebrum_central <- log(11.872)
    label("Cerebrum-to-central first-order rate constant Ksc (1/h)") # Table 1, Ksc mean = 11.872 (median 11.872, SD 1.736)
    lv_cerebrum <- log(0.024)
    label("Apparent volume of the cerebrum compartment, Vcns/f (L)") # Table 1, Vcns/f mean = 0.024 (median 0.024, SD 0.009)

    # --- Pharmacodynamics: Hope 2019 Table 1 (murine). Growth and kill rates
    # are printed as 'log10 CFU/g/h' but enter the ODEs as natural-scale
    # first-order rate constants (1/h) multiplying the CFU state directly.
    lkgmax_s <- log(0.078)
    label("Maximum growth rate of the susceptible subpopulation (1/h)") # Table 1, Kgmax_s mean = 0.078 (median 0.080, SD 0.014)
    lpopmax <- log(26294350.171)
    label("Maximum theoretical total fungal density in cerebrum (CFU/g)") # Table 1, popmax mean = 26,294,350.171 (median 42,296,494.976, SD 22,574,600.414)
    lkkmax_s <- log(0.257)
    label("Maximum fluconazole killing rate of the susceptible subpopulation (1/h)") # Table 1, kkmax_s mean = 0.257 (median 0.279, SD 0.022)
    lc50k_s <- log(25.090)
    label("Cerebral fluconazole concentration at half-maximal killing of the susceptible subpopulation (mg/L)") # Table 1, C50k_s mean = 25.090 (median 23.496, SD 1.641)
    lhill_kill_susceptible <- log(15.252)
    label("Hill coefficient of the susceptible-subpopulation killing function (unitless)") # Table 1, Hk_s mean = 15.252 (median 14.323, SD 1.167)
    lkgmax_r <- log(0.032)
    label("Maximum growth rate of the resistant subpopulation (1/h)") # Table 1, Kgmax_r mean = 0.032 (median 0.026, SD 0.007)
    lkkmax_r <- log(1.469)
    label("Maximum fluconazole killing rate of the resistant subpopulation (1/h)") # Table 1, kkmax_r mean = 1.469 (median 1.716, SD 0.436)
    lc50k_r <- log(88.795)
    label("Cerebral fluconazole concentration at half-maximal killing of the resistant subpopulation (mg/L)") # Table 1, C50k_r mean = 88.795 (median 89.265, SD 1.809)
    lhill_kill_resistant <- log(18.989)
    label("Hill coefficient of the resistant-subpopulation killing function (unitless)") # Table 1, Hk_r mean = 18.989 (median 19.822, SD 0.950)
    lrbase_susceptible <- log(148.570)
    label("Initial density of the susceptible subpopulation in cerebrum (CFU/g)") # Table 1, IC_s mean = 148.570 (median 144.106, SD 17.730)
    lrbase_resistant <- log(9.230)
    label("Initial density of the resistant subpopulation in cerebrum (CFU/g)") # Table 1, IC_r mean = 9.230 (median 10.000, SD 1.493)

    # --- Inter-individual variability. Each nonparametric marginal is
    # approximated by an independent log-normal, omega^2 = log(1 + (SD/mean)^2),
    # carrying the mean as the log-normal median (same approximation as
    # Le_2019). SCL/F has SD 0.000 in Table 1, so it carries no IIV.
    etalka ~ 0.002846 # Table 1, Ka: log(1 + (0.052/0.974)^2)
    etalvc ~ 0.015504 # Table 1, V/F: log(1 + (0.001/0.008)^2)
    etalk12 ~ 0.000118 # Table 1, Kcp: log(1 + (0.026/2.391)^2)
    etalk21 ~ 0.087620 # Table 1, Kpc: log(1 + (4.741/15.667)^2)
    etalk_central_cerebrum ~ 0.095224 # Table 1, Kcs: log(1 + (5.959/18.853)^2)
    etalk_cerebrum_central ~ 0.021157 # Table 1, Ksc: log(1 + (1.736/11.872)^2)
    etalv_cerebrum ~ 0.131576 # Table 1, Vcns/f: log(1 + (0.009/0.024)^2)
    etalkgmax_s ~ 0.031708 # Table 1, Kgmax_s: log(1 + (0.014/0.078)^2)
    etalpopmax ~ 0.552206 # Table 1, popmax: log(1 + (22574600.414/26294350.171)^2)
    etalkkmax_s ~ 0.007301 # Table 1, kkmax_s: log(1 + (0.022/0.257)^2)
    etalc50k_s ~ 0.004269 # Table 1, C50k_s: log(1 + (1.641/25.090)^2)
    etalhill_kill_susceptible ~ 0.005837 # Table 1, Hk_s: log(1 + (1.167/15.252)^2)
    etalkgmax_r ~ 0.046742 # Table 1, Kgmax_r: log(1 + (0.007/0.032)^2)
    etalkkmax_r ~ 0.084424 # Table 1, kkmax_r: log(1 + (0.436/1.469)^2)
    etalc50k_r ~ 0.000415 # Table 1, C50k_r: log(1 + (1.809/88.795)^2)
    etalhill_kill_resistant ~ 0.002500 # Table 1, Hk_r: log(1 + (0.950/18.989)^2)
    etalrbase_susceptible ~ 0.014141 # Table 1, IC_s: log(1 + (17.730/148.570)^2)
    etalrbase_resistant ~ 0.025828 # Table 1, IC_r: log(1 + (1.493/9.230)^2)

    # --- Residual error. Hope 2019 publishes no residual-error magnitude. The
    # PK proportional SD is the LC-MS/MS interday imprecision from Materials and
    # Methods (an assay stand-in enabling stochastic simulation, not a fitted
    # residual; same device as Le_2019); the PD additive SDs are fixed at zero.
    propSd <- fixed(0.067)
    label("Proportional residual SD for plasma fluconazole, from the LC-MS/MS interday imprecision (fraction)") # Materials and Methods: plasma interday CV < 6.7%
    propSd_Ccerebrum <- fixed(0.067)
    label("Proportional residual SD for cerebral fluconazole, from the LC-MS/MS interday imprecision (fraction)") # Materials and Methods: plasma interday CV < 6.7% (no cerebrum-specific value reported)
    addSd_log_total <- fixed(0)
    label("Additive residual SD for the total cerebral fungal density; value not published (log10 CFU/g)") # Hope 2019 reports no PD residual-error magnitude
    addSd_logres <- fixed(0)
    label("Additive residual SD for the resistant cerebral fungal density; value not published (log10 CFU/g)") # Hope 2019 reports no PD residual-error magnitude
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_cerebrum <- exp(lk_central_cerebrum + etalk_central_cerebrum)
    k_cerebrum_central <- exp(lk_cerebrum_central + etalk_cerebrum_central)
    v_cerebrum <- exp(lv_cerebrum + etalv_cerebrum)
    kel <- cl / vc

    kgmax_s <- exp(lkgmax_s + etalkgmax_s)
    popmax <- exp(lpopmax + etalpopmax)
    kkmax_s <- exp(lkkmax_s + etalkkmax_s)
    c50k_s <- exp(lc50k_s + etalc50k_s)
    hill_kill_susceptible <- exp(lhill_kill_susceptible + etalhill_kill_susceptible)
    kgmax_r <- exp(lkgmax_r + etalkgmax_r)
    kkmax_r <- exp(lkkmax_r + etalkkmax_r)
    c50k_r <- exp(lc50k_r + etalc50k_r)
    hill_kill_resistant <- exp(lhill_kill_resistant + etalhill_kill_resistant)
    rbase_susceptible <- exp(lrbase_susceptible + etalrbase_susceptible)
    rbase_resistant <- exp(lrbase_resistant + etalrbase_resistant)

    # Apparent oral-gavage PK: F is folded into SCL/F, V/F, Vcns/f, so the
    # gavage dose enters depot with F = 1. Rate constants Kcp/Kpc connect
    # central and peripheral; Kcs/Ksc connect central and cerebrum.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k_central_cerebrum * central + k_cerebrum_central * cerebrum
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(cerebrum) <- k_central_cerebrum * central - k_cerebrum_central * cerebrum

    Cc <- central / vc
    Ccerebrum <- cerebrum / v_cerebrum

    # Cerebral fluconazole drives killing of both subpopulations. Guard the
    # concentration non-negative for the non-integer Hill power.
    cs_pos <- max(Ccerebrum, 0)
    kill_s <- kkmax_s * cs_pos^hill_kill_susceptible / (c50k_s^hill_kill_susceptible + cs_pos^hill_kill_susceptible)
    kill_r <- kkmax_r * cs_pos^hill_kill_resistant / (c50k_r^hill_kill_resistant + cs_pos^hill_kill_resistant)

    # Both subpopulations grow logistically against a shared carrying capacity
    # popmax (total fungal density) and are killed by cerebral fluconazole. The
    # murine PD ODEs are not printed; this extends the clinical Eqs 7-8 by
    # giving the susceptible subpopulation the growth term Table 1 reports
    # (Kgmax_s). See the vignette Assumptions section.
    d/dt(fungal_s) <- kgmax_s * (1 - (fungal_s + fungal_r) / popmax) * fungal_s -
      kill_s * fungal_s
    d/dt(fungal_r) <- kgmax_r * (1 - (fungal_s + fungal_r) / popmax) * fungal_r -
      kill_r * fungal_r
    fungal_s(0) <- rbase_susceptible
    fungal_r(0) <- rbase_resistant

    log_total <- log10(max(fungal_s + fungal_r, 1e-10))
    logres <- log10(max(fungal_r, 1e-10))

    Cc ~ prop(propSd)
    Ccerebrum ~ prop(propSd_Ccerebrum)
    log_total ~ add(addSd_log_total)
    logres ~ add(addSd_logres)
  })
}
