Hope_2019_fluconazole <- function() {
  description <- paste(
    "Linked population pharmacokinetic-pharmacodynamic model of fluconazole",
    "for cryptococcal meningitis in adults (Hope 2019). A four-compartment PK",
    "model (gut, plasma, peripheral, cerebrospinal fluid) drives a",
    "two-subpopulation Cryptococcus neoformans model in CSF: a",
    "fluconazole-susceptible subpopulation that can only decline (first-order",
    "sigmoidal killing by CSF fluconazole) and a resistant subpopulation with",
    "logistic growth plus sigmoidal killing, reproducing the emergence of",
    "resistance seen under fluconazole monotherapy. Fitted by nonparametric",
    "Bayesian estimation (Pmetrics NPAG) to 16 Tanzanian patients (PK) and 11",
    "with serial CSF fungal counts (PD).",
    sep = " "
  )
  reference <- paste(
    "Hope, Stone, Johnson, McEntee, Farrington, Santoro-Castelazo, Liu,",
    "Lucaci, Hughes, Oliver, Giamberardino, Mfinanga, Harrison, Perfect,",
    "Bicanic. Fluconazole monotherapy is a suboptimal option for initial",
    "treatment of cryptococcal meningitis because of emergence of resistance.",
    "mBio. 2019;10(6):e02575-19. doi:10.1128/mBio.02575-19.",
    "PK typical values: Table 3 'Mean' column; PD typical values: Table 5",
    "'Mean' column (medians recorded in each comment); equations: Materials",
    "and Methods, 'PK-PD modeling' (Eqs 1-10).",
    sep = " "
  )
  vignette <- "Hope_2019_fluconazole"
  paper_specific_parameters <- c("lc50k_r", "lc50k_s", "lkgmax_r", "lkkmax_r", "lkkmax_s")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_compartments <- c("fungal_s", "fungal_r")

  compartmentData <- list(
    depot = list(analyte = "fluconazole", units = "mg", specimen = "not applicable", verified = TRUE),
    central = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fluconazole", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "fluconazole", units = "mg", specimen = "CSF", verified = TRUE),
    fungal_s = list(
      analyte = "Cryptococcus neoformans, fluconazole-susceptible subpopulation",
      units = "CFU/mL",
      specimen = "CSF",
      verified = TRUE
    ),
    fungal_r = list(
      analyte = "Cryptococcus neoformans, fluconazole-resistant subpopulation (grows on agar containing 32 mg/liter fluconazole)",
      units = "CFU/mL",
      specimen = "CSF",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "19-56 years",
    sex_female_pct = 62.5,
    disease_state = paste(
      "Adults with a first episode of cryptococcal meningitis (cryptococcal",
      "antigen and/or culture positive) receiving fluconazole as induction",
      "monotherapy. Median CD4 count 28 cells/mm3; 50% with Glasgow coma",
      "scale < 15; 63% with CSF opening pressure > 20 cm H2O; median baseline",
      "CSF fungal burden 11,200 CFU/mL (IQR 390-63,000). The PD substudy used",
      "11 of the 16 with more than one CSF fungal-density estimate."
    ),
    dose_range = "Fluconazole 800-1200 mg/day orally or intravenously, as a single or twice-daily divided dose",
    regions = "Tanzania (Muhimbili National Hospital, Dar es Salaam)",
    notes = paste(
      "Run-in study to the ACTA trial. Of 17 enrolled, one was excluded for a",
      "single PK sample. Fitting used the nonparametric adaptive grid (NPAG)",
      "algorithm of Pmetrics in two steps: the four-compartment PK first, then",
      "the two-subpopulation PD with each patient's Bayesian posterior PK",
      "parameters fixed. Typical values here are the Table 3 / Table 5 MEANS,",
      "following the convention of the same group's sibling Pmetrics model in",
      "this package (Le_2019_amphotericinB_deoxycholate); the medians are",
      "recorded in each parameter comment. Per-subject fungal densities were",
      "assayed by plating CSF onto drug-free agar (total population) and agar",
      "containing 32 mg/liter fluconazole (resistant subpopulation)."
    )
  )

  ini({
    # --- Pharmacokinetics: Hope 2019 Table 3 (16 patients). Pmetrics NPAG
    # reports the mean, median and SD of each parameter's nonparametric
    # marginal distribution. The MEANS are the typical values (sibling
    # convention, Le_2019_amphotericinB_deoxycholate); medians are in comments.
    lka <- log(4.383)
    label("First-order absorption rate constant from gut to plasma (1/h)") # Table 3, Ka mean = 4.383 (median 1.031, SD 6.483)
    lcl <- log(0.794)
    label("Clearance of fluconazole from the central compartment (L/h)") # Table 3, SCL mean = 0.794 (median 0.624, SD 0.303)
    lvc <- log(18.136)
    label("Volume of the central compartment (L)") # Table 3, V mean = 18.136 (median 10.464, SD 11.302)
    lk12 <- log(10.341)
    label("Central-to-peripheral first-order rate constant Kcp (1/h)") # Table 3, Kcp mean = 10.341 (median 0.260, SD 12.674)
    lk21 <- log(15.603)
    label("Peripheral-to-central first-order rate constant Kpc (1/h)") # Table 3, Kpc mean = 15.603 (median 14.915, SD 7.905)
    lk_central_csf <- log(27.805)
    label("Central-to-CSF first-order rate constant Kcs (1/h)") # Table 3, Kcs mean = 27.805 (median 27.189, SD 13.131)
    lk_csf_central <- log(35.756)
    label("CSF-to-central first-order rate constant Ksc (1/h)") # Table 3, Ksc mean = 35.756 (median 39.671, SD 10.776)
    lv_csf <- log(16.293)
    label("Volume of the CSF compartment (L)") # Table 3, Vcsf mean = 16.293 (median 13.425, SD 14.369)
    lfdepot <- log(0.903)
    label("Oral bioavailability of fluconazole (fraction)") # Table 3, F mean = 0.903 (median 1.000, SD 0.152)

    # --- Pharmacodynamics: Hope 2019 Table 5 (11 patients). Growth and kill
    # rates are printed as 'log10 CFU/ml/h' but enter the published ODEs as
    # natural-scale first-order rate constants (1/h), multiplying the CFU
    # state directly (Eqs 7-8); the same group's Le_2019 model documents the
    # identical labelling convention.
    lpopmax <- log(9066008.322)
    label("Maximum theoretical total fungal density in CSF (CFU/mL)") # Table 5, popmax mean = 9,066,008.322 (median 9,986,903.386, SD 2,745,844.217)
    lkkmax_s <- log(0.101)
    label("Maximum fluconazole killing rate of the susceptible subpopulation (1/h)") # Table 5, kkmax_s mean = 0.101 (median 0.035, SD 0.114)
    lc50k_s <- log(35.563)
    label("CSF fluconazole concentration at half-maximal killing of the susceptible subpopulation (mg/L)") # Table 5, C50k_s mean = 35.563 (median 37.687, SD 13.324)
    lhill_kill_susceptible <- log(12.409)
    label("Hill coefficient of the susceptible-subpopulation killing function (unitless)") # Table 5, Hk_s mean = 12.409 (median 13.691, SD 6.858)
    lkgmax_r <- log(0.031)
    label("Maximum growth rate of the resistant subpopulation (1/h)") # Table 5, Kgmax_r mean = 0.031 (median 0.030, SD 0.001)
    lkkmax_r <- log(0.039)
    label("Maximum fluconazole killing rate of the resistant subpopulation (1/h)") # Table 5, kkmax_r mean = 0.039 (median 0.041, SD 0.013)
    lc50k_r <- log(14.702)
    label("CSF fluconazole concentration at half-maximal killing of the resistant subpopulation (mg/L)") # Table 5, C50k_r mean = 14.702 (median 10.897, SD 12.898)
    lhill_kill_resistant <- log(18.020)
    label("Hill coefficient of the resistant-subpopulation killing function (unitless)") # Table 5, Hk_r mean = 18.020 (median 18.510, SD 1.882)
    lrbase_susceptible <- log(89543.363)
    label("Initial density of the susceptible subpopulation in CSF (CFU/mL)") # Table 5, Initial Condition_s mean = 89,543.363 (median 11,218.526, SD 133,792.013)
    lrbase_resistant <- log(304.542)
    label("Initial density of the resistant subpopulation in CSF (CFU/mL)") # Table 5, Initial Condition_r mean = 304.542 (median 94.955, SD 373.212)

    # --- Inter-individual variability. Pmetrics NPAG estimates a discrete
    # joint distribution over support points; Hope 2019 reports only each
    # marginal's mean and SD, so each marginal is approximated by an
    # independent log-normal with the same coefficient of variation,
    # omega^2 = log(1 + (SD / mean)^2), carrying the mean as the log-normal
    # median. No correlations are published. (Same approximation as Le_2019.)
    etalka ~ 1.159333 # Table 3, Ka: log(1 + (6.483/4.383)^2)
    etalcl ~ 0.135953 # Table 3, SCL: log(1 + (0.303/0.794)^2)
    etalvc ~ 0.328119 # Table 3, V: log(1 + (11.302/18.136)^2)
    etalk12 ~ 0.917135 # Table 3, Kcp: log(1 + (12.674/10.341)^2)
    etalk21 ~ 0.228471 # Table 3, Kpc: log(1 + (7.905/15.603)^2)
    etalk_central_csf ~ 0.201326 # Table 3, Kcs: log(1 + (13.131/27.805)^2)
    etalk_csf_central ~ 0.086937 # Table 3, Ksc: log(1 + (10.776/35.756)^2)
    etalv_csf ~ 0.575360 # Table 3, Vcsf: log(1 + (14.369/16.293)^2)
    etalfdepot ~ 0.027940 # Table 3, F: log(1 + (0.152/0.903)^2)
    etalpopmax ~ 0.087765 # Table 5, popmax: log(1 + (2745844.217/9066008.322)^2)
    etalkkmax_s ~ 0.821537 # Table 5, kkmax_s: log(1 + (0.114/0.101)^2)
    etalc50k_s ~ 0.131352 # Table 5, C50k_s: log(1 + (13.324/35.563)^2)
    etalhill_kill_susceptible ~ 0.266538 # Table 5, Hk_s: log(1 + (6.858/12.409)^2)
    etalkgmax_r ~ 0.001040 # Table 5, Kgmax_r: log(1 + (0.001/0.031)^2)
    etalkkmax_r ~ 0.105361 # Table 5, kkmax_r: log(1 + (0.013/0.039)^2)
    etalc50k_r ~ 0.570780 # Table 5, C50k_r: log(1 + (12.898/14.702)^2)
    etalhill_kill_resistant ~ 0.010849 # Table 5, Hk_r: log(1 + (1.882/18.020)^2)
    etalrbase_susceptible ~ 1.173259 # Table 5, Initial Condition_s: log(1 + (133792.013/89543.363)^2)
    etalrbase_resistant ~ 0.917017 # Table 5, Initial Condition_r: log(1 + (373.212/304.542)^2)

    # --- Residual error. Hope 2019 publishes no residual-error magnitude for
    # either the PK (only observed-vs-predicted r2 of 0.58 plasma, 0.77 CSF)
    # or the PD fits. The two PK proportional SDs are set to the LC-MS/MS assay
    # interday imprecision reported in Materials and Methods, so that stochastic
    # simulation is possible; they are assay stand-ins, not fitted residuals
    # (same device as the sibling Le_2019 model). The PD additive SDs (on the
    # log10 density scale) are fixed at zero because no magnitude is reported.
    propSd <- fixed(0.067)
    label("Proportional residual SD for plasma fluconazole, from the LC-MS/MS interday imprecision (fraction)") # Materials and Methods: plasma interday CV < 6.7%
    propSd_Ccsf <- fixed(0.053)
    label("Proportional residual SD for CSF fluconazole, from the LC-MS/MS interday imprecision (fraction)") # Materials and Methods: CSF interday CV < 5.3%
    addSd_log_total <- fixed(0)
    label("Additive residual SD for the total CSF fungal density; value not published (log10 CFU/mL)") # Hope 2019 reports no PD residual-error magnitude
    addSd_logres <- fixed(0)
    label("Additive residual SD for the resistant CSF fungal density; value not published (log10 CFU/mL)") # Hope 2019 reports no PD residual-error magnitude
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    k_csf_central <- exp(lk_csf_central + etalk_csf_central)
    v_csf <- exp(lv_csf + etalv_csf)
    fdepot <- exp(lfdepot + etalfdepot)
    kel <- cl / vc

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

    # Oral doses enter depot with bioavailability fdepot; IV doses given
    # directly into central carry F = 1.
    f(depot) <- fdepot

    # Four-compartment PK (Eqs 1-6). The printed Eqs 2-3 render both
    # central<->peripheral rate constants as 'Kcp'; Table 3 and the prose give
    # two distinct constants (Kcp central->peripheral, Kpc peripheral->central),
    # which is the only mass-balanced reading and the form used here.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k_central_csf * central + k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf

    # Plasma and CSF concentrations (Eqs 5-6).
    Cc <- central / vc
    Ccsf <- csf / v_csf

    # CSF fluconazole drives killing of both subpopulations (Eqs 7-8). Guard
    # the concentration non-negative so the non-integer Hill power is defined
    # if integration noise dips it slightly below zero past washout.
    cs_pos <- max(Ccsf, 0)
    kill_s <- kkmax_s * cs_pos^hill_kill_susceptible / (c50k_s^hill_kill_susceptible + cs_pos^hill_kill_susceptible)
    kill_r <- kkmax_r * cs_pos^hill_kill_resistant / (c50k_r^hill_kill_resistant + cs_pos^hill_kill_resistant)

    # Susceptible subpopulation declines only (growth not observable under
    # therapy); resistant subpopulation has logistic growth capped at popmax
    # plus sigmoidal killing.
    d/dt(fungal_s) <- -kill_s * fungal_s
    d/dt(fungal_r) <- kgmax_r * (1 - fungal_r / popmax) * fungal_r - kill_r * fungal_r
    fungal_s(0) <- rbase_susceptible
    fungal_r(0) <- rbase_resistant

    # Observed densities are log10 of total and resistant burden (Eqs 9-10).
    # Floor the argument so log10 is finite when a subpopulation is cleared.
    log_total <- log10(max(fungal_s + fungal_r, 1e-10))
    logres <- log10(max(fungal_r, 1e-10))

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
    log_total ~ add(addSd_log_total)
    logres ~ add(addSd_logres)
  })
}
