Jacobsson_2021_zoliflodacin_whoX <- function() {
  description <- "In vitro (Neisseria gonorrhoeae WHO X; extensively drug-resistant reference strain, including ceftriaxone resistance). Mechanism-based PK/PD model for zoliflodacin against N. gonorrhoeae in a dynamic hollow fiber infection model (HFIM): one-compartment apparent PK reproducing the human free (protein-unbound) zoliflodacin plasma profile drives logistic growth and sigmoid-Emax killing of two bacterial subpopulations (a fully susceptible population bact_s and a less-susceptible/resistant population bact_r carrying a gyrB D429N target mutation), each with its own growth-rate, kill-rate, half-maximal concentration and Hill coefficient, capped by a shared maximal population size POPMAX. Three simultaneously fitted outputs: free zoliflodacin concentration, total bacterial burden and resistant burden. Strain-specific parameter values from Jacobsson 2021 Table 2 (WHO X column); identical structural model to Jacobsson_2021_zoliflodacin_whoF. Fitted with the nonparametric adaptive grid (NPAG); the NPAG marginal MEANS are the typical values and the marginal SDs give independent log-normal IIV (no correlations or residual-error magnitudes were published)."
  reference <- paste(
    "Jacobsson S, Golparian D, Oxelbark J, Franceschi F, Brown D, Louie A,",
    "Drusano G, Unemo M. (2021). Pharmacodynamic Evaluation of Dosing,",
    "Bacterial Kill, and Resistance Suppression for Zoliflodacin Against",
    "Neisseria gonorrhoeae in a Dynamic Hollow Fiber Infection Model.",
    "Frontiers in Pharmacology 12:682135. doi:10.3389/fphar.2021.682135.",
    sep = " "
  )
  vignette <- "Jacobsson_2021_zoliflodacin_gonorrhoeae"
  paper_specific_parameters <- c("lc50_s", "lc50_r")

  units <- list(
    time = "h",
    dosing = "mg (nominal oral zoliflodacin dose; delivered to the central reservoir as a 3-h zero-order infusion to mimic the human free-plasma concentration-time profile)",
    concentration = "mg/L (free zoliflodacin; Cc) and log10 CFU/mL (bacterial burden; logtot and logres)"
  )

  paper_specific_compartments <- c("bact_s", "bact_r")

  # Jacobsson 2021 Methods ('Population PK/PD Mathematical Modeling') and
  # Table 2 footnote: bact_s and bact_r are the susceptible and resistant
  # (gyrB D429N) N. gonorrhoeae subpopulations in CFU/mL within the HFIM
  # extra-capillary space (modified fastidious broth); central holds the
  # free zoliflodacin mass whose concentration Cc = central/vc mimics the
  # human free-plasma profile.
  compartmentData <- list(
    central = list(analyte = "zoliflodacin (free)", units = "mg", specimen = "culture medium", verified = TRUE),
    bact_s = list(
      analyte = "Neisseria gonorrhoeae susceptible subpopulation",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_r = list(
      analyte = "Neisseria gonorrhoeae zoliflodacin-resistant (gyrB D429N) subpopulation",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Neisseria gonorrhoeae WHO X)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "N. gonorrhoeae WHO X reference strain (Unemo 2016); extensively drug-resistant (resistant to first-line ceftriaxone, cefixime and ciprofloxacin) but zoliflodacin-susceptible; zoliflodacin agar-dilution MIC 0.125 mg/L, microbroth-dilution MIC 0.25 mg/L (Jacobsson 2021 Table 1)",
    system = "Dynamic in vitro hollow fiber infection model (HFIM) with cellulosic cartridges, modified fastidious broth (mFB) at 36 C, 5% CO2; a syringe pump plus isovolumetric peristaltic dilution reproduces the human free-zoliflodacin profile (17% protein-unbound fraction, 6.47 h half-life, 3-h infusion time; single oral dose PK assumed linear across all doses; study STI_Zoli002, O'Donnell 2019)",
    duration = "7 days (168 h); quantitative viable counts on drug-free and 2-3x MIC zoliflodacin-containing GCAGP agar, dose-range sampling at 3, 6.5, 24, 48, 72, 96, 120, 144, 168 h and finer q12 h / q8 h grids for the dose-fractionation arms",
    inoculum_target = "approximately 10^5-10^6 CFU/mL (Table 2: IC2 total mean 2.922x10^5 CFU/mL)",
    regimens = "Dose-range experiments (n = 2): single oral zoliflodacin doses of 0.5, 1, 2, 3, 4, 6, 8 g; dose-fractionation experiments (n = 2): 1, 2, 3, 4 g/day given once, split q12 h and split q8 h over 24 h; plus an untreated growth control",
    notes = "In-vitro pharmacodynamic study; no human or animal subjects. The 'subjects' of the nonparametric population are the experimental HFIM arms; the NPAG marginal mean is used as the typical value and the marginal SD defines an independent log-normal IIV per parameter (Jacobsson 2021 Table 2, WHO X column). For WHO X the kill-rate constants and half-maximal concentrations were substantially higher than for WHO F; a single 2 g dose gave AUC/MIC 75.6 using the microbroth-dilution MIC (Discussion). For the schedule comparison the authors used the dose-averaged Bayesian clearance and volume, so the AUC/MIC computed from the Table 2 mean CL differs slightly from the reported value. No residual-error magnitudes were published; the proportional SD on free zoliflodacin is a stand-in from the LC-MS/MS assay imprecision (fixed, not fitted) and the two bacterial-burden SDs are fixed at zero."
  )

  ini({
    # ================================================================
    # Apparent PK reproducing the human free-zoliflodacin plasma
    # profile (Jacobsson 2021 Table 2, WHO X column). Pmetrics/NPAG
    # reports each parameter's nonparametric marginal mean, median and
    # SD; the MEANS are the typical values (medians in each comment),
    # following the sibling Pmetrics convention of
    # Le_2019_amphotericinB_deoxycholate / Hope_2019_fluconazole. The
    # nominal oral dose in mg is delivered to central and Cc = central/vc
    # is the free zoliflodacin concentration; AUC = dose/CL.
    # ================================================================
    lcl <- log(119.2)
    label("Apparent clearance of free zoliflodacin; CL (L/h)") # Table 2 WHO X mean 119.2 (median 116.6, SD 28.12)
    lvc <- log(1066)
    label("Apparent central volume of distribution; Vc (L)") # Table 2 WHO X mean 1066 (median 1081, SD 274.4)

    # ================================================================
    # Bacterial growth, kill and carrying capacity (Jacobsson 2021
    # Table 2, WHO X column). Kg and Kkill are natural-scale first-order
    # rate constants (1/h) multiplying the CFU state directly.
    # ================================================================
    lkgrow_susceptible <- log(1.163)
    label("First-order growth-rate constant of the susceptible population; Kg-s (1/h)") # Table 2 WHO X mean 1.163 (median 1.407, SD 0.4059)
    lkgrow_resistant <- log(1.206)
    label("First-order growth-rate constant of the resistant population; Kg-r (1/h)") # Table 2 WHO X mean 1.206 (median 1.680, SD 0.9231)
    lkkill_s <- log(20.74)
    label("Maximal first-order kill-rate constant of the susceptible population; Kkill-s (1/h)") # Table 2 WHO X mean 20.74 (median 18.11, SD 5.846)
    lkkill_r <- log(3.256)
    label("Maximal first-order kill-rate constant of the resistant population; Kkill-r (1/h)") # Table 2 WHO X mean 3.256 (median 3.661, SD 1.374)
    lc50_s <- log(0.7454)
    label("Free zoliflodacin concentration at half-maximal kill of the susceptible population; C50-s (mg/L)") # Table 2 WHO X mean 0.7454 (median 0.6349, SD 0.3133)
    lc50_r <- log(1.520)
    label("Free zoliflodacin concentration at half-maximal kill of the resistant population; C50-r (mg/L)") # Table 2 WHO X mean 1.520 (median 1.059, SD 1.276)
    lhill_susceptible <- log(8.494)
    label("Hill coefficient of the susceptible-population kill function; Hs (unitless)") # Table 2 WHO X mean 8.494 (median 4.963, SD 5.870)
    lhill_resistant <- log(11.68)
    label("Hill coefficient of the resistant-population kill function; Hr (unitless)") # Table 2 WHO X mean 11.68 (median 13.07, SD 5.976)
    lpopmax <- log(2.665e11)
    label("Maximal (carrying-capacity) bacterial population size; POPMAX (CFU/mL)") # Table 2 WHO X mean 2.665e11 (median 9.149e10, SD 2.896e11)
    lrbase_bact_total <- log(2.922e5)
    label("Total bacterial burden at therapy initiation; IC2 (CFU/mL)") # Table 2 WHO X mean 2.922e5 (median 2.471e5, SD 2.352e5)
    lrbase_bact_resistant <- log(8.080)
    label("Resistant bacterial burden at therapy initiation; IC3 (CFU/mL)") # Table 2 WHO X mean 8.080 (median 5.478, SD 7.135)

    # ================================================================
    # Inter-arm variability. NPAG reports only each marginal mean and
    # SD, so each is approximated by an independent log-normal with the
    # same CV, omega^2 = log(1 + (SD/mean)^2), carrying the mean as the
    # log-normal median. No correlations are published.
    # ================================================================
    etalcl ~ 0.0541583 # Table 2 WHO X 'CL' SD 28.12 on mean 119.2 -> log(1 + (28.12/119.2)^2)
    etalvc ~ 0.0641575 # Table 2 WHO X 'Vc' SD 274.4 on mean 1066 -> log(1 + (274.4/1066)^2)
    etalkgrow_susceptible ~ 0.114942 # Table 2 WHO X 'Kg-s' SD 0.4059 on mean 1.163 -> log(1 + (0.4059/1.163)^2)
    etalkgrow_resistant ~ 0.461135 # Table 2 WHO X 'Kg-r' SD 0.9231 on mean 1.206 -> log(1 + (0.9231/1.206)^2)
    etalkkill_s ~ 0.0764527 # Table 2 WHO X 'Kkill-s' SD 5.846 on mean 20.74 -> log(1 + (5.846/20.74)^2)
    etalkkill_r ~ 0.163882 # Table 2 WHO X 'Kkill-r' SD 1.374 on mean 3.256 -> log(1 + (1.374/3.256)^2)
    etalc50_s ~ 0.162681 # Table 2 WHO X 'C50-s' SD 0.3133 on mean 0.7454 -> log(1 + (0.3133/0.7454)^2)
    etalc50_r ~ 0.533399 # Table 2 WHO X 'C50-r' SD 1.276 on mean 1.520 -> log(1 + (1.276/1.520)^2)
    etalhill_susceptible ~ 0.39041 # Table 2 WHO X 'Hs' SD 5.870 on mean 8.494 -> log(1 + (5.870/8.494)^2)
    etalhill_resistant ~ 0.232523 # Table 2 WHO X 'Hr' SD 5.976 on mean 11.68 -> log(1 + (5.976/11.68)^2)
    etalpopmax ~ 0.779725 # Table 2 WHO X 'POPMAX' SD 2.896e11 on mean 2.665e11 -> log(1 + (2.896/2.665)^2)
    etalrbase_bact_total ~ 0.499507 # Table 2 WHO X 'IC2' SD 2.352e5 on mean 2.922e5 -> log(1 + (2.352/2.922)^2)
    etalrbase_bact_resistant ~ 0.576483 # Table 2 WHO X 'IC3' SD 7.135 on mean 8.080 -> log(1 + (7.135/8.080)^2)

    # ================================================================
    # Residual error. Jacobsson 2021 reports no residual-error
    # magnitudes. The free-zoliflodacin proportional SD is a stand-in
    # from the LC-MS/MS within-laboratory imprecision (Methods: CV 2.7%
    # at 10 mg/L, 2.8% at 0.5 mg/L), fixed rather than fitted; the two
    # bacterial-burden additive SDs (log10 CFU/mL scale) are fixed at
    # zero because no magnitude is published.
    # ================================================================
    propSd <- fixed(0.028)
    label("Proportional residual SD for free zoliflodacin, from the LC-MS/MS assay imprecision (fraction)") # Methods 'Zoliflodacin Concentration Determination': within-lab CV 2.8% at 0.5 mg/L
    addSd_log_total <- fixed(0)
    label("Additive residual SD for total bacterial burden; not published (log10 CFU/mL)") # Jacobsson 2021 does not report a residual-error magnitude
    addSd_logres <- fixed(0)
    label("Additive residual SD for resistant bacterial burden; not published (log10 CFU/mL)") # Jacobsson 2021 does not report a residual-error magnitude
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kgrow_susceptible <- exp(lkgrow_susceptible + etalkgrow_susceptible)
    kg_r <- exp(lkgrow_resistant + etalkgrow_resistant)
    kkill_s <- exp(lkkill_s + etalkkill_s)
    kkill_r <- exp(lkkill_r + etalkkill_r)
    c50_s <- exp(lc50_s + etalc50_s)
    c50_r <- exp(lc50_r + etalc50_r)
    hill_susceptible <- exp(lhill_susceptible + etalhill_susceptible)
    hill_resistant <- exp(lhill_resistant + etalhill_resistant)
    popmax <- exp(lpopmax + etalpopmax)
    rbase_bact_total <- exp(lrbase_bact_total + etalrbase_bact_total)
    rbase_bact_resistant <- exp(lrbase_bact_resistant + etalrbase_bact_resistant)
    kel <- cl / vc

    # Free zoliflodacin concentration driving the kill. max(.,0) guards
    # the non-integer Hill power against integration noise taking the
    # concentration slightly negative past washout.
    Cc <- central / vc
    ccp <- max(Cc, 0)

    # Populations cannot be negative; the max(.,0) guards keep the
    # per-capita rates finite if a sharply-killed state dips slightly
    # below zero during integration, which also keeps the solver stable
    # across the >10 orders of magnitude the burden spans.
    bs <- max(bact_s, 0)
    br <- max(bact_r, 0)
    cap <- 1 - (bs + br) / popmax

    kill_s <- kkill_s * ccp^hill_susceptible / (ccp^hill_susceptible + c50_s^hill_susceptible)
    kill_r <- kkill_r * ccp^hill_resistant / (ccp^hill_resistant + c50_r^hill_resistant)

    d/dt(central) <- -kel * central
    d/dt(bact_s) <- (kgrow_susceptible * cap - kill_s) * bs
    d/dt(bact_r) <- (kg_r * cap - kill_r) * br

    bact_s(0) <- rbase_bact_total - rbase_bact_resistant
    bact_r(0) <- rbase_bact_resistant

    # Observed burdens on the log10 CFU/mL scale; +1 floors the output at
    # 0 log10 where the assay detection limit clips an eradicated arm.
    log_total <- log10(bs + br + 1)
    logres <- log10(br + 1)

    Cc ~ prop(propSd)
    log_total ~ add(addSd_log_total)
    logres ~ add(addSd_logres)
  })
}
