Jacobsson_2022_zoliflodacin <- function() {
  description <- paste(
    "In vitro (hollow fiber infection model; Neisseria gonorrhoeae clinical",
    "strain SE600/18 harbouring a pre-existing GyrB S467N substitution,",
    "zoliflodacin agar MIC 0.25 mg/L, microbroth MIC 0.5 mg/L).",
    "Mechanism-based three-output population PK/PD model of zoliflodacin",
    "free-drug pharmacokinetics and bacterial killing/resistance dynamics",
    "over 7 days. One-compartment apparent PK (CL, Vc) driven by a 3-h",
    "zero-order infusion of the nominal oral dose (mg) yields free",
    "zoliflodacin concentration Cc (mg/L) mimicking adult human unbound",
    "plasma PK (17% unbound, target half-life 6.47 h). Two bacterial",
    "subpopulations -- susceptible (bact_susceptible) and in vitro selected",
    "resistant GyrB S467N + D429N mutant (bact_resistant) -- grow",
    "logistically towards a shared carrying capacity POPMAX and undergo",
    "subpopulation-specific sigmoidal Emax killing. Fitted in NPAG; typical",
    "values are the Table 2 marginal means with independent log-normal",
    "inter-arm variability matching Table 2 SD/mean.",
    sep = " "
  )
  reference <- paste(
    "Jacobsson S, Golparian D, Oxelbark J, Franceschi F, Brown D, Louie A,",
    "Drusano G, Unemo M. (2022). Pharmacodynamic Evaluation of Zoliflodacin",
    "Treatment of Neisseria gonorrhoeae Strains With Amino Acid Substitutions",
    "in the Zoliflodacin Target GyrB Using a Dynamic Hollow Fiber Infection",
    "Model. Front Pharmacol 13:874176. doi:10.3389/fphar.2022.874176.",
    "Parameter estimates: Table 2 (SE600/18). Strain characteristics:",
    "Table 1. Three-output HFIM PK/PD modeling framework as in Brown AN et",
    "al. (2015) mBio 6:e01741-15 (doi:10.1128/mBio.01741-15) and Jacobsson S",
    "et al. (2021) Front Pharmacol 12:682135 (doi:10.3389/fphar.2021.682135).",
    sep = " "
  )
  vignette <- "Jacobsson_2022_zoliflodacin"
  paper_specific_parameters <- c("lc50_s", "lc50_r")

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "zoliflodacin",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Neisseria gonorrhoeae SE600/18 susceptible subpopulation (GyrB S467N)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Neisseria gonorrhoeae SE600/18-D429N resistant subpopulation (GyrB S467N + D429N)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber infection model; Neisseria gonorrhoeae clinical strain SE600/18)",
    n_subjects = 6L,
    n_studies = 1L,
    organism = paste(
      "Neisseria gonorrhoeae clinical strain SE600/18 (isolated in Sweden,",
      "2018; MLST ST7363, NG-MAST ST20643, NG-STAR ST3537; pre-existing GyrB",
      "S467N substitution; zoliflodacin agar dilution MIC 0.25 mg/L,",
      "microbroth MIC in mFB 0.5 mg/L; ceftriaxone MIC 0.032 mg/L, cefixime",
      "0.125 mg/L, ciprofloxacin 0.5 mg/L, azithromycin 0.125 mg/L; Table 1).",
      "In vitro selected resistant subpopulation SE600/18-D429N carries GyrB",
      "S467N + D429N (zoliflodacin agar MIC 2 mg/L, microbroth MIC 4 mg/L).",
      sep = " "
    ),
    model_system = paste(
      "Dynamic two-compartment cellulosic hollow fiber infection model",
      "(FiberCell Systems Inc.) in modified Fastidious Broth (mFB) at 36 C,",
      "5% CO2 over 7 days (168 h). Initial inoculum: 10 mL of ~10^6 CFU/mL",
      "mid-log phase culture inoculated into the extracapillary space.",
      "Syringe pump infused zoliflodacin over 3 h and peristaltic pumps",
      "isovolumetrically replaced drug-containing medium with drug-free",
      "medium to mimic fasted adult human unbound plasma PK (17% unbound",
      "fraction, 6.47 h half-life; O'Donnell et al. 2019). Quantitative",
      "cultures plated on drug-free GCAGP agar (total burden) and GCAGP agar",
      "with 2x MIC zoliflodacin (resistant subpopulation; detection limit",
      ">= 100 CFU/cartridge). Broth zoliflodacin concentrations assayed by",
      "LC-MS/MS.",
      sep = " "
    ),
    dose_range = paste(
      "SE600/18 dose-range HFIM (modeled in Table 2): single oral dose",
      "equivalents of 0 (untreated growth control), 0.5, 1, 2, 3, and 4 g",
      "(500-4000 mg infused over 3 h; 6 experimental arms). Additional",
      "monoculture experiments with the isolated resistant mutant",
      "SE600/18-D429N (2-6 g single dose and 4-8 g q12h) and coculture",
      "biofitness experiments were reported descriptively without a separate",
      "PK/PD model fit.",
      sep = " "
    ),
    notes = paste(
      "Three system outputs (free zoliflodacin concentration, log10 total",
      "bacterial burden, log10 resistant bacterial burden) were fitted",
      "simultaneously in NPAG (Pmetrics) using the modeling framework of",
      "Brown et al. (2015); simulations were performed in ADAPT 5 with",
      "Bayesian posterior estimates. n_subjects = 6 reflects the 6 HFIM arms",
      "for SE600/18 (untreated control plus 0.5, 1, 2, 3, and 4 g). Table 2",
      "reports nonparametric marginal mean, median, and SD; marginal means",
      "are encoded as typical values (matching Supplementary Figure 2A-C",
      "pre-Bayesian regressions from the mean parameter vector) and marginal",
      "SDs as independent log-normal inter-arm variances",
      "omega^2 = log(1 + (SD/mean)^2). Note the bimodal/skewed NPAG marginal",
      "distributions (e.g., Vc mean 1073 L vs median 99.03 L, CL mean",
      "116.3 L/h vs median 13.11 L/h). Residual error magnitudes were not",
      "published in Jacobsson 2022.",
      sep = " "
    )
  )

  ini({
    # -------------------------------------------------------------------------
    # Apparent free-drug PK parameters (Table 2, SE600/18, marginal means).
    # Nominal oral dose (mg) is infused over 3 h into central; Cc = central/vc
    # is the unbound (free) zoliflodacin concentration (mg/L).
    # -------------------------------------------------------------------------
    lvc <- log(1073)
    label("Apparent central volume of distribution for unbound zoliflodacin (L)") # Table 2, 'Vc (L)' mean = 1073 (median 99.03, SD 1050)
    lcl <- log(116.3)
    label("Apparent clearance for unbound zoliflodacin (L/h)") # Table 2, 'CL (L/hr)' mean = 116.3 (median 13.11, SD 107.2)

    # -------------------------------------------------------------------------
    # Bacterial growth, killing, and carrying-capacity parameters (Table 2).
    # Hill exponents hill_s and hill_r are kept on the natural scale per
    # convention (NPAG estimates natural-scale positive parameters).
    # -------------------------------------------------------------------------
    lkgrow_susceptible <- log(0.68)
    label("Growth rate constant of the susceptible subpopulation Kg-s (1/h)") # Table 2, 'Kg-s (hr-1)' mean = 0.68 (median 0.117, SD 0.591)
    lkgrow_resistant <- log(0.088)
    label("Growth rate constant of the resistant subpopulation Kg-r (1/h)") # Table 2, 'Kg-r (hr-1)' mean = 0.088 (median 0.066, SD 0.050)
    lkkill_s <- log(9.087)
    label("Maximal kill rate constant of the susceptible subpopulation Kkill-s (1/h)") # Table 2, 'Kkill-s (hr-1)' mean = 9.087 (median 5.218, SD 4.065)
    lkkill_r <- log(1.820)
    label("Maximal kill rate constant of the resistant subpopulation Kkill-r (1/h)") # Table 2, 'Kkill-r (hr-1)' mean = 1.820 (median 0.520, SD 1.759)
    lc50_s <- log(0.724)
    label("Free zoliflodacin concentration for half-maximal susceptible kill C50-s (mg/L)") # Table 2, 'C50-s (mg/L)' mean = 0.724 (median 0.134, SD 0.670)
    lc50_r <- log(2.527)
    label("Free zoliflodacin concentration for half-maximal resistant kill C50-r (mg/L)") # Table 2, 'C50-r (mg/L)' mean = 2.527 (median 1.274, SD 1.802)
    hill_s <- 4.202
    label("Hill constant for susceptible subpopulation killing Hs (unitless)") # Table 2, 'Hs' mean = 4.202 (median 3.191, SD 2.350); natural scale in NPAG
    hill_r <- 13.86
    label("Hill constant for resistant subpopulation killing Hr (unitless)") # Table 2, 'Hr' mean = 13.86 (median 5.663, SD 12.78); natural scale in NPAG
    lpopmax <- log(0.261e11)
    label("Maximal bacterial population size POPMAX (CFU/mL)") # Table 2, 'POPMAX (CFU/ml)' mean = 0.261 x 10^11 (median 0.109 x 10^11, SD 0.337 x 10^11)
    lrbase_bact_susceptible <- log(8.789e5)
    label("Initial susceptible bacterial population size IC2 at therapy initiation (CFU/mL)") # Table 2, 'IC2 (CFU/ml)' mean = 8.789 x 10^5 (median 1.066 x 10^5, SD 9.209 x 10^5)
    lrbase_bact_resistant <- log(5.012)
    label("Initial resistant bacterial population size IC3 at therapy initiation (CFU/mL)") # Table 2, 'IC3 (CFU/ml)' mean = 5.012 (median 3.059, SD 3.769)

    # -------------------------------------------------------------------------
    # Inter-arm variability (NPAG marginal SD -> independent log-normal
    # omega^2 = log(1 + (SD / mean)^2); no correlations published).
    # -------------------------------------------------------------------------
    etalvc ~ 0.671714 # Table 2, 'Vc' SD 1050 on mean 1073 -> log(1 + (1050/1073)^2)
    etalcl ~ 0.614986 # Table 2, 'CL' SD 107.2 on mean 116.3 -> log(1 + (107.2/116.3)^2)
    etalkgrow_susceptible ~ 0.562677 # Table 2, 'Kg-s' SD 0.591 on mean 0.68 -> log(1 + (0.591/0.68)^2)
    etalkgrow_resistant ~ 0.279774 # Table 2, 'Kg-r' SD 0.050 on mean 0.088 -> log(1 + (0.050/0.088)^2)
    etalkkill_s ~ 0.182418 # Table 2, 'Kkill-s' SD 4.065 on mean 9.087 -> log(1 + (4.065/9.087)^2)
    etalkkill_r ~ 0.659637 # Table 2, 'Kkill-r' SD 1.759 on mean 1.820 -> log(1 + (1.759/1.820)^2)
    etalc50_s ~ 0.618635 # Table 2, 'C50-s' SD 0.670 on mean 0.724 -> log(1 + (0.670/0.724)^2)
    etalc50_r ~ 0.411122 # Table 2, 'C50-r' SD 1.802 on mean 2.527 -> log(1 + (1.802/2.527)^2)
    etahill_s ~ 0.272139 # Table 2, 'Hs' SD 2.350 on mean 4.202 -> log(1 + (2.350/4.202)^2)
    etahill_r ~ 0.615309 # Table 2, 'Hr' SD 12.78 on mean 13.86 -> log(1 + (12.78/13.86)^2)
    etalpopmax ~ 0.981016 # Table 2, 'POPMAX' SD 0.337e11 on mean 0.261e11 -> log(1 + (0.337/0.261)^2)
    etalrbase_bact_susceptible ~ 0.740917 # Table 2, 'IC2' SD 9.209e5 on mean 8.789e5 -> log(1 + (9.209/8.789)^2)
    etalrbase_bact_resistant ~ 0.448203 # Table 2, 'IC3' SD 3.769 on mean 5.012 -> log(1 + (3.769/5.012)^2)

    # -------------------------------------------------------------------------
    # Residual error (not published in Jacobsson 2022).
    # propSd uses the LC-MS/MS assay CV (2.8% at 0.5 mg/L) from the cited
    # bioanalytical method paper (Jacobsson et al. 2021, on-disk sibling) as a
    # non-fitted stand-in; bacterial-count residual SDs are held at 0.
    # -------------------------------------------------------------------------
    propSd <- fixed(0.028)
    label("Proportional residual SD for free zoliflodacin; LC-MS/MS assay CV taken from Jacobsson 2021 (fraction)") # Inherited from Jacobsson 2021 Methods ('Zoliflodacin Concentration Determination': CV 2.8% at 0.5 mg/L; cited in Jacobsson 2022 Methods)
    addSd_log_total <- fixed(0)
    label("Additive residual SD on log10 total bacterial burden; not published (log10 CFU/mL)") # Residual error magnitude not published in Jacobsson 2022
    addSd_logres <- fixed(0)
    label("Additive residual SD on log10 resistant bacterial burden; not published (log10 CFU/mL)") # Residual error magnitude not published in Jacobsson 2022
  })

  model({
    # 1. Individual parameters
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    kgrow_susceptible <- exp(lkgrow_susceptible + etalkgrow_susceptible)
    kg_r <- exp(lkgrow_resistant + etalkgrow_resistant)
    kkill_s <- exp(lkkill_s + etalkkill_s)
    kkill_r <- exp(lkkill_r + etalkkill_r)
    c50_s <- exp(lc50_s + etalc50_s)
    c50_r <- exp(lc50_r + etalc50_r)
    hill_s_i <- hill_s * exp(etahill_s)
    hill_r_i <- hill_r * exp(etahill_r)
    popmax <- exp(lpopmax + etalpopmax)
    rbase_bact_susceptible <- exp(lrbase_bact_susceptible + etalrbase_bact_susceptible)
    rbase_bact_resistant <- exp(lrbase_bact_resistant + etalrbase_bact_resistant)

    # 2. Micro-constant and PK ODE (3-h zero-order infusion into central)
    kel <- cl / vc
    d/dt(central) <- -kel * central
    Cc <- central / vc

    # 3. Sigmoid Emax killing written in log-ratio form via expit() to prevent
    #    floating-point overflow at large sampled Hill coefficients
    #    (algebraically identical to Cc^H / (C50^H + Cc^H) for Cc > 0).
    cc_pos <- max(Cc, 0)
    if (cc_pos > 0) {
      zs <- max(min(hill_s_i * log(cc_pos / c50_s), 500), -500)
      zr <- max(min(hill_r_i * log(cc_pos / c50_r), 500), -500)
      ms <- expit(zs)
      mr <- expit(zr)
    } else {
      ms <- 0
      mr <- 0
    }

    # 4. Bacterial subpopulation ODEs with shared logistic carrying capacity
    #    (Brown et al. 2015 / Jacobsson et al. 2021, 2022).
    #    Non-negative state guards keep the solver stable across >10 orders of
    #    magnitude in CFU/mL.
    ns <- max(bact_susceptible, 0)
    nr <- max(bact_resistant, 0)
    cap <- 1 - (ns + nr) / popmax

    d/dt(bact_susceptible) <- kgrow_susceptible * ns * cap - kkill_s * ms * ns
    d/dt(bact_resistant) <- kg_r * nr * cap - kkill_r * mr * nr

    bact_susceptible(0) <- rbase_bact_susceptible
    bact_resistant(0) <- rbase_bact_resistant

    # 5. Three simultaneously modeled outputs (Supplementary Figure 2A-F)
    log_total <- log10(ns + nr + 1e-30)
    logres <- log10(nr + 1e-30)

    Cc ~ prop(propSd)
    log_total ~ add(addSd_log_total)
    logres ~ add(addSd_logres)
  })
}
