Coletti_2020_prostateCancer_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Quantitative systems pharmacology model of",
    "prostate cancer immunotherapy in prostate-specific Pten-/- mice",
    "(Coletti 2020), extending the Peng 2016 prostate-cancer ODE framework",
    "with natural killer (NK) cells, myeloid-derived suppressor cells (MDSCs),",
    "immune checkpoint blockade (ICB: anti-CTLA-4 + anti-PD-1 cocktail), and",
    "anti-MDSC therapy (cabozantinib). Nineteen ODEs span two anatomical",
    "compartments -- the prostate gland / tumor microenvironment (ADPC, AIPC,",
    "mature dendritic cells, CTLs, NK cells, Tregs, MDSCs, IL-2, androgen) and",
    "the lymphoid tissue (functional and regulatory dendritic cells, CTLs,",
    "Tregs, IL-2) -- plus five first-order drug-decay states (vaccine V,",
    "anti-IL-2, anti-Treg, anti-MDSC, ICB). All biological states are",
    "non-dimensionalized as fold-changes relative to their 14-week-old",
    "baseline (all start at 1 except AIPC X2 = 0). Five therapies enter as",
    "unit boluses into V, antiI, antiR, antiM, or ICB; NK cell infusion enters",
    "as a +9 baseline-unit bolus into N (raising N from 1 to 10); and",
    "castration / androgen deprivation (CX) is toggled by the binary",
    "ON_TREATMENT covariate (Eq. 9). Deterministic mechanism model: 23 of 51",
    "parameters are taken from literature or computed analytically (fixed) and",
    "28 were calibrated by genetic algorithm without IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Coletti R, Leonardelli L, Parolo S, Marchetti L (2020).",
    "A QSP model of prostate cancer immunotherapy to identify effective",
    "combination therapies. Scientific Reports 10:9063.",
    "doi:10.1038/s41598-020-65590-0. PMID: 32493951. PMCID: PMC7270132.",
    "ODEs from main text Equations 1-19 and Supplementary File 2 (ColettiPCa.m);",
    "parameter values from Supplementary File 1 Table S1; built on Peng H et al.",
    "(2016) Sci Rep 6:21599 (doi:10.1038/srep21599), de Pillis L et al. (2013)",
    "Discrete Contin Dyn Syst B 18:915-943, and Shariatpanahi SP et al. (2018)",
    "J Theor Biol 442:1-10.",
    sep = " "
  )
  vignette <- "Coletti_2020_prostateCancer_mouse_qsp"

  # All 19 states are non-dimensionalized paper-mechanistic QSP variables
  # (Equations 1-19; Supplementary File 2 ColettiPCa.m).
  paper_specific_compartments <- c(
    "X1",
    "X2",
    "Dm",
    "C2",
    "N",
    "R2",
    "M",
    "I2",
    "A",
    "Df",
    "Dr",
    "C1",
    "R1",
    "I1",
    "V",
    "antiI",
    "antiR",
    "antiM",
    "ICB"
  )

  paper_specific_parameters <- c(
    "aCI",
    "aDC",
    "aDR",
    "aDfDr",
    "aDrR",
    "aIC",
    "aIN",
    "aIR",
    "aVD",
    "aXD",
    "aXM",
    "aXR",
    "dICB",
    "kCX",
    "kMC",
    "kMN",
    "kNX",
    "kRC",
    "kRN",
    "kXN",
    "kantiII",
    "kantiMM",
    "kantiRR",
    "lamA",
    "lamAI",
    "lamAM",
    "lamAR",
    "lamICB",
    "lamV",
    "mC",
    "mD",
    "mR",
    "muC",
    "muD",
    "muI",
    "muM",
    "muN",
    "muR",
    "pC",
    "pD",
    "pR",
    "rM",
    "rhoM",
    "rhoN",
    "rp1",
    "rp2",
    "sI",
    "sM",
    "sN"
  )
  units <- list(
    time = "day",
    dosing = paste(
      "unitless (normalized therapy bolus: 1 unit per dose into V, antiI,",
      "antiR, antiM, or ICB; 9 baseline units into N at t = 0 for NK cell",
      "infusion; androgen deprivation toggled via ON_TREATMENT = 1)",
      sep = " "
    ),
    concentration = "unitless (fold-change relative to 14-week-old mouse baseline)"
  )

  dosing <- c("V", "antiI", "antiR", "antiM", "ICB", "N")

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Androgen deprivation therapy (castration, CX) indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intact / no androgen deprivation)",
      notes = paste(
        "1 = castration / androgen deprivation therapy active (1_CX = 1 in",
        "Eq. 9; androgen decays exponentially at rate lamA = ln(2)/7 per day,",
        "driving ADPC apoptosis and mutation into AIPC); 0 = intact mouse",
        "(1_CX = 0; androgen remains constant at A = 1 and AIPC does not",
        "emerge). Supports both constant (from t = 0) and time-varying",
        "castration schedules. Corresponds to the Boolean function 1_CX in",
        "main text Eq. 9 and parameter ocx in Supplementary File 2 (ColettiPCa.m).",
        sep = " "
      ),
      source_name = "1_CX"
    )
  )

  compartmentData <- list(
    X1 = list(
      analyte = "androgen-dependent prostate cancer cells (ADPC), normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    X2 = list(
      analyte = "androgen-independent prostate cancer cells (AIPC), normalized to baseline ADPC",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    Dm = list(
      analyte = "mature dendritic cells in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    C2 = list(
      analyte = "cytotoxic T lymphocytes (CTLs) in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    N = list(
      analyte = "natural killer (NK) cells in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    R2 = list(
      analyte = "regulatory T cells (Tregs) in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    M = list(
      analyte = "myeloid-derived suppressor cells (MDSCs) in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    I2 = list(
      analyte = "interleukin-2 (IL-2) in prostate gland, normalized to baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    A = list(
      analyte = "androgen in prostate gland, normalized to intact baseline",
      units = "fold-change",
      specimen = "tumor",
      verified = TRUE
    ),
    Df = list(
      analyte = "functional dendritic cells in lymphoid tissue, normalized to baseline",
      units = "fold-change",
      specimen = "lymph",
      verified = TRUE
    ),
    Dr = list(
      analyte = "regulatory dendritic cells in lymphoid tissue, normalized to baseline",
      units = "fold-change",
      specimen = "lymph",
      verified = TRUE
    ),
    C1 = list(
      analyte = "cytotoxic T lymphocytes (CTLs) in lymphoid tissue, normalized to baseline",
      units = "fold-change",
      specimen = "lymph",
      verified = TRUE
    ),
    R1 = list(
      analyte = "regulatory T cells (Tregs) in lymphoid tissue, normalized to baseline",
      units = "fold-change",
      specimen = "lymph",
      verified = TRUE
    ),
    I1 = list(
      analyte = "interleukin-2 (IL-2) in lymphoid tissue, normalized to baseline",
      units = "fold-change",
      specimen = "lymph",
      verified = TRUE
    ),
    V = list(
      analyte = "dendritic-cell vaccine activity, normalized",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    antiI = list(
      analyte = "anti-IL-2 monoclonal antibody activity, normalized",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    antiR = list(
      analyte = "anti-CD25 (anti-Treg) monoclonal antibody activity, normalized",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    antiM = list(
      analyte = "cabozantinib (anti-MDSC) drug activity, normalized",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    ICB = list(
      analyte = "immune checkpoint blockade (anti-CTLA-4 + anti-PD-1 cocktail) activity, normalized",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (prostate-specific Pten-/-; supplemented with in vitro human PCa and Pten-/- mouse cell co-culture data)",
    n_subjects = NA_integer_,
    n_studies = 4L,
    age_range = "14-21 weeks (in vivo Pten-/- mice; 7-week calibration horizon starting at 14 weeks of age)",
    disease_state = "prostate cancer (androgen-dependent and castration-resistant / androgen-independent prostate cancer)",
    dose_range = paste(
      "Seven treatments: castration / androgen deprivation (CX, ON_TREATMENT = 1);",
      "mature DC vaccine (V, 1 unit at t = 0); anti-IL-2 mAb (AI, 1 unit at t = 0);",
      "anti-CD25 / anti-Treg mAb (AR, 1 unit at t = 0); NK cell infusion (NK, +9",
      "baseline units into N at t = 0 giving N(0+) = 10); ICB anti-CTLA-4 +",
      "anti-PD-1 cocktail (ICB, 1 unit 3x/week Mon/Wed/Fri for 4 weeks);",
      "anti-MDSC cabozantinib (AM, 1 unit 5 days/week Mon-Fri for 4 weeks).",
      sep = " "
    ),
    notes = paste(
      "Calibrated jointly against four published preclinical datasets (Materials",
      "and Methods, 'Experimental data'): (1) Peng et al. (2016) tumor volume,",
      "CTL, and Treg fold-changes over 5 weeks in 14-week-old Pten-/- mice across",
      "7 treatment protocols (untreated, CX, V, CX+V, CX+AI, CX+AR, CX+V+AR);",
      "(2) Garcia et al. (2014) untreated Pten-/- mouse prostate CTL and MDSC",
      "ratios at weeks 6, 9, and 16 plus 42% in vitro CTL reduction by MDSCs;",
      "(3) Lin et al. (2017) 50% tumor reduction over 48 h in human PCa cell",
      "lines co-cultured with NK cells; and (4) Lu et al. (2017) castration-",
      "resistant Pten-/- mouse tumor and MDSC ratios after 4 weeks of ICB,",
      "cabozantinib (AM), or ICB+AM initiated 21 days post-castration.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # 51 model parameters from Supplementary File 1 Table S1 (pp. 10-12).
    # Per Materials and Methods ('Model calibration'), 23 parameters were taken
    # directly from the literature or computed analytically (wrapped in fixed())
    # and 28 parameters were numerically estimated via genetic algorithm (bare).
    # No IIV or residual error was fitted.
    # =========================================================================

    # --- Tumor proliferation, death, and mutation ----------------------------
    rp1 <- 3.63e-2; label("Proliferation rate of ADPC cells (1/day)")                                 # Table S1, p. 11: 'rp1' = 3.63e-2 day^-1 (optimized +/-30% around Peng 2016)
    rp2 <- 1.70e-1; label("Proliferation rate of AIPC cells (1/day)")                                 # Table S1, p. 11: 'rp2' = 1.70e-1 day^-1 (optimized +/-30% around Peng 2016)
    kdeath_tumor_androgen_dependent <- 1.01e-2; label("Death rate of ADPC cells under androgen deprivation (1/day)")              # Table S1, p. 12: 'mu1' = 1.01e-2 day^-1 (optimized +/-30% around Peng 2016)
    kdeath_tumor_androgen_independent <- 1.48e-1; label("Death rate of AIPC cells (1/day)")                                         # Table S1, p. 12: 'mu2' = 1.48e-1 day^-1 (optimized +/-30% around Peng 2016)
    rM  <- 8.11e-1; label("Mutation rate of ADPC into AIPC under androgen deprivation (1/day)")       # Table S1, p. 11: 'rM' = 8.11e-1 day^-1 (optimized +/-30% around Peng 2016)

    # --- Tumor killing by CTLs and NK cells ----------------------------------
    kCX  <- 6.55e-4; label("Killing rate of tumor cells by CTLs (1/day)")                             # Table S1, p. 10: 'kCX' = 6.55e-4 day^-1 (optimized in [0, kCX_Peng])
    dICB <- 1.09e+1; label("Effect of ICB drugs on CTL tumor-killing rate (unitless)")                # Table S1, p. 11: 'deltaICB' = 1.09e+1 (optimized in [1, 100])
    kNX  <- 7.22e-3; label("Maximal killing rate of tumor cells by NK cells (1/day)")                 # Table S1, p. 11: 'kNX' = 7.22e-3 day^-1 (optimized in [0.001, 10]/7)
    kRN  <- 2.07;    label("Treg-dependent inhibition coefficient on NK killing (unitless)")          # Table S1, p. 11: 'kRN' = 2.07 (optimized in [0.001, 10])
    kMN  <- 3.88;    label("MDSC-dependent inhibition coefficient on NK killing (unitless)")          # Table S1, p. 10: 'kMN' = 3.88 (optimized in [0.001, 10])

    # --- Dendritic cell recruitment, migration, transformation, and death ----
    aVD <- 8.08e-1; label("Activation rate of mature dendritic cells by vaccine (1/day)")             # Table S1, p. 10: 'aVD' = 8.08e-1 day^-1 (optimized +/-30% around Peng 2016)
    aXD <- 1.911;   label("Recruitment of mature dendritic cells by dying tumor cells (unitless)")    # Table S1, p. 10 prints 'aXD' = 2.73e-1 (erroneously divided by teta = 7 days/week); ColettiPCa.m leaves dimensionless axd unscaled by 1/teta; 7 * 0.273 = 1.911 reproduces Figs 3-6, S10, and Supp 3 LSA
    mD  <- 9.36e-1; label("Migration rate of mature dendritic cells out of prostate gland (1/day)")   # Table S1, p. 11: 'mD' = 9.36e-1 day^-1 (optimized +/-30% around Peng 2016)
    pD  <- fixed(0.5);     label("Probability of migrating mature DCs reaching lymphoid tissue, from Peng 2016 (fraction)") # Table S1, p. 11: 'pD' = 0.5 (taken from Peng 2016)
    aDfDr <- fixed(1.43e-2); label("Transformation rate of functional DCs to regulatory DCs, from Peng 2016 (1/day)")       # Table S1, p. 10: 'aDfDr' = 1.43e-2 day^-1 (taken from Peng 2016)
    muD <- fixed(9.29e-2); label("Death rate of regulatory dendritic cells, from Peng 2016 (1/day)")  # Table S1, p. 12: 'muD' = 9.29e-2 day^-1 (taken from Peng 2016)

    # --- CTL activation, proliferation, migration, inhibition, and death -----
    aDC <- 4.24e-1; label("Activation rate of CTLs by dendritic cells (1/day)")                       # Table S1, p. 10: 'aDC' = 4.24e-1 day^-1 (optimized +/-30% around Peng 2016; shared by Dm in Eq. 4 and Df in Eq. 12 per ColettiPCa.m)
    aIC <- 7.70e+2; label("Maximal activation rate of CTLs by IL-2 (1/day)")                          # Table S1, p. 10: 'aIC' = 7.70e+2 day^-1 (unconstrained optimization)
    sI  <- 7.72e+4; label("IL-2 saturation level for CTL clonal expansion (unitless)")                # Table S1, p. 11: 'sI' = 7.72e+4 (optimized +/-30% around Rutter & Kuang 2017)
    mC  <- 4.29e-1; label("Migration rate of CTLs out of lymphoid tissue (1/day)")                    # Table S1, p. 11: 'mC' = 4.29e-1 day^-1 (optimized +/-30% around Peng 2016)
    pC  <- fixed(0.5);     label("Probability of migrating CTLs reaching prostate gland, from Peng 2016 (fraction)")         # Table S1, p. 11: 'pC' = 0.5 (taken from Peng 2016)
    kRC <- 1.00e-1; label("Treg-dependent inhibition rate of CTLs (1/day)")                           # Table S1, p. 11: 'kRC' = 1.00e-1 day^-1 (optimized in [0, kRC_Peng])
    kMC <- 9.62e-2; label("MDSC-dependent inhibition rate of CTLs (1/day)")                           # Table S1, p. 10: 'kMC' = 9.62e-2 day^-1 (optimized in [0.001, 10])
    muC <- 1.46e-1; label("Death rate of CTLs (1/day)")                                               # Table S1, p. 12: 'muC' = 1.46e-1 day^-1 (optimized +/-30% around Peng 2016)

    # --- NK cell source, death, tumor inactivation, and IL-2 stimulation -----
    rhoN <- fixed(9.00e-2); label("Constitutive source rate of NK cells, from tumor-free steady state (1/day)")             # Table S1, p. 12 & Eq. 5: 'rhoN' = 9.00e-2 day^-1
    muN  <- fixed(9.00e-2); label("Death rate of NK cells, scaled from de Pillis 2013 (1/day)")       # Table S1, p. 12 & Eq. 5: 'muN' = 9.00e-2 day^-1
    kXN  <- 1.60e-3; label("Inactivation rate of NK cells by tumor cells (1/day)")                    # Table S1, p. 11: 'kXN' = 1.60e-3 day^-1 (optimized in [0.0001, 1])
    aIN  <- 7.43e-2; label("Maximal activation rate of NK cells by IL-2 (1/day)")                     # Table S1, p. 10: 'aIN' = 7.43e-2 day^-1 (optimized +/-30% around de Pillis 2013)
    sN   <- 1.49e+2; label("IL-2 saturation level for NK cell clonal expansion (unitless)")           # Table S1, p. 11: 'sN' = 1.49e+2 (optimized +/-30% around de Pillis 2013)

    # --- Treg activation, migration, death, and anti-Treg depletion ----------
    aDR     <- fixed(1.06e-1); label("Activation rate of Tregs by mature dendritic cells, from Peng 2016 (1/day)")          # Table S1, p. 10: 'aDR' = 1.06e-1 day^-1 (taken from Peng 2016)
    aDrR    <- fixed(6.75e-2); label("Activation rate of Tregs by regulatory dendritic cells, from Peng 2016 (1/day)")      # Table S1, p. 10: 'aDrR' = 6.75e-2 day^-1 (taken from Peng 2016)
    aIR     <- fixed(5.06e-2); label("Activation rate of Tregs by IL-2, from Peng 2016 (1/day)")      # Table S1, p. 10: 'aIR' = 5.06e-2 day^-1 (taken from Peng 2016)
    aXR     <- fixed(2.06e-2); label("Activation rate of Tregs by tumor cells, from Peng 2016 (1/day)")                     # Table S1, p. 10: 'aXR' = 2.06e-2 day^-1 (taken from Peng 2016)
    mR      <- fixed(1.43e-2); label("Migration rate of Tregs out of lymphoid tissue, from Peng 2016 (1/day)")              # Table S1, p. 11: 'mR' = 1.43e-2 day^-1 (taken from Peng 2016)
    pR      <- fixed(0.5);     label("Probability of migrating Tregs reaching prostate gland, from Peng 2016 (fraction)")   # Table S1, p. 11: 'pR' = 0.5 (taken from Peng 2016)
    muR     <- fixed(8.07e-2); label("Death rate of Tregs, from Peng 2016 (1/day)")                   # Table S1, p. 12: 'muR' = 8.07e-2 day^-1 (taken from Peng 2016)
    kantiRR <- fixed(1.43);    label("Depletion rate of Tregs by anti-Treg antibody, from Peng 2016 (1/day)")               # Table S1, p. 10: 'kantiRR' = 1.43 day^-1 (taken from Peng 2016)

    # --- MDSC source, death, tumor activation, and anti-MDSC depletion -------
    rhoM    <- 3.24e-1; label("Constitutive source rate of MDSCs (1/day)")                            # Table S1, p. 12: 'rhoM' = 3.24e-1 (optimized +/-30% around Shariatpanahi 2018; unit day^-1 omitted in Table S1)
    muM     <- 2.94e-1; label("Death rate of MDSCs (1/day)")                                          # Table S1, p. 12: 'muM' = 2.94e-1 day^-1 (optimized +/-30% around Shariatpanahi 2018)
    aXM     <- 6.70e+2; label("Maximal activation rate of MDSCs by tumor cells (1/day)")              # Table S1, p. 10: 'aXM' = 6.70e+2 day^-1 (optimized +/-30% around Shariatpanahi 2018)
    sM      <- 1.82e+4; label("Tumor cell saturation level for MDSC expansion (unitless)")            # Table S1, p. 11: 'sM' = 1.82e+4 (optimized +/-30% around Shariatpanahi 2018)
    kantiMM <- 7.57e+1; label("Inhibition rate of MDSCs by cabozantinib (1/day)")                     # Table S1, p. 10: 'kantiMM' = 7.57e+1 day^-1 (optimized in [0, 100])

    # --- IL-2 production, degradation, and anti-IL-2 neutralization ----------
    aCI     <- fixed(5.84e-2); label("Production rate of IL-2 by CTLs, from Peng 2016 (1/day)")       # Table S1, p. 10: 'aCI' = 5.84e-2 day^-1 (taken from Peng 2016)
    muI     <- fixed(3.05e-2); label("Degradation rate of IL-2, from Peng 2016 (1/day)")              # Table S1, p. 12: 'muI' = 3.05e-2 day^-1 (taken from Peng 2016)
    kantiII <- fixed(7.14e-1); label("Neutralization rate of IL-2 by anti-IL-2 antibody, from Peng 2016 (1/day)")           # Table S1, p. 10: 'kantiII' = 7.14e-1 day^-1 (taken from Peng 2016)

    # --- Androgen and treatment decay rates (ln(2) / t_half) -----------------
    lamA   <- fixed(9.90e-2); label("Androgen decay rate under castration, t1/2 = 7 day (1/day)")     # Table S1, p. 12 & Eq. 9: 'lamA' = 9.90e-2 day^-1
    lamV   <- fixed(9.90e-2); label("Vaccine decay rate, t1/2 = 7 day (1/day)")                       # Table S1, p. 12 & Eq. 15: 'lamV' = 9.90e-2 day^-1
    lamAI  <- fixed(9.90e-2); label("Anti-IL-2 antibody decay rate, t1/2 = 7 day (1/day)")            # Table S1, p. 12 & Eq. 16: 'lamAI' = 9.90e-2 day^-1
    lamAR  <- fixed(9.90e-2); label("Anti-Treg antibody decay rate, t1/2 = 7 day (1/day)")            # Table S1, p. 12 & Eq. 17: 'lamAR' = 9.90e-2 day^-1
    lamAM  <- fixed(4.75);    label("Cabozantinib (anti-MDSC) decay rate, t1/2 = 3.5 h (1/day)")      # Table S1, p. 12 & Eq. 18: 'lamAM' = 4.75 day^-1
    lamICB <- fixed(1.39e-1); label("ICB antibody cocktail decay rate, t1/2 = 5 day (1/day)")         # Table S1, p. 12 & Eq. 19: 'lamICB' = 1.39e-1 day^-1
  })

  model({
    # ---- Initial conditions (14-week-old Pten-/- mouse baseline) ------------
    # All biological variables are expressed as fold-change relative to their
    # initial values (main text 'The mathematical model', ColettiPCa.m). AIPC
    # starts at 0 and emerges only under androgen deprivation (ON_TREATMENT=1).
    # The five treatment states (V, antiI, antiR, antiM, ICB) start at 0 and
    # are driven by unit boluses from the event table; NK infusion is delivered
    # as a +9 unit bolus into N at t = 0 (raising N from 1 to 10).
    X1(0) <- 1
    X2(0) <- 0
    Dm(0) <- 1
    C2(0) <- 1
    N(0)  <- 1
    R2(0) <- 1
    M(0)  <- 1
    I2(0) <- 1
    A(0)  <- 1
    Df(0) <- 1
    Dr(0) <- 1
    C1(0) <- 1
    R1(0) <- 1
    I1(0) <- 1

    # ---- Shared tumor-killing rate expressions ------------------------------
    ctlKill <- kCX * (1 + dICB * ICB) * C2
    nkKill  <- kNX * (exp(-kRN * R2) + exp(-kMN * M)) * N
    tumorTot <- X1 + X2

    # ---- Prostate gland / tumor microenvironment compartment (Eqs. 1-9) -----
    d/dt(X1) <- rp1 * A * X1 - kdeath_tumor_androgen_dependent * (1 - A) * X1 - rM * (1 - A) * X1 -
      ctlKill * X1 - nkKill * X1                                              # Eq. 1 (ADPC)
    d/dt(X2) <- rp2 * X2 - kdeath_tumor_androgen_independent * X2 + rM * (1 - A) * X1 -
      ctlKill * X2 - nkKill * X2                                              # Eq. 2 (AIPC)
    d/dt(Dm) <- aVD * V + aXD * (
      kdeath_tumor_androgen_dependent * (1 - A) * X1 + kdeath_tumor_androgen_independent * X2 + ctlKill * tumorTot + nkKill * tumorTot
    ) - mD * Dm                                                               # Eq. 3 (mature DC; R2 in nkKill per ColettiPCa.m)
    d/dt(C2) <- aDC * Dm + aIC * C2 * I2 / (sI + I2) + pC * mC * C1 -
      kRC * R2 * C2 - kMC * M * C2 - muC * C2                                 # Eq. 4 (prostate CTL)
    d/dt(N)  <- rhoN - muN * N - kXN * N * tumorTot +
      aIN * N * I2 / (sN + I2)                                                # Eq. 5 (NK cells)
    d/dt(R2) <- aDR * Dm + aIR * I2 + pR * mR * R1 + aXR * tumorTot -
      muR * R2 - kantiRR * antiR * R2                                         # Eq. 6 (prostate Treg)
    d/dt(M)  <- rhoM - muM * M + aXM * tumorTot / (sM + tumorTot) -
      kantiMM * antiM * M                                                     # Eq. 7 (MDSC)
    d/dt(I2) <- aCI * C2 - muI * I2 - kantiII * antiI * I2                    # Eq. 8 (prostate IL-2)
    d/dt(A)  <- lamA * (1 - A) - lamA * ON_TREATMENT                          # Eq. 9 (androgen; ON_TREATMENT = 1_CX)

    # ---- Lymphoid tissue compartment (Eqs. 10-14) ---------------------------
    d/dt(Df) <- pD * mD * Dm - aDfDr * Df                                     # Eq. 10 (functional DC)
    d/dt(Dr) <- aDfDr * Df - muD * Dr                                         # Eq. 11 (regulatory DC)
    d/dt(C1) <- aDC * Df + aIC * C1 * I1 / (sI + I1) - mC * C1 -
      kRC * R1 * C1 - muC * C1                                                # Eq. 12 (lymphoid CTL; aDC shared per ColettiPCa.m)
    d/dt(R1) <- aDrR * Dr + aIR * I1 - mR * R1 - muR * R1 -
      kantiRR * antiR * R1                                                    # Eq. 13 (lymphoid Treg)
    d/dt(I1) <- aCI * C1 - muI * I1 - kantiII * antiI * I1                    # Eq. 14 (lymphoid IL-2)

    # ---- Treatment decay equations (Eqs. 15-19) -----------------------------
    d/dt(V)     <- -lamV * V                                                  # Eq. 15 (vaccine)
    d/dt(antiI) <- -lamAI * antiI                                             # Eq. 16 (anti-IL-2)
    d/dt(antiR) <- -lamAR * antiR                                             # Eq. 17 (anti-Treg)
    d/dt(antiM) <- -lamAM * antiM                                             # Eq. 18 (cabozantinib / anti-MDSC)
    d/dt(ICB)   <- -lamICB * ICB                                              # Eq. 19 (anti-CTLA-4 + anti-PD-1 ICB)

    # ---- Observable (ColettiPCa.m y1 = X1 + X2) -----------------------------
    tumor_total <- tumorTot
  })
}
