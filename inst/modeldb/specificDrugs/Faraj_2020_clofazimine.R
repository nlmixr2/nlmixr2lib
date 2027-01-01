Faraj_2020_clofazimine <- function() {
  description <- paste(
    "Combined population PK/PD model for oral clofazimine monotherapy in",
    "treatment-naive adults with pulmonary tuberculosis (Faraj 2020): a",
    "two-compartment disposition PK model with first-order absorption,",
    "absorption lag time, interindividual variability on CL/F, Vc/F, and ka,",
    "interoccasion variability on bioavailability F across five sampling",
    "occasions, and proportional residual error, linked sequentially to the",
    "Multistate Tuberculosis Pharmacometric (MTP) three-state bacterial",
    "disease model (fast-, slow-, and nonmultiplying Mycobacterium",
    "tuberculosis substates; fixed growth and transfer parameters from Clewe",
    "2016) with re-estimated carrying capacity Bmax (with IIV) and a linear",
    "second-order clofazimine killing effect (NDslope) on the nonmultiplying",
    "persister substate that explains the paradoxical increase in sputum CFU",
    "counts via Gompertz density-dependent regrowth."
  )
  reference <- paste(
    "Faraj A, Svensson RJ, Diacon AH, Simonsson USH. (2020).",
    "Drug Effect of Clofazimine on Persisters Explains an Unexpected",
    "Increase in Bacterial Load in Patients.",
    "Antimicrob Agents Chemother 64(5):e01905-19.",
    "doi:10.1128/AAC.01905-19. PMID:32122887. PMCID:PMC7179644.",
    "MTP natural-growth structure and fixed transfer rates from",
    "Clewe O, Aulin L, Hu Y, Coates ARM, Simonsson U. (2016).",
    "J Antimicrob Chemother 71(4):964-974. doi:10.1093/jac/dkv416.",
    "Clinical trial data from Diacon AH et al. (2015).",
    "Am J Respir Crit Care Med 191(8):943-953.",
    "doi:10.1164/rccm.201410-1801OC.",
    sep = " "
  )
  vignette <- "Faraj_2020_clofazimine_pyrazinamide"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L for plasma Cc; natural-log CFU/mL for log_cfu"
  )

  compartmentData <- list(
    depot = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fast = list(
      analyte = "Mycobacterium tuberculosis (fast-multiplying substate)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    slow = list(
      analyte = "Mycobacterium tuberculosis (slow-multiplying substate)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    nonm = list(
      analyte = "Mycobacterium tuberculosis (nonmultiplying persister substate)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    OCC = list(
      description = "PK sampling occasion indicator for between-occasion variability on clofazimine bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Maps the five PK sampling days in Supplementary Text 2 and 4",
        "(DAY = 0, 1, 2, 7, 13, i.e., treatment days 1, 2, 3, 8, and 14)",
        "to OCC = 1, 2, 3, 4, 5. Any other value (e.g., OCC = 0 on",
        "non-PK-sampling days or pre-treatment) sets the IOV shift to 0.",
        "Because depot carries alag(depot), event tables should carry each",
        "dose's OCC across its interval and pass addlKeepsCov = FALSE to",
        "rxSolve()."
      ),
      source_name = "DAY"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kgrow",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F (Results: no statistically significant",
        "covariate relationship found; median study weight 53 kg per",
        "Methods Eqs. 7-8). Omitted from the final published NONMEM",
        "control streams (Supplementary Text 2 and Text 4)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL/F and V/F and not retained in the final model (Results; Supplementary Text 2).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL/F and V/F as SEX and not retained in the final model (Results; Supplementary Text 2).",
      source_name = "SEX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "adults (details in Diacon et al. 2015, AJRCCM 191:943-953)",
    weight_median = "53 kg (study median reported in Methods Eqs. 7-8)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Faraj 2020 (South African trial cohort, Diacon et al. 2015)",
    disease_state = "Confirmed treatment-naive pulmonary tuberculosis (Mycobacterium tuberculosis), assumed to be in stationary phase of infection (150 days post-infection) at treatment start.",
    dose_range = "Clofazimine oral monotherapy: 300 mg once daily loading dose on days 1-3 followed by 100 mg once daily on days 4-14.",
    regions = "South Africa (two centers: University of Cape Town and Pharma Ethics Pty. Ltd.)",
    notes = paste(
      "Phase IIa, two-center, open-label, randomized 14-day EBA trial",
      "(Diacon et al. 2015). PK plasma sampling hourly predose to 5 h",
      "postdose on days 1, 2, 3, and 8, plus 10, 16, and 24 h on day 14.",
      "Overnight (16 h) sputum CFU counts quantified daily in replicate",
      "from 2 days before treatment start through day 14. NONMEM 7.3",
      "(FOCE+I); 90% CIs by 1,000-sample nonparametric bootstrap (Table 1)."
    )
  )

  paper_specific_parameters <- c(
    "lk_fast_nonm",
    "lk_slow_nonm",
    "lk_slow_fast",
    "lk_nonm_slow",
    "lk_fast_slow_time_slope"
  )

  ini({
    # =========================================================================
    # Clofazimine two-compartment oral PopPK parameters (Faraj 2020 Table 1;
    # structure verified against Supplementary Text 2 and Text 4).
    # Note: Supplementary Text 4 carries unrounded Stage-1 estimates
    # TVCL = 12.47, TVQ = 63.32, TVALAG1 = 0.6241; Table 1 values are used.
    # =========================================================================
    lcl <- log(12.5)
    label("Apparent oral clearance CL/F (L/h)") # Table 1 Population PK parameters of CLO: CL/F = 12.5 L/h (145% RSE)

    lvc <- log(1138)
    label("Apparent central volume of distribution Vc/F (L)") # Table 1: Vc/F = 1,138 L (18.4% RSE)

    lka <- log(0.67)
    label("First-order absorption rate constant ka (1/h)") # Table 1: ka = 0.67 1/h (50% RSE)

    lq <- log(63.3)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 1: Q/F = 63.3 L/h (12.7% RSE)

    lvp <- log(8062)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Table 1: Vp/F = 8,062 L (82.7% RSE)

    ltlag <- log(0.62)
    label("Absorption lag time tlag (h)") # Table 1: tlag = 0.62 h (0.75% RSE)

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability anchor F (fraction)") # Table 1: F = 1 (FIX)

    # =========================================================================
    # MTP disease model parameters (Faraj 2020 Table 1; all fixed to in vitro
    # estimates of Clewe et al. 2016 except Bmax). Time scale of these rates
    # is days; Supplementary Text 4 converts to hours inside $DES via /24.
    # =========================================================================
    lkgrow <- fixed(log(0.206))
    label("Fast-multiplying bacterial growth rate kG, from Clewe 2016 (1/day)") # Table 1 MTP model parameters: kG = 0.206 day^-1 (FIX)

    lk_fast_nonm <- fixed(log(8.98e-7))
    label("Transfer rate from fast- to nonmultiplying state kFN, from Clewe 2016 (1/day)") # Table 1: kFN = 8.98e-7 day^-1 (FIX); Text 4 uses 8.97e-7

    lk_slow_nonm <- fixed(log(0.186))
    label("Transfer rate from slow- to nonmultiplying state kSN, from Clewe 2016 (1/day)") # Table 1: kSN = 0.186 day^-1 (FIX)

    lk_slow_fast <- fixed(log(0.0145))
    label("Transfer rate from slow- to fast-multiplying state kSF, from Clewe 2016 (1/day)") # Table 1: kSF = 0.0145 day^-1 (FIX)

    lk_nonm_slow <- fixed(log(0.00123))
    label("Transfer rate from non- to slow-multiplying state kNS, from Clewe 2016 (1/day)") # Table 1: kNS = 0.00123 day^-1 (FIX); Eq. 2-3 and Text 4 confirm N->S

    lk_fast_slow_time_slope <- fixed(log(0.00166))
    label("Time-dependent slope of fast-to-slow transfer kFSlin, from Clewe 2016 (1/day^2)") # Table 1: kFSlin = 0.00166 day^-2 (FIX)

    lrbase_fast <- fixed(log(4.11))
    label("Initial fast-multiplying bacterial count at infection F0, from Clewe 2016 (CFU/mL)") # Table 1: F0 = 4.11 mL^-1 (FIX); Text 4 uses 4.1

    lrbase <- fixed(log(9770))
    label("Initial slow-multiplying bacterial count at infection S0, from Clewe 2016 (CFU/mL)") # Table 1: S0 = 9,770 mL^-1 (FIX)

    # =========================================================================
    # Clofazimine exposure-response parameters (Faraj 2020 Table 1).
    # =========================================================================
    lkkill_nonmultiplying <- log(1.63)
    label("Second-order nonmultiplying state death rate NDslope (L/(mg*day))") # Table 1 Exposure-response parameters of CLO: NDslope = 1.63 L/(mg*day) (11.5% RSE)

    lbmax <- log(0.06e9)
    label("System carrying capacity per mL sputum Bmax, CLO arm (CFU/mL)") # Table 1: Bmax = 0.06e9 mL^-1 (35.1% RSE)

    # =========================================================================
    # Interindividual and interoccasion variability (Table 1; approximate
    # %CV = 100 * sqrt(omega^2), verified against Supplementary Text 2 & 4
    # $OMEGA blocks and Figures 2A & 4).
    # =========================================================================
    etalcl ~ 0.748^2 # Table 1 CLO CL/F IIV = 74.8% CV (160% RSE, 10.5% shrinkage); omega^2 = 0.748^2 = 0.5595
    etalvc ~ 0.230^2 # Table 1 CLO Vc/F IIV = 23.0% CV (85.9% RSE, 16.5% shrinkage); omega^2 = 0.230^2 = 0.0529
    etalka ~ 0.353^2 # Table 1 CLO ka IIV = 35.3% CV (95.3% RSE, 38.3% shrinkage); omega^2 = 0.353^2 = 0.1246

    etaiov_fdepot_1 ~ 0.438^2 # Table 1 CLO F IOV = 43.8% CV (26.1% RSE); omega^2 = 0.438^2 = 0.1918 (occasion 1, DAY 0)
    etaiov_fdepot_2 ~ 0.438^2 # Table 1 CLO F IOV = 43.8% CV; same variance (occasion 2, DAY 1)
    etaiov_fdepot_3 ~ 0.438^2 # Table 1 CLO F IOV = 43.8% CV; same variance (occasion 3, DAY 2)
    etaiov_fdepot_4 ~ 0.438^2 # Table 1 CLO F IOV = 43.8% CV; same variance (occasion 4, DAY 7)
    etaiov_fdepot_5 ~ 0.438^2 # Table 1 CLO F IOV = 43.8% CV; same variance (occasion 5, DAY 13)

    etalbmax ~ 1.33^2 # Table 1 CLO Bmax IIV = 133% CV (13.7% RSE); omega^2 = 1.33^2 = 1.7689 (Text 4 initial 1.73)

    # =========================================================================
    # Residual error parameters (Table 1; Supplementary Text 2 & 4).
    # CLO PD L2-nested common (128%) and between-replicate (49%) additive
    # log-scale errors are folded into one SD = sqrt(1.28^2 + 0.49^2) = 1.371.
    # =========================================================================
    propSd <- 0.139
    label("Proportional residual error on clofazimine plasma concentration (fraction)") # Table 1: eps_prop = 13.9% CV (0.08% RSE, 15.6% shrinkage)

    addSd_log_cfu <- sqrt(1.28^2 + 0.49^2)
    label("Combined additive residual SD on natural-log CFU/mL (unitless)") # Table 1 CLO: eps_add = 128% (7.85% RSE) + eps_repl = 49% (17.4% RSE) combined as sqrt(1.28^2 + 0.49^2) = 1.371
  })

  model({
    # 1. Occasion indicators for IOV on bioavailability F (Text 2 & 4).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 + oc5 * etaiov_fdepot_5

    # 2. Individual PK parameters (units: L, L/h, 1/h, h).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Individual MTP disease and drug-effect parameters (day-based rates).
    kgrow <- exp(lkgrow)
    k_fast_nonm <- exp(lk_fast_nonm)
    k_slow_nonm <- exp(lk_slow_nonm)
    k_slow_fast <- exp(lk_slow_fast)
    k_nonm_slow <- exp(lk_nonm_slow)
    k_fast_slow_time_slope <- exp(lk_fast_slow_time_slope)
    rbase_fast <- exp(lrbase_fast)
    rbase <- exp(lrbase)
    bmax <- exp(lbmax + etalbmax)
    kkill_nonmultiplying <- exp(lkkill_nonmultiplying)

    # 5. Derived MTP terms (Supplementary Text 4 $DES).
    # Time t is elapsed hours since infection; treatment begins at stationary
    # phase t = 150 days = 3600 h. kfs is scaled to days: kfslin * (t / 24).
    Cc <- central / vc
    bact_total <- fast + slow + nonm + 1e-6
    growth <- kgrow * log(bmax / bact_total)
    if (growth < 0) growth <- 0
    k_fast_slow <- k_fast_slow_time_slope * t / 24
    nd_eff <- kkill_nonmultiplying * Cc
    if (nd_eff < 0) nd_eff <- 0

    # 6. PK ODE system (h^-1).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 7. MTP PD ODE system (Eqs. 1-4; Supplementary Text 4 divides day^-1
    #    rates by 24 to integrate on the hour time grid).
    d/dt(fast) <- (fast * growth + k_slow_fast * slow - k_fast_slow * fast - k_fast_nonm * fast) / 24
    d/dt(slow) <- (k_fast_slow * fast + k_nonm_slow * nonm - k_slow_nonm * slow - k_slow_fast * slow) / 24
    d/dt(nonm) <- (k_slow_nonm * slow + k_fast_nonm * fast - k_nonm_slow * nonm - nd_eff * nonm) / 24

    # 8. Initial conditions and dosing modifiers.
    alag(depot) <- tlag
    f(depot) <- fdepot
    fast(0) <- rbase_fast
    slow(0) <- rbase
    nonm(0) <- 0

    # 9. Observations and residual error.
    log_cfu <- log(fast + slow + 1e-6)
    Cc ~ prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
