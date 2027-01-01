Faraj_2020_pyrazinamide <- function() {
  description <- paste(
    "Combined population PK/PD model for oral pyrazinamide monotherapy in",
    "treatment-naive adults with pulmonary tuberculosis (Faraj 2020): a",
    "one-compartment PK model with sequential zero-order release (D1) and",
    "unimodal fast-absorber first-order absorption (ka), linear body weight",
    "effects on CL/F and V/F, male-sex effect on V/F, correlated IIV on CL/F",
    "and V/F, IIV on D1, IOV on CL/F and ka across five sampling occasions,",
    "and combined additive-proportional residual error (all PK parameters",
    "inherited without re-estimation from Wilkins 2006 per Supplementary Text",
    "1 with bimodal ka reduced to unimodal fast-absorber ka), linked",
    "sequentially to the Multistate Tuberculosis Pharmacometric (MTP)",
    "three-state bacterial disease model (fast-, slow-, and nonmultiplying",
    "Mycobacterium tuberculosis substates; fixed growth and transfer",
    "parameters from Clewe 2016) with re-estimated carrying capacity Bmax",
    "(with IIV) and a linear second-order pyrazinamide killing effect",
    "(SDslope) on the slow-multiplying semidormant bacterial substate."
  )
  reference <- paste(
    "Faraj A, Svensson RJ, Diacon AH, Simonsson USH. (2020).",
    "Drug Effect of Clofazimine on Persisters Explains an Unexpected",
    "Increase in Bacterial Load in Patients.",
    "Antimicrob Agents Chemother 64(5):e01905-19.",
    "doi:10.1128/AAC.01905-19. PMID:32122887. PMCID:PMC7179644.",
    "Upstream pyrazinamide popPK structure and parameter values reproduced",
    "from Wilkins JJ, Langdon G, McIlleron H, Pillai GC, Smith PJ,",
    "Simonsson U. (2006) Eur J Clin Pharmacol 62(9):727-735.",
    "doi:10.1007/s00228-006-0141-z (Supplementary Text 1).",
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
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "plasma",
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
    WT = list(
      description = "Body weight",
      units = "kgrow",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate centered at 48 kg on CL/F and V/F from Wilkins",
        "2006 (Supplementary Text 1): TVCL = 3.42 + 0.0545 * (WT - 48) and",
        "TVV = 29 + 0.433 * (WT - 48) + 4.55 * (1 - SEXF)."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) -- source TVV = 29 L at 48 kg female, +4.55 L for male",
      notes = paste(
        "Supplementary Text 1 codes SEX = 1 male, SEX = 0 female with",
        "TVV = 29 + 0.433 * (WT - 48) + 4.55 * SEX. Encoded under canonical",
        "SEXF (1 = female, 0 = male) via sex_male <- 1 - SEXF so the",
        "published female-reference V/F = 29 L and male increment +4.55 L",
        "are preserved verbatim."
      ),
      source_name = "SEX"
    ),
    OCC = list(
      description = "PK sampling occasion indicator for between-occasion variability on pyrazinamide CL/F and ka",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Maps the five PK sampling days in Supplementary Text 1",
        "(DAY = 0, 1, 2, 7, 13, i.e., treatment days 1, 2, 3, 8, and 14)",
        "to OCC = 1, 2, 3, 4, 5. Any other value (e.g., OCC = 0 on",
        "non-PK-sampling days or pre-treatment) sets the IOV shifts to 0."
      ),
      source_name = "DAY"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "adults (details in Diacon et al. 2015, AJRCCM 191:943-953)",
    weight_median = "53 kg (study median reported in Methods Eqs. 7-8; PK reference weight 48 kg from Wilkins 2006)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Faraj 2020 (South African trial cohort, Diacon et al. 2015)",
    disease_state = "Confirmed treatment-naive pulmonary tuberculosis (Mycobacterium tuberculosis), assumed to be in stationary phase of infection (150 days post-infection) at treatment start.",
    dose_range = "Pyrazinamide oral monotherapy: 1,500 mg once daily for 14 days (administered with rate = -2 to activate modelled zero-order release duration D1 into depot).",
    regions = "South Africa (two centers: University of Cape Town and Pharma Ethics Pty. Ltd.)",
    notes = paste(
      "Phase IIa, two-center, open-label, randomized 14-day EBA trial",
      "(Diacon et al. 2015). PK plasma sampling hourly predose to 5 h",
      "postdose on days 1, 2, 3, and 8, plus 10, 16, and 24 h on day 14.",
      "Overnight (16 h) sputum CFU counts quantified daily in replicate",
      "from 2 days before treatment start through day 14. PK parameters",
      "fixed from Wilkins et al. (2006) without re-estimation (NONMEM",
      "MAXEVAL=0 POSTHOC; Supplementary Text 1) using unimodal fast-absorber",
      "ka = 3.56 1/h per Results. PD parameters estimated in NONMEM 7.3",
      "(FOCE+I) with 90% CIs by 1,000-sample bootstrap (Table 1)."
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
    # Pyrazinamide one-compartment PK parameters inherited without re-estimation
    # from Wilkins et al. (2006) (Faraj 2020 Results; Supplementary Text 1).
    # Only the unimodal fast-absorber ka = 3.56 1/h was applied in Faraj 2020
    # (Results: bimodal ka mixture from Wilkins 2006 was not supported).
    # =========================================================================
    lcl <- fixed(log(3.42))
    label("Apparent oral clearance CL/F at 48 kg, from Wilkins 2006 (L/h)") # Supplementary Text 1: THETA(1) = 3.42 L/h

    lvc <- fixed(log(29))
    label("Apparent central volume V/F for 48 kg female, from Wilkins 2006 (L)") # Supplementary Text 1: THETA(2) = 29 L

    lka <- fixed(log(3.56))
    label("First-order absorption rate constant ka, fast absorber from Wilkins 2006 (1/h)") # Supplementary Text 1: THETA(3) KA1 = 3.56 1/h; Results unimodal fast absorber

    ld1 <- fixed(log(0.290))
    label("Zero-order formulation release duration into depot D1, from Wilkins 2006 (h)") # Supplementary Text 1: THETA(6) = 0.290 h

    cov_wt_cl <- fixed(0.0545)
    label("Linear body weight slope on CL/F centered at 48 kg, from Wilkins 2006 (L/(h*kg))") # Supplementary Text 1: THETA(10) = 0.0545 L/(h*kg)

    cov_wt_vc <- fixed(0.433)
    label("Linear body weight slope on V/F centered at 48 kg, from Wilkins 2006 (L/kg)") # Supplementary Text 1: THETA(9) = 0.433 L/kg

    cov_sex_vc <- fixed(4.55)
    label("Additive male sex effect on V/F applied to 1 - SEXF, from Wilkins 2006 (L)") # Supplementary Text 1: THETA(11) = 4.55 L for SEX=1 (male)

    # =========================================================================
    # MTP disease model parameters (Faraj 2020 Table 1; all fixed to in vitro
    # estimates of Clewe et al. 2016 except Bmax). Time scale of these rates
    # is days; Supplementary Text 3 converts to hours inside $DES via /24.
    # =========================================================================
    lkgrow <- fixed(log(0.206))
    label("Fast-multiplying bacterial growth rate kG, from Clewe 2016 (1/day)") # Table 1 MTP model parameters: kG = 0.206 day^-1 (FIX)

    lk_fast_nonm <- fixed(log(8.98e-7))
    label("Transfer rate from fast- to nonmultiplying state kFN, from Clewe 2016 (1/day)") # Table 1: kFN = 8.98e-7 day^-1 (FIX); Text 3 uses 8.97e-7

    lk_slow_nonm <- fixed(log(0.186))
    label("Transfer rate from slow- to nonmultiplying state kSN, from Clewe 2016 (1/day)") # Table 1: kSN = 0.186 day^-1 (FIX)

    lk_slow_fast <- fixed(log(0.0145))
    label("Transfer rate from slow- to fast-multiplying state kSF, from Clewe 2016 (1/day)") # Table 1: kSF = 0.0145 day^-1 (FIX)

    lk_nonm_slow <- fixed(log(0.00123))
    label("Transfer rate from non- to slow-multiplying state kNS, from Clewe 2016 (1/day)") # Table 1: kNS = 0.00123 day^-1 (FIX); Eq. 2-3 and Text 3 confirm N->S

    lk_fast_slow_time_slope <- fixed(log(0.00166))
    label("Time-dependent slope of fast-to-slow transfer kFSlin, from Clewe 2016 (1/day^2)") # Table 1: kFSlin = 0.00166 day^-2 (FIX)

    lrbase_fast <- fixed(log(4.11))
    label("Initial fast-multiplying bacterial count at infection F0, from Clewe 2016 (CFU/mL)") # Table 1: F0 = 4.11 mL^-1 (FIX); Text 3 uses 4.1

    lrbase <- fixed(log(9770))
    label("Initial slow-multiplying bacterial count at infection S0, from Clewe 2016 (CFU/mL)") # Table 1: S0 = 9,770 mL^-1 (FIX)

    # =========================================================================
    # Pyrazinamide exposure-response parameters (Faraj 2020 Table 1).
    # =========================================================================
    lkkill_slow_multiplying <- log(0.02)
    label("Second-order slow-multiplying state death rate SDslope (L/(mg*day))") # Table 1 Exposure-response parameters of PZA: SDslope = 0.02 L/(mg*day) (30.6% RSE)

    lbmax <- log(0.08e9)
    label("System carrying capacity per mL sputum Bmax, PZA arm (CFU/mL)") # Table 1: Bmax = 0.08e9 mL^-1 (54.7% RSE)

    # =========================================================================
    # Interindividual and interoccasion variability.
    # PK variances/covariances from Supplementary Text 1 (Wilkins 2006, fixed);
    # Bmax IIV from Table 1 (approximate %CV = 100 * sqrt(omega^2), verified
    # against Figure 3).
    # =========================================================================
    etalcl + etalvc ~ fixed(c(0.0351, 0.01, 0.0251)) # Supplementary Text 1 $OMEGA BLOCK(2): IIV CL/F 0.0351, cov 0.01, IIV V/F 0.0251
    etald1 ~ fixed(0.957) # Supplementary Text 1 $OMEGA: IIV D1 = 0.957

    etaiov_cl_1 ~ fixed(0.0238) # Supplementary Text 1 $OMEGA BLOCK(1): IOV CL/F = 0.0238 (occasion 1, DAY 0)
    etaiov_cl_2 ~ fixed(0.0238) # Supplementary Text 1 SAME: IOV CL/F (occasion 2, DAY 1)
    etaiov_cl_3 ~ fixed(0.0238) # Supplementary Text 1 SAME: IOV CL/F (occasion 3, DAY 2)
    etaiov_cl_4 ~ fixed(0.0238) # Supplementary Text 1 SAME: IOV CL/F (occasion 4, DAY 7)
    etaiov_cl_5 ~ fixed(0.0238) # Supplementary Text 1 SAME: IOV CL/F (occasion 5, DAY 13)

    etaiov_ka_1 ~ fixed(0.623) # Supplementary Text 1 $OMEGA BLOCK(1): IOV ka = 0.623 (occasion 1, DAY 0)
    etaiov_ka_2 ~ fixed(0.623) # Supplementary Text 1 SAME: IOV ka (occasion 2, DAY 1)
    etaiov_ka_3 ~ fixed(0.623) # Supplementary Text 1 SAME: IOV ka (occasion 3, DAY 2)
    etaiov_ka_4 ~ fixed(0.623) # Supplementary Text 1 SAME: IOV ka (occasion 4, DAY 7)
    etaiov_ka_5 ~ fixed(0.623) # Supplementary Text 1 SAME: IOV ka (occasion 5, DAY 13)

    etalbmax ~ 2.17^2 # Table 1 PZA Bmax IIV = 217% CV (16.3% RSE); omega^2 = 2.17^2 = 4.7089

    # =========================================================================
    # Residual error parameters (Supplementary Text 1 & Table 1).
    # PZA PK uses combined2 (sqrt(add^2 + (prop*Cc)^2)) per Supplementary Text 1.
    # PZA PD L2-nested common (98.5%) and between-replicate (39%) additive
    # log-scale errors are folded into one SD = sqrt(0.985^2 + 0.39^2) = 1.059.
    # =========================================================================
    addSd <- fixed(1.89)
    label("Additive residual SD on pyrazinamide plasma concentration, from Wilkins 2006 (mg/L)") # Supplementary Text 1: THETA(4) = 1.89 mg/L

    propSd <- fixed(0.0907)
    label("Proportional residual error on pyrazinamide plasma concentration, from Wilkins 2006 (fraction)") # Supplementary Text 1: THETA(5) = 0.0907

    addSd_log_cfu <- sqrt(0.985^2 + 0.39^2)
    label("Combined additive residual SD on natural-log CFU/mL (unitless)") # Table 1 PZA: eps_add = 98.5% (6.12% RSE) + eps_repl = 39% (11.6% RSE) combined as sqrt(0.985^2 + 0.39^2) = 1.059
  })

  model({
    # 1. Occasion indicators for IOV on CL/F and ka (Supplementary Text 1).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 +
      oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5

    # 2. Male-sex indicator matching Supplementary Text 1 (SEX = 1 male).
    sex_male <- 1 - SEXF

    # 3. Individual PK parameters (units: L, L/h, 1/h, h).
    tvcl <- exp(lcl) + cov_wt_cl * (WT - 48)
    tvvc <- exp(lvc) + cov_wt_vc * (WT - 48) + cov_sex_vc * sex_male
    cl <- tvcl * exp(etalcl + iov_cl)
    vc <- tvvc * exp(etalvc)
    ka <- exp(lka + iov_ka)
    d1 <- exp(ld1 + etald1)
    kel <- cl / vc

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
    kkill_slow_multiplying <- exp(lkkill_slow_multiplying)

    # 5. Derived MTP terms (Supplementary Text 3 $DES).
    # Time t is elapsed hours since infection; treatment begins at stationary
    # phase t = 150 days = 3600 h. kfs is scaled to days: kfslin * (t / 24).
    Cc <- central / vc
    bact_total <- fast + slow + nonm + 1e-6
    growth <- kgrow * log(bmax / bact_total)
    if (growth < 0) growth <- 0
    k_fast_slow <- k_fast_slow_time_slope * t / 24
    sd_eff <- kkill_slow_multiplying * Cc
    if (sd_eff < 0) sd_eff <- 0

    # 6. PK ODE system (h^-1); dose records with rate = -2 use dur(depot) = d1.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 7. MTP PD ODE system (Eqs. 1-3, 5; Supplementary Text 3 divides day^-1
    #    rates by 24 to integrate on the hour time grid).
    d/dt(fast) <- (fast * growth + k_slow_fast * slow - k_fast_slow * fast - k_fast_nonm * fast) / 24
    d/dt(slow) <- (k_fast_slow * fast + k_nonm_slow * nonm - k_slow_nonm * slow - k_slow_fast * slow - sd_eff * slow) / 24
    d/dt(nonm) <- (k_slow_nonm * slow + k_fast_nonm * fast - k_nonm_slow * nonm) / 24

    # 8. Initial conditions and zero-order depot input duration.
    dur(depot) <- d1
    fast(0) <- rbase_fast
    slow(0) <- rbase
    nonm(0) <- 0

    # 9. Observations and residual error.
    log_cfu <- log(fast + slow + 1e-6)
    Cc ~ add(addSd) + prop(propSd) + combined2()
    log_cfu ~ add(addSd_log_cfu)
  })
}
