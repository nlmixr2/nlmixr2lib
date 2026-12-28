Hopkins_2016_dasotraline <- function() {
  description <- "One-compartment population PK model for oral dasotraline in healthy adults and adults with ADHD (sequential zero-order then first-order absorption; parallel Michaelis-Menten and time-dependent linear elimination; weight on CL/F and V/F), with the sequentially fitted exposure-response models for plasma DHPG (power function of time-matched concentration) and the ADHD RS-IV total score (sigmoid Emax time course whose Emax is linear in average concentration)."
  reference <- "Hopkins SC, Sunkaraneni S, Skende E, Hing J, Passarell JA, Loebel A, Koblan KS. Pharmacokinetics and Exposure-Response Relationships of Dasotraline in the Treatment of Attention-Deficit/Hyperactivity Disorder in Adults. Clin Drug Investig. 2016;36(2):137-146. doi:10.1007/s40261-015-0358-7"
  vignette <- "Hopkins_2016_dasotraline"
  paper_specific_parameters <- c("pow_dhpg")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL/F intercept (exponent 1.64), induced CL/F (1.18) and V/F (0.777), each normalised by the median weight of the pooled analysis population (MWTKG, supplement Eq. 1). MWTKG is not printed; 70 kg is used (see vignette Assumptions).",
      source_name = "WTKG"
    ),
    STUDY_PHASE2 = list(
      description = "Study-phase indicator: 1 = phase II Study 201 (adults with ADHD), 0 = the three phase I studies (healthy adults)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase I, healthy adults)",
      notes = "Selects the induced CL/F (CLind1 8.16 vs CLind2 15.0 L/h) and the residual-error magnitudes (Table S1 'PH1' / 'PH2'), and switches off the IIV on ka and D1, which were estimated 'in Phase 1 data only' (supplement Appendix B).",
      source_name = "PHS"
    ),
    PLACEBO = list(
      description = "Placebo-arm indicator (1 = placebo, 0 = dasotraline 4 or 8 mg/day)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dasotraline arm)",
      notes = "Selects the time to 50% of Emax in the ADHD RS-IV model (T50 0.762 weeks for placebo vs T50A 1.08 weeks for dasotraline, Table S3). Placebo subjects receive no doses, so their concentration and hence their Cav term are zero.",
      source_name = "(arm)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dasotraline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dasotraline", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 395L,
    n_studies = 4L,
    age_range = "adults (healthy volunteers in phase I; adult outpatients with DSM-IV-TR ADHD in phase II)",
    weight_range = "40-130 kg (Discussion); Study 001 mean 72 +/- 13 kg",
    sex_female_pct = "Study 001: 65 of 128 (50.8%); not reported for the pooled population",
    disease_state = "Healthy adults (Studies 001, 002, 011) and adults with ADHD (Study 201, NCT01692782)",
    dose_range = "0.2-36 mg single oral dose (solution); 1-3 mg/day for 21 days; 4 or 8 mg/day for 4 weeks (capsule)",
    regions = "United States",
    notes = "PK: 4570 concentrations from 395 subjects (128 Study 001 SAD, 27 Study 002 MAD, 19 Study 011 PET, 221 Study 201). DHPG model: 759 observations from 220 dasotraline-treated Study 201 subjects. ADHD RS-IV model: 1847 observations from 330 Study 201 subjects (placebo and active). The time-to-dropout model (semi-parametric Cox) is not encoded."
  )

  ini({
    # --- Dasotraline PK (supplement Table S1) ---
    lka <- log(1.43); label("First-order absorption rate constant ka (1/h)") # Table S1 'ka' = 1.43 1/h (7.95 %SEM)
    ld1 <- log(6.38); label("Duration of the zero-order input into the depot D1 (h)") # Table S1 'D1' = 6.38 h (3.09 %SEM)
    lvc <- log(2800); label("Apparent volume of distribution V/F at the median weight (L)") # Table S1 'V/F' = 2800 L (1.33 %SEM)
    lvmax <- log(0.0495); label("Maximum Michaelis-Menten elimination rate Vmax (mg/h)") # Table S1 'Vmax' = 0.0495 mg/h (4.02 %SEM)
    lkm <- log(4.74); label("Michaelis-Menten constant Km, on the AMOUNT scale (mg)") # Table S1 'Km' = 4.74 mg (5.42 %SEM)
    lcl <- log(4.95); label("Linear CL/F intercept at time 0, CLint (L/h)") # Table S1 'CLint' = 4.95 L/h (13.1 %SEM)
    lcl_exp_inf_phase1 <- log(8.16); label("Induced (asymptotic) linear CL/F, phase I studies, CLind1 (L/h)") # Table S1 'CLind1' = 8.16 L/h (12.4 %SEM)
    lcl_exp_inf_phase2 <- log(15.0); label("Induced (asymptotic) linear CL/F, phase II Study 201, CLind2 (L/h)") # Table S1 'CLind2' = 15.0 L/h (7.54 %SEM)
    lcl_exp_kdes <- log(0.00644); label("First-order rate of induction of linear CL/F, INDrate (1/h)") # Table S1 'Rate of induction' = 0.00644 1/h (34.2 %SEM)
    cov_wt_vc <- 0.777; label("Power of weight on V/F (unitless)") # Table S1 'Power of weight on V' = 0.777
    cov_wt_cl <- 1.64; label("Power of weight on the CL/F intercept CLint, POW2 (unitless)") # Table S1 'Power of weight on CLint' = 1.64
    cov_wt_cl_exp_inf <- 1.18; label("Power of weight on the induced CL/F CLind, POW1 (unitless)") # Table S1 'Power of weight on CLind' = 1.18

    # IIV: exponential; Table S1 %CV = sqrt(omega^2) * 100 (the convention that
    # reproduces the printed Table S3 r^2 = 0.351, see vignette).
    etalka ~ 0.769129 # Table S1 'ka' IIV 87.7 %CV (phase I data only): 0.877^2
    etald1 ~ 0.104976 # Table S1 'D1' IIV 32.4 %CV (phase I data only): 0.324^2
    etalvc ~ 0.032761 # Table S1 'V/F' IIV 18.1 %CV: 0.181^2
    etalkm ~ 0.173056 # Table S1 'Km' IIV 41.6 %CV: 0.416^2
    etalcl ~ 0.484416 # Table S1 'IIV on CL' 69.6 %CV: 0.696^2

    # Residual error: additive plus constant-CV, variance = sigma^2 * (F^2 + theta^2),
    # with theta the printed additive/proportional ratio (Table S1 footnote).
    propSd_Cc_phase1 <- sqrt(0.0244); label("Proportional residual SD, phase I (fraction)") # Table S1 'Proportional RV PH1' sigma^2 = 0.0244
    addSd_Cc_phase1 <- 0.0218 * sqrt(0.0244); label("Additive residual SD, phase I (ng/mL)") # Table S1 'Ratio of additive/proportional component of RV Phase 1' = 0.0218
    propSd_Cc_phase2 <- sqrt(0.0714); label("Proportional residual SD, phase II (fraction)") # Table S1 'Proportional RV PH2' sigma^2 = 0.0714
    addSd_Cc_phase2 <- 0.194 * sqrt(0.0714); label("Additive residual SD, phase II (ng/mL)") # Table S1 'Ratio of additive/proportional component of RV Phase 2' = 0.194

    # --- DHPG power model (supplement Appendix C, Eq. 2, Table S2) ---
    rbase_dhpg <- 863; label("Typical baseline plasma DHPG (pg/mL)") # Table S2 'BL' = 863 pg/mL (1.84 %SEM)
    slope_dhpg <- -92.4; label("Change in DHPG at the median time-matched concentration of 2.27 ng/mL (pg/mL)") # Table S2 'SLP' = -92.4 (15.5 %SEM)
    pow_dhpg <- 0.335; label("Power (exponent) on the normalised dasotraline concentration (unitless)") # Table S2 'POW' = 0.335 (26.7 %SEM)
    etarbase_dhpg ~ 29929 # Table S2 'BL' IIV 173 SD (additive): 173^2
    etapow_dhpg ~ 0.1156 # Table S2 'POW' IIV 34.0 %CV (exponential): 0.340^2
    addSd_dhpg <- sqrt(11900); label("Additive residual SD of DHPG (pg/mL)") # Table S2 'RV' = 11900 (variance; 109 SD)

    # --- ADHD RS-IV total score, sigmoid Emax time course (Appendix D, Eq. 3, Table S3) ---
    rbase <- 36.8; label("Typical baseline ADHD RS-IV total score; ADHD RS-IV points (unitless)") # Table S3 'BL' = 36.8 (0.991 %SEM)
    emax <- -10.2; label("Maximum change in ADHD RS-IV total score due to time alone; ADHD RS-IV points (unitless)") # Table S3 'Emax' = -10.2 (8.90 %SEM)
    cov_cav_emax <- -0.422; label("Slope of average dasotraline concentration on Emax; ADHD RS-IV points per ng/mL (mL/ng)") # Table S3 'SLP' = -0.422 (26.2 %SEM)
    lt50max_placebo <- log(0.762); label("Time to 50% of Emax, placebo (week)") # Table S3 'T50' = 0.762 weeks (10.9 %SEM)
    lt50max_active <- log(1.08); label("Time to 50% of Emax, dasotraline 4 and 8 mg/day (week)") # Table S3 'T50A' = 1.08 weeks (7.79 %SEM)
    hill <- 1.14; label("Hill coefficient of the time course (unitless)") # Table S3 'S' = 1.14 (11.3 %SEM)
    etarbase ~ 35.7604 # Table S3 'BL' IIV 5.98 SD (additive): 5.98^2
    etalt50max ~ 0.186624 # Table S3 'T50' and 'T50A' share one IIV, 43.2 %CV (exponential): 0.432^2
    etaemax + etahill ~ c(85.1929, -6.24, 1.2996) # Table S3: 'Emax' IIV 9.23 SD (additive) = 85.1929; 'cov(IIV on S, IIV on Emax)' = -6.24; 'S' IIV 114 %CV (exponential) = 1.14^2
    addSd_adhdrs <- sqrt(15.9); label("Additive residual SD of the ADHD RS-IV total score; ADHD RS-IV points (unitless)") # Table S3 'Residual variability' = 15.9 (variance; 3.98 SD)
  })
  model({
    # Median weight of the pooled population (MWTKG); not printed, 70 kg assumed.
    wt_ref <- 70
    # Median model-predicted concentration normalising the DHPG power term
    # (supplement Appendix C: 'median concentration of 2.27 ng/mL').
    conc_ref_dhpg <- 2.27

    phase1 <- 1 - STUDY_PHASE2

    # --- PK ---
    # IIV on ka and D1 was estimated in the phase I data only.
    ka <- exp(lka + etalka * phase1)
    d1 <- exp(ld1 + etald1 * phase1)
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)

    # Supplement Eq. 1: CL/F = CLind * (WT/MWT)^POW1 +
    #   (CLint * (WT/MWT)^POW2 - CLind * (WT/MWT)^POW1) * exp(-INDrate * time),
    # time = time since the first dose. The single 'IIV on CL' multiplies the
    # whole linear CL/F expression.
    cl_exp_inf <- exp(lcl_exp_inf_phase1 * phase1 + lcl_exp_inf_phase2 * STUDY_PHASE2) *
      (WT / wt_ref)^cov_wt_cl_exp_inf
    cl0 <- exp(lcl) * (WT / wt_ref)^cov_wt_cl
    cl_exp_kdes <- exp(lcl_exp_kdes)
    cl <- (cl_exp_inf + (cl0 - cl_exp_inf) * exp(-cl_exp_kdes * t)) * exp(etalcl)
    kel <- cl / vc

    # Sequential zero-order (duration d1) then first-order absorption: each dose
    # enters the depot as a zero-order input lasting d1 hours (dose records need
    # rate = -2). Michaelis-Menten elimination is on the amount scale (Km in mg).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - vmax * central / (km + central)
    dur(depot) <- d1

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc

    propSd <- propSd_Cc_phase1 * phase1 + propSd_Cc_phase2 * STUDY_PHASE2
    addSd <- addSd_Cc_phase1 * phase1 + addSd_Cc_phase2 * STUDY_PHASE2

    # --- DHPG: power function of the time-matched concentration (Eq. 2) ---
    # Encoded as baseline PLUS slope (slope_dhpg < 0 gives the reported fall
    # in DHPG); Eq. 2 is printed with a minus sign, see vignette Errata.
    pow_i <- pow_dhpg * exp(etapow_dhpg)
    dhpg <- rbase_dhpg + etarbase_dhpg + slope_dhpg * (Cc / conc_ref_dhpg)^pow_i

    # --- ADHD RS-IV total score (Eq. 3) ---
    # Emax_i = -10.2 - 0.422 * Cav_ij; Cav_ij is the model-predicted average
    # concentration at the visit, represented here by Cc (see vignette).
    week <- t / 168
    emax_i <- emax + etaemax + cov_cav_emax * Cc
    t50 <- exp(lt50max_placebo * PLACEBO + lt50max_active * (1 - PLACEBO) + etalt50max)
    hill_i <- hill * exp(etahill)
    adhdrs <- rbase + etarbase + emax_i * week^hill_i / (t50^hill_i + week^hill_i)

    Cc ~ add(addSd) + prop(propSd) + combined2()
    dhpg ~ add(addSd_dhpg)
    adhdrs ~ add(addSd_adhdrs)
  })
}
