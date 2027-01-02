Ngwalero_2021_bedaquiline <- function() {
  description <- "Population PK model for bedaquiline and its N-desmethyl metabolite M2 in plasma and in peripheral blood mononuclear cells (PBMCs) of South African adults with rifampin-resistant tuberculosis. The plasma layer is the Svensson 2016 model (two-transit absorption, three-compartment bedaquiline, one-compartment M2, time-varying weight and albumin, Black-race and age effects on clearance) with the lopinavir/ritonavir clearance interaction of Brill 2017 held fixed; each analyte's intracellular concentration follows an effect-compartment-type link with a 1-min equilibration half-life and an intracellular-plasma accumulation ratio that rises linearly over the first 1500 h of treatment, is shared-IIV between analytes, and is 54% lower in HIV-positive patients."
  reference <- paste(
    "Ngwalero P, Brust JCM, van Beek SW, Wasserman S, Maartens G, Meintjes G,",
    "Joubert A, Norman J, Castel S, Gandhi NR, Denti P, McIlleron H,",
    "Svensson EM, Wiesner L. Relationship between Plasma and Intracellular",
    "Concentrations of Bedaquiline and Its M2 Metabolite in South African",
    "Patients with Rifampin-Resistant Tuberculosis. Antimicrob Agents",
    "Chemother. 2021;65(11):e02399-20. doi:10.1128/AAC.02399-20.",
    "Plasma PK structure and values from Svensson EM, Dosne AG, Karlsson MO.",
    "CPT Pharmacometrics Syst Pharmacol. 2016;5(12):682-691,",
    "doi:10.1002/psp4.12147 (DDMORE DDMODEL00000219; see",
    "modellib('Svensson_2016_bedaquiline')); lopinavir/ritonavir effect from",
    "Brill MJ, Svensson EM, Pandie M, Maartens G, Karlsson MO. Int J",
    "Antimicrob Agents. 2017;49(2):212-217, doi:10.1016/j.ijantimicag.2016.10.020.",
    sep = " "
  )
  vignette <- "Ngwalero_2021_bedaquiline"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight (time-varying)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power on clearances (estimated exponent) and volumes (exponent fixed to 1) around 70 kg. Svensson 2016 predicted each patient's weight with a linear 120-week trajectory fitted jointly with the PK; here the weight is supplied as a time-varying column (observed or predicted).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin (time-varying)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects relative to the typical steady-state albumin 40.4068 g/L (Svensson 2016 THETA(2) = 4.04068 g/dL): (ALB/40.4068)^1.64 on bedaquiline CL, the inverse power on the fraction metabolised (so CLM2 carries the doubled power and VM2 the single power), and an unbound-fraction power (40.4068/ALB)^1 on the volumes used for the plasma observations only. Svensson 2016 predicted albumin from a logistic return-to-normal model fitted jointly with the PK; here albumin is supplied as a time-varying column. Canonical units are g/L (the source used g/dL).",
      source_name = "ALB"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on bedaquiline and M2 clearance around 32 years: 1 + 0.00881 * (32 - AGE) (Svensson 2016 .mod THETA(24)).",
      source_name = "AGE"
    ),
    RACE_BLACK = list(
      description = "Black race indicator (1 = Black, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black; includes the mixed-race majority of the Ngwalero 2021 cohort)",
      notes = "Multiplicative 1 + 0.839 * RACE_BLACK on bedaquiline and M2 clearance (Svensson 2016 .mod THETA(23); source column RACE == 2).",
      source_name = "RACE"
    ),
    HIV_POS = list(
      description = "HIV-positive indicator (1 = HIV-positive, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Multiplicative 1 + (-0.54) * HIV_POS on the intracellular-plasma accumulation ratio of both bedaquiline and M2 (Ngwalero 2021 Table 3 reports the factor 1 + theta = 0.46; supplement code HIVACR = 1 + HIV*THETA(29)). 10 of 21 participants (48%) were HIV-positive.",
      source_name = "HIV"
    ),
    CONMED_LOPINAVIR = list(
      description = "Concomitant lopinavir/ritonavir-based antiretroviral therapy (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir)",
      notes = "Lopinavir/ritonavir changes bedaquiline clearance to 25% and M2 clearance to 59% of their original values (Brill 2017 abstract). Ngwalero 2021 Methods fixed these effect sizes in the plasma model. The source column name in the Ngwalero 2021 dataset is not reported. 5 of 21 participants received lopinavir/ritonavir-based ART.",
      source_name = "(not reported)"
    ),
    OCC = list(
      description = "Occasion index for the between-occasion variability on bioavailability and mean absorption time",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1",
      notes = "Svensson 2016 .mod: OCC == 2 draws the second BOV eta, every other value the first. Ngwalero 2021 does not report how occasions were defined in its application of the plasma model; supply OCC = 1 for a single occasion.",
      source_name = "OCC"
    )
  )

  paper_specific_parameters <- c("f_kp_pbmc_t0", "t_kp_pbmc_max")

  compartmentData <- list(
    depot = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bedaquiline", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "bedaquiline", units = "mg", specimen = "tissue", verified = TRUE),
    central_m2 = list(analyte = "M2", units = "mg", specimen = "plasma", verified = TRUE),
    pbmc = list(analyte = "bedaquiline", units = "umol/L", specimen = "blood cell", verified = TRUE),
    pbmc_m2 = list(analyte = "M2", units = "umol/L", specimen = "blood cell", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "IQR 27-46 years (enrolled cohort, n = 21; Table 1)",
    age_median = "29 years",
    weight_range = "IQR 44.3-63.4 kg",
    weight_median = "54 kg",
    sex_female_pct = 57,
    race_ethnicity = c(`Mixed race` = 71, Black = 29),
    disease_state = "Rifampin-resistant (MDR or XDR) pulmonary tuberculosis; 48% HIV-positive (half on lopinavir/ritonavir-based and half on nevirapine-based ART).",
    dose_range = "Bedaquiline 400 mg once daily for 14 days, then 200 mg three times weekly for 22 weeks, with food.",
    regions = "South Africa (single centre in Cape Town; PROBeX substudy)",
    notes = "21 participants enrolled (Table 1); 20 entered the population PK analysis (one lacked dosing information), contributing 187 plasma and 67 intracellular observations each for bedaquiline and M2. Sparse sampling at months 1, 2 and 6 of treatment and 3 and 6 months after treatment; intensive sampling at month 2. Plasma parameters were not re-estimated (Svensson 2016 model, Brill 2017 lopinavir/ritonavir effect); the intracellular parameters were estimated with the individual plasma parameters as input."
  )

  ini({
    # ---- Plasma layer: Svensson 2016 (DDMODEL00000219 .mod $THETA), not
    # re-estimated by Ngwalero 2021 ----
    # MAT = 6 h * expit(logitmat); FR is the fraction of MAT that is transit delay.
    logitmat <- log(0.662045 / (1 - 0.662045)); label("Mean absorption time as a logit fraction of 6 h (unitless)") # Svensson 2016 .mod THETA(9) = 0.662045
    f_mat_transit <- 0.466443; label("Fraction of the mean absorption time spent in the transit delay (fraction)") # Svensson 2016 .mod THETA(10) = 0.466443
    lcl <- log(2.61592); label("Apparent bedaquiline clearance CL/F (L/h)") # Svensson 2016 .mod THETA(11)
    lvc <- log(198.34); label("Apparent bedaquiline central volume V/F (L)") # Svensson 2016 .mod THETA(12)
    lq <- log(3.658); label("Apparent first intercompartmental clearance Q1/F (L/h)") # Svensson 2016 .mod THETA(13)
    lvp <- log(8549.06); label("Apparent first peripheral volume VP1/F (L)") # Svensson 2016 .mod THETA(14)
    lq2 <- log(7.33504); label("Apparent second intercompartmental clearance Q2/F (L/h)") # Svensson 2016 .mod THETA(15)
    lvp2 <- log(2690.91); label("Apparent second peripheral volume VP2/F (L)") # Svensson 2016 .mod THETA(16)
    lcl_m2 <- log(10.0496); label("Apparent M2 clearance CLM2/(F*fm) (L/h)") # Svensson 2016 .mod THETA(17)
    lvc_m2 <- log(2203.71); label("Apparent M2 volume VM2/(F*fm) (L)") # Svensson 2016 .mod THETA(18)
    lfdepot <- fixed(log(1)); label("Relative bioavailability (fraction)") # apparent parameters; F carries IIV and BOV only

    cov_wt_cl <- 0.180912; label("Allometric weight exponent on CL, Q1, Q2 and CLM2 (unitless)") # Svensson 2016 .mod THETA(19)
    cov_wt_vc <- fixed(1); label("Allometric weight exponent on V, VP1, VP2 and VM2 (unitless)") # Svensson 2016 .mod THETA(20) FIX
    cov_alb_vc <- fixed(1); label("Unbound-fraction (inverse albumin) power on the observation volumes (unitless)") # Svensson 2016 .mod THETA(21) FIX
    cov_alb_cl <- 1.64021; label("Albumin power on CL and inverse power on the fraction metabolised (unitless)") # Svensson 2016 .mod THETA(22)
    cov_race_black_cl <- 0.838743; label("Fractional change in CL and CLM2 for Black race (fraction)") # Svensson 2016 .mod THETA(23)
    cov_age_cl <- 0.00880756; label("Linear age effect on CL and CLM2 per year below 32 years (1/year)") # Svensson 2016 .mod THETA(24)

    # Lopinavir/ritonavir: CL to 25% and CLM2 to 59% of original values.
    cov_lopinavir_cl <- fixed(-0.75); label("Fractional change in bedaquiline CL with lopinavir/ritonavir (fraction)") # Brill 2017 abstract, CL 'to 25%'; fixed per Ngwalero 2021 Methods
    cov_lopinavir_cl_m2 <- fixed(-0.41); label("Fractional change in M2 clearance with lopinavir/ritonavir (fraction)") # Brill 2017 abstract, M2 clearance 'to 59%'; fixed per Ngwalero 2021 Methods

    etalcl + etalcl_m2 ~ c(0.152776, 0.13486, 0.212124) # Svensson 2016 .mod OMEGA BLOCK(2) 'BSV CL', 'BSV CLM2'
    etalvc ~ 0.171909 # Svensson 2016 .mod OMEGA 'BSV V'
    etalq ~ 0.181182 # Svensson 2016 .mod OMEGA 'BSV Q1'
    etalvc_m2 ~ 0.150223 # Svensson 2016 .mod OMEGA 'BSV VM2'
    etalfdepot ~ 0.0803271 # Svensson 2016 .mod OMEGA 'BSV F'
    etaiov_fdepot_1 ~ 0.0382322 # Svensson 2016 .mod OMEGA 'BOV F' occasion 1
    etaiov_fdepot_2 ~ fixed(0.0382322) # Svensson 2016 .mod OMEGA BLOCK(1) SAME, occasion 2
    etaiov_logitmat_1 ~ 1.16205 # Svensson 2016 .mod OMEGA 'BOV MAT' occasion 1 (logit scale)
    etaiov_logitmat_2 ~ fixed(1.16205) # Svensson 2016 .mod OMEGA BLOCK(1) SAME, occasion 2

    expSd <- sqrt(0.0518161); label("Bedaquiline plasma residual SD; log scale (unitless)") # Svensson 2016 .mod SIGMA 'Prop error TMC' variance 0.0518161
    expSd_m2 <- sqrt(0.0366836); label("M2 plasma residual SD; log scale (unitless)") # Svensson 2016 .mod SIGMA 'Prop error M2' variance 0.0366836

    # ---- Intracellular layer: Ngwalero 2021 Table 3 ----
    lthalf_pbmc <- fixed(log(1 / 60)); label("Intracellular-plasma equilibration half-life (h)") # Table 3 'equilibration half-life, min' = 1, fixed (supplement THETA(27) = 0.017 h FIX)
    lkp_pbmc <- log(1.10); label("Maximum intracellular-plasma accumulation ratio of bedaquiline, month 2 onward (unitless)") # Table 3 = 1.10 (0.74-1.63)
    lkp_pbmc_m2 <- log(22.2); label("Maximum intracellular-plasma accumulation ratio of M2, month 2 onward (unitless)") # Table 3 = 22.2 (15.6-32.3)
    f_kp_pbmc_t0 <- 0.123; label("Accumulation ratio at the start of treatment as a fraction of the maximum (fraction)") # Table 3 'Factor of maximum ... at start of treatment' = 0.123 (0.003-0.439)
    t_kp_pbmc_max <- fixed(1500); label("Time on treatment at which the accumulation ratio reaches its maximum (h)") # Results, 'about 2 months of treatment (1,500 h)'; supplement $DES T2 capped at 1500
    cov_hiv_pos_kp_pbmc <- -0.54; label("Fractional change in the accumulation ratios for HIV-positive patients (fraction)") # Table 3 'HIV effect' = 0.46 = 1 + theta; Abstract 'decreased by 54%'

    etalkp_pbmc ~ 0.2328 # Table 3 'IIV of the accumulation ratio' 51.2% CV, log(1 + 0.512^2); shared by bedaquiline and M2

    expSd_Cpbmc <- 0.8678; label("Intracellular bedaquiline residual SD; log scale (unitless)") # Table 3 'Proportional residual error intracellular bedaquiline' 106% CV, sqrt(log(1 + 1.06^2))
    expSd_Cpbmc_m2 <- 0.7061; label("Intracellular M2 residual SD; log scale (unitless)") # Table 3 'Proportional residual error intracellular M2' 80.4% CV, sqrt(log(1 + 0.804^2))
  })

  model({
    # Covariate terms (Svensson 2016 .mod $PK / $DES / $ERROR)
    alb_rel <- ALB / 40.4068 # albumin relative to the typical steady state, 4.04068 g/dL = 40.4068 g/L
    blackcl <- 1 + cov_race_black_cl * RACE_BLACK
    agecl <- 1 + cov_age_cl * (32 - AGE)
    allcl <- (WT / 70)^cov_wt_cl
    allv <- (WT / 70)^cov_wt_vc
    albcl <- alb_rel^cov_alb_cl
    albfm <- alb_rel^(-cov_alb_cl)
    fu_alb <- (1 / alb_rel)^cov_alb_vc
    lpvcl <- 1 + cov_lopinavir_cl * CONMED_LOPINAVIR
    lpvcl_m2 <- 1 + cov_lopinavir_cl_m2 * CONMED_LOPINAVIR

    # Between-occasion variability (Svensson 2016: OCC == 2 uses the second eta)
    oc2 <- (OCC == 2)
    iov_fdepot <- (1 - oc2) * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_logitmat <- (1 - oc2) * etaiov_logitmat_1 + oc2 * etaiov_logitmat_2

    # Absorption: MAT is the overall time for the delay plus 90% complete
    # absorption; the absorption half-life is MAT * (1 - FR) / 3.3.
    mat <- 6 * expit(logitmat + iov_logitmat)
    mtt <- mat * f_mat_transit
    ka <- log(2) / (mat * (1 - f_mat_transit) / 3.3)
    ktr <- 2 / mtt

    cl <- exp(lcl + etalcl) * blackcl * agecl * albcl * allcl * lpvcl
    vc <- exp(lvc + etalvc) * allv
    q <- exp(lq + etalq) * allcl
    vp <- exp(lvp) * allv
    q2 <- exp(lq2) * allcl
    vp2 <- exp(lvp2) * allv
    cl_m2 <- exp(lcl_m2 + etalcl_m2) * blackcl * agecl * albcl / albfm * allcl * lpvcl_m2
    vc_m2 <- exp(lvc_m2 + etalvc_m2) / albfm * allv

    # Intracellular layer (Ngwalero 2021 Methods equation and supplement code)
    hivacr <- 1 + cov_hiv_pos_kp_pbmc * HIV_POS
    kp_pbmc <- exp(lkp_pbmc + etalkp_pbmc) * hivacr
    kp_pbmc_m2 <- exp(lkp_pbmc_m2 + etalkp_pbmc) * hivacr
    ttrt <- t
    if (ttrt > t_kp_pbmc_max) ttrt <- t_kp_pbmc_max
    kp_pbmc_t <- kp_pbmc * (f_kp_pbmc_t0 + (1 - f_kp_pbmc_t0) * ttrt / t_kp_pbmc_max)
    kp_pbmc_m2_t <- kp_pbmc_m2 * (f_kp_pbmc_t0 + (1 - f_kp_pbmc_t0) * ttrt / t_kp_pbmc_max)
    kpi <- log(2) / exp(lthalf_pbmc)

    # Amounts are mg of bedaquiline (M2 in bedaquiline-equivalent mg, formed
    # mole for mole); 1000 / 555.5 converts mg/L to umol/L (bedaquiline
    # 555.5 g/mol, the 1.8002 umol/mg factor of the Svensson 2016 .mod).
    mg2umol <- 1000 / 555.5
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - cl / vc * central - q / vc * central + q / vp * peripheral1 -
      q2 / vc * central + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2
    d/dt(central_m2) <- cl / vc * central - cl_m2 / vc_m2 * central_m2
    # Intracellular concentrations follow the plasma concentration on V (not
    # the unbound-fraction-corrected observation volume), as in the supplement.
    d/dt(pbmc) <- kpi * (kp_pbmc_t * central / vc * mg2umol - pbmc)
    d/dt(pbmc_m2) <- kpi * (kp_pbmc_m2_t * central_m2 / vc_m2 * mg2umol - pbmc_m2)

    f(depot) <- exp(lfdepot + etalfdepot + iov_fdepot)

    # Plasma observations use the unbound-fraction-corrected volumes.
    Cc <- central / (vc * fu_alb) * mg2umol
    Cc_m2 <- central_m2 / (vc_m2 * fu_alb) * mg2umol
    Cpbmc <- pbmc
    Cpbmc_m2 <- pbmc_m2

    Cc ~ lnorm(expSd)
    Cc_m2 ~ lnorm(expSd_m2)
    Cpbmc ~ lnorm(expSd_Cpbmc)
    Cpbmc_m2 ~ lnorm(expSd_Cpbmc_m2)
  })
}
