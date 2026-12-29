Chasseloup_2024_bedaquiline <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral bedaquiline (BDQ)",
    "and its N-desmethyl metabolite M2 in adult healthy volunteers and",
    "patients with pulmonary tuberculosis (DS-TB and MDR-TB), from Chasseloup",
    "et al. (PAGE 2024). Bedaquiline exhibits dual parallel zero-order",
    "absorption (fraction FR1/(1+FR1) via a lagged input compartment with",
    "rate fixed to 1000 1/h and duration D1; remainder directly into central",
    "with duration D2 and lag D1 + TLAG) and four-compartment disposition",
    "(central plus three peripheral compartments). A fraction FM of total",
    "apparent bedaquiline clearance forms M2, which follows two-compartment",
    "disposition with central volume fixed to the parent central volume.",
    "Covariate effects include Black race on parent and M2 clearance, healthy",
    "volunteer or study C202 status on parent clearance, female sex on",
    "central volume, tablet versus oral solution on first-pathway lag time,",
    "study-group effects on relative bioavailability, and healthy-volunteer",
    "status on fraction metabolized and BDQ proportional residual error."
  )
  reference <- "Chasseloup E, Ungphakorn W, McDougall D, Remmerie B, Perez Ruixo JJ, Dosne AG. Population PK Parent-Metabolite Model development for bedaquiline and M2. PAGE 32 (2024) Abstr 11246 [www.page-meeting.org/?abstract=11246]."
  vignette <- "Chasseloup_2024_bedaquiline"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    RACE_BLACK = list(
      description = "Black race indicator (1 = Black, 0 = non-Black)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = paste(
        "Multiplicative effect on both parent clearance CL_PAR/F and",
        "metabolite clearance CL_MET/Fm: 1 + 0.711 * RACE_BLACK (Poster",
        "Table 1: Effect_Black,CL_PAR/F = 71.1%, Effect_Black,CL_MET/Fm fixed",
        "to Effect_Black,CL_PAR/F). Poster footnote a prints '1 + 0.711^Effect',",
        "which is treated as a typographical error for (1 + 0.711)^Effect =",
        "1 + 0.711 * Effect."
      ),
      source_name = "Black race"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Multiplicative effect on apparent central volume Vc,PAR/F (and",
        "consequently Vc,MET/Fm, which is fixed equal to Vc,PAR/F):",
        "1 - 0.258 * SEXF (Poster Table 1: Effect_Sex,Vc,PAR/F = -25.8%).",
        "Poster footnote c erroneously prints '+0.450^Effect' copied from",
        "footnote b; the tabulated estimate -25.8% is used."
      ),
      source_name = "Sex"
    ),
    FORM_TABLET = list(
      description = "Oral formulation indicator (1 = tablet, 0 = oral solution)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral solution)",
      notes = paste(
        "Selects the absorption lag time for the first zero-order pathway:",
        "ALAG1_solution = 0.48 h when FORM_TABLET = 0 and ALAG1_tablet =",
        "0.921 h when FORM_TABLET = 1 (Poster Table 1)."
      ),
      source_name = "Formulation (solution vs tablet)"
    ),
    DIS_HEALTHY = list(
      description = "Healthy volunteer indicator (1 = healthy volunteer, 0 = TB patient)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TB patient: studies C202, C208, C209)",
      notes = paste(
        "1 for healthy volunteers in the six Phase 1 studies (R207910-CDE-102,",
        "C104, C109, C110, C111, TBC1003); 0 for TB patients in Phase 2",
        "studies (C202, C208, C209). Enters CL_PAR/F (+45.0% for HVs or study",
        "C202), FM (FM_TB * (1 - 0.481) for HVs), relative bioavailability",
        "(combined with STUDY_CDE102_C104 and STUDY_C202), and BDQ",
        "proportional residual error (23.9% in HVs vs 28.8% in TB patients)."
      ),
      source_name = "HV"
    ),
    STUDY_CDE102_C104 = list(
      description = "Indicator for Phase 1 multiple-dose HV studies R207910-CDE-102 and C104 (1 = study 102 or C104, 0 = other studies)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not study 102 or C104)",
      notes = paste(
        "Together with DIS_HEALTHY and STUDY_C202, maps each subject to the",
        "three relative bioavailability strata in Poster Table 1: F = 1 fixed",
        "for MDR-TB studies C208/C209 (DIS_HEALTHY = 0, STUDY_CDE102_C104 = 0,",
        "STUDY_C202 = 0); F_HV-MD = 1.49 for HV multiple-dose studies 102 and",
        "C104 (DIS_HEALTHY = 1, STUDY_CDE102_C104 = 1, STUDY_C202 = 0); and",
        "F_HV-SD,DS-TB = 1.93 for HV single-dose studies C109/C110/C111/TBC1003",
        "(DIS_HEALTHY = 1, STUDY_CDE102_C104 = 0, STUDY_C202 = 0) and DS-TB",
        "study C202 (DIS_HEALTHY = 0, STUDY_CDE102_C104 = 0, STUDY_C202 = 1)."
      ),
      source_name = "Studies 102 and C104 (HV-MD)"
    ),
    STUDY_C202 = list(
      description = "Indicator for Phase 2a drug-susceptible TB study TMC207-TiDP13-C202 (1 = study C202, 0 = other studies)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not study C202)",
      notes = paste(
        "Study C202 enrolled patients with drug-susceptible TB (DS-TB) and",
        "shares both the +45.0% CL_PAR/F effect (Poster Table 1:",
        "Effect_HV,202,CL_PAR/F = 'Effect of HVs or study C202 on CL_PAR/F';",
        "footnote b misprints R207910-CDE-102) and the F_HV-SD,DS-TB = 1.93",
        "relative bioavailability stratum with HV single-dose studies."
      ),
      source_name = "Study C202 (DS-TB)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bedaquiline", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "bedaquiline", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral3 = list(analyte = "bedaquiline", units = "mg", specimen = "tissue", verified = TRUE),
    central_m2 = list(analyte = "M2 (N-desmethyl bedaquiline)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_m2 = list(analyte = "M2 (N-desmethyl bedaquiline)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 479L,
    n_observations_bdq = 5222L,
    n_observations_m2 = 4717L,
    n_studies = 9L,
    age_range = "adults (exact range not reported in abstract or poster)",
    weight_range = "30-113 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster (Black vs non-Black included as covariate)",
    disease_state = paste(
      "Pooled healthy adult volunteers (111 HVs across 6 Phase 1 studies:",
      "R207910-CDE-102, C104, C109, C110, C111, TBC1003) and adult patients",
      "with pulmonary tuberculosis (368 patients across 3 Phase 2 studies:",
      "DS-TB study C202 and MDR-TB studies C208 and C209). Externally",
      "validated on 282 MDR/RR-TB patients from the STREAM Stage 2 Phase 3",
      "trial (3087 BDQ and 3068 M2 concentrations; weight 28-123.4 kg)."
    ),
    dose_range = paste(
      "Oral bedaquiline (solution and tablet): single doses of 100, 400, and",
      "800 mg in HVs; multiple doses of 400 mg QD for 14 days in HVs and",
      "patients; MDR-TB clinical regimen of 400 mg QD for 2 weeks followed by",
      "200 mg three times weekly for 22 weeks (to Week 24)."
    ),
    notes = paste(
      "Model-building cohort reported in Chasseloup 2024 PAGE 32 Abstract",
      "11246 and accompanying poster Methods section. Demographic breakdowns",
      "beyond total N, HV/TB split, and weight range were not tabulated in",
      "the abstract or poster."
    )
  )

  ini({
    # Bedaquiline structural disposition parameters (Poster Table 1, Final BDQ-M2 PK Model)
    lcl  <- log(2.62); label("Apparent bedaquiline clearance CL_PAR/F (L/h)")                                    # Poster Table 1: CL_PAR/F = 2.62 L/h (4.4% RSE, 95% CI 2.40-2.85)
    lvc  <- log(117);  label("Apparent bedaquiline central volume Vc,PAR/F (L)")                                 # Poster Table 1: Vc,PAR/F = 117 L (8.0% RSE, 95% CI 98-134)
    lq   <- log(23.3); label("Apparent intercompartmental clearance to first peripheral CLp1/F (L/h)")           # Poster Table 1: CLp1/F = 23.3 L/h (6.8% RSE, 95% CI 20.1-26.6)
    lvp  <- log(124);  label("Apparent volume of first peripheral compartment Vp1/F (L)")                        # Poster Table 1: Vp1/F = 124 L (5.0% RSE, 95% CI 113-137)
    lq2  <- log(8.61); label("Apparent intercompartmental clearance to second peripheral CLp2/F (L/h)")          # Poster Table 1: CLp2/F = 8.61 L/h (3.8% RSE, 95% CI 8.01-9.25)
    lvp2 <- log(2770); label("Apparent volume of second peripheral compartment Vp2/F (L)")                       # Poster Table 1: Vp2/F = 2770 L (5.6% RSE, 95% CI 2466-3062)
    lq3  <- log(3.35); label("Apparent intercompartmental clearance to third peripheral CLp3/F (L/h)")           # Poster Table 1: CLp3/F = 3.35 L/h (4.3% RSE, 95% CI 3.11-3.68)
    lvp3 <- log(7670); label("Apparent volume of third peripheral compartment Vp3/F (L)")                        # Poster Table 1: Vp3/F = 7670 L (3.0% RSE, 95% CI 7255-8166)

    # Dual parallel zero-order absorption parameters (Poster Figure 4 and Table 1)
    # Pathway 1 enters the input compartment (depot) with duration D1, lag ALAG1,
    # and fraction FR1/(1+FR1), then transfers instantaneously to central at rate 1000 1/h.
    # Pathway 2 enters central directly with duration D2, lag ALAG2 = D1 + TLAG,
    # and fraction 1 - FR1/(1+FR1). Because FR1_i = 1.06 * exp(eta),
    # FR1_i / (1 + FR1_i) = expit(log(1.06) + eta).
    lka          <- fixed(log(1000)); label("Transfer rate constant from input compartment to central (1/h)")    # Poster Figure 4 footnote *: Rate parameter was fixed to 1000
    logitfrel    <- log(1.06);        label("Log-odds of dose fraction absorbed via first pathway, log(FR1) (unitless)") # Poster Table 1: FR1 = 1.06 (11.9% RSE, 95% CI 0.85-1.34); footnote *: FR1/(1+FR1)
    ld1          <- log(2.53);        label("Duration of zero-order input for first absorption pathway D1 (h)")  # Poster Table 1: D1 = 2.53 h (4.0% RSE, 95% CI 2.33-2.71)
    ltlag        <- log(0.48);        label("Absorption lag time for oral solution ALAG1_solution (h)")          # Poster Table 1: ALAG1_solution = 0.48 h (10.6% RSE, 95% CI 0.38-0.59)
    ltlag_tablet <- log(0.921);       label("Absorption lag time for tablet ALAG1_tablet (h)")                   # Poster Table 1: ALAG1_tablet = 0.921 h (0.5% RSE, 95% CI 0.911-0.930)
    ld2          <- log(2.31);        label("Duration of zero-order input for second absorption pathway D2 (h)") # Poster Table 1: D2 = 2.31 h (5.8% RSE, 95% CI 2.07-2.60)
    ldtlag2      <- log(0.815);       label("Incremental lag time for second absorption pathway beyond D1, TLAG (h)") # Poster Table 1: TLAG = 0.815 h (13.7% RSE, 95% CI 0.525-0.989); footnote **: ALAG2 = D1 + TLAG

    # Reference bioavailability and fraction metabolized (Poster Table 1)
    lfdepot <- fixed(log(1)); label("Reference relative bioavailability for studies C208 and C209 (unitless)")   # Poster Table 1: F_208,209 = 1 Fixed
    fm      <- 0.542;         label("Fraction of bedaquiline metabolized to M2 in MDR-TB patients FM_TB (fraction)") # Poster Table 1: FM_TB = 0.542 (6.3% RSE, 95% CI 0.471-0.603)

    # M2 metabolite structural disposition parameters (Poster Table 1; Vc,MET/Fm fixed equal to Vc,PAR/F)
    lcl_m2 <- log(4.95); label("Apparent M2 clearance CL_MET/Fm (L/h)")                                          # Poster Table 1: CL_MET/Fm = 4.95 L/h (6.9% RSE, 95% CI 4.21-5.65)
    lq_m2  <- log(104);  label("Apparent M2 intercompartmental clearance CLp1,MET/Fm (L/h)")                     # Poster Table 1: CLp1,MET/Fm = 104 L/h (15.7% RSE, 95% CI 77-140)
    lvp_m2 <- log(862);  label("Apparent M2 peripheral volume Vp1,MET/Fm (L)")                                   # Poster Table 1: Vp1,MET/Fm = 862 L (6.7% RSE, 95% CI 748-970)

    # Covariate effects (Poster Table 1 and footnotes a-d)
    cov_race_black_cl            <-  0.711; label("Fractional change in CL_PAR/F and CL_MET/Fm for Black race (fraction)") # Poster Table 1: Effect_Black,CL_PAR/F = 71.1% (13.4% RSE); Effect_Black,CL_MET/Fm fixed to Effect_Black,CL_PAR/F
    cov_dis_healthy_cl           <-  0.450; label("Fractional change in CL_PAR/F for HVs or study C202 (fraction)")        # Poster Table 1: Effect_HV,202,CL_PAR/F = 45.0% (28.6% RSE, 95% CI 23.9-72.6)
    cov_sexf_vc                  <- -0.258; label("Fractional change in Vc,PAR/F for female sex (fraction)")               # Poster Table 1: Effect_Sex,Vc,PAR/F = -25.8% (35.9% RSE, 95% CI -42.7 to -6.2)
    cov_study_cde102_c104_fdepot <-  1.49;  label("Relative bioavailability for HV multiple-dose studies 102 and C104 (unitless)") # Poster Table 1: F_HV-MD = 1.49 (9.7% RSE, 95% CI 1.23-1.82)
    cov_study_hvsd_c202_fdepot   <-  1.93;  label("Relative bioavailability for studies C109, C110, C111, C202, and TBC1003 (unitless)") # Poster Table 1: F_HV-SD,DS-TB = 1.93 (5.3% RSE, 95% CI 1.74-2.14)
    cov_dis_healthy_fm           <-  0.481; label("Fractional reduction in FM for healthy volunteers (fraction)")          # Poster Table 1: Effect_HV,FM = 48.1% (10.2% RSE, 95% CI 38.1-57.4); footnote d: FM_MDR-TB * (1 - 0.481)

    # Inter-individual variability (BSV, Poster Table 1; converted from %CV via omega^2 = log(1 + CV^2))
    etalcl + etalcl_m2 ~ c(
      log(1 + 0.44^2),
      0.908 * sqrt(log(1 + 0.44^2) * log(1 + 0.453^2)),
      log(1 + 0.453^2)
    ) # Poster Table 1: BSV_CL_PAR/F = 44% (7.7% RSE), BSV_CL_MET/Fm = 45.3% (8.5% RSE), corr = 0.908 (7.5% RSE)
    etalvc       ~ log(1 + 0.711^2) # Poster Table 1: BSV_Vc,PAR/F = 71.1% (13.5% RSE)
    etalogitfrel ~ log(1 + 0.97^2)  # Poster Table 1: BSV_FR1 = 97% (16.1% RSE)
    etalfdepot   ~ log(1 + 0.369^2) # Poster Table 1: BSV_F = 36.9% (7.4% RSE)
    etafm        ~ log(1 + 0.279^2) # Poster Table 1: BSV_FM = 27.9% (14.6% RSE)
    etalq_m2     ~ log(1 + 1.58^2)  # Poster Table 1: BSV_CLp1,MET/Fm = 158% (18.4% RSE)

    # Residual unexplained variability (RUV, Poster Table 1; proportional SD).
    # Cross-analyte RUV correlations (BDQ,HV-M2 = 0.652; BDQ,MDR-TB-M2 = 0.492)
    # are not representable in nlmixr2 endpoint syntax and are documented in
    # the vignette Assumptions and deviations section.
    propSd_Cc_hv      <- 0.239; label("Proportional residual error for bedaquiline in healthy volunteers (fraction)")  # Poster Table 1: RUV_BDQ,HV = 23.9% (2.3% RSE, 95% CI 23.5-24.5)
    propSd_Cc_patient <- 0.288; label("Proportional residual error for bedaquiline in MDR-TB patients (fraction)")     # Poster Table 1: RUV_BDQ,TB = 28.8% (1.9% RSE, 95% CI 28.3-29.3)
    propSd_m2         <- 0.248; label("Proportional residual error for M2 metabolite (fraction)")                      # Poster Table 1: RUV_M2 = 24.8% (0.9% RSE, 95% CI 24.5-25.0)
  })

  model({
    # 1. Derived covariate indicators and multipliers
    is_hv_or_c202    <- DIS_HEALTHY + STUDY_C202 * (1 - DIS_HEALTHY)
    is_hv_sd_or_c202 <- DIS_HEALTHY * (1 - STUDY_CDE102_C104) + STUDY_C202 * (1 - DIS_HEALTHY)

    cl_black <- 1 + cov_race_black_cl * RACE_BLACK
    cl_pop   <- 1 + cov_dis_healthy_cl * is_hv_or_c202
    vc_sex   <- 1 + cov_sexf_vc * SEXF
    f_study  <- 1 + (cov_study_cde102_c104_fdepot - 1) * STUDY_CDE102_C104 +
      (cov_study_hvsd_c202_fdepot - 1) * is_hv_sd_or_c202

    # 2. Individual PK parameters
    cl  <- exp(lcl + etalcl) * cl_black * cl_pop
    vc  <- exp(lvc + etalvc) * vc_sex
    q   <- exp(lq)
    vp  <- exp(lvp)
    q2  <- exp(lq2)
    vp2 <- exp(lvp2)
    q3  <- exp(lq3)
    vp3 <- exp(lvp3)

    # Absorption parameters
    ka            <- exp(lka)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel          <- expit(logitfrel_ind)
    d1            <- exp(ld1)
    d2            <- exp(ld2)
    tlag1         <- exp(ltlag) * (1 - FORM_TABLET) + exp(ltlag_tablet) * FORM_TABLET
    dtlag2        <- exp(ldtlag2)
    tlag2         <- d1 + dtlag2
    f_bio         <- exp(lfdepot + etalfdepot) * f_study

    # Fraction metabolized and M2 metabolite parameters
    fm_m2 <- fm * (1 - cov_dis_healthy_fm * DIS_HEALTHY) * exp(etafm)
    cl_m2 <- exp(lcl_m2 + etalcl_m2) * cl_black
    vc_m2 <- vc
    q_m2  <- exp(lq_m2 + etalq_m2)
    vp_m2 <- exp(lvp_m2)

    # 3. Micro-constants
    kel_par <- cl / vc
    k12     <- q / vc
    k21     <- q / vp
    k13     <- q2 / vc
    k31     <- q2 / vp2
    k14     <- q3 / vc
    k41     <- q3 / vp3
    kel_m2  <- cl_m2 / vc_m2
    k12_m2  <- q_m2 / vc_m2
    k21_m2  <- q_m2 / vp_m2

    # 4. ODE system (amounts in mg, time in h)
    d/dt(depot)          <- -ka * depot
    d/dt(central)        <-  ka * depot - kel_par * central -
                              k12 * central + k21 * peripheral1 -
                              k13 * central + k31 * peripheral2 -
                              k14 * central + k41 * peripheral3
    d/dt(peripheral1)    <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2)    <-  k13 * central - k31 * peripheral2
    d/dt(peripheral3)    <-  k14 * central - k41 * peripheral3
    d/dt(central_m2)     <-  kel_par * fm_m2 * central - kel_m2 * central_m2 -
                              k12_m2 * central_m2 + k21_m2 * peripheral1_m2
    d/dt(peripheral1_m2) <-  k12_m2 * central_m2 - k21_m2 * peripheral1_m2

    # 5. Bioavailability, zero-order durations, and lag times
    # Each oral dose requires two concurrent rate = -2 records with full dose amt:
    # one to cmt = "depot" (pathway 1, fraction frel) and one to cmt = "central"
    # (pathway 2, fraction 1 - frel).
    f(depot)      <- f_bio * frel
    dur(depot)    <- d1
    alag(depot)   <- tlag1
    f(central)    <- f_bio * (1 - frel)
    dur(central)  <- d2
    alag(central) <- tlag2

    # 6. Observations (mg/L * 1000 = ng/mL) and residual error
    Cc     <- central / vc * 1000
    Cc_m2  <- central_m2 / vc_m2 * 1000
    propSd <- propSd_Cc_patient * (1 - DIS_HEALTHY) + propSd_Cc_hv * DIS_HEALTHY

    Cc    ~ prop(propSd)
    Cc_m2 ~ prop(propSd_m2)
  })
}
