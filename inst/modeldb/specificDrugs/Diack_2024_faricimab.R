Diack_2024_faricimab <- function() {
  description <- paste(
    "Three-compartment catenary linear population PK model for free faricimab",
    "in vitreous humor, aqueous humor, and plasma following intravitreal",
    "administration in adults with neovascular age-related macular degeneration",
    "(nAMD) or diabetic macular edema (DME) (Diack 2024). Sequential transfer",
    "from vitreous (volume fixed to 0.0045 L) to aqueous humor (0.253 mL) to",
    "plasma (1.48 L, clearance 2.33 L/day) produces flip-flop kinetics governed",
    "by the slow vitreous elimination rate (0.0929 1/day, t1/2 = 7.46 days).",
    "Covariates: age power and time-varying ADA multiplier on vitreous",
    "elimination rate; body weight power on plasma volume and clearance; female",
    "sex and Phase 1-2 formulation multipliers on clearance; figure-derived",
    "Phase 1-2 formulation multiplier on aqueous-to-plasma rate. Correlated IIV",
    "on kVH, kAH, and CL; independent IIV on VC and on proportional residual SD",
    "(shared across aqueous humor and plasma with Phase 1/2 multipliers).",
    "Pooled 2246 patients (1095 aqueous humor and 8372 plasma samples) across",
    "nine Phase 1-3 trials.",
    sep = " "
  )
  reference <- paste(
    "Diack C, Gibiansky L, Jaminion F, Gibiansky E, Gaudreault J, Bogman K,",
    "Cosson V. Ocular Pharmacokinetics of Faricimab Following Intravitreal",
    "Administration in Patients With Retinal Disease. Transl Vis Sci Technol.",
    "2024;13(11):14. doi:10.1167/tvst.13.11.14. PMID: 39535744. PMCID: PMC11563007.",
    sep = " "
  )
  vignette <- "Diack_2024_faricimab"
  paper_specific_etas <- c("etaruv")
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "vitreous"

  paper_specific_parameters <- c(
    "cov_form_faricimab_phase12_k_aqueous_humour_central",
    "lk_vitreous_aqueous_humour"
  )

  compartmentData <- list(
    vitreous = list(
      analyte = "free faricimab",
      units = "mg",
      specimen = "vitreous",
      verified = TRUE
    ),
    aqueous_humour = list(
      analyte = "free faricimab",
      units = "mg",
      specimen = "aqueous humour",
      verified = TRUE
    ),
    central = list(
      analyte = "free faricimab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling (WT/80)^1.00 on VC and (WT/80)^0.773 on CL; reference weight 80 kg from Figure 3 panel subtitles. Pooled mean 82 kg, range 37-209 kg (Table 2).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling (AGE/65)^-0.533 on vitreous-to-aqueous elimination rate kVH; reference age 65 years from Figure 3 panel subtitles. Pooled mean 67.5 years, range 24-99 years (Table 2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Multiplicative factor 0.863^SEXF on CL (13.7% slower plasma clearance in females; Table 3 theta11, Results). 48% female in pooled analysis (Table 2).",
      source_name = "female"
    ),
    ADA_POS = list(
      description = "Treatment-emergent anti-faricimab antibody (ADA) status indicator (1 = ADA positive, 0 = ADA negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA negative)",
      notes = "Time-varying covariate (Table 2 footnote a: 'ADAs were included in the model as a time-varying covariate'). Multiplicative factor 1.30^ADA_POS on kVH (30.4% faster vitreous elimination; Table 3 theta14). Detected at least once in 218/2246 patients (10%).",
      source_name = "ADA"
    ),
    FORM_FARICIMAB_PHASE12 = list(
      description = "Faricimab Phase 1-2 clinical formulation indicator (1 = Phase 1-2 formulation, 0 = Phase 3 / commercial formulation)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 3 / commercial formulation)",
      notes = "Multiplicative factor 0.816^FORM_FARICIMAB_PHASE12 on CL (Table 3 theta12 'CLformulation1'; Figure 3 top-right 'Phase 1-2 formation on CL') and figure-derived multiplicative factor 0.717^FORM_FARICIMAB_PHASE12 on kAH (digitised from Figure 3 top-left; omitted from Table 3). Set to 0 to simulate the commercial Phase 3 formulation.",
      source_name = "formulation1"
    ),
    STUDY_PHASE2 = list(
      description = "Phase 2 study-stratum indicator (1 = Phase 2 trial, 0 = other phase)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 3 when STUDY_PHASE3 = 1; Phase 1 when STUDY_PHASE3 = 0)",
      notes = "Residual-error stratum only: multiplies the proportional residual SD by 0.788 when STUDY_PHASE2 = 1 (Table 3 theta8 'SDPhaseII'). Touches no structural PK parameter. Set STUDY_PHASE2 = 0 and STUDY_PHASE3 = 1 for Phase 3 simulations.",
      source_name = "Phase II"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 study-stratum indicator (1 = Phase 3 trial, 0 = Phase 1 or Phase 2 trial)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 when STUDY_PHASE2 = 0; Phase 2 when STUDY_PHASE2 = 1)",
      notes = "Residual-error stratum only: Phase 3 (STUDY_PHASE3 = 1, STUDY_PHASE2 = 0) is the reference stratum with proportional SD = 0.414; Phase 1 (1 - STUDY_PHASE2 - STUDY_PHASE3 = 1) multiplies SD by 0.614 (Table 3 theta7 'SDPhaseI'). Touches no structural PK parameter.",
      source_name = "Phase III"
    )
  )

  covariatesDataExcluded <- list(
    HEPIMP = list(
      description = "Hepatic impairment indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a candidate covariate (Methods and Results) and not retained in the final parsimonious model."
    ),
    PRIOR_CATARACT_SURGERY = list(
      description = "History of prior cataract surgery indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a covariate on PK parameters such as vitreous half-life; no significant effect was detected (Discussion, data not shown). Retained in the DME Week 52 Q4W/Q8W/Q12W durability logistic regression (Diack_2024_faricimab_dme_q4w_q8w_q12w)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2246L,
    n_observations = "9467 total samples: 1095 aqueous humor (284 patients; 1027 quantifiable, 68 BLQ) and 8372 plasma (2246 patients; 6793 quantifiable, 1579 BLQ) (Supplementary Table S1)",
    n_studies = 9L,
    age_range = "24-99 years; pooled mean 67.5 years (nAMD mean 76, range 50-99; DME mean 62.1, range 24-91)",
    weight_range = "37-209 kg; pooled mean 82 kg (nAMD mean 75, range 37-172; DME mean 87, range 41-209)",
    sex_female_pct = 48,
    race_ethnicity = c(White = 82, Asian = 9, Black = 5, Other = 4),
    disease_state = "Neovascular age-related macular degeneration (nAMD, n = 880, 39%) and diabetic macular edema (DME, n = 1366, 61%).",
    dose_range = "Intravitreal faricimab 0.5 mg (n = 3), 1.5 mg (n = 110), 3.0 mg (n = 9), or 6.0 mg (n = 2124, 95%) Q4W, Q8W, Q12W, or up to Q16W (personalized treat-and-extend).",
    regions = "Global multinational Phase 1-3 trials (NCT01941082, JP39844 [Japan], AVENUE, BOULEVARD, STAIRWAY, TENAYA, LUCERNE, YOSEMITE, RHINE).",
    ada_positive_pct = 10,
    notes = "Table 2 and Supplementary Table S1. Phase 1/2 contributed 365 patients (16%) and Phase 3 contributed 1881 patients (84%). Free faricimab was measured by colorimetric ELISA (LLOQ 7.81 ng/mL in AH and 0.800 ng/mL in plasma); BLQ observations were handled by Beal's M3 likelihood method in NONMEM 7.5.0."
  )

  ini({
    # Structural PK parameters (Table 3 theta1-theta5; reference patient from
    # Figure 3: Male, 80 kg, 65 years, Phase 3 formulation, ADA-negative, nAMD).
    # VVH is fixed to the literature value 0.0045 L (Methods, Eq. 1-3 text).
    # Table 3 prints VA = 0.253 mL (converted here to 0.000253 L so mg/L = ug/mL)
    # and prints a unit typo 'L/day' on kVH and kAH (Figure 3 confirms '1/day').
    lv_vitreous <- fixed(log(0.0045)); label("Vitreous humor volume VVH; literature value (L)") # Methods text before Eq. 1: VVH fixed to 0.0045 L (ref 24)
    lv_aqueous_humour <- log(0.000253); label("Aqueous humor volume VA (L)") # Table 3 theta1: VA = 0.253 mL = 0.000253 L (RSE 12.4%)
    lvc <- log(1.48); label("Central plasma volume of distribution VC at 80 kg reference (L)") # Table 3 theta2: VC = 1.48 L (RSE 4.47%)
    lk_vitreous_aqueous_humour <- log(0.0929); label("Vitreous-to-aqueous elimination rate constant kVH at 65 yr ADA-negative reference (1/day)") # Table 3 theta3: kVH = 0.0929 1/day (RSE 0.674%; Fig 3 confirms 1/day)
    lk_aqueous_humour_central <- log(15.6); label("Aqueous-to-plasma elimination rate constant kAH at Phase 3 formulation reference (1/day)") # Table 3 theta4: kAH = 15.6 1/day (RSE 12.9%; Fig 3 confirms 1/day)
    lcl <- log(2.33); label("Apparent systemic plasma clearance CL at 80 kg male Phase 3 reference (L/day)") # Table 3 theta5: CL = 2.33 L/day (RSE 1.29%)

    # Covariate effects (Table 3 theta9-theta14; reference values from Figure 3).
    cov_wt_vc <- 1.00; label("Power exponent of WT/80 on VC (unitless)") # Table 3 theta9: VC,WT = 1.00 (RSE 10.6%); Fig 3 ref 80 kg
    cov_wt_cl <- 0.773; label("Power exponent of WT/80 on CL (unitless)") # Table 3 theta10: CLWT = 0.773 (RSE 4.88%); Fig 3 ref 80 kg
    cov_sexf_cl <- 0.863; label("Multiplicative female sex factor on CL (unitless)") # Table 3 theta11: CLfemale = 0.863 (RSE 1.56%)
    cov_form_faricimab_phase12_cl <- 0.816; label("Multiplicative Phase 1-2 formulation factor on CL (unitless)") # Table 3 theta12: CLformulation1 = 0.816 (RSE 1.71%); Fig 3 top-right
    cov_age_k_vitreous_aqueous_humour <- -0.533; label("Power exponent of AGE/65 on kVH (unitless)") # Table 3 theta13: kVH,age = -0.533 (RSE 6.46%); Fig 3 ref 65 yr
    cov_ada_pos_k_vitreous_aqueous_humour <- 1.30; label("Multiplicative treatment-emergent ADA factor on kVH (unitless)") # Table 3 theta14: kVH,ADA = 1.30 (RSE 1.5%; Results: 30.4% faster)

    # Figure-derived formulation effect on kAH: plotted in Figure 3 top-left
    # ('Phase 1-2 formation on kAH', point estimate 0.717, 95% CI 0.623-0.812)
    # but omitted from Table 3 (which stops at theta14).
    cov_form_faricimab_phase12_k_aqueous_humour_central <- 0.717; label("Multiplicative Phase 1-2 formulation factor on kAH; figure-derived (unitless)") # digitised from Figure 3 top-left (0.717, 95% CI 0.623-0.812); omitted from Table 3

    # Inter-individual variability (Table 3 Omega(1,1)-Omega(5,5), variances
    # and covariances on the log scale; Table 3 CV column is sqrt(omega^2)).
    # Correlations: R(kVH, kAH) = 0.174 -> cov 0.0251; R(kAH, CL) = 0.349 ->
    # cov 0.0311; cov(kVH, CL) = 0 (not estimated).
    etalvc ~ 1.34 # Table 3 Omega(1,1) = 1.34 (RSE 5.4%, CV 115.6%, shrinkage 60.5%)
    etalk_vitreous_aqueous_humour + etalk_aqueous_humour_central + etalcl ~ c(
      0.087,
      0.0251, 0.24,
      0, 0.0311, 0.0331
    ) # Table 3 Omega(2,2) 0.087, Omega(2,3) 0.0251, Omega(3,3) 0.24, Omega(3,4) 0.0311, Omega(4,4) 0.0331
    etaruv ~ 0.086 # Table 3 Omega(5,5) omega2_eps = 0.086 (RSE 7.03%, CV 29.3%, shrinkage 42.3%); IIV on residual SD

    # Residual error (Table 3 theta6-theta8, Sigma(1,1) = Sigma(2,2) = 1 Fixed).
    # Single shared proportional SD (0.414 in Phase 3) scaled multiplicatively
    # by Phase 1 (0.614 -> 0.254) and Phase 2 (0.788 -> 0.326) factors and
    # individual exp(etaruv); see vignette Assumptions and deviations.
    propSd <- 0.414; label("Proportional residual error SD on plasma Cc, Phase 3 reference (fraction)") # Table 3 theta6: SDprop = 0.414 (RSE 1.44%)
    propSd_Caqueous_humour <- 0.414; label("Proportional residual error SD on aqueous humor Caqueous_humour, Phase 3 reference (fraction)") # Table 3 theta6: SDprop = 0.414, shared across AH and plasma
    cov_study_phase1_sd <- 0.614; label("Multiplicative Phase 1 study factor on proportional residual SD (unitless)") # Table 3 theta7: SDPhaseI = 0.614 (RSE 5.28%)
    cov_study_phase2_sd <- 0.788; label("Multiplicative Phase 2 study factor on proportional residual SD (unitless)") # Table 3 theta8: SDPhaseII = 0.788 (RSE 2.61%)
  })

  model({
    # 1. Derived phase indicator for residual-error scaling
    is_phase1 <- 1 - STUDY_PHASE2 - STUDY_PHASE3

    # 2. Individual PK parameters (Table 3, Figure 3 reference: 80 kg, 65 yr,
    #    male, ADA-negative, Phase 3 commercial formulation)
    v_vitreous <- exp(lv_vitreous)
    v_aqueous_humour <- exp(lv_aqueous_humour)
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    k_vitreous_aqueous_humour <- exp(lk_vitreous_aqueous_humour + etalk_vitreous_aqueous_humour) *
      (AGE / 65)^cov_age_k_vitreous_aqueous_humour *
      cov_ada_pos_k_vitreous_aqueous_humour^ADA_POS
    k_aqueous_humour_central <- exp(lk_aqueous_humour_central + etalk_aqueous_humour_central) *
      cov_form_faricimab_phase12_k_aqueous_humour_central^FORM_FARICIMAB_PHASE12
    cl <- exp(lcl + etalcl) *
      (WT / 80)^cov_wt_cl *
      cov_sexf_cl^SEXF *
      cov_form_faricimab_phase12_cl^FORM_FARICIMAB_PHASE12

    # 3. Micro-constant
    kel <- cl / vc

    # 4. Three-compartment catenary ODE system (Equations 1-3, Figure 1).
    #    State amounts in mg; intravitreal dose enters vitreous.
    d/dt(vitreous) <- -k_vitreous_aqueous_humour * vitreous
    d/dt(aqueous_humour) <- k_vitreous_aqueous_humour * vitreous - k_aqueous_humour_central * aqueous_humour
    d/dt(central) <- k_aqueous_humour_central * aqueous_humour - kel * central

    # 5. Concentrations (mg / L = ug / mL). Cvitreous is derived for ocular
    #    exposure evaluation; Cc (plasma) and Caqueous_humour (AH) are observed.
    Cvitreous <- vitreous / v_vitreous
    Caqueous_humour <- aqueous_humour / v_aqueous_humour
    Cc <- central / vc

    # 6. Residual error: proportional SD scaled by study phase and exp(etaruv)
    ruv_scale <- cov_study_phase1_sd^is_phase1 * cov_study_phase2_sd^STUDY_PHASE2 * exp(etaruv)
    propSd_i <- propSd * ruv_scale
    propSd_Caqueous_humour_i <- propSd_Caqueous_humour * ruv_scale

    Cc ~ prop(propSd_i)
    Caqueous_humour ~ prop(propSd_Caqueous_humour_i)
  })
}
