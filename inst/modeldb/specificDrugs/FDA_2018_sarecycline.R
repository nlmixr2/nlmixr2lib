FDA_2018_sarecycline <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model with first-order",
    "absorption, absorption lag time, and linear elimination for oral",
    "sarecycline (SEYSARA) in healthy subjects, subjects with renal or",
    "hepatic impairment, and patients aged 9-45 years with moderate-to-severe",
    "acne vulgaris (Allergan sponsor PopPK model reported in FDA NDA 209521",
    "Multi-Disciplinary Review, 2018)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Multi-Disciplinary Review and Evaluation, NDA 209521 ORIG-1",
    "(SEYSARA, sarecycline tablets; Allergan, Inc.), Approval Date",
    "October 1, 2018, Section 13.4.3 (Population PK and Exposure-Response",
    "Analysis, pp. 147-156, Tables 61-64, Figures 11-13).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/355_209521%20sarecycline%20multidisciplinary%20review_1.pdf"
  )
  vignette <- "FDA_2018_sarecycline"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F ((WT / 78.7)^cov_wt_cl) and Vc/F",
        "((WT / 78.7)^cov_wt_vc). Reference body weight 78.7 kg is reported in",
        "Section 13.4.3 (pp. 150, 155) and reproduces Table 64 and Figures",
        "12-13."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female; Table 62 estimates male-vs-female fractional increases on CL/F and V1/F)",
      notes = paste(
        "Table 62 parameterises sex as a male indicator (CL/F_Male = 0.156,",
        "V1/F_Male = 0.347) with females as reference (Section 6.5.2 p. 61:",
        "females have 15.6% higher steady-state AUC than males). Stored under",
        "canonical SEXF (1 = female, 0 = male) and applied via (1 - SEXF) so",
        "both published positive coefficients and the female reference values",
        "of CL/F and Vc/F are preserved verbatim."
      ),
      source_name = "Male"
    ),
    DOSE = list(
      description = "Administered oral sarecycline dose level",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-record administered dose in mg (20-500 mg across Phase 1-3;",
        "60, 100, or 150 mg in Phase 3), centred at 100 mg. Acts linearly on",
        "relative bioavailability F (1 + cov_dose_fdepot * (DOSE - 100)) and as",
        "an inverse power on ka ((100 / DOSE)^cov_dose_ka). In rxode2 event",
        "tables, place event columns (id, time, amt, evid, cmt) before DOSE so",
        "rxode2 does not consume DOSE as the dose amount."
      ),
      source_name = "Dose"
    ),
    FED = list(
      description = "Prandial state indicator at dosing (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Modifies relative bioavailability F (1 + cov_fed_fdepot * FED) and,",
        "interacting with formulation (FORM_CAPSULE), modifies ka via",
        "cov_fed_form_capsule_ka (capsule) or cov_fed_form_tablet_ka (tablet)."
      ),
      source_name = "food"
    ),
    FORM_CAPSULE = list(
      description = "Capsule formulation indicator (1 = capsule, 0 = tablet or oral solution)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (to-be-marketed tablet formulation)",
      notes = paste(
        "Selects the capsule vs tablet food effect on ka when FED = 1",
        "(Table 62: theta8 'ka food capsule' = -0.837 vs theta15 'ka food",
        "tablet' = -0.670). Has no effect under fasted dosing (FED = 0),",
        "consistent with demonstrated bioequivalence between fasted tablets",
        "and capsules (Study PR-12014, Table 56)."
      ),
      source_name = "capsule"
    ),
    RENALIMP = list(
      description = "Renal impairment indicator (1 = renal impairment, 0 = normal renal function)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function)",
      notes = paste(
        "Single binary indicator for renal impairment from dedicated Study",
        "SRC-PK-04 (mild, moderate, or severe renal impairment vs matched",
        "healthy controls, Table 61). Reduces CL/F by 25.8%",
        "(Table 62: theta22 'CL/F_RenalImpairment' = -0.258)."
      ),
      source_name = "RenalImpairment"
    ),
    STUDY_PHASE3 = list(
      description = "Phase 3 clinical trial indicator (1 = Phase 3 Studies SC1401/SC1402, 0 = Phase 1 studies)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 studies)",
      notes = paste(
        "Reduces relative bioavailability F by 19.8% (Table 62: theta19",
        "'F Ph3' = -0.198) and selects the Phase 3 combined residual error",
        "(propSd_Cc_phase3 = 0.366, addSd_Cc_phase3 = 136 ng/mL) rather than",
        "the Phase 1 combined residual error (propSd_Cc_phase1 = 0.224,",
        "addSd_Cc_phase1 = 4.17 ng/mL). Set STUDY_PHASE3 = 1 when simulating",
        "acne vulgaris patients under the Phase 3/labelled regimen."
      ),
      source_name = "Ph3"
    ),
    STUDY_PR11914 = list(
      description = "Study PR-11914 indicator (1 = Study PR-11914, 0 = other study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other studies)",
      notes = paste(
        "Phase 1 food-effect and oral-solution relative bioavailability study",
        "(n = 19, 150 mg tablet vs aqueous solution, fasted vs high-fat meal;",
        "Table 61). Modifies ka via theta16 = 17.4 (RSE 117.7%); set to 0 for",
        "Phase 3 patient simulations."
      ),
      source_name = "study PR-11914"
    ),
    STUDY_SC1401 = list(
      description = "Phase 3 Study SC1401 indicator (1 = Study SC1401, 0 = other study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other studies)",
      notes = paste(
        "Pivotal Phase 3 acne vulgaris trial SC1401 (Table 61). Reduces ka by",
        "64.7% (Table 62: theta20 'ka study SC1401' = -0.647). Setting",
        "STUDY_PHASE3 = 1, STUDY_SC1401 = 1, STUDY_SC1402 = 0 reproduces",
        "Table 64 and Figures 12-13."
      ),
      source_name = "study SC1401"
    ),
    STUDY_SC1402 = list(
      description = "Phase 3 Study SC1402 indicator (1 = Study SC1402, 0 = other study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other studies)",
      notes = paste(
        "Pivotal Phase 3 acne vulgaris trial SC1402 (Table 61). Reduces ka by",
        "85.5% (Table 62: theta21 'ka study SC1402' = -0.855). Mutually",
        "exclusive with STUDY_SC1401 and STUDY_PR11914."
      ),
      source_name = "study SC1402"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in stepwise covariate modeling (Section 13.4.3 p. 147) and",
        "not retained (Section 6.5.2 p. 61: 'Age was not an influential",
        "covariate on the PK parameters of sarecycline')."
      )
    ),
    HEPIMP = list(
      description = "Hepatic impairment indicator (Child-Pugh Class A or B vs normal)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modeling using Study SRC-PK-03 (n = 8",
        "each Child-Pugh A, Child-Pugh B, and normal controls; Table 61) and",
        "not retained in the final model (Section 13.4.3 p. 147, Table 62)."
      )
    )
  )

  compartmentData <- list(
    depot       = list(analyte = "sarecycline", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "sarecycline", units = "mg", specimen = "plasma",              verified = TRUE),
    peripheral1 = list(analyte = "sarecycline", units = "mg", specimen = "plasma",              verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 562L,
    n_studies      = 12L,
    age_range      = "9-45 years (Phase 3 SC1401/SC1402); adult volunteers in Phase 1",
    age_median     = "17-18 years (Phase 3 SC1401/SC1402, Table 23)",
    weight_range   = "36.5-135.6 kg (Phase 3 SC1401/SC1402, Table 23); 53.5-98.3 kg 10th-90th percentile in Phase 3",
    weight_median  = "78.7 kg (PopPK reference weight, pp. 150, 155); 68.7-68.8 kg in Phase 3 (Table 23)",
    sex_female_pct = 58.2,
    race_ethnicity = c(White = 78.2, Black = 14.6, Asian = 3.4, Other = 3.8),
    disease_state  = paste(
      "Healthy subjects (Phase 1, n = 255), patients with hepatic impairment",
      "(SRC-PK-03, n = 16) or renal impairment (SRC-PK-04, n = 24), and",
      "patients with moderate-to-severe facial acne vulgaris (Phase 3",
      "SC1401/SC1402 PK subset, n = 267)"
    ),
    dose_range     = paste(
      "20-500 mg oral single and multiple doses (capsules, tablets, and oral",
      "solution) across Phase 1; 60 mg (33-54 kg), 100 mg (55-84 kg), and",
      "150 mg (85-136 kg) oral tablets QD for 12 weeks in Phase 3"
    ),
    notes          = paste(
      "Allergan sponsor PopPK model (run 23; NONMEM v7.3, FOCE-I; PsN v4.2.0",
      "SCM) fitted to 8,400 plasma sarecycline concentrations from 562",
      "subjects across 10 Phase 1 studies (PR-10711, PR-01010, PR-05011,",
      "PR-07112, PR-11914, PR-12014, SRC-PK-03, SRC-PK-04, SRC-PK-06,",
      "SRC-PK-08) and 2 Phase 3 trials (SC1401, SC1402; 686 observations from",
      "267 patients). Sex and race percentages above reflect the sarecycline",
      "ITT arms of Phase 3 trials SC1401/SC1402 (Table 23, p. 73); combined",
      "562-subject PopPK demographic summary table was not printed in the",
      "FDA review."
    )
  )

  # Sponsor estimated separate combined proportional + additive residual error
  # models for Phase 1 (intensive sampling) and Phase 3 (sparse sampling)
  # studies (Table 62, theta13-theta14 and theta17-theta18). Declare these
  # stratum-specific SD parameters so checkModelConventions() recognizes them.
  paper_specific_residual_sds <- c(
    "propSd_Cc_phase1",
    "addSd_Cc_phase1",
    "propSd_Cc_phase3",
    "addSd_Cc_phase3"
  )

  ini({
    # Structural PK parameters (Table 62, p. 151; Pharmacist/Sponsor Report Table 11)
    # Reference subject: 78.7 kg female, 100 mg fasted, Phase 1, normal renal function.
    lcl     <- log(3.15);     label("Apparent systemic clearance CL/F (L/h)")                    # Table 62 theta1 'CL/F (L*h-1)' = 3.15 (RSE 2.1%, 95% CI 3.02-3.28)
    lvc     <- log(54.2);     label("Apparent central volume of distribution V1/F (L)")          # Table 62 theta2 'V1/F (L)' = 54.2 (RSE 2.6%, 95% CI 51.4-57)
    lka     <- log(3.45);     label("First-order absorption rate constant ka (1/h)")             # Table 62 theta3 'ka (h-1)' = 3.45 (RSE 16%, 95% CI 2.37-4.53)
    lq      <- log(1.18);     label("Apparent intercompartmental clearance Q/F (L/h)")           # Table 62 theta4 'Q/F (L*h-1)' = 1.18 (RSE 15.8%, 95% CI 0.813-1.54)
    lvp     <- log(15.1);     label("Apparent peripheral volume of distribution V2/F (L)")       # Table 62 theta5 'V2/F (L)' = 15.1 (RSE 6.5%, 95% CI 13.1-17)
    ltlag   <- log(0.300);    label("Absorption lag time ALAG1 (h)")                             # Table 62 theta6 'ALAG1 (h)' = 0.300 (RSE 1.9%, 95% CI 0.288-0.311)
    lfdepot <- fixed(log(1)); label("Reference relative oral bioavailability F (fraction)")      # Structural anchor F = 1 for fasted Phase 1 at 100 mg; Table 62

    # Body weight power exponents (centred at 78.7 kg; pp. 150, 155, Table 62)
    cov_wt_cl <- 0.291;         label("Power exponent of body weight on CL/F (unitless)")          # Table 62 theta10 'CL/F_WT' = 0.291 (RSE 22.5%, 95% CI 0.163-0.42)
    cov_wt_vc <- 0.706;         label("Power exponent of body weight on V1/F (unitless)")          # Table 62 theta11 'V1/F_WT' = 0.706 (RSE 10.2%, 95% CI 0.564-0.848)

    # Sex effects (male vs female reference; applied via (1 - SEXF))
    cov_sexf_cl <- 0.156;       label("Fractional increase in CL/F for male sex; applied via (1 - SEXF) (unitless)")  # Table 62 theta23 'CL/F_Male' = 0.156 (RSE 18.4%, 95% CI 0.0998-0.212)
    cov_sexf_vc <- 0.347;       label("Fractional increase in V1/F for male sex; applied via (1 - SEXF) (unitless)")  # Table 62 theta25 'V1/F_Male' = 0.347 (RSE 10.2%, 95% CI 0.278-0.417)

    # Renal impairment effect on CL/F
    cov_renalimp_cl <- -0.258;  label("Fractional change in CL/F for renal impairment (unitless)") # Table 62 theta22 'CL/F_RenalImpairment' = -0.258 (RSE 9.5%, 95% CI -0.306 to -0.21)

    # Dose, food, and study effects on ka and relative bioavailability F
    cov_fed_form_capsule_ka <- -0.837;    label("Fractional change in ka with food for capsule formulation (unitless)") # Table 62 theta8 'ka food capsule' = -0.837 (RSE 6.4%, 95% CI -0.942 to -0.732)
    cov_fed_form_tablet_ka  <- -0.670;    label("Fractional change in ka with food for tablet formulation (unitless)")  # Table 62 theta15 'ka food tablet' = -0.670 (RSE 22.2%, 95% CI -0.961 to -0.379)
    cov_dose_ka             <- 0.456;     label("Inverse power exponent of dose on ka via (100/DOSE)^cov_dose_ka (unitless)") # Table 62 theta12 'ka dose' = 0.456 (RSE 44.3%, 95% CI 0.0602-0.853); inverse power verified against Table 64 & Figure 13
    cov_study_pr11914_ka    <- 17.4;      label("Fractional change in ka for Study PR-11914 (unitless)")                # Table 62 theta16 'ka study PR-11914' = 17.4 (RSE 117.7%, 95% CI -22.7 to 57.5)
    cov_study_sc1401_ka     <- -0.647;    label("Fractional change in ka for Study SC1401 (unitless)")                  # Table 62 theta20 'ka study SC1401' = -0.647 (RSE 11.7%, 95% CI -0.795 to -0.499)
    cov_study_sc1402_ka     <- -0.855;    label("Fractional change in ka for Study SC1402 (unitless)")                  # Table 62 theta21 'ka study SC1402' = -0.855 (RSE 4.8%, 95% CI -0.936 to -0.775)
    cov_fed_fdepot          <- -0.217;    label("Fractional change in bioavailability F with food (unitless)")          # Table 62 theta9 'F food' = -0.217 (RSE 11.4%, 95% CI -0.266 to -0.169)
    cov_study_phase3_fdepot <- -0.198;    label("Fractional change in bioavailability F in Phase 3 studies (unitless)") # Table 62 theta19 'F Ph3' = -0.198 (RSE 11.5%, 95% CI -0.242 to -0.153)
    cov_dose_fdepot         <- -0.000395; label("Linear slope of dose on bioavailability F centred at 100 mg (1/mg)")   # Table 62 theta24 'F_Dose' = -0.000395 (RSE 18.3%, 95% CI -0.000536 to -0.000254)

    # Inter-individual variability (variances and covariance; Table 62, p. 151)
    # Footnote reports CV% = sqrt(omega^2)*100: CL/F 18.3%, V1/F 17.8%, ka 109%; r(CL/F, V1/F) = 0.812.
    etalcl + etalvc ~ c(
      0.0336,
      0.0265, 0.0317
    ) # Table 62 omega1.1 = 0.0336 (RSE 13.7%), omega2.1 = 0.0265 (RSE 16.8%), omega2.2 = 0.0317 (RSE 17%)
    etalka ~ 1.19 # Table 62 omega3.3 = 1.19 (RSE 12%, 95% CI 0.906-1.46)

    # Residual unexplained variability (THETA-parameterized SDs; Table 62, p. 151)
    propSd_Cc_phase1 <- 0.224; label("Proportional residual error SD in Phase 1 studies (fraction)") # Table 62 theta13 'Proportional residual variability Ph1' = 0.224 (RSE 2.7%, 95% CI 0.212-0.235)
    addSd_Cc_phase1  <- 4.17;  label("Additive residual error SD in Phase 1 studies (ng/mL)")        # Table 62 theta14 'Additive residual variability Ph1' = 4.17 (RSE 14.6%, 95% CI 2.98-5.37)
    propSd_Cc_phase3 <- 0.366; label("Proportional residual error SD in Phase 3 studies (fraction)") # Table 62 theta17 'Proportional residual variability Ph3' = 0.366 (RSE 7.3%, 95% CI 0.313-0.418)
    addSd_Cc_phase3  <- 136;   label("Additive residual error SD in Phase 3 studies (ng/mL)")        # Table 62 theta18 'Additive residual variability Ph3' = 136. (RSE 22.6%, 95% CI 75.5-196)
  })

  model({
    # 1. Derived covariate terms (WT centred at 78.7 kg; DOSE centred at 100 mg)
    is_male  <- 1 - SEXF
    ka_food  <- 1 + FED * (cov_fed_form_capsule_ka * FORM_CAPSULE + cov_fed_form_tablet_ka * (1 - FORM_CAPSULE))
    ka_study <- (1 + cov_study_pr11914_ka * STUDY_PR11914) *
      (1 + cov_study_sc1401_ka * STUDY_SC1401) *
      (1 + cov_study_sc1402_ka * STUDY_SC1402)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) *
      (WT / 78.7)^cov_wt_cl *
      (1 + cov_sexf_cl * is_male) *
      (1 + cov_renalimp_cl * RENALIMP)
    vc <- exp(lvc + etalvc) *
      (WT / 78.7)^cov_wt_vc *
      (1 + cov_sexf_vc * is_male)
    ka <- exp(lka + etalka) *
      ka_food *
      (100 / DOSE)^cov_dose_ka *
      ka_study
    q      <- exp(lq)
    vp     <- exp(lvp)
    tlag   <- exp(ltlag)
    fdepot <- exp(lfdepot) *
      (1 + cov_fed_fdepot * FED) *
      (1 + cov_study_phase3_fdepot * STUDY_PHASE3) *
      (1 + cov_dose_fdepot * (DOSE - 100))

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with first-order oral absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Absorption lag time and relative bioavailability on depot
    alag(depot) <- tlag
    f(depot)    <- fdepot

    # 6. Observation (mg/L -> ng/mL via x1000) and phase-stratified combined error
    Cc <- central / vc * 1000
    propSd <- propSd_Cc_phase3 * STUDY_PHASE3 + propSd_Cc_phase1 * (1 - STUDY_PHASE3)
    addSd  <- addSd_Cc_phase3  * STUDY_PHASE3 + addSd_Cc_phase1  * (1 - STUDY_PHASE3)
    Cc ~ add(addSd) + prop(propSd)
  })
}
