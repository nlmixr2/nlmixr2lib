Larson_2026_sulbactam_durlobactam_pediatric_allometry_crcl <- function() {
  description <- paste(
    "Pediatric 'Allometry + CLCR' adaptation of the adult",
    "sulbactam-durlobactam population PK model, the second of the two",
    "approaches explored to select dosing regimens for the Phase 1b pediatric",
    "trial NCT06801223 (Larson 2026 / Cammarata IDWeek 2025 poster P-444).",
    "The structure and values are those printed in the poster's 'Adult",
    "Allometry + CLCR Population PK Model' equation panels. Every covariate",
    "relationship of the sibling 'Adult with Allometry' model is removed",
    "except body weight and renal function: total clearance is the sum of a",
    "non-renal arm scaled by (WT / 75)^0.75 and a renal arm scaled by",
    "(CLcr / 90)^theta with NO weight term, so in a child the renal arm keeps",
    "its adult size; Vc and Vp scale with weight at 1.0 and Q at 0.75. The",
    "sulbactam panel also prints an outer (WT / 75)^1.03 on total",
    "clearance; it is left out, because the poster's own Figure 3[B] is",
    "reproduced without it and not with it (see the vignette Errata). The",
    "infection-type and East Asian region shifts and the severe-renal-",
    "impairment shift are dropped. Values are those of the refitted adult",
    "model (fraction excreted renally 0.660 / 0.648). This approach predicted",
    "lower exposures than the sibling model and would have supported higher",
    "doses, so the sibling was chosen as the more conservative basis for",
    "initial dose selection. Durlobactam uses the unsuffixed canonical",
    "compartment / parameter set; sulbactam carries the sibling-drug suffix",
    "_sbt throughout. See",
    "modellib('Larson_2026_sulbactam_durlobactam_pediatric_allometry') and",
    "modellib('Cammarata_2024_sulbactam_durlobactam')."
  )
  reference <- paste(
    "Larson KB, O'Donnell J, Tanudra A, Cammarata AP, Rubino CM. P-444.",
    "Population Pharmacokinetics (PPK) Analysis of Sulbactam-Durlobactam (SUD)",
    "to Support Dose Selection for Evaluation in a Clinical Trial in Pediatric",
    "Patients with Acinetobacter Baumannii-Calcoaceticus Complex (ABC)",
    "Infections. Open Forum Infectious Diseases.",
    "2026;13(Supplement_1):ofaf695.659. doi:10.1093/ofid/ofaf695.659. PMCID:",
    "PMC12792777.",
    "The model specification is taken from the corresponding IDWeek 2025",
    "poster, which carries a different author order: Cammarata A, Larson KB,",
    "Tanudra A, O'Donnell JP, Bhavnani SM, Rubino CM. 'Population",
    "pharmacokinetics analysis of sulbactam-durlobactam to support the dose",
    "selection for evaluation in a clinical trial in pediatric patients with",
    "Acinetobacter baumannii-calcoaceticus complex infections.' Poster P-444,",
    "IDWeek 2025, Atlanta, GA. Typical values, reference values and the",
    "covariate structure are read from the poster's 'Adult Allometry + CLCR",
    "Population PK Model' equation panels (durlobactam and sulbactam); the",
    "defining sentence is the poster Methods bullet: 'The second approach",
    "removed all covariate relationships from the Adult Allometry model",
    "except for body weight (on all parameters) and renal function (on renal",
    "clearance only)'. Values the poster does not print - the",
    "inter-individual variability, the residual error and the epithelial",
    "lining fluid ratios - are taken from the adult parent publication:",
    "Cammarata AP, Safir MC, Trang M, Larson KB, O'Donnell JP, Bhavnani SM,",
    "Rubino CM. Population pharmacokinetic analyses for sulbactam-durlobactam",
    "using Phase 1, 2, and 3 data. Antimicrob Agents Chemother.",
    "2025;69(1):e00485-24. doi:10.1128/aac.00485-24 (Table 1 and Table S6);",
    "see modellib('Cammarata_2024_sulbactam_durlobactam').",
    sep = " "
  )
  vignette <- "Larson_2026_sulbactam_durlobactam_pediatric"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "central_sbt")

  # Durlobactam plasma residual variability is stratified by study phase in the
  # adult parent model. The poster prints no residual-error model, so the
  # adult phase-stratified structure and the Cammarata 2024 Table 1
  # magnitudes are carried over, exactly as in the sibling model.
  paper_specific_residual_sds <- c(
    "propSd_Cc_phase1",
    "propSd_Cc_phase2",
    "propSd_Cc_phase3",
    "addSd_Cc_phase1"
  )

  compartmentData <- list(
    central = list(analyte = "durlobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "durlobactam", units = "mg", specimen = "plasma", verified = TRUE),
    central_sbt = list(analyte = "sulbactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sbt = list(analyte = "sulbactam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "One of the only two covariates this model retains. Poster P-444",
        "Methods: 'The second approach removed all covariate relationships",
        "from the Adult Allometry model except for body weight (on all",
        "parameters) and renal function (on renal clearance only).' The",
        "poster's 'Adult Allometry + CLCR Population PK Model' equation panels",
        "print where weight enters: (WTKG/75)^0.75 on the NON-RENAL clearance",
        "arm only (in red, i.e. moved relative to the Adult Allometry model,",
        "where it multiplies the sum of the two arms), (WTKG/75)^1.00 on Vc",
        "and Vp, and (WTKG/75)^0.75 on Q, for both drugs. The sulbactam panel",
        "additionally prints (WTKG/75)^1.03 on total clearance (in black);",
        "the durlobactam panel has no such term. That factor is NOT encoded:",
        "with it the model over-predicts the poster's Figure 3[B] sulbactam",
        "exposures many-fold in infants, without it the figure is reproduced",
        "(operator decision 2026-12-19; vignette Errata; author query).",
        "Reference weight 75 kg, as printed. Baseline (time-fixed) per",
        "subject. Pediatric applicability range: birth (28 weeks of",
        "gestation) to < 18 years of age."
      ),
      source_name = "WTKG"
    ),
    CRCL = list(
      description = paste(
        "Baseline creatinine clearance, normalized to body surface area"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The other retained covariate, and the one this model is named for.",
        "Poster P-444 Methods keep 'renal function (on renal clearance",
        "only)', and the equation panels print CL_R = FE x CL x",
        "(CLcr / 90)^0.694 (durlobactam) and (CLcr / 90)^0.932 (sulbactam):",
        "reference 90 mL/min/1.73 m^2. The severe-renal-impairment",
        "proportional shift on TOTAL clearance is not in the panels. Figure 1",
        "notes give the units: 'CLCR represents GFR normalized to BSA in",
        "units of mL/min/1.73m2'. Because the renal arm carries no weight",
        "term, a child with a given BSA-normalized CLcr has the renal",
        "clearance of an adult with the same CLcr. The Larson 2026 abstract",
        "states that renal function for the simulated pediatric cohort was",
        "estimated using the Rhodin formula from fat-free mass; that formula's",
        "constants are not reported in either source, so the covariate VALUES",
        "are a simulation input rather than part of this model - see the",
        "vignette Errata."
      ),
      source_name = "CLcr"
    ),
    STUDY_SULDUR_PHASE2 = list(
      description = "Phase 2 study cohort indicator (1 = Study CS2514-2017-0003)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 studies, when STUDY_SULDUR_PHASE3 is also 0)",
      notes = paste(
        "Selects the durlobactam Phase 2 proportional residual magnitude,",
        "carried over from the adult parent model (Cammarata 2024 Table 1).",
        "The poster prints no residual-error model, so the adult",
        "phase-stratified residual structure is retained. Paired with",
        "STUDY_SULDUR_PHASE3; both 0 selects Phase 1."
      ),
      source_name = "study phase"
    ),
    STUDY_SULDUR_PHASE3 = list(
      description = "Phase 3 study cohort indicator (1 = Study CS2514-2017-0004)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 studies, when STUDY_SULDUR_PHASE2 is also 0)",
      notes = paste(
        "Selects the durlobactam Phase 3 proportional residual magnitude,",
        "carried over unchanged from the adult parent model. See the",
        "STUDY_SULDUR_PHASE2 notes."
      ),
      source_name = "study phase"
    )
  )

  covariatesDataExcluded <- list(
    REGION_EASTASIA = list(
      description = "East Asian region of origin indicator (1 = China, Taiwan, or South Korea)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Present in the adult parent model and in the sibling Adult with",
        "Allometry model, but deliberately removed here: poster P-444 Methods",
        "state that this approach 'removed all covariate relationships from",
        "the Adult Allometry model except for body weight ... and renal",
        "function'. Documented so the provenance of the removal is visible."
      )
    ),
    RENALIMP_SEV = list(
      description = "Severe renal impairment indicator (1 = baseline CLcr < 30 mL/min/1.73 m^2)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Removed here. It is a renal-function covariate, but it acts as a",
        "proportional shift on TOTAL clearance, whereas poster P-444 retains",
        "renal function 'on renal clearance only', and the 'Adult Allometry +",
        "CLCR' equation panels print no BCLCRNLT30 term. The continuous CRCL",
        "power function on the renal arm is what survives."
      )
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis-session gate (1 while a session is running)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Not part of this model: the adult hemodialysis sub-model",
        "(Cammarata 2024 Table S4) is absent from both of poster P-444's",
        "pediatric models. The simulated pediatric cohort had normal renal",
        "function and no dialysis."
      )
    ),
    DIS_HABP = list(
      description = "Hospital-acquired bacterial pneumonia cohort indicator",
      units = "(binary)",
      type = "binary",
      notes = "Infection-type shift removed per poster P-444 Methods, second approach."
    ),
    DIS_VABP = list(
      description = "Ventilator-associated bacterial pneumonia cohort indicator",
      units = "(binary)",
      type = "binary",
      notes = "Infection-type shift removed per poster P-444 Methods, second approach."
    ),
    DIS_CUTI = list(
      description = "Complicated urinary tract infection cohort indicator",
      units = "(binary)",
      type = "binary",
      notes = "Infection-type shift removed per poster P-444 Methods, second approach."
    ),
    DIS_BACTEREMIA = list(
      description = "Bacteremia / bloodstream-infection cohort indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Infection-type shift removed per poster P-444 Methods, second",
        "approach. The sibling Adult with Allometry model was simulated with",
        "infection type set to bacteremia, whose sulbactam CL shift (-0.444)",
        "is absent here; together with the weight-independent renal arm this",
        "is why this model predicts lower exposures."
      )
    ),
    DIS_AP = list(
      description = "Acute pyelonephritis cohort indicator",
      units = "(binary)",
      type = "binary",
      notes = "Infection-type shift removed per poster P-444 Methods, second approach."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 8000L,
    n_studies = 0L,
    age_range = "birth (28 weeks of gestation) to < 18 years",
    weight_range = "not reported; CDC growth-chart body size by age and sex",
    disease_state = paste(
      "Simulated pediatric patients with Acinetobacter",
      "baumannii-calcoaceticus complex infection. This is a SIMULATION",
      "population, not an estimation data set: no pediatric clinical trial",
      "data existed when the analysis was done. The parameter values are",
      "those of the refitted adult model (fraction excreted renally revised",
      "to 0.660 / 0.648; Cammarata 2024 Results), estimated in 373 adults",
      "contributing 5,188 plasma concentrations pooled from six Phase 1, one",
      "Phase 2, and one Phase 3 study (432 subjects and 8,100 concentrations",
      "before exclusions, the counts the poster quotes). Because every",
      "infection-type covariate is removed,",
      "this model predicts the exposure of a body-size- and",
      "renal-function-matched subject with no infection-related shift."
    ),
    dose_range = paste(
      "Simulations supporting the Phase 1b regimens of poster P-444 Table 2:",
      "25 mg/kg sulbactam with 25 mg/kg durlobactam q6h (12 to < 18 y, 6 to",
      "< 12 y, 1 to < 6 y, 3 mo to < 1 y, and term infants 2 to < 3 mo, with",
      "a cap of 1 g of each drug in the two oldest cohorts), 25 mg/kg q8h for",
      "term infants from birth to < 2 mo, 20 mg/kg q8h for preterm infants 2",
      "to < 3 mo, and 20 mg/kg q12h for preterm infants from birth to < 2 mo.",
      "The sulbactam-durlobactam ratio is 1:1 and every regimen is a 3-hour",
      "intravenous infusion. Birth is defined as 7 days post-natal."
    ),
    renal_function = paste(
      "Normal renal function was assumed throughout. Poster P-444 Methods:",
      "the simulated dataset incorporated 'age- and sex-specific body size",
      "distributions based on the published Centers for Disease Control and",
      "Prevention (CDC) growth chart for height and weight and assuming",
      "normal renal function'. The Larson 2026 abstract adds that renal",
      "function was estimated using the Rhodin formula from fat-free mass;",
      "that formula's constants are not reported in either source."
    ),
    notes = paste(
      "8,000 hypothetical pediatric patients, 1,000 per cohort across the",
      "eight age / maturity cohorts of poster P-444 Table 2. Poster P-444",
      "Results: 'Compared to the adult with allometry model, the adult with",
      "allometry + CLCR model predicted lower SUD exposures, which would have",
      "supported the selection of higher doses. Thus, the adult with allometry",
      "model represents a more conservative approach for initial dose",
      "selection for the pediatric clinical trial.' PK/PD target attainment",
      "was assessed against >= 50% fT>MIC for sulbactam and a free-drug",
      "AUC/MIC ratio of 10 for durlobactam."
    )
  )

  ini({
    # =====================================================================
    # DURLOBACTAM, as printed in poster P-444's 'Adult Allometry + CLCR
    # Population PK Model' durlobactam equation panel (refitted adult
    # model, FE = 0.660). Values refer to CRCL = 90 mL/min/1.73 m^2 and
    # WT = 75 kg, the only two covariate conditions that remain.
    #
    #   CL_NR_DUR  = (1 - 0.660) x 9.36 x [WTKG / 75]^0.75
    #   CL_R_DUR   = 0.660 x 9.36 x [CLcr / 90]^0.694
    #   CLtot_DUR  = (CL_NR_DUR + CL_R_DUR)
    #   Vc_DUR     = 12.5 x [WTKG / 75]^1.00
    #   Q_DUR      = 4.42 x [WTKG / 75]^0.75
    #   Vp_DUR     = 5.83 x [WTKG / 75]^1.00
    # =====================================================================
    lcl <- log(9.36); label("Durlobactam total CL at CRCL = 90 mL/min/1.73 m^2, WT = 75 kg (L/h)") # Poster P-444 durlobactam panel: CL_NR_DUR = (1 - 0.660) x 9.36 x ...; CL_R_DUR = 0.660 x 9.36 x ...
    lvc <- log(12.5); label("Durlobactam central volume Vc at WT = 75 kg (L)")                     # Poster P-444 durlobactam panel: Vc_DUR = 12.5 x [WTKG/75]^1.00
    lq  <- log(4.42); label("Durlobactam inter-compartmental clearance Q at WT = 75 kg (L/h)")     # Poster P-444 durlobactam panel: Q_DUR = 4.42 x [WTKG/75]^0.75
    lvp <- log(5.83); label("Durlobactam peripheral volume Vp at WT = 75 kg (L)")                  # Poster P-444 durlobactam panel: Vp_DUR = 5.83 x [WTKG/75]^1.00

    fe <- fixed(0.660); label("Durlobactam fraction of total CL excreted renally (unitless)") # Poster P-444 durlobactam panel: FE = 0.660 in CL_NR_DUR and CL_R_DUR; fixed per Cammarata 2024 Results

    cov_crcl_cl_renal <- 0.694; label("Durlobactam CLcr power exponent on the renal CL arm (unitless)") # Poster P-444 durlobactam panel: CL_R_DUR = 0.660 x 9.36 x [CLcr/90]^0.694

    # Weight on the NON-RENAL arm only (printed in red in the panel): the
    # renal arm is scaled by BSA-normalized CLcr and carries no weight term.
    cov_wt_cl_nonren <- fixed(0.75); label("Durlobactam allometric exponent on non-renal CL (unitless)") # Poster P-444 durlobactam panel: CL_NR_DUR = (1 - 0.660) x 9.36 x [WTKG/75]^0.75
    cov_wt_vc <- fixed(1.0);  label("Durlobactam allometric exponent on Vc (unitless)")                  # Poster P-444 durlobactam panel: Vc_DUR = 12.5 x [WTKG/75]^1.00
    cov_wt_q  <- fixed(0.75); label("Durlobactam allometric exponent on Q (unitless)")                   # Poster P-444 durlobactam panel: Q_DUR = 4.42 x [WTKG/75]^0.75
    cov_wt_vp <- fixed(1.0);  label("Durlobactam allometric exponent on Vp (unitless)")                  # Poster P-444 durlobactam panel: Vp_DUR = 5.83 x [WTKG/75]^1.00

    # =====================================================================
    # SULBACTAM, as printed in the poster's 'Adult Allometry + CLCR'
    # sulbactam equation panel (refitted adult model, FE = 0.648).
    #
    #   CL_NR_SUL  = (1 - 0.648) x 13.6 x [WTKG / 75]^0.75
    #   CL_R_SUL   = 0.648 x 13.6 x [CLcr / 90]^0.932
    #   CLtot_SUL  = (CL_NR_SUL + CL_R_SUL) x [WTKG / 75]^1.03   (outer
    #                factor printed but NOT encoded; see below)
    #   Vc_SUL     = 12.1 x [WTKG / 75]^1.00
    #   Q_SUL      = 7.82 x [WTKG / 75]^0.75
    #   Vp_SUL     = 6.98 x [WTKG / 75]^1.00
    # =====================================================================
    lcl_sbt <- log(13.6); label("Sulbactam total CL at CRCL = 90 mL/min/1.73 m^2, WT = 75 kg (L/h)") # Poster P-444 sulbactam panel: CL_NR_SUL = (1 - 0.648) x 13.6 x ...; CL_R_SUL = 0.648 x 13.6 x ...
    lvc_sbt <- log(12.1); label("Sulbactam central volume Vc at WT = 75 kg (L)")                     # Poster P-444 sulbactam panel: Vc_SUL = 12.1 x [WTKG/75]^1.00
    lq_sbt  <- log(7.82); label("Sulbactam inter-compartmental clearance Q at WT = 75 kg (L/h)")     # Poster P-444 sulbactam panel: Q_SUL = 7.82 x [WTKG/75]^0.75
    lvp_sbt <- log(6.98); label("Sulbactam peripheral volume Vp at WT = 75 kg (L)")                  # Poster P-444 sulbactam panel: Vp_SUL = 6.98 x [WTKG/75]^1.00

    fe_sbt <- fixed(0.648); label("Sulbactam fraction of total CL excreted renally (unitless)") # Poster P-444 sulbactam panel: FE = 0.648 in CL_NR_SUL and CL_R_SUL; fixed per Cammarata 2024 Results

    cov_crcl_cl_renal_sbt <- 0.932; label("Sulbactam CLcr power exponent on the renal CL arm (unitless)") # Poster P-444 sulbactam panel: CL_R_SUL = 0.648 x 13.6 x [CLcr/90]^0.932

    cov_wt_cl_nonren_sbt <- fixed(0.75); label("Sulbactam allometric exponent on non-renal CL (unitless)") # Poster P-444 sulbactam panel: CL_NR_SUL = (1 - 0.648) x 13.6 x [WTKG/75]^0.75
    # The panel also prints an outer (WTKG/75)^1.03 on total sulbactam
    # clearance, in black (not one of the poster's red pediatric changes),
    # with no counterpart in the durlobactam panel. It is not encoded: the
    # poster's Figure 3[B] is reproduced without it and over-predicted
    # many-fold with it, so it reads as the refitted adult CL-weight exponent
    # carried over from the adult equation (Cammarata 2024 Table 1 prints
    # 1.01 pre-refit). Operator decision 2026-12-19 (sidecar request-001);
    # the vignette Errata reproduces both simulations, and
    # author_queries/Larson_2026_sulbactam_durlobactam_pediatric.yaml holds
    # the query.
    cov_wt_vc_sbt <- fixed(1.0);  label("Sulbactam allometric exponent on Vc (unitless)")             # Poster P-444 sulbactam panel: Vc_SUL = 12.1 x [WTKG/75]^1.00
    cov_wt_q_sbt  <- fixed(0.75); label("Sulbactam allometric exponent on Q (unitless)")              # Poster P-444 sulbactam panel: Q_SUL = 7.82 x [WTKG/75]^0.75
    cov_wt_vp_sbt <- fixed(1.0);  label("Sulbactam allometric exponent on Vp (unitless)")             # Poster P-444 sulbactam panel: Vp_SUL = 6.98 x [WTKG/75]^1.00

    # =====================================================================
    # EPITHELIAL LINING FLUID SUB-MODEL (Cammarata 2024 Table S6). Not in
    # the poster's equation panels, but poster P-444 Figure 3[C] presents
    # 'total-drug ELF' exposures for this model. An ELF-to-plasma ratio is
    # not a covariate relationship, so it is unaffected by the covariate
    # removal.
    # =====================================================================
    lratio_elf_plasma     <- log(0.372); label("Durlobactam ELF / total-drug plasma concentration ratio (unitless)") # Cammarata 2024 Table S6: PLASMA-ELF ratio (durlobactam) = 0.372 (%SEM 3.6)
    lratio_elf_plasma_sbt <- log(0.533); label("Sulbactam ELF / total-drug plasma concentration ratio (unitless)")   # Cammarata 2024 Table S6: PLASMA-ELF ratio (sulbactam) = 0.533 (%SEM 5.41)

    # =====================================================================
    # Inter-individual variability. The poster prints typical-value equations
    # only, so the variances are Cammarata 2024 Table 1's; that paper reports
    # that in the refit the IIV 'either remained consistent (for the volume
    # parameters) or decreased slightly'. Table 1 reports omega^2 directly.
    # =====================================================================
    etalcl + etalvc ~ c(0.0778,
                        0.0494, 0.0757)
    # Cammarata 2024 Table 1 Durlobactam: omega^2 CL = 0.0778 (27.9 %CV);
    # omega^2 Vc = 0.0757 (27.5 %CV); Covariance = 0.0494 (r^2 = 0.415)
    etalvp ~ 0.0773
    # Cammarata 2024 Table 1 Durlobactam: omega^2 Vp = 0.0773 (27.8 %CV)

    etalcl_sbt + etalvc_sbt ~ c(0.221,
                                0.0727, 0.0967)
    # Cammarata 2024 Table 1 Sulbactam: omega^2 CL = 0.221 (47.0 %CV);
    # omega^2 Vc = 0.0967 (31.1 %CV); Covariance = 0.0727 (r^2 = 0.2448)
    etalvp_sbt ~ 0.196
    # Cammarata 2024 Table 1 Sulbactam: omega^2 Vp = 0.196 (44.3 %CV)

    # =====================================================================
    # Residual variability, from Cammarata 2024 (the poster prints none; the
    # paper reports the refit changed these by less than 2%).
    # =====================================================================
    propSd_Cc_phase1 <- sqrt(0.019);   label("Durlobactam proportional residual SD, Phase 1 plasma (fraction)")   # Cammarata 2024 Table 1 Durlobactam: sigma^2 plasma, Proportional Phase 1 = 0.019 (13.8 %CV)
    addSd_Cc_phase1  <- sqrt(0.00136); label("Durlobactam additive residual SD, Phase 1 plasma (mg/L)")           # Cammarata 2024 Table 1 Durlobactam: sigma^2 plasma, Additive Phase 1 = 0.00136 (0.0369 mg/L)
    propSd_Cc_phase2 <- sqrt(0.0794);  label("Durlobactam proportional residual SD, Phase 2 plasma (fraction)")   # Cammarata 2024 Table 1 Durlobactam: sigma^2 plasma, Proportional Phase 2 = 0.0794 (28.2 %CV)
    propSd_Cc_phase3 <- sqrt(0.203);   label("Durlobactam proportional residual SD, Phase 3 plasma (fraction)")   # Cammarata 2024 Table 1 Durlobactam: sigma^2 plasma, Proportional Phase 3 = 0.203 (45.0 %CV)

    propSd_sbt <- sqrt(0.0433); label("Sulbactam proportional residual SD, plasma (fraction)") # Cammarata 2024 Table 1 Sulbactam: sigma^2 plasma, Proportional = 0.0433 (20.8 %CV)
    addSd_sbt  <- sqrt(0.0054); label("Sulbactam additive residual SD, plasma (mg/L)")         # Cammarata 2024 Table 1 Sulbactam: sigma^2 plasma, Additive = 0.0054 (0.0735 mg/L)

    propSd_Celf     <- sqrt(0.0322); label("Durlobactam proportional residual SD, ELF (fraction)") # Cammarata 2024 Table S6: sigma^2 ELF, Proportional (durlobactam) = 0.0322 (17.9 %CV)
    propSd_Celf_sbt <- sqrt(0.0628); label("Sulbactam proportional residual SD, ELF (fraction)")   # Cammarata 2024 Table S6: sigma^2 ELF, Proportional (sulbactam) = 0.0628 (25.1 %CV)
  })

  model({
    # ------------------------------------------------------------------
    # 1. Durlobactam individual PK parameters (poster durlobactam panel).
    #    Weight scales the non-renal arm only; the renal arm follows
    #    BSA-normalized CLcr alone.
    # ------------------------------------------------------------------
    cl_renal  <- exp(lcl) * fe * (CRCL / 90)^cov_crcl_cl_renal
    cl_nonren <- exp(lcl) * (1 - fe) * (WT / 75)^cov_wt_cl_nonren

    cl <- (cl_renal + cl_nonren) * exp(etalcl)
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc
    q  <- exp(lq)           * (WT / 75)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 75)^cov_wt_vp

    # ------------------------------------------------------------------
    # 2. Sulbactam individual PK parameters (poster sulbactam panel,
    #    without the printed outer (WT / 75)^1.03 on total clearance).
    # ------------------------------------------------------------------
    cl_renal_sbt  <- exp(lcl_sbt) * fe_sbt * (CRCL / 90)^cov_crcl_cl_renal_sbt
    cl_nonren_sbt <- exp(lcl_sbt) * (1 - fe_sbt) * (WT / 75)^cov_wt_cl_nonren_sbt

    cl_sbt <- (cl_renal_sbt + cl_nonren_sbt) * exp(etalcl_sbt)
    vc_sbt <- exp(lvc_sbt + etalvc_sbt) * (WT / 75)^cov_wt_vc_sbt
    q_sbt  <- exp(lq_sbt)               * (WT / 75)^cov_wt_q_sbt
    vp_sbt <- exp(lvp_sbt + etalvp_sbt) * (WT / 75)^cov_wt_vp_sbt

    # ------------------------------------------------------------------
    # 3. Micro-constants.
    # ------------------------------------------------------------------
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    kel_sbt <- cl_sbt / vc_sbt
    k12_sbt <- q_sbt  / vc_sbt
    k21_sbt <- q_sbt  / vp_sbt

    # ------------------------------------------------------------------
    # 4. Four-compartment system: two independent two-compartment IV
    #    dispositions. Doses are 3-hour intravenous infusions into the
    #    respective central compartments.
    # ------------------------------------------------------------------
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-   k12 * central        - k21 * peripheral1

    d/dt(central_sbt)     <- -(kel_sbt + k12_sbt) * central_sbt + k21_sbt * peripheral1_sbt
    d/dt(peripheral1_sbt) <-   k12_sbt * central_sbt            - k21_sbt * peripheral1_sbt

    # ------------------------------------------------------------------
    # 5. Observations. Dose in mg, volumes in L -> concentrations in mg/L.
    # ------------------------------------------------------------------
    Cc     <- central     / vc
    Cc_sbt <- central_sbt / vc_sbt

    Celf     <- Cc     * exp(lratio_elf_plasma)
    Celf_sbt <- Cc_sbt * exp(lratio_elf_plasma_sbt)

    phase1 <- 1 - STUDY_SULDUR_PHASE2 - STUDY_SULDUR_PHASE3
    propSd <- propSd_Cc_phase1 * phase1 +
              propSd_Cc_phase2 * STUDY_SULDUR_PHASE2 +
              propSd_Cc_phase3 * STUDY_SULDUR_PHASE3
    addSd  <- addSd_Cc_phase1 * phase1

    Cc       ~ add(addSd)     + prop(propSd)
    Cc_sbt   ~ add(addSd_sbt) + prop(propSd_sbt)
    Celf     ~ prop(propSd_Celf)
    Celf_sbt ~ prop(propSd_Celf_sbt)
  })
}
