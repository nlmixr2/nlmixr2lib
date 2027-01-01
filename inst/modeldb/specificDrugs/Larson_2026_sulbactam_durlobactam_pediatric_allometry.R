Larson_2026_sulbactam_durlobactam_pediatric_allometry <- function() {
  description <- paste(
    "Pediatric 'Adult with Allometry' adaptation of the adult",
    "sulbactam-durlobactam population PK model, used to select the dosing",
    "regimens evaluated in the Phase 1b pediatric trial NCT06801223 (Larson",
    "2026 / Cammarata IDWeek 2025 poster P-444). The structure and values are",
    "those printed in the poster's 'Adult Allometry Population PK Model'",
    "equation panels: the adult four-compartment (two compartments per drug)",
    "model of Cammarata 2024 in its REFITTED form (fraction excreted renally",
    "0.660 durlobactam / 0.648 sulbactam, renal clearance scaled by",
    "(CLcr / 90) with exponents 0.694 / 0.932, severe-renal-impairment shifts",
    "-0.508 / -0.560), with the adult body-weight exponents replaced by fixed",
    "allometric exponents - 0.75 on total CL and Q, 1.0 on Vc and Vp - and",
    "the infection-type and East Asian region proportional shifts retained.",
    "The poster's pediatric equations carry no hemodialysis term, so none is",
    "included. This is the more conservative of the two approaches the poster",
    "explored and is the one that guided dose selection. Durlobactam uses the",
    "unsuffixed canonical compartment / parameter set; sulbactam carries the",
    "sibling-drug suffix _sbt throughout. See",
    "modellib('Larson_2026_sulbactam_durlobactam_pediatric_allometry_crcl')",
    "for the alternative 'Allometry + CLCR' approach and",
    "modellib('Cammarata_2024_sulbactam_durlobactam') for the adult model as",
    "published in its Table 1 (pre-refit)."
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
    "covariate structure are read from the poster's 'Adult Allometry",
    "Population PK Model' equation panels (durlobactam and sulbactam).",
    "Values the poster does not print - the infection-type coefficients",
    "(printed only as Theta(VcINFTYPN) / Theta(CLINFTYPN)), the",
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
  # adult parent model, so the canonical propSd / addSd used by the error model
  # are derived inside model() from three phase-specific ini() magnitudes. The
  # poster prints no residual-error model, so the adult structure and the
  # Cammarata 2024 Table 1 magnitudes are carried over (that paper reports the
  # refit changed the residual parameters by less than 2%).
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
        "Poster P-444 Methods: 'The first approach utilized the full covariate",
        "model from adults with the only change being the use of allometric",
        "scaling with fixed exponents of 0.75 for clearance and 1.0 for volume",
        "of distribution.' The Figure 1 notes add: 'WTKG effects added to Q",
        "and Vp for both drugs to account for likely changes in these",
        "parameters in children.' The poster's 'Adult Allometry Population PK",
        "Model' equation panels print every term: (WTKG/75)^0.75 on the SUM of",
        "renal and nonrenal clearance and on Q, (WTKG/75)^1.00 on Vc and Vp,",
        "for both drugs. The adult model carried estimated exponents on CL and",
        "Vc only (Cammarata 2024 Table 1: 0.646 / 0.521 durlobactam, 1.01 /",
        "0.831 sulbactam) and no weight effect on Q or Vp. Reference weight",
        "75 kg, as printed in the panels. Baseline (time-fixed) per subject.",
        "Pediatric applicability range: birth (28 weeks of gestation) to",
        "< 18 years of age."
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
        "Power function on the RENAL clearance arm only; the non-renal arm is",
        "CLcr-independent. Poster P-444 equation panels: CL_R = FE x CL x",
        "(CLcr / 90)^0.694 (durlobactam) and (CLcr / 90)^0.932 (sulbactam), so",
        "the reference value is 90 mL/min/1.73 m^2. Figure 1 notes give the",
        "units: 'CLCR represents GFR normalized to BSA in units of",
        "mL/min/1.73m2'. The pediatric simulation cohort assumed normal renal",
        "function; the Larson 2026 abstract adds that renal function was",
        "estimated using the Rhodin formula from fat-free mass, but neither",
        "source reports that formula's constants, so the covariate VALUES are",
        "a simulation input rather than part of this model - see the vignette",
        "Errata."
      ),
      source_name = "CLcr"
    ),
    RENALIMP_SEV = list(
      description = paste(
        "Severe renal impairment indicator",
        "(1 = baseline CLcr < 30 mL/min/1.73 m^2; 0 otherwise)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline CLcr >= 30 mL/min/1.73 m^2)",
      notes = paste(
        "Proportional shift on TOTAL CL on top of the continuous CRCL power",
        "function on the renal arm. Poster P-444 equation panels print",
        "(1 - 0.508 x BCLCRNLT30) for durlobactam and (1 - 0.560 x",
        "BCLCRNLT30) for sulbactam (the refitted values; Cammarata 2024",
        "Table 1 prints -0.58 / -0.635 for the pre-refit model). The pediatric",
        "simulation cohort assumed normal renal function, so the term is",
        "inert there. Derived from CRCL; supply as 1 * (CRCL < 30). Contrast",
        "with the sibling 'Allometry + CLCR' model, which drops it."
      ),
      source_name = "BCLCRNLT30"
    ),
    REGION_EASTASIA = list(
      description = paste(
        "East Asian region of origin indicator",
        "(1 = enrolled in China, Taiwan, or South Korea; 0 otherwise)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-East-Asian region)",
      notes = paste(
        "Proportional shifts on durlobactam CL and Vc; sulbactam carries no",
        "region effect. Poster P-444 durlobactam equation panel prints",
        "(1 - 0.191 x EASIAFL) on total CL and (1 - 0.261 x EASIAFL) on Vc",
        "(Cammarata 2024 Table 1, pre-refit: -0.199 / -0.263). Figure 1",
        "notes state the value used for the pediatric simulations: 'East",
        "Asian flag was set to 'not East Asian'', i.e. REGION_EASTASIA = 0",
        "for the whole simulated pediatric cohort."
      ),
      source_name = "EASIAFL"
    ),
    DIS_HABP = list(
      description = "Hospital-acquired bacterial pneumonia cohort indicator (1 = HABP)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled healthy-volunteer / non-infected Phase 1 cohort)",
      notes = paste(
        "Cammarata 2024 Table 1 level INFTYPN1. The poster's equation panels",
        "keep the infection-type terms but print them only as",
        "Theta(VcINFTYPN) / Theta(CLINFTYPN), so the coefficients are the",
        "Cammarata 2024 Table 1 values. The five infection-type indicators",
        "are mutually exclusive. Poster P-444 set infection type to",
        "'Bacteremia' for the pediatric simulations, so this indicator is 0",
        "there."
      ),
      source_name = "INFTYPN = 1"
    ),
    DIS_VABP = list(
      description = "Ventilator-associated bacterial pneumonia cohort indicator (1 = VABP)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled healthy-volunteer / non-infected Phase 1 cohort)",
      notes = paste(
        "Cammarata 2024 Table 1 level INFTYPN2 (coefficients from that table;",
        "the poster prints only Theta(...)). Shares the merged durlobactam",
        "HABP-and-VABP Vc coefficient. 0 in the poster's pediatric",
        "simulations."
      ),
      source_name = "INFTYPN = 2"
    ),
    DIS_CUTI = list(
      description = "Complicated urinary tract infection cohort indicator (1 = cUTI)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled healthy-volunteer / non-infected Phase 1 cohort)",
      notes = paste(
        "Cammarata 2024 Table 1 level INFTYPN3 (coefficients from that table;",
        "the poster prints only Theta(...)). 0 in the poster's pediatric",
        "simulations."
      ),
      source_name = "INFTYPN = 3"
    ),
    DIS_BACTEREMIA = list(
      description = "Bacteremia / bloodstream-infection cohort indicator (1 = bacteremia)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled healthy-volunteer / non-infected Phase 1 cohort)",
      notes = paste(
        "Cammarata 2024 Table 1 level INFTYPN4 (coefficients from that table;",
        "the poster prints only Theta(...)). This is the level the pediatric",
        "simulations",
        "used: poster P-444 Figure 1 notes state 'Infection type was set to",
        "'Bacteremia''. It carries the largest single covariate effect in the",
        "adult model (durlobactam Vc +3.32) together with a -0.444",
        "proportional shift on sulbactam CL, so this choice raises simulated",
        "exposures relative to an uninfected reference subject and is part of",
        "why this approach is the more conservative of the two."
      ),
      source_name = "INFTYPN = 4"
    ),
    DIS_AP = list(
      description = "Acute pyelonephritis cohort indicator (1 = AP)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pooled healthy-volunteer / non-infected Phase 1 cohort)",
      notes = paste(
        "Cammarata 2024 Table 1 level INFTYPN5 (coefficients from that table;",
        "the poster prints only Theta(...)). Durlobactam carries no AP term.",
        "0 in the poster's pediatric simulations."
      ),
      source_name = "INFTYPN = 5"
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
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis-session gate (1 while a session is running)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Not part of this model. The adult publication fitted a separate",
        "hemodialysis sub-model (Cammarata 2024 Table S4), but poster P-444's",
        "'Adult Allometry Population PK Model' equation panels print total",
        "clearance with no hemodialysis term for either drug, and the",
        "simulated pediatric cohort had normal renal function and no",
        "dialysis. Documented so the provenance of the omission is visible."
      )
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
      "before exclusions, the counts the poster quotes); the pediatric",
      "adaptation changed only the body-size terms. The simulated cohort was",
      "assigned an infection type of bacteremia and a non-East-Asian region."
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
      "eight age / maturity cohorts of poster P-444 Table 2. PK/PD target",
      "attainment was assessed against the poster's stated drivers: >= 50%",
      "fT>MIC for sulbactam and a free-drug AUC/MIC ratio of 10 for",
      "durlobactam. Dosing regimens were selected to give PTA >= 90% with a",
      "median exposure similar to adults, judged against the adult Day 1 and",
      "Day 3 exposures of poster P-444 Table 1."
    )
  )

  ini({
    # =====================================================================
    # DURLOBACTAM structural parameters, as printed in poster P-444's
    # 'Adult Allometry Population PK Model' durlobactam equation panel.
    # These are the values of the REFITTED adult model (fraction excreted
    # renally revised to 0.660; Cammarata 2024 Results), not the pre-refit
    # Cammarata 2024 Table 1 values. Values refer to the reference subject:
    # CRCL = 90 mL/min/1.73 m^2, WT = 75 kg, non-East-Asian region, no
    # infection, CLcr >= 30 mL/min/1.73 m^2.
    #
    #   CL_NR_DUR  = (1 - 0.660) x 9.36
    #   CL_R_DUR   = 0.660 x 9.36 x [CLcr / 90]^0.694
    #   CLtot_DUR  = (CL_NR_DUR + CL_R_DUR) x [WTKG / 75]^0.75
    #                x (1 - 0.508 x BCLCRNLT30) x (1 - 0.191 x EASIAFL)
    #   Vc_DUR     = 12.5 x [WTKG / 75]^1.00 x (1 - 0.261 x EASIAFL)
    #                x (1 + Theta(VcINFTYPN))
    #   Q_DUR      = 4.42 x [WTKG / 75]^0.75
    #   Vp_DUR     = 5.83 x [WTKG / 75]^1.00
    # =====================================================================
    lcl <- log(9.36); label("Durlobactam total CL at CRCL = 90 mL/min/1.73 m^2, WT = 75 kg (L/h)")   # Poster P-444 durlobactam panel: CL_NR_DUR = (1 - 0.660) x 9.36; CL_R_DUR = 0.660 x 9.36 x ...
    lvc <- log(12.5); label("Durlobactam central volume Vc at WT = 75 kg, no infection (L)")         # Poster P-444 durlobactam panel: Vc_DUR = 12.5 x [WTKG/75]^1.00 x ...
    lq  <- log(4.42); label("Durlobactam inter-compartmental clearance Q at WT = 75 kg (L/h)")       # Poster P-444 durlobactam panel: Q_DUR = 4.42 x [WTKG/75]^0.75
    lvp <- log(5.83); label("Durlobactam peripheral volume Vp at WT = 75 kg (L)")                    # Poster P-444 durlobactam panel: Vp_DUR = 5.83 x [WTKG/75]^1.00

    fe <- fixed(0.660); label("Durlobactam fraction of total CL excreted renally (unitless)")  # Poster P-444 durlobactam panel: FE = 0.660 in CL_NR_DUR and CL_R_DUR; fixed per Cammarata 2024 Results ('refit using the corrected FE values of 0.660 for durlobactam')

    cov_crcl_cl_renal <- 0.694; label("Durlobactam CLcr power exponent on the renal CL arm (unitless)") # Poster P-444 durlobactam panel: CL_R_DUR = 0.660 x 9.36 x [CLcr/90]^0.694

    # ---------------------------------------------------------------------
    # ALLOMETRIC BODY-SIZE EXPONENTS (printed in red in the poster panels).
    # Poster P-444 Methods: 'fixed exponents of 0.75 for clearance and 1.0
    # for volume of distribution'; Figure 1 notes: 'WTKG effects added to Q
    # and Vp for both drugs'. The panels print (WTKG/75)^0.75 on the SUM
    # CL_NR + CL_R and on Q, and (WTKG/75)^1.00 on Vc and Vp.
    # ---------------------------------------------------------------------
    cov_wt_cl <- fixed(0.75); label("Durlobactam allometric exponent on total CL (unitless)") # Poster P-444 durlobactam panel: (CL_NR + CL_R) x [WTKG/75]^0.75
    cov_wt_vc <- fixed(1.0);  label("Durlobactam allometric exponent on Vc (unitless)")       # Poster P-444 durlobactam panel: Vc_DUR = 12.5 x [WTKG/75]^1.00
    cov_wt_q  <- fixed(0.75); label("Durlobactam allometric exponent on Q (unitless)")        # Poster P-444 durlobactam panel: Q_DUR = 4.42 x [WTKG/75]^0.75
    cov_wt_vp <- fixed(1.0);  label("Durlobactam allometric exponent on Vp (unitless)")       # Poster P-444 durlobactam panel: Vp_DUR = 5.83 x [WTKG/75]^1.00

    cov_renalimp_sev_cl     <- -0.508; label("Durlobactam proportional shift in total CL for CLcr < 30 mL/min/1.73 m^2 (fraction)") # Poster P-444 durlobactam panel: (1 - 0.508 x BCLCRNLT30)
    cov_region_eastasia_cl  <- -0.191; label("Durlobactam proportional shift in total CL for East Asian region (fraction)")         # Poster P-444 durlobactam panel: (1 - 0.191 x EASIAFL) on CLtot_DUR
    cov_region_eastasia_vc  <- -0.261; label("Durlobactam proportional shift in Vc for East Asian region (fraction)")               # Poster P-444 durlobactam panel: (1 - 0.261 x EASIAFL) on Vc_DUR

    # Infection type: the poster panel prints (1 + Theta(VcINFTYPN)) on Vc
    # without values, so the coefficients are Cammarata 2024 Table 1's. That
    # paper reports that the refit altered 'only ... the relationships
    # between CL and CLcr' to a noticeable extent.
    cov_habp_vabp_vc   <- 1.52;  label("Durlobactam proportional shift in Vc for HABP or VABP (fraction)")  # Cammarata 2024 Table 1 Durlobactam: V1INFTYPN1&2 = 1.52 (%SEM 26.5)
    cov_cuti_vc        <- 0.343; label("Durlobactam proportional shift in Vc for cUTI (fraction)")          # Cammarata 2024 Table 1 Durlobactam: V1INFTYPN3 = 0.343 (%SEM 62.3)
    cov_bacteremia_vc  <- 3.32;  label("Durlobactam proportional shift in Vc for bacteremia (fraction)")    # Cammarata 2024 Table 1 Durlobactam: V1INFTYPN4 = 3.32 (%SEM 53.7)

    # =====================================================================
    # SULBACTAM structural parameters, as printed in poster P-444's 'Adult
    # Allometry Population PK Model' sulbactam equation panel (refitted
    # adult model, FE = 0.648). Same reference subject.
    #
    #   CL_NR_SUL  = (1 - 0.648) x 13.6
    #   CL_R_SUL   = 0.648 x 13.6 x [CLcr / 90]^0.932
    #   CLtot_SUL  = (CL_NR_SUL + CL_R_SUL) x [WTKG / 75]^0.75
    #                x (1 - 0.560 x BCLCRNLT30) x (1 + Theta(CLINFTYPN))
    #   Vc_SUL     = 12.1 x [WTKG / 75]^1.00 x (1 + Theta(VcINFTYPN))
    #   Q_SUL      = 7.82 x [WTKG / 75]^0.75
    #   Vp_SUL     = 6.98 x [WTKG / 75]^1.00
    # =====================================================================
    lcl_sbt <- log(13.6); label("Sulbactam total CL at CRCL = 90 mL/min/1.73 m^2, WT = 75 kg (L/h)")  # Poster P-444 sulbactam panel: CL_NR_SUL = (1 - 0.648) x 13.6; CL_R_SUL = 0.648 x 13.6 x ...
    lvc_sbt <- log(12.1); label("Sulbactam central volume Vc at WT = 75 kg, no infection (L)")        # Poster P-444 sulbactam panel: Vc_SUL = 12.1 x [WTKG/75]^1.00 x ...
    lq_sbt  <- log(7.82); label("Sulbactam inter-compartmental clearance Q at WT = 75 kg (L/h)")      # Poster P-444 sulbactam panel: Q_SUL = 7.82 x [WTKG/75]^0.75
    lvp_sbt <- log(6.98); label("Sulbactam peripheral volume Vp at WT = 75 kg (L)")                   # Poster P-444 sulbactam panel: Vp_SUL = 6.98 x [WTKG/75]^1.00

    fe_sbt <- fixed(0.648); label("Sulbactam fraction of total CL excreted renally (unitless)") # Poster P-444 sulbactam panel: FE = 0.648 in CL_NR_SUL and CL_R_SUL; fixed per Cammarata 2024 Results ('0.648 for sulbactam')

    cov_crcl_cl_renal_sbt <- 0.932; label("Sulbactam CLcr power exponent on the renal CL arm (unitless)") # Poster P-444 sulbactam panel: CL_R_SUL = 0.648 x 13.6 x [CLcr/90]^0.932

    cov_wt_cl_sbt <- fixed(0.75); label("Sulbactam allometric exponent on total CL (unitless)") # Poster P-444 sulbactam panel: (CL_NR + CL_R) x [WTKG/75]^0.75
    cov_wt_vc_sbt <- fixed(1.0);  label("Sulbactam allometric exponent on Vc (unitless)")       # Poster P-444 sulbactam panel: Vc_SUL = 12.1 x [WTKG/75]^1.00
    cov_wt_q_sbt  <- fixed(0.75); label("Sulbactam allometric exponent on Q (unitless)")        # Poster P-444 sulbactam panel: Q_SUL = 7.82 x [WTKG/75]^0.75
    cov_wt_vp_sbt <- fixed(1.0);  label("Sulbactam allometric exponent on Vp (unitless)")       # Poster P-444 sulbactam panel: Vp_SUL = 6.98 x [WTKG/75]^1.00

    cov_renalimp_sev_cl_sbt <- -0.560; label("Sulbactam proportional shift in total CL for CLcr < 30 mL/min/1.73 m^2 (fraction)") # Poster P-444 sulbactam panel: (1 - 0.560 x BCLCRNLT30)

    # Infection type: printed only as (1 + Theta(CLINFTYPN)) and
    # (1 + Theta(VcINFTYPN)); coefficients from Cammarata 2024 Table 1.
    cov_habp_cl_sbt       <- -0.424; label("Sulbactam proportional shift in total CL for HABP (fraction)")       # Cammarata 2024 Table 1 Sulbactam: CLINFTYPN1 = -0.424 (%SEM 19.4)
    cov_vabp_cl_sbt       <- -0.298; label("Sulbactam proportional shift in total CL for VABP (fraction)")       # Cammarata 2024 Table 1 Sulbactam: CLINFTYPN2 = -0.298 (%SEM 36.5)
    cov_cuti_cl_sbt       <- -0.157; label("Sulbactam proportional shift in total CL for cUTI (fraction)")       # Cammarata 2024 Table 1 Sulbactam: CLINFTYPN3 = -0.157 (%SEM 96.8)
    cov_bacteremia_cl_sbt <- -0.444; label("Sulbactam proportional shift in total CL for bacteremia (fraction)") # Cammarata 2024 Table 1 Sulbactam: CLINFTYPN4 = -0.444 (%SEM 20.9)
    cov_ap_cl_sbt         <- -0.382; label("Sulbactam proportional shift in total CL for acute pyelonephritis (fraction)") # Cammarata 2024 Table 1 Sulbactam: CLINFTYPN5 = -0.382 (%SEM 28.8)

    cov_habp_vc_sbt       <-  0.836; label("Sulbactam proportional shift in Vc for HABP (fraction)")       # Cammarata 2024 Table 1 Sulbactam: V3INFTYPN1 = 0.836 (%SEM 25.3)
    cov_vabp_vc_sbt       <-  1.43;  label("Sulbactam proportional shift in Vc for VABP (fraction)")       # Cammarata 2024 Table 1 Sulbactam: V3INFTYPN2 = 1.43 (%SEM 19.5)
    cov_cuti_vc_sbt       <-  0.17;  label("Sulbactam proportional shift in Vc for cUTI (fraction)")       # Cammarata 2024 Table 1 Sulbactam: V3INFTYPN3 = 0.17 (%SEM 89.8)
    cov_bacteremia_vc_sbt <-  1.85;  label("Sulbactam proportional shift in Vc for bacteremia (fraction)") # Cammarata 2024 Table 1 Sulbactam: V3INFTYPN4 = 1.85 (%SEM 44.7)
    cov_ap_vc_sbt         <- -0.704; label("Sulbactam proportional shift in Vc for acute pyelonephritis (fraction)") # Cammarata 2024 Table 1 Sulbactam: V3INFTYPN5 = -0.704 (%SEM 13.2)

    # =====================================================================
    # EPITHELIAL LINING FLUID SUB-MODEL (Cammarata 2024 Table S6). Not in
    # the poster's equation panels, but poster P-444 Figures 2[C] and 3[C]
    # present 'total-drug ELF' exposures for the pediatric cohort, so the ELF
    # observables are part of the published pediatric analysis. ELF
    # concentration is an instantaneous ratio of the plasma concentration.
    # =====================================================================
    lratio_elf_plasma     <- log(0.372); label("Durlobactam ELF / total-drug plasma concentration ratio (unitless)") # Cammarata 2024 Table S6: PLASMA-ELF ratio (durlobactam) = 0.372 (%SEM 3.6)
    lratio_elf_plasma_sbt <- log(0.533); label("Sulbactam ELF / total-drug plasma concentration ratio (unitless)")   # Cammarata 2024 Table S6: PLASMA-ELF ratio (sulbactam) = 0.533 (%SEM 5.41)

    # =====================================================================
    # Inter-individual variability. The poster prints typical-value equations
    # only, so the variances are Cammarata 2024 Table 1's; that paper reports
    # that in the refit the IIV 'either remained consistent (for the volume
    # parameters) or decreased slightly'. Table 1 reports omega^2 directly
    # (the parenthetical %CV is sqrt(omega^2) x 100).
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
    # paper reports the refit changed these by less than 2%). Both tables
    # report sigma^2; the SDs below are sqrt(sigma^2).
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
    # 1. Derived covariate terms. The five infection-type indicators are
    #    mutually exclusive, so the proportional shifts are summed inside a
    #    single (1 + ...) bracket -- the poster's (1 + Theta(...INFTYPN)).
    # ------------------------------------------------------------------
    infect_vc     <- 1 + cov_habp_vabp_vc  * (DIS_HABP + DIS_VABP) +
                         cov_cuti_vc       * DIS_CUTI +
                         cov_bacteremia_vc * DIS_BACTEREMIA

    infect_cl_sbt <- 1 + cov_habp_cl_sbt       * DIS_HABP +
                         cov_vabp_cl_sbt       * DIS_VABP +
                         cov_cuti_cl_sbt       * DIS_CUTI +
                         cov_bacteremia_cl_sbt * DIS_BACTEREMIA +
                         cov_ap_cl_sbt         * DIS_AP

    infect_vc_sbt <- 1 + cov_habp_vc_sbt       * DIS_HABP +
                         cov_vabp_vc_sbt       * DIS_VABP +
                         cov_cuti_vc_sbt       * DIS_CUTI +
                         cov_bacteremia_vc_sbt * DIS_BACTEREMIA +
                         cov_ap_vc_sbt         * DIS_AP

    # ------------------------------------------------------------------
    # 2. Durlobactam individual PK parameters (poster durlobactam panel).
    # ------------------------------------------------------------------
    cl_renal  <- exp(lcl) * fe * (CRCL / 90)^cov_crcl_cl_renal
    cl_nonren <- exp(lcl) * (1 - fe)

    cl <- (cl_renal + cl_nonren) *
      (WT / 75)^cov_wt_cl *
      (1 + cov_renalimp_sev_cl * RENALIMP_SEV) *
      (1 + cov_region_eastasia_cl * REGION_EASTASIA) *
      exp(etalcl)

    vc <- exp(lvc + etalvc) *
      (WT / 75)^cov_wt_vc *
      (1 + cov_region_eastasia_vc * REGION_EASTASIA) *
      infect_vc

    q  <- exp(lq)           * (WT / 75)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 75)^cov_wt_vp

    # ------------------------------------------------------------------
    # 3. Sulbactam individual PK parameters (poster sulbactam panel;
    #    sulbactam carries no region effect but does carry infection-type
    #    effects on both CL and Vc).
    # ------------------------------------------------------------------
    cl_renal_sbt  <- exp(lcl_sbt) * fe_sbt * (CRCL / 90)^cov_crcl_cl_renal_sbt
    cl_nonren_sbt <- exp(lcl_sbt) * (1 - fe_sbt)

    cl_sbt <- (cl_renal_sbt + cl_nonren_sbt) *
      (WT / 75)^cov_wt_cl_sbt *
      (1 + cov_renalimp_sev_cl_sbt * RENALIMP_SEV) *
      infect_cl_sbt *
      exp(etalcl_sbt)

    vc_sbt <- exp(lvc_sbt + etalvc_sbt) *
      (WT / 75)^cov_wt_vc_sbt *
      infect_vc_sbt

    q_sbt  <- exp(lq_sbt)               * (WT / 75)^cov_wt_q_sbt
    vp_sbt <- exp(lvp_sbt + etalvp_sbt) * (WT / 75)^cov_wt_vp_sbt

    # ------------------------------------------------------------------
    # 4. Micro-constants.
    # ------------------------------------------------------------------
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    kel_sbt <- cl_sbt / vc_sbt
    k12_sbt <- q_sbt  / vc_sbt
    k21_sbt <- q_sbt  / vp_sbt

    # ------------------------------------------------------------------
    # 5. Four-compartment system: two independent two-compartment IV
    #    dispositions (the two drugs do not interconvert). Doses are given
    #    as intravenous infusions into the respective central compartments.
    # ------------------------------------------------------------------
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-   k12 * central        - k21 * peripheral1

    d/dt(central_sbt)     <- -(kel_sbt + k12_sbt) * central_sbt + k21_sbt * peripheral1_sbt
    d/dt(peripheral1_sbt) <-   k12_sbt * central_sbt            - k21_sbt * peripheral1_sbt

    # ------------------------------------------------------------------
    # 6. Observations. Dose in mg, volumes in L -> concentrations in mg/L.
    #    ELF tracks plasma instantaneously (no time lag).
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
