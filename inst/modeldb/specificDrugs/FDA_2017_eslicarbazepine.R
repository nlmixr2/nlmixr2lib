FDA_2017_eslicarbazepine <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order oral absorption ",
    "and first-order elimination for eslicarbazepine, the primary active ",
    "metabolite of once-daily oral eslicarbazepine acetate (Aptiom), in ",
    "adult monotherapy (FDA NDA 022416 SUPPL-9 Clinical Pharmacology ",
    "Review, Section 6, Equations 1-2 and Table 2; fitted by the sponsor ",
    "Sunovion Pharmaceuticals Inc., report cog002454-2013-eslipk-rpt.pdf, ",
    "from 10 Phase 1 studies and 2 Phase 3 monotherapy trials SEP-093-045 ",
    "and SEP-093-046, n = 876). In the sponsor PK dataset, oral doses of ",
    "eslicarbazepine acetate are converted to eslicarbazepine equivalents ",
    "by molecular weight ratio (mg eslicarbazepine = mg eslicarbazepine ",
    "acetate * 254.28 / 296.32; Appendix A, p. 21). Body weight scales ",
    "apparent clearance (CL/F) and apparent volume (V/F) via power ",
    "functions normalized to 74.4 kg (exponents 0.291 and 0.718), and ",
    "female sex introduces additive shifts (-0.240 L/h on CL/F and ",
    "-7.76 L on V/F) applied outside the weight power terms. Residual ",
    "variability is stratified by development phase: combined proportional ",
    "and additive error in Phase 1 (STUDY_PHASE3 = 0) and proportional ",
    "error in Phase 3 (STUDY_PHASE3 = 1), on the ng/mL scale."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation",
    "and Research (CDER), Office of Clinical Pharmacology (DPM/DCP I).",
    "Clinical Pharmacology Review (Pediatric Clinical Pharmacology",
    "Review), Aptiom (eslicarbazepine acetate), NDA 022416 SUPPL-9",
    "(sNDA 022416/s-009), Reference ID 4141019, signed 2017-08-17,",
    "decision date 2017-09-13.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/200_22416S009%20eslicarbazepine%20clinpharm%20prea.pdf.",
    "Sponsor adult monotherapy popPK report: Sunovion Pharmaceuticals Inc.,",
    "cog002454-2013-eslipk-rpt.pdf (pages 38 and 67 of 212, sequence 0140;",
    "previously reviewed in NDA 022416 Clinical Pharmacology Review signed",
    "2015-07-23).",
    sep = " "
  )
  vignette <- "FDA_2017_eslicarbazepine"

  # Residual variability is stratified by development phase (STUDY_PHASE3):
  # combined proportional + additive in Phase 1 and proportional only in
  # Phase 3, assembled into one derived SD on Cc (the
  # Friberg_2012_voriconazole.R / Gidal_2018_eslicarbazepine.R pattern).
  paper_specific_residual_sds <- c(
    "propSd_Cc_phase1",
    "addSd_Cc_phase1",
    "propSd_Cc_phase3"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Acts on both CL/F and V/F via power functions normalized to 74.4 kg:",
        "(WT / 74.4)^0.291 on CL/F (Equation 1, p. 5) and (WT / 74.4)^0.718",
        "on V/F (Equation 2, p. 5). The additive female-sex shifts are applied",
        "outside these power terms."
      ),
      source_name = "WTKG (Equations 1 and 2)"
    ),
    SEXF = list(
      description = "Sex; 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Same orientation as the source variable SEXF (0 = male, 1 = female);",
        "no value transformation needed. Enters as an additive shift outside",
        "the weight power term on both CL/F (-0.240 L/h, Equation 1 and",
        "Table 2) and V/F (-7.76 L, Equation 2 and Table 2)."
      ),
      source_name = "SEXF (Equations 1 and 2)"
    ),
    STUDY_PHASE3 = list(
      description = paste(
        "Development-phase stratum of the record; 1 = Phase 3 monotherapy",
        "trial (SEP-093-045 / SEP-093-046), 0 = one of the 10 pooled Phase 1",
        "studies."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 1 studies)",
      notes = paste(
        "Selects the residual-error stratum only; typical-value predictions",
        "are identical across strata. Phase 1 (STUDY_PHASE3 = 0) uses",
        "combined proportional + additive residual error; Phase 3",
        "(STUDY_PHASE3 = 1) uses proportional (CCV) residual error only",
        "(Table 2, p. 6)."
      ),
      source_name = "Phase 1 / Phase 3 (Table 2, RV rows)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "eslicarbazepine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "eslicarbazepine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 876L,
    n_studies = 12L,
    age_range = "adults (>= 18 years; exact range not reported in this supplement review)",
    weight_median = "reference 74.4 kg (Equations 1 and 2, p. 5; exact range not reported in this supplement review)",
    disease_state = paste(
      "healthy adult subjects (10 Phase 1 studies: BIA-2093-105, -110, -111,",
      "-115, -116, -119, -120, -121, -127, -129) and adults with",
      "partial-onset seizures receiving eslicarbazepine acetate monotherapy",
      "(2 Phase 3 studies: SEP-093-045 and SEP-093-046)"
    ),
    dose_range = paste(
      "approved adult monotherapy dosing: 400 mg once daily",
      "initiation/titration and 800-1200 mg once daily maintenance",
      "(eslicarbazepine acetate); converted in the PK dataset to mg",
      "eslicarbazepine via * 254.28 / 296.32 (Appendix A, p. 21)"
    ),
    notes = paste(
      "Model fitted by the sponsor (Sunovion Pharmaceuticals Inc., report",
      "cog002454-2013-eslipk-rpt.pdf, pp. 38 and 67 of 212, sequence 0140)",
      "and previously reviewed by FDA OCP (NDA 022416 Clinical Pharmacology",
      "Review signed 2015-07-23). Full baseline demographic tables are not",
      "printed in this pediatric supplement review; n = 876 is reported in",
      "the Figure 3 legend (p. 15). Phase 3 data were not included in the",
      "estimation of interindividual variability in ka or V/F (Table 2",
      "footnote c). Minimum value of the objective function = 65352.751."
    )
  )

  ini({
    # ==================================================================
    # FDA NDA 022416 SUPPL-9 Clinical Pharmacology Review, Section 6,
    # Equations 1-2 (p. 5) and Table 2 (p. 6):
    #
    #   CL/F_j = 2.56 * (WTKG_j / 74.4)^0.291 - 0.24 * SEXF_j
    #   V/F_j  = 62.6 * (WTKG_j / 74.4)^0.718 - 7.76 * SEXF_j
    #
    # Note: Equation 1 prints -0.24 while Table 2 prints -0.240 (same
    # value to 3 significant digits).
    # ==================================================================

    # ----- Structural parameters -----
    lka <- log(1.06) ; label("First-order absorption rate constant (1/h)")  # Table 2, p. 6: 'ka: Absorption rate constant (1/h)' = 1.06 (6.15 %SEM)
    lcl <- log(2.56) ; label("Apparent oral clearance for a 74.4 kg male (L/h)")  # Table 2, p. 6 and Equation 1, p. 5: 'CL/F: Apparent clearance (L/h)' = 2.56 (1.71 %SEM)
    lvc <- log(62.6) ; label("Apparent volume of distribution for a 74.4 kg male (L)")  # Table 2, p. 6 and Equation 2, p. 5: 'V/F: Apparent volume of distribution (L)' = 62.6 (2.30 %SEM)

    # ----- Covariate effects on CL/F -----
    cov_wt_cl <- 0.291 ; label("Power exponent of body weight normalized to 74.4 kg on apparent clearance (unitless)")  # Table 2, p. 6 and Equation 1, p. 5: 'CL/F: Power of weight effect on CL' = 0.291 (21.9 %SEM)
    cov_sexf_cl <- -0.240 ; label("Additive shift in apparent clearance for females versus males (L/h)")  # Table 2, p. 6 and Equation 1, p. 5: 'CL/F: Additive shift for female gender on CL (L/h)' = -0.240 (26.6 %SEM)

    # ----- Covariate effects on V/F -----
    cov_wt_vc <- 0.718 ; label("Power exponent of body weight normalized to 74.4 kg on apparent volume (unitless)")  # Table 2, p. 6 and Equation 2, p. 5: 'V/F: Power of weight effect on V' = 0.718 (15.9 %SEM)
    cov_sexf_vc <- -7.76 ; label("Additive shift in apparent volume for females versus males (L)")  # Table 2, p. 6 and Equation 2, p. 5: 'V/F: Additive shift for female gender on V (L)' = -7.76 (26.8 %SEM)

    # ----- Interindividual variability -----
    # Table 2 reports IIV as %CV; log-scale variance omega^2 = log(1 + CV^2).
    etalka ~ log(1 + 0.755^2)  # Table 2, p. 6: ka IIV 75.5 %CV (14.9 %SEM; Phase 3 data excluded per footnote c)
    etalcl ~ log(1 + 0.228^2)  # Table 2, p. 6: CL/F IIV 22.8 %CV (10.6 %SEM)
    etalvc ~ log(1 + 0.186^2)  # Table 2, p. 6: V/F IIV 18.6 %CV (18.8 %SEM; Phase 3 data excluded per footnote c)

    # ----- Residual variability, stratified by study phase -----
    # Table 2 footnote formula for Phase 1:
    #   RV (%CV) = (SQRT(0.0132 * (F^2 + 6870^2)) / F) * 100
    # Check: at F = 3500 ng/mL -> 25.31 %CV (printed 25.3 %CV);
    #        at F = 39000 ng/mL -> 11.67 %CV (printed 11.7 %CV).
    # Thus Phase 1 proportional SD = sqrt(0.0132) = 0.114891 and
    # Phase 1 additive SD = 6870 * sqrt(0.0132) = 789.3029 ng/mL.
    # For Phase 3, Table 2 reports CCV RV variance = 0.0915 (30.2 %CV);
    # sqrt(0.0915) = 0.302490 (no additive component).
    propSd_Cc_phase1 <- 0.114891 ; label("Proportional residual SD in Phase 1 studies (fraction)")  # Table 2, p. 6: 'CCV RV for Phase 1' variance 0.0132 (15.7 %SEM); sqrt(0.0132) = 0.114891
    addSd_Cc_phase1 <- 789.3029 ; label("Additive residual SD in Phase 1 studies (ng/mL)")  # Table 2, p. 6: 'Ratio of additive/proportional component of RV for Phase 1' = 6870 (36.5 %SEM); 6870 * sqrt(0.0132) = 789.3029
    propSd_Cc_phase3 <- 0.302490 ; label("Proportional residual SD in Phase 3 studies (fraction)")  # Table 2, p. 6: 'CCV RV for Phase 3' variance 0.0915 (9.40 %SEM, 30.2 %CV); sqrt(0.0915) = 0.302490
  })

  model({
    # Individual PK parameters (Equations 1 and 2, p. 5)
    ka <- exp(lka + etalka)
    cl <- (exp(lcl) * (WT / 74.4)^cov_wt_cl + cov_sexf_cl * SEXF) * exp(etalcl)
    vc <- (exp(lvc) * (WT / 74.4)^cov_wt_vc + cov_sexf_vc * SEXF) * exp(etalvc)

    kel <- cl / vc

    # ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Observation: dose in mg eslicarbazepine and vc in L yield mg/L (ug/mL);
    # factor 1000 puts Cc on the ng/mL scale of Table 2 (F = 3500-39000 ng/mL).
    Cc <- 1000 * central / vc

    # Phase-stratified residual error (Table 2, p. 6):
    # Phase 1 (STUDY_PHASE3 = 0): combined proportional + additive
    # Phase 3 (STUDY_PHASE3 = 1): proportional only
    propSdPhase <- propSd_Cc_phase1 * (1 - STUDY_PHASE3) + propSd_Cc_phase3 * STUDY_PHASE3
    addSdPhase <- addSd_Cc_phase1 * (1 - STUDY_PHASE3)
    sdCc <- sqrt((propSdPhase * Cc)^2 + addSdPhase^2)

    Cc ~ add(sdCc)
  })
}
