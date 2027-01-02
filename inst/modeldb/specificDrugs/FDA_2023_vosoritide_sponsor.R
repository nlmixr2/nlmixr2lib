FDA_2023_vosoritide_sponsor <- function() {
  description <- paste(
    "One-compartment population PK model with first-order elimination and",
    "change-point first-order absorption for subcutaneous vosoritide",
    "(Voxzogo, BMN 111) in pediatric patients aged 4.5 months to 15 years",
    "with achondroplasia, fitted by the sponsor (BioMarin Pharmaceutical",
    "Inc.) to five pooled clinical trials (111-202, 111-205, 111-206,",
    "111-301, 111-302; N = 191) in FDA NDA 214938/S-002 (Table 45 and",
    "Table 46, Applicant's Model). Updates the predecessor model",
    "Qi_2024_vosoritide with full Trial 111-206 data in children under",
    "5 years. Body weight scales CL/F (exponent 0.53) and V/F (exponent",
    "1.08) relative to 20 kg; relative bioavailability increases",
    "exponentially with time on treatment and is 1.64-fold higher for the",
    "0.2 mg/mL solution used only in Study 111-202. Change-point time is",
    "normally distributed (0.26 h, fixed IIV variance 0.05); study-level",
    "nested random effects on CL/F and V/F use SIDN, with separate",
    "log-additive residual errors for ELISA and ECL assays."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Integrated Review: Voxzogo (vosoritide) for injection,",
    "NDA 214938, Supplement 2 (NDA 214938/S-002; 214938Orig1s002; SUPPL-2),",
    "Reference ID 5263452 (Approval Letter Reference ID 5264485), decision",
    "date October 20, 2023, Section 14.5.1, Table 45 (p. 113) and Table 46",
    "(p. 117; Applicant's Model fitted by BioMarin Pharmaceutical Inc.,",
    "adapted from Applicant's Population PK Report Table 12, p. 49, and",
    "Equations, p. 48).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/214938Orig1s002.pdf",
    "Updates the earlier 5-study interim model in Qi et al. (2024)",
    "Clin Pharmacokinet 63(5):707-719; see modellib('Qi_2024_vosoritide')."
  )
  vignette <- "FDA_2023_vosoritide"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    depot = list(
      analyte = "vosoritide",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "vosoritide",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on both CL/F and V/F standardized to 20 kg (NDA 214938/S-002 Section 14.5.1, Table 45 p. 113 and Table 46 p. 117): (WT/20)^0.53 on CL/F and (WT/20)^1.08 on V/F.",
      source_name = "WT"
    ),
    FORM_VOSO_SOLN02 = list(
      description = "Indicator that the dose was prepared from the 0.2 mg/mL vosoritide dosing solution, 1 = 0.2 mg/mL, 0 = 0.8 or 2.0 mg/mL.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (0.8 mg/mL or 2.0 mg/mL dosing solutions; commercial and Phase 3 strengths).",
      notes = "Per-dose-record indicator. The 0.2 mg/mL solution was used only in dose-escalation Study 111-202 for doses < 65 ug (Table 43 p. 110) and will not be used for commercial formulations (p. 111). Multiplies relative bioavailability F by 1.64 (Table 45 'Effect of Solution Concentration (0.2 mg/mL)' = 1.64; Equations p. 113: Form3 = 1, IF(SOLNC = 0.2) FORM3 = theta11).",
      source_name = "SOLNC"
    ),
    ELISA = list(
      description = "Bioanalytical assay indicator, 1 = plasma vosoritide measured by ELISA, 0 = measured by electrochemiluminescence assay (ECLA/ECL).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECLA/ECL assay; Studies 111-206, 111-301, 111-302, LLOQ 0.137 ug/L).",
      notes = "Per-observation indicator. ELISA = 1 for Studies 111-202 and 111-205 (LLOQ 0.391 ug/L); ELISA = 0 for Studies 111-206, 111-301 and 111-302 (Table 43 p. 110). Selects the log-scale residual SD: 0.669 for ELISA ('Residual Error 1') and 0.667 for ECLA ('Residual Error 2') per Table 45 (p. 113) and Table 46 (p. 117).",
      source_name = "Assay (Table 43 p. 110; Table 45 footnote p. 113)"
    ),
    SIDN = list(
      description = "Secondary study identity number: an integer grouping column identifying the clinical study stratum for the study-level nested random effects on CL/F and V/F.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- SIDN is a study-level nesting column above the subject, indexing eta6 (IIV StudyCL) and eta7 (IIV StudyV) rather than entering any typical-value equation.",
      notes = "Table 45 footnote (p. 113): 'IIV StudyCL - nested variability based on study identifier number, IIV StudyV - nested variability based on study identifier number.' Implemented with rxode2/nlmixr2 native nested random effects (`etalcl_study ~ ... | SIDN`, `etalvc_study ~ ... | SIDN`). At least two distinct SIDN levels must be present in simulation event tables.",
      source_name = "SIDN (study identifier number)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      notes = "Evaluated across 0.372-15.0 years (Table 44 p. 111) and not retained: Section 10 / p. 95 states 'No other covariates including age were found to be predictive for CL/F, Vd/F, or F in popPK analyses.'"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      notes = "Summarized in Table 44 (p. 111) and not retained in the final popPK model."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity indicator.",
      units = "(binary)",
      type = "binary",
      notes = "Section 14.5.1 (p. 111): 'Anti-drug antibodies (ADA) titers and ADA positivity (categorical variables) were not found to increase vosoritide CL/F.'"
    ),
    ADA_TITER = list(
      description = "Anti-drug antibody titer.",
      units = "(reciprocal dilution)",
      type = "continuous",
      notes = "Section 14.5.1 (p. 111): 'Anti-drug antibodies (ADA) titers and ADA positivity (categorical variables) were not found to increase vosoritide CL/F.'"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 191L,
    n_studies = 5L,
    age_range = "0.372-15.0 years (4.5 months to 15 years; Table 44, p. 111)",
    weight_range = "5.20-74.5 kg (Table 44, p. 111)",
    sex_female_pct = 47.1,
    disease_state = "Pediatric patients with achondroplasia (ACH) and open epiphyses.",
    dose_range = "2.5, 7.5, 15, or 30 ug/kg/day subcutaneous once daily (Table 42, p. 110).",
    n_observations = "6022 PK samples from 191 subjects, including 925 BLQ observations handled with the M3 likelihood method; Trial 111-206 contributed 1411 observations from 43 subjects (270 BLQ) (Section 14.5.1, p. 110).",
    notes = "Pooled across five BioMarin clinical studies (Table 42 p. 110 and Table 44 p. 111): 111-202 (N = 29 in PK dataset, age 5.00-11.0 y, weight 15.6-36.4 kg, 16 female), its extension 111-205 (N = 29, age 7.00-13.0 y, weight 19.4-41.3 kg, 16 female), 111-206 (N = 43, age 0.372-4.98 y, weight 5.20-19.1 kg, 18 female), 111-301 (N = 60, age 5.07-13.1 y, weight 13.6-53.0 kg, 29 female), and its extension 111-302 (N = 119, age 6.00-15.0 y, weight 13.0-74.5 kg, 56 female). Across the 191 unique subjects (29 + 43 + 119), 90 (47.1%) were female."
  )

  ini({
    # ==================================================================
    # Applicant's Final Population PK Model from FDA NDA 214938/S-002
    # Integrated Review, Table 45 (p. 113) and Table 46 (p. 117).
    #
    # Printed equations under Table 45 (p. 113):
    #   CL = exp(theta1 + eta1 + eta6) * (WT(Kg)/20)^theta14
    #   Vc = exp(theta2 + eta2 + eta7) * (WT(Kg)/20)^theta15
    #   Ka1 = exp(theta5 + eta5)            (eta5 fixed to zero)
    #   Ka2 = exp(theta6 + eta8)            (eta8 fixed to zero)
    #   Change = theta7 + eta9
    #   If (Time After Dose < Change) KA = Ka1 else KA = Ka2
    #   SD1 = theta8 ; SD2 = theta9
    #   Form3 = 1 ; IF(SOLNC = 0.2) FORM3 = theta11
    #   F = exp(theta16 * Time/10000) * Form3
    #
    # Variability scale: the fixed change-point IIV is printed as
    # '22.4 Fixed' (Table 45) / '22.4% FIXED' (Table 46), matching
    # 100 * sqrt(0.05) = 22.36 -> 22.4 (rather than 100 * sqrt(exp(0.05) - 1)
    # = 22.6). Every IIV percentage is therefore converted via
    # omega^2 = (CV/100)^2, matching Table 46's direct SD reporting for
    # residual error (0.669 and 0.667) and the predecessor Qi_2024_vosoritide.
    #
    # Change-point distribution: Section 14.5.1 (p. 116) confirms that
    # the Applicant's model treated Change as normally distributed
    # (Change = theta7 + eta9, with fixed variance 0.05 -> SD = 0.224 h),
    # which reproduces the Applicant's Figure 24 and Figure 25 simulated
    # 5th-percentile Cmax and AUC0-5h; the FDA reviewer subsequently
    # re-parameterized Change as log-normal (see FDA_2023_vosoritide_reviewer).
    # ==================================================================

    # ---------------- Structural (typical-value) parameters ----------------
    lcl <- log(31.50)
    label("Log apparent clearance CL/F at the 20 kg reference weight (L/h)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: CL/F = 31.50 L/h (%SE 1.70; bootstrap 25.62 / 31.19 / 35.87)
    lvc <- log(13.60)
    label("Log apparent central volume of distribution V/F at the 20 kg reference weight (L)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: V/F = 13.60 L (%SE 2.70; bootstrap 11.02 / 13.46 / 16.06)
    lka_early <- log(1.55)
    label("Log first-order absorption rate constant Ka1, active before the change-point (1/h)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Ka1 = 1.55 1/h (%SE 19.20; bootstrap 1.20 / 1.56 / 2.00)
    lka_late <- log(0.03)
    label("Log first-order absorption rate constant Ka2, active from the change-point onward (1/h)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Ka2 = 0.03 1/h (%SE 2.50; bootstrap 0.02 / 0.03 / 0.03; prose p. 111 misprints 0.33)
    tkacut <- 0.26
    label("Time after dose at which absorption switches from Ka1 to Ka2 (h)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Change-point = 0.26 h (%SE 7.30; bootstrap 0.25 / 0.26 / 0.28); linear scale per Change = theta7 + eta9 and p. 116 reviewer note

    # ---------------- Covariate effects ----------------
    cov_wt_cl <- 0.53
    label("Power exponent of (WT/20) on CL/F (unitless)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Effect of Weight on CL/F = 0.53 (%SE 11.40; bootstrap 0.28 / 0.53 / 0.75)
    cov_wt_vc <- 1.08
    label("Power exponent of (WT/20) on V/F (unitless)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Effect of Weight on V/F = 1.08 (%SE 5.40; bootstrap 0.91 / 1.07 / 1.21)
    cov_form_voso_soln02_fdepot <- log(1.64)
    label("Log relative bioavailability multiplier for the 0.2 mg/mL dosing solution (unitless)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Effect of Solution Concentration (0.2 mg/mL) = 1.64 (%SE 13.20; bootstrap 1.26 / 1.61 / 2.16)
    cov_time_fdepot <- 0.24
    label("Slope of log relative bioavailability on time after starting dose, per 10000 h (unitless)") # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: Effect of Time on F = 0.24 (%SE 6.30; bootstrap 0.18 / 0.24 / 0.28), entering as exp(0.24 * Time/10000)

    # ---------------- Subject-level IIV ----------------
    # omega^2 = (CV/100)^2 per the variability scale note above.
    etalcl ~ 0.079524 # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: 'IIV CL' = 28.20% (%SE 8.20); 0.282^2 = 0.079524
    etalvc ~ 0.043681 # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: 'IIV V' = 20.90% (%SE 13.60); 0.209^2 = 0.043681
    etatkacut ~ fixed(0.05) # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: IIV change-point = 22.4% (0% SE, bootstrap NE); 100*sqrt(0.05) = 22.36 -> 22.4

    # ---------------- Study-level (nested) variability ----------------
    etalcl_study ~ 0.049284 | SIDN # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: 'IIV StudyCL' = 22.20% (%SE 47.90); 0.222^2 = 0.049284
    etalvc_study ~ 0.001089 | SIDN # NDA 214938/S-002 Table 45 p. 113 & Table 46 p. 117: 'IIV StudyV' = 3.30% (%SE 57.70); 0.033^2 = 0.001089

    # ---------------- Residual variability ----------------
    # Additive on log-transformed concentrations (Table 46: 'Exponential
    # (log-additive) error'), i.e. log-normal on linear concentration -> lnorm().
    expSd_Cc_elisa <- 0.669
    label("Log-scale residual SD for concentrations measured by the ELISA assay (unitless)") # NDA 214938/S-002 Table 45 p. 113 ('Residual Error 1' = 66.90%, %SE 1.60) & Table 46 p. 117 ('assay 1: ELISA' = 0.669 SD)
    expSd_Cc_eclia <- 0.667
    label("Log-scale residual SD for concentrations measured by the electrochemiluminescence assay (unitless)") # NDA 214938/S-002 Table 45 p. 113 ('Residual Error 2' = 66.70%, %SE 1.20) & Table 46 p. 117 ('assay 2: ECL' = 0.667 SD)
  })

  model({
    ref_wt <- 20

    # Individual PK parameters (Table 45 Equations, p. 113)
    cl <- exp(lcl + etalcl + etalcl_study) * (WT / ref_wt)^cov_wt_cl
    vc <- exp(lvc + etalvc + etalvc_study) * (WT / ref_wt)^cov_wt_vc

    ka_early <- exp(lka_early)
    ka_late <- exp(lka_late)

    # Normal additive change-point per Table 45 ('Change = theta7 + eta9')
    # and Reviewer's Comments (p. 116). When t_change <= 0, (t - tlast()) >=
    # t_change holds from t = 0 so absorption runs at ka_late throughout.
    t_change <- tkacut + etatkacut

    kel <- cl / vc

    # Relative bioavailability (Table 45 Equations, p. 113):
    #   F = exp(theta16 * Time / 10000) * Form3
    # where Form3 = 1.64 if SOLNC == 0.2 mg/mL else 1.
    f(depot) <- exp(
      cov_form_voso_soln02_fdepot * FORM_VOSO_SOLN02 +
        cov_time_fdepot * tafd() / 10000
    )

    # Change-point first-order absorption written inline in the ODEs so
    # rxode2 evaluates the switch at every solver step rather than holding
    # a record-level ka constant across observation intervals.
    d/dt(depot) <- -(ka_early * ((t - tlast()) < t_change) +
      ka_late * ((t - tlast()) >= t_change)) * depot
    d/dt(central) <- (ka_early * ((t - tlast()) < t_change) +
      ka_late * ((t - tlast()) >= t_change)) * depot -
      kel * central

    # Observation: doses in ug, volume in L -> concentration in ug/L.
    Cc <- central / vc

    expSd <- expSd_Cc_elisa * ELISA + expSd_Cc_eclia * (1 - ELISA)
    Cc ~ lnorm(expSd)
  })
}
