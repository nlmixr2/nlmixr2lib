FDA_2023_vosoritide_reviewer <- function() {
  description <- paste(
    "One-compartment population PK model with first-order elimination and",
    "change-point first-order absorption for subcutaneous vosoritide",
    "(Voxzogo, BMN 111) in pediatric patients aged 4.5 months to 15 years",
    "with achondroplasia, fitted by the FDA pharmacometrics reviewer to",
    "five pooled clinical trials (111-202, 111-205, 111-206, 111-301,",
    "111-302; N = 191) in FDA NDA 214938/S-002 (Table 46, Reviewer's",
    "Updated Final). Re-parameterizes the sponsor's model",
    "(FDA_2023_vosoritide_sponsor) with a log-normally distributed",
    "change-point (0.19 h, fixed IIV variance 0.05; Delta OFV = -130) and",
    "an estimated 58.2% correlation between CL/F and Vc/F IIV (Delta OFV",
    "= -23, p < 0.001), with all parameters re-estimated (CL/F 26.31 L/h,",
    "Vc/F 12.06 L at 20 kg; weight exponents 0.387 and 0.874). Study-level",
    "nested random effects use SIDN; residual error is log-additive by",
    "assay (ELISA vs ECL). Used for FDA's independent weight-band dosing",
    "simulations for children weighing 3 to 90+ kg."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Integrated Review: Voxzogo (vosoritide) for injection,",
    "NDA 214938, Supplement 2 (NDA 214938/S-002; 214938Orig1s002; SUPPL-2),",
    "Reference ID 5263452 (Approval Letter Reference ID 5264485), decision",
    "date October 20, 2023, Section 14.5.1, Reviewer's Comments (pp. 116-117)",
    "and Table 46 (p. 117; Reviewer's Updated Final PK model fitted by the",
    "FDA pharmacometrics reviewer).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/214938Orig1s002.pdf",
    "Updates the sponsor's model in Table 45/46",
    "(modellib('FDA_2023_vosoritide_sponsor')) and the earlier 5-study",
    "interim model in Qi et al. (2024) Clin Pharmacokinet 63(5):707-719",
    "(modellib('Qi_2024_vosoritide'))."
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
      notes = "Power covariate on both CL/F and Vc/F standardized to 20 kg (NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final): (WT/20)^0.387 on CL/F and (WT/20)^0.874 on Vc/F.",
      source_name = "WT"
    ),
    FORM_VOSO_SOLN02 = list(
      description = "Indicator that the dose was prepared from the 0.2 mg/mL vosoritide dosing solution, 1 = 0.2 mg/mL, 0 = 0.8 or 2.0 mg/mL.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (0.8 mg/mL or 2.0 mg/mL dosing solutions; commercial and Phase 3 strengths).",
      notes = "Per-dose-record indicator. The 0.2 mg/mL solution was used only in dose-escalation Study 111-202 for doses < 65 ug (Table 43 p. 110). Multiplies relative bioavailability F by 1.59 (Table 46 p. 117, Reviewer's Updated Final: 'Solution concentration (0.2 mg/mL) on F' = 1.59).",
      source_name = "SOLNC"
    ),
    ELISA = list(
      description = "Bioanalytical assay indicator, 1 = plasma vosoritide measured by ELISA, 0 = measured by electrochemiluminescence assay (ECLA/ECL).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECLA/ECL assay; Studies 111-206, 111-301, 111-302, LLOQ 0.137 ug/L).",
      notes = "Per-observation indicator. ELISA = 1 for Studies 111-202 and 111-205 (LLOQ 0.391 ug/L); ELISA = 0 for Studies 111-206, 111-301 and 111-302 (Table 43 p. 110). Selects the log-scale residual SD: 0.675 for ELISA and 0.668 for ECL per Table 46 (p. 117, Reviewer's Updated Final).",
      source_name = "Assay (Table 43 p. 110; Table 46 p. 117)"
    ),
    SIDN = list(
      description = "Secondary study identity number: an integer grouping column identifying the clinical study stratum for the study-level nested random effects on CL/F and Vc/F.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- SIDN is a study-level nesting column above the subject, indexing study-level random effects on CL/F and Vc/F rather than entering any typical-value equation.",
      notes = "Table 46 (p. 117): 'CL/F by Study' (20.2% CV) and 'Vc/F by Study' (2.5% CV). Implemented with rxode2/nlmixr2 native nested random effects (`etalcl_study ~ ... | SIDN`, `etalvc_study ~ ... | SIDN`). At least two distinct SIDN levels must be present in simulation event tables.",
      source_name = "SIDN (study identifier number)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      notes = "Evaluated across 0.372-15.0 years (Table 44 p. 111) and not retained in the final popPK model (Section 10 p. 95)."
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
      notes = "Section 14.5.1 (p. 111): ADA positivity was not found to increase vosoritide CL/F."
    ),
    ADA_TITER = list(
      description = "Anti-drug antibody titer.",
      units = "(reciprocal dilution)",
      type = "continuous",
      notes = "Section 14.5.1 (p. 111): ADA titers were not found to increase vosoritide CL/F."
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
    notes = "Same pooled 5-study dataset as FDA_2023_vosoritide_sponsor (Table 42 p. 110 and Table 44 p. 111): Studies 111-202 (N = 29), 111-205 (N = 29), 111-206 (N = 43), 111-301 (N = 60), and 111-302 (N = 119); 90/191 (47.1%) unique subjects female."
  )

  ini({
    # ==================================================================
    # FDA Reviewer's Updated Final Population PK Model from FDA
    # NDA 214938/S-002 Integrated Review, Section 14.5.1 (pp. 116-117)
    # and Table 46 (p. 117, 'Reviewer's Updated Final' column).
    #
    # Structural changes relative to the Applicant's Model (p. 116):
    #   1. Change-point re-parameterized as log-normal:
    #      CP = EXP(MU_5 + ETA(5)) -> Delta OFV = -130 points.
    #   2. Correlation of 58.2% estimated between CL/F and Vc/F random
    #      effects -> Delta OFV = -23 points (1 df, p < 0.001).
    #
    # Variability scale: both columns of Table 46 report the fixed
    # change-point IIV as '22.4% FIXED', matching 100 * sqrt(0.05) = 22.36
    # -> 22.4 (rather than 100 * sqrt(exp(0.05) - 1) = 22.6). Therefore
    # every IIV %CV is mapped to variance via omega^2 = (CV/100)^2 and
    # covariance via cov = r * (CV_CL/100) * (CV_Vc/100):
    #   var(etalcl) = 0.399^2 = 0.159201
    #   var(etalvc) = 0.312^2 = 0.097344
    #   cov(etalcl, etalvc) = 0.582 * 0.399 * 0.312 = 0.072452
    # ==================================================================

    # ---------------- Structural (typical-value) parameters ----------------
    lcl <- log(26.31)
    label("Log apparent clearance CL/F at the 20 kg reference weight (L/h)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: CL/F = 26.31 L/h (%RSE 1.8)
    lvc <- log(12.06)
    label("Log apparent central volume of distribution Vc/F at the 20 kg reference weight (L)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Vc/F = 12.06 L (%RSE 2.5)
    lka_early <- log(1.45)
    label("Log first-order absorption rate constant Ka1, active before the change-point (1/h)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Ka1 = 1.45 1/h (%RSE 18.6)
    lka_late <- log(0.02)
    label("Log first-order absorption rate constant Ka2, active from the change-point onward (1/h)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Ka2 = 0.02 1/h (%RSE 2.1)
    ltkacut <- log(0.19)
    label("Log time after dose at which absorption switches from Ka1 to Ka2 (h)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Change point = 0.19 h (%RSE 2.5); log-normal CP = EXP(MU_5 + ETA(5)) per p. 116

    # ---------------- Covariate effects ----------------
    cov_wt_cl <- 0.387
    label("Power exponent of (WT/20) on CL/F (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Weight on CL/F = 0.387 (%RSE 16.1)
    cov_wt_vc <- 0.874
    label("Power exponent of (WT/20) on Vc/F (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Weight on Vc/F = 0.874 (%RSE 7.4)
    cov_form_voso_soln02_fdepot <- log(1.59)
    label("Log relative bioavailability multiplier for the 0.2 mg/mL dosing solution (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Solution concentration (0.2 mg/mL) on F = 1.59 (%RSE 14.5)
    cov_time_fdepot <- 0.208
    label("Slope of log relative bioavailability on time after starting dose, per 10000 h (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: Time on bioavailability (F) = 0.208 (%RSE 7.3)

    # ---------------- Subject-level IIV (correlated CL/F and Vc/F block) ----------------
    etalcl + etalvc ~ c(0.159201, 0.072452, 0.097344) # NDA 214938/S-002 Table 46 p. 117: CL/F 39.9% (%RSE 6.5; 0.399^2 = 0.159201), Vc/F 31.2% (%RSE 9.5; 0.312^2 = 0.097344), correlation 58.2% (0.582*0.399*0.312 = 0.072452)
    etaltkacut ~ fixed(0.05) # NDA 214938/S-002 Table 46 p. 117: Change Point IIV = 22.4% (held constant); 100*sqrt(0.05) = 22.36 -> 22.4

    # ---------------- Study-level (nested) variability ----------------
    etalcl_study ~ 0.040804 | SIDN # NDA 214938/S-002 Table 46 p. 117: 'CL/F by Study' = 20.2% (%RSE 45.5); 0.202^2 = 0.040804
    etalvc_study ~ 0.000625 | SIDN # NDA 214938/S-002 Table 46 p. 117: 'Vc/F by Study' = 2.5% (%RSE 60.); 0.025^2 = 0.000625

    # ---------------- Residual variability ----------------
    expSd_Cc_elisa <- 0.675
    label("Log-scale residual SD for concentrations measured by the ELISA assay (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: 'assay 1: ELISA' = 0.675 (%RSE 1.6)
    expSd_Cc_eclia <- 0.668
    label("Log-scale residual SD for concentrations measured by the electrochemiluminescence assay (unitless)") # NDA 214938/S-002 Table 46 p. 117, Reviewer's Updated Final: 'assay 2: ECL' = 0.668 (%RSE 1.2)
  })

  model({
    ref_wt <- 20

    # Individual PK parameters
    cl <- exp(lcl + etalcl + etalcl_study) * (WT / ref_wt)^cov_wt_cl
    vc <- exp(lvc + etalvc + etalvc_study) * (WT / ref_wt)^cov_wt_vc

    ka_early <- exp(lka_early)
    ka_late <- exp(lka_late)

    # Log-normal change-point per FDA Reviewer's Comments (p. 116):
    # CP = EXP(MU_5 + ETA(5))
    tkacut <- exp(ltkacut + etaltkacut)

    kel <- cl / vc

    # Relative bioavailability
    f(depot) <- exp(
      cov_form_voso_soln02_fdepot * FORM_VOSO_SOLN02 +
        cov_time_fdepot * tafd() / 10000
    )

    # Change-point first-order absorption written inline in the ODEs so
    # rxode2 evaluates the switch at every solver step.
    d/dt(depot) <- -(ka_early * ((t - tlast()) < tkacut) +
      ka_late * ((t - tlast()) >= tkacut)) * depot
    d/dt(central) <- (ka_early * ((t - tlast()) < tkacut) +
      ka_late * ((t - tlast()) >= tkacut)) * depot -
      kel * central

    # Observation: doses in ug, volume in L -> concentration in ug/L.
    Cc <- central / vc

    expSd <- expSd_Cc_elisa * ELISA + expSd_Cc_eclia * (1 - ELISA)
    Cc ~ lnorm(expSd)
  })
}
