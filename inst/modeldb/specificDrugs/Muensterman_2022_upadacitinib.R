Muensterman_2022_upadacitinib <- function() {
  description <- paste0(
    "Two-compartment population PK model for oral upadacitinib (a selective ",
    "JAK1 inhibitor) updated with data from adults with psoriatic arthritis ",
    "(PsA) in the phase III SELECT-PsA 1 and SELECT-PsA 2 trials. The ",
    "structure, covariates and variance components of the pooled healthy ",
    "volunteer / rheumatoid arthritis model of Klunder 2019 were kept, and ",
    "every parameter was re-estimated on the PsA data with the Klunder 2019 ",
    "estimates as a NONMEM PRIOR (TNPRI). Absorption of the extended-release ",
    "tablet is a parallel mixed process: a fraction of the dose enters the ",
    "central compartment by a zero-order input of fixed duration and the ",
    "remainder enters a depot absorbed first-order, both delayed by a common ",
    "lag time; a formulation switch selects the immediate-release capsule ",
    "branch (first-order only, its own Ka and lag time, unit relative ",
    "bioavailability). Covariates are creatinine clearance and body weight ",
    "on apparent oral clearance, body weight on apparent central volume, and ",
    "a patient-versus-healthy-volunteer clearance ratio. Interindividual ",
    "variability on CL/F and Vc/F and the proportional residual error carry ",
    "separate phase I and phase II/III magnitudes. Companion logistic ",
    "exposure-response models from the same paper (ACR50, ACR70, sIGA 0/1, ",
    "serious infections and hemoglobin decreases) are driven by the average ",
    "concentration this model predicts."
  )
  reference <- paste(
    "Muensterman E, Engelhardt B, Gopalakrishnan S, Anderson JK, Mohamed",
    "M-EF. Upadacitinib pharmacokinetics and exposure-response analyses of",
    "efficacy and safety in psoriatic arthritis patients - Analyses of",
    "phase III clinical trials. Clin Transl Sci. 2022;15(1):267-278.",
    "doi:10.1111/cts.13146.",
    "Parameter values are Table S3 of the Supporting Information; the model",
    "code is the NONMEM control stream in the Supporting Information. The",
    "prior model is Klunder B et al., Clin Pharmacokinet 2019;58:1045-1058",
    "(modellib('Klunder_2019_upadacitinib')).",
    sep = " "
  )
  vignette <- "Muensterman_2022_upadacitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "upadacitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power-form effects on apparent oral clearance (exponent 0.123) and ",
        "apparent central volume (exponent 0.864), both normalized to 74 kg ",
        "(control stream 'THETA(15)*LOG(WTKG/74)' and ",
        "'THETA(14)*LOG(WTKG/74)'; Table S3 footnote b). The 74 kg reference ",
        "is inherited from the prior model, not the PsA median of 84.6 kg ",
        "(Table S1)."
      ),
      source_name = "WTKG"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance (raw mL/min, NOT BSA-normalized).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power-form effect on apparent oral clearance (exponent 0.258) ",
        "normalized to 108.7 mL/min (control stream ",
        "'THETA(13)*LOG(CRCL/108.70)'; Table S3 footnote b, ",
        "'CRCL[mL/min]/108.7 mL/min'). Raw Cockcroft-Gault creatinine ",
        "clearance in mL/min, as in the sibling upadacitinib models; do not ",
        "supply a mL/min/1.73 m^2 value. The PsA creatinine clearance ",
        "distribution is not tabulated."
      ),
      source_name = "CRCL"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant cohort indicator (1 = healthy volunteer, 0 = patient with PsA or rheumatoid arthritis).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy volunteer). lcl is the healthy-volunteer clearance; patients carry the ratio 0.756 (Table S3 'CL/F Ratio of diseased Patients Compared to Healthy Subjects').",
      notes = paste0(
        "Time-fixed. The control stream hard-codes 'RA = 1' and applies ",
        "THETA(12) to every PsA record, so the PsA fit is entirely at ",
        "DIS_HEALTHY = 0; Table S3 footnote b gives the same factor 'for PsA ",
        "and RA patients'. Same orientation as ",
        "modellib('Bhatnagar_2024_upadacitinib')."
      ),
      source_name = "RA (1 = patient in the control stream; DIS_HEALTHY = 1 - RA)"
    ),
    FORM_UPA_ER = list(
      description = "Upadacitinib formulation indicator (1 = extended-release tablet, 0 = immediate-release capsule).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release capsule). Table S3 footnote a: CL/F, Vc/F, Q/F and Vp/F 'are for the immediate release (based on immediate release bioavailability)'.",
      notes = paste0(
        "Per dose occasion. Every SELECT-PsA patient took the 15 or 30 mg ",
        "once-daily extended-release tablet; the control stream sets ",
        "'FORM = 0' (extended release) and switches to the immediate-release ",
        "branch only under 'IF(FORM.EQ.1)'. The immediate-release branch is ",
        "kept because Table S3 re-estimates its Ka and lag time and because ",
        "it is the bioavailability reference."
      ),
      source_name = "FORM (0 = extended release, 1 = immediate release in this control stream; FORM_UPA_ER = 1 - FORM)"
    ),
    STUDY_UPA_PHASE1 = list(
      description = "Study-stratum indicator (1 = phase I study record, 0 = phase II/III study record).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase II/III; every SELECT-PsA patient).",
      notes = paste0(
        "Selects the interindividual-variability magnitudes on CL/F and ",
        "Vc/F and the proportional residual-error magnitude; no typical ",
        "value depends on it. In the PsA run the control stream sets ",
        "Ph23flag = 1 for every record and routes every observation to the ",
        "phase II/III proportional error EPS(3), so the phase I magnitudes ",
        "in Table S3 were informed only through the prior. Use ",
        "STUDY_UPA_PHASE1 = 0 for PsA patients."
      ),
      source_name = "Ph23flag (STUDY_UPA_PHASE1 = 1 - Ph23flag)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1694L,
    n_studies = 2L,
    age_range = "19-83 years (Table S1)",
    age_median = "52.0 years (Table S1; mean 51.5, SD 12.2)",
    weight_range = "41.0-188 kg (Table S1)",
    weight_median = "84.6 kg (Table S1; mean 86.8, SD 20.8)",
    sex_female_pct = 54.1,
    race_ethnicity = c(White = 88.8, Black = 1.2, Asian = 8.6, Other = 0.6, Multiple = 0.8),
    disease_state = "Moderately to severely active psoriatic arthritis with inadequate response to non-biologic DMARDs (SELECT-PsA 1; 66.5% DMARD-IR) or to biologic DMARDs (SELECT-PsA 2; 33.5% bDMARD-IR).",
    dose_range = "Upadacitinib 15 mg (n = 841) or 30 mg (n = 853) once daily, extended-release tablet, monotherapy or with up to two non-biologic DMARDs.",
    regions = "Global (SELECT-PsA 1 NCT03104400, SELECT-PsA 2 NCT03104374).",
    notes = paste0(
      "Plasma samples at weeks 2, 4, 8, 12, 14, 16, 20 and 24; LLOQ 0.05 ",
      "ng/mL. Median hsCRP 5.82 mg/L; 80.6% used concomitant DMARDs ",
      "(Table S1). Fitted in NONMEM 7.4.4 by FOCE-I with the PRIOR ",
      "subroutine (TNPRI) using the Klunder 2019 healthy-volunteer / RA ",
      "model (4170 subjects) as the prior."
    )
  )

  ini({
    # All values are Table S3 'Model Updated with PsA Studies', each
    # re-estimated on the PsA data under the Klunder 2019 prior (Table S3
    # gives a 95% CI for every row, and the Methods state 'All model
    # parameters were re-estimated'), so none is wrapped in fixed().
    #
    # SOURCE-TRACE CONFIRMATION. A typical PsA patient at the reference
    # covariates has CL/F = 41.3 * 0.756 = 31.2 L/h, so on 15 mg once daily of
    # the extended-release tablet the paper's Equation 6 gives
    #   Cavg = 15000 ug * 0.760 / (31.2 L/h * 24 h) = 15.2 ng/mL,
    # equal to the Table 1 PsA median Cavg of 15.2 ng/mL.

    # ---------------- Disposition ------------------------------------------
    lcl <- log(41.3)
    label("Apparent oral clearance CL/F of a healthy volunteer at the reference covariates (L/h)")
    # Table S3 'CL/F (L/h)' = 41.3 (95% CI 40.0-42.6); footnote a: on immediate-release bioavailability.

    lvc <- log(156)
    label("Apparent central volume Vc/F at the reference body weight (L)")
    # Table S3 'Vc/F (L)' = 156 (95% CI 151-161).

    lq <- log(3.22)
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Table S3 'Q/F (L/h)' = 3.22 (95% CI 2.88-3.60).

    lvp <- log(67.4)
    label("Apparent peripheral volume Vp/F (L)")
    # Table S3 'Vp/F (L)' = 67.4 (95% CI 58.7-77.3).

    # ---------------- Extended-release absorption ---------------------------
    lka_er <- log(0.0539)
    label("First-order absorption rate constant of the extended-release tablet (1/h)")
    # Table S3 'Extended-Release KA (1/h)' = 0.0539 (95% CI 0.0489-0.0595).

    ltlag_er <- log(0.153)
    label("Absorption lag time of the extended-release tablet (h)")
    # Table S3 'Extended-Release Lag time (h)' = 0.153 (95% CI 0.131-0.178). Control stream: ALAG1 = ALAG2 = LAG, so both arms carry it.

    logitf_first_order <- log(0.269 / 0.731)
    label("Logit of the share of the extended-release dose taking the first-order depot route (fraction)")
    # Complement of Table S3 'Fraction of Extended-Release Dose Absorbed through Zero-Order Process (%)' = 73.1 (95% CI 70.5-75.6): first-order share 1 - 0.731 = 0.269. The control stream estimates the zero-order share on the logit scale (INFRAC = EXP(MM_5)/(1+EXP(MM_5))), and logit(1 - x) = -logit(x).

    ld2 <- log(3.32)
    label("Duration of the zero-order input into the central compartment (h)")
    # Table S3 'Zero-Order Infusion Duration (h)' = 3.32 (95% CI 3.21-3.43); control stream D2 = INDUR.

    lfrel_er <- log(0.760)
    label("Bioavailability of the extended-release tablet relative to the immediate-release capsule (fraction)")
    # Table S3 'Bioavailability of the Extended-Release Formulation Relative to the Immediate-Release Formulation (%)' = 76.0 (95% CI 73.9-78.0); control stream TBIO.

    # ---------------- Immediate-release absorption --------------------------
    lka_ir <- log(2.75)
    label("First-order absorption rate constant of the immediate-release capsule (1/h)")
    # Table S3 'Immediate-Release KA (1/h)' = 2.75 (95% CI 2.37-3.18).

    ltlag_ir <- log(0.200)
    label("Absorption lag time of the immediate-release capsule (h)")
    # Table S3 'Immediate-Release Lag time (h)' = 0.200 (95% CI 0.185-0.216).

    # ---------------- Covariate effects -------------------------------------
    # Control stream:
    #   MU_1 = THETA(1) + THETA(13)*LOG(CRCL/108.70) + THETA(15)*LOG(WTKG/74)
    #   MU_2 = THETA(2) + THETA(14)*LOG(WTKG/74)
    #   pref1 = 1; IF(RA.EQ.1) pref1 = THETA(12); CL = EXP(MU_1 + ETA)*pref1
    cov_crcl_cl <- 0.258
    label("Power exponent of creatinine clearance on CL/F (unitless)")
    # Table S3 'Covariate Exponent of Creatinine Clearance on CL/F' = 0.258 (95% CI 0.214-0.302).

    cov_wt_cl <- 0.123
    label("Power exponent of body weight on CL/F (unitless)")
    # Table S3 'Covariate Exponent of Weight on CL/F' = 0.123 (95% CI 0.0569-0.189); Results: 'estimated to be 0.12'.

    cov_wt_vc <- 0.864
    label("Power exponent of body weight on Vc/F (unitless)")
    # Table S3 'Covariate Exponent of Weight on Vc/F' = 0.864 (95% CI 0.744-0.984); Results: 'estimated to be ... 0.86'.

    cov_patient_cl <- log(0.756)
    label("Log ratio of CL/F in patients relative to healthy volunteers (unitless)")
    # Table S3 'CL/F Ratio of diseased Patients Compared to Healthy Subjects' = 0.756 (95% CI 0.730-0.782); applied to (1 - DIS_HEALTHY).

    # ---------------- Interindividual variability ---------------------------
    # Table S3 footnote: '%ISV was calculated as SQRT(omega^2) x 100', so each
    # variance is (percentage / 100)^2. The control stream estimates a
    # CL/F-Vc/F covariance within each phase stratum ($OMEGA BLOCK(2)), but
    # its value is not reported; the blocks are encoded as diagonal.
    etalcl_ph1 ~ 0.042025
    # Table S3 'ISV on CL/F in Phase 1 (%)' = 20.5; 0.205^2 = 0.042025

    etalvc_ph1 ~ 0.058564
    # Table S3 'ISV on Vc/F in Phase 1 (%)' = 24.2; 0.242^2 = 0.058564

    etalka_er ~ 0.407044
    # Table S3 'ISV on Extended-Release KA (%)' = 63.8; 0.638^2 = 0.407044. The control stream overwrites KA with EXP(MM_7) (no eta) in the immediate-release branch.

    etalcl_ph23 ~ 0.131769
    # Table S3 'ISV on CL/F in Phase 2/3 (%)' = 36.3; 0.363^2 = 0.131769

    etalvc_ph23 ~ 0.368449
    # Table S3 'ISV on Vc/F in Phase 2/3 (%)' = 60.7; 0.607^2 = 0.368449

    # ---------------- Residual error ----------------------------------------
    # Control stream: Y = IPRED + IPRED*EPS(1 or 3) + EPS(2), diagonal $SIGMA.
    propSd_phase1 <- 0.345
    label("Proportional residual error SD in the phase I stratum (fraction)")
    # Table S3 'Proportional Error in Phase 1 SD' = 0.345 (95% CI 0.325-0.364).

    propSd_phase23 <- 0.559
    label("Proportional residual error SD in the phase II/III stratum (fraction)")
    # Table S3 'Proportional Error in Phase 2/3 SD' = 0.559 (95% CI 0.550-0.568).

    addSd <- 0.0809
    label("Additive residual error SD (ng/mL)")
    # Table S3 'Additive Error SD (ng/mL)' = 0.0809 (95% CI 0.0529-0.101).
  })

  model({
    # Reference covariates from the control stream (LOG(CRCL/108.70),
    # LOG(WTKG/74)) and Table S3 footnote b.
    ref_crcl <- 108.7 # mL/min
    ref_wt <- 74 # kg

    # Formulation-gated absorption, reproducing the control stream's
    #   IF(FORM.EQ.1) THEN KA = EXP(MM_7); LAG = EXP(MM_8); TBIO = 1;
    #                      INFRAC = 0; ENDIF
    # by indicator arithmetic. ffo is the first-order share of the dose; it
    # is 1 for the immediate-release capsule (no zero-order arm).
    ka <- exp((lka_er + etalka_er) * FORM_UPA_ER + lka_ir * (1 - FORM_UPA_ER))
    tlag <- exp(ltlag_er * FORM_UPA_ER + ltlag_ir * (1 - FORM_UPA_ER))
    frel <- exp(lfrel_er * FORM_UPA_ER)
    f_first_order <- expit(logitf_first_order) * FORM_UPA_ER + (1 - FORM_UPA_ER)

    # Phase-stratified random effects (control stream ETA(1)/ETA(2) versus
    # ETA(4)/ETA(5) selected by Ph23flag).
    etalcl_eff <- etalcl_ph1 * STUDY_UPA_PHASE1 + etalcl_ph23 * (1 - STUDY_UPA_PHASE1)
    etalvc_eff <- etalvc_ph1 * STUDY_UPA_PHASE1 + etalvc_ph23 * (1 - STUDY_UPA_PHASE1)

    cl <- exp(
      lcl + etalcl_eff +
        cov_crcl_cl * log(CRCL / ref_crcl) +
        cov_wt_cl * log(WT / ref_wt) +
        cov_patient_cl * (1 - DIS_HEALTHY)
    )
    vc <- exp(lvc + etalvc_eff + cov_wt_vc * log(WT / ref_wt))
    q <- exp(lq)
    vp <- exp(lvp)
    d2 <- exp(ld2)

    # NONMEM ADVAN4 micro-constants: K = CL/V2, K23 = Q/V2, K32 = Q/V3.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # DOSING. Each extended-release administration is two dose records at the
    # same time with the same nominal amount: one to cmt = "depot" and one to
    # cmt = "central" with rate = -2 (modelled duration dur(central)). An
    # immediate-release administration needs only the depot record.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Control stream: F1 = TBIO*(1-INFRAC), F2 = TBIO*INFRAC, D2 = INDUR,
    # ALAG1 = ALAG2 = LAG; here ffo = 1 - INFRAC.
    f(depot) <- frel * f_first_order
    f(central) <- frel * (1 - f_first_order)
    dur(central) <- d2
    alag(depot) <- tlag
    alag(central) <- tlag

    # Doses in mg and vc in L give mg/L; x 1000 gives the ng/mL of the source.
    propSd <- propSd_phase1 * STUDY_UPA_PHASE1 + propSd_phase23 * (1 - STUDY_UPA_PHASE1)

    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
