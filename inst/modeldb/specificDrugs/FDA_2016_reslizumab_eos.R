FDA_2016_reslizumab_eos <- function() {
  description <- paste(
    "Indirect-response PK/PD model of blood eosinophil count for intravenous",
    "reslizumab in patients with asthma (5 studies, n = 958): reslizumab",
    "inhibits the zero-order production of blood eosinophils (Imax 0.949,",
    "IC50 0.773 ug/mL with inter-individual variability), and the production",
    "rate is set from each patient's own baseline count. The PK layer is the",
    "sponsor population PK model (FDA_2016_reslizumab, Table 9) held fixed.",
    "Additive residual error stratified by sampling design and study phase.",
    "Sponsor (Teva) Report CP-15-001, as printed in FDA BLA 761033 Clinical",
    "Pharmacology Review Table 11."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab; applicant Teva). Reference ID 3861614; approval",
    "2016-03-23. Section 4.2 Appendix - Pharmacometrics Review, Section 1.1.5",
    "(equation, p. 90) and Section 2.2.1, Table 11 (sponsor Report CP-15-001,",
    "page 9); PK layer from Table 9 (sponsor Report CP-11-006). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/761033%20reslizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_reslizumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "reslizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "reslizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_eosinophils = list(
      analyte = "eosinophils",
      units = "10^9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "PK layer only: power effects on CL and Vc centred on 73 kg (Table 9).",
      source_name = "WT"
    ),
    EOS = list(
      description = "Baseline blood eosinophil count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the production rate kin = kout * EOS_baseline (Review p. 90) and the",
        "initial value of the blood_eosinophils state. Supplied in cells/uL (the",
        "register unit) and divided by 1000 in the model to give 10^9 cells/L,",
        "the unit in which the review reports the counts and the residual",
        "error. No typical baseline is printed in Table 11, so the model uses",
        "each patient's observed baseline."
      ),
      source_name = "EOSbaseline"
    ),
    SAMPLE_INTENSIVE = list(
      description = "1 = observation from a full-profile (intensively sampled) phase 1/2 study, 0 = sparse sample",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse sample; the phase is then read from STUDY_PHASE3)",
      notes = "Selects the 'RV (Phase 1/2, full-profile EOS)' residual SD of Table 11. Residual error only.",
      source_name = "full-profile stratum of the Table 11 residual error"
    ),
    STUDY_PHASE3 = list(
      description = "1 = record from a phase 3 study (3081 or 3082), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with SAMPLE_INTENSIVE = 0 this selects the phase 2 sparse residual SD)",
      notes = "Selects the 'RV (Phase 3, sparse EOS)' residual SD of Table 11 for a sparse sample. Residual error only.",
      source_name = "Phase 3 stratum of the Table 11 residual error"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on IC50 and not retained (Review Section 2.2.1), with body weight, sex, race and concomitant leukotriene antagonists, anticholinergics or theophylline."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 958L,
    n_studies = 5L,
    n_observations = "10063 blood eosinophil counts",
    disease_state = "Asthma (Phase 1/2 Studies 350, 290 and 10; Phase 3 Studies 3081 and 3082)",
    dose_range = "Intravenous reslizumab 0.03-3 mg/kg, including 0.3 and 3 mg/kg every 4 weeks, and placebo",
    notes = paste(
      "12 patients from Study 350, 75 from Study 290, 100 from Study 10, 304 from",
      "Study 3081 and 467 from Study 3082 (Review p. 90). Fitted by the sponsor",
      "(Teva) in NONMEM, sequentially on the individual predicted reslizumab",
      "concentrations of the population PK model."
    )
  )

  ini({
    # PK layer: sponsor population PK model, Table 9 (Review p. 97), held
    # fixed because the PD model was fitted on its predicted concentrations.
    # See FDA_2016_reslizumab for the derivations.
    lcl <- fixed(log(0.00716)); label("Clearance CL for a 73 kg subject (L/h)") # Table 9 'CL: clearance (mL/h)' 7.16 -> 0.00716 L/h
    lvc <- fixed(log(3.130)); label("Central volume Vc for a 73 kg subject (L)") # Table 9 'Vc (mL)' 3130
    lq <- fixed(log(0.0100)); label("Intercompartmental clearance Q (L/h)") # Table 9 'Q (mL/h)' 10.0
    lvp <- fixed(log(2.050)); label("Peripheral volume Vp (L)") # Table 9 'Vp (mL)' 2050
    cov_wt_cl <- fixed(0.561); label("Power exponent of WT/73 on CL (unitless)") # Table 9 'Power for weight on CL' 0.561
    cov_wt_vc <- fixed(0.606); label("Power exponent of WT/73 on Vc (unitless)") # Table 9 'Power for weight on Vc' 0.606
    etalcl + etalvc + etalq + etalvp ~ fix(
      0.1052,
      0.0410, 0.06541,
      0.138, 0, 0.6651,
      0.129, 0.0332, 0.382, 0.2626
    ) # Table 9 IIV block; see FDA_2016_reslizumab

    # PD layer: Table 11 (Review p. 100 / PDF p. 97).
    lkout <- log(0.0388); label("First-order loss rate of blood eosinophils kout (1/h)") # Table 11 'kout, 1/h' 0.0388 (%SEM 8.64)
    imax <- 0.949; label("Maximal fractional inhibition of eosinophil production Imax (fraction)") # Table 11 'Imax' 0.949 (%SEM 0.600)
    lic50 <- log(0.773); label("Reslizumab concentration at half-maximal inhibition IC50 (ug/mL)") # Table 11 'IC50, ug/mL' 0.773 (%SEM 11.9)
    etalic50 ~ 0.5943 # Table 11 'IC50' IIV 90.1 %CV -> log(1 + 0.901^2) = 0.5943

    # Additive residual error on the count (10^9 cells/L). Table 11 prints the
    # variance and the SD but not the scale; see the vignette.
    addSd_blood_eosinophils_intensive <- 0.262; label("Additive residual SD, phase 1/2 full-profile eosinophil data (10^9 cells/L)") # Table 11 'RV (Phase 1/2, full-profile EOS)' 0.0685 (0.262 SD)
    addSd_blood_eosinophils_phase2 <- 0.183; label("Additive residual SD, phase 2 sparse eosinophil data (10^9 cells/L)") # Table 11 'RV (Phase 2, sparse EOS)' 0.0334 (0.183 SD)
    addSd_blood_eosinophils_phase3 <- 0.278; label("Additive residual SD, phase 3 sparse eosinophil data (10^9 cells/L)") # Table 11 'RV (Phase 3, sparse EOS)' 0.0773 (0.278 SD)
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 73)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 73)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Review p. 90: dR/dt = kin * (1 - Imax * C / (IC50 + C)) - kout * R,
    # kin = kout * EOS_baseline.
    kout <- exp(lkout)
    ic50 <- exp(lic50 + etalic50)
    rbase <- EOS / 1000
    kin <- kout * rbase
    inh <- imax * Cc / (ic50 + Cc)
    blood_eosinophils(0) <- rbase
    d/dt(blood_eosinophils) <- kin * (1 - inh) - kout * blood_eosinophils

    addSd <- SAMPLE_INTENSIVE * addSd_blood_eosinophils_intensive +
      (1 - SAMPLE_INTENSIVE) * (STUDY_PHASE3 * addSd_blood_eosinophils_phase3 +
        (1 - STUDY_PHASE3) * addSd_blood_eosinophils_phase2)
    blood_eosinophils ~ add(addSd)
  })
}
