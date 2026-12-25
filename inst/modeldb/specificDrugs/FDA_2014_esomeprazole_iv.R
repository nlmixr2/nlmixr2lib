FDA_2014_esomeprazole_iv <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous esomeprazole in",
    "healthy adult volunteers (sponsor run 'Run36'), fitted by the sponsor",
    "(AstraZeneca) to Studies D961DC00004 and D9615C00015 and summarised in",
    "the FDA Office of Clinical Pharmacology review of NDA 021689 S-014",
    "(Nexium I.V.). The typical clearance and the proportional residual",
    "error are estimated separately for each study; the between-subject",
    "variability on CL is shared, and the crossover Study D9615C00015 adds",
    "between-occasion variability on CL. Log-normal between-subject",
    "variability on CL, V, Q and VP."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 021689 Supplement 14",
    "(Nexium I.V., esomeprazole sodium for injection; AstraZeneca),",
    "Clinical Pharmacology / Pharmacometrics Review of the complete response",
    "(reviewers Sandhya K Apparaju, Kevin M Krudys; team leaders Nitin",
    "Mehrotra, Sue-Chih H Lee; signed 2013-07-19), Section 3.3, Table 3",
    "'Parameter Estimates of Model Using I.V. Dataset' (review p. 7 of 14;",
    "PDF p. 634), reproduced from Appendix C of the sponsor's Complete",
    "Response, Table 1. Supplement approved 2014-03-04. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/021689Orig1s014.pdf"
  )
  vignette <- "FDA_2014_esomeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  dosing <- "central"

  covariateData <- list(
    STUDY_D9615C00015 = list(
      description = "Study D9615C00015 indicator (1 = record from Study D9615C00015, 0 = Study D961DC00004)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D961DC00004)",
      notes = paste(
        "Selects the study-specific typical clearance (6.21 vs 7.31 L/h) and",
        "proportional residual error (17.5% vs 9.85%), and switches on the",
        "between-occasion variability on CL, which Table 3 reports for Study",
        "D9615C00015 only. Study D9615C00015 was a five-period crossover of IV",
        "regimens in 26 healthy Caucasian volunteers; Study D961DC00004 was a",
        "two-way esomeprazole / omeprazole crossover (80 mg + 8 mg/h) in",
        "healthy volunteers. Set 0 to simulate the Study D961DC00004",
        "population, which the sponsor used as the reference for its",
        "hepatic-impairment simulations."
      ),
      source_name = "study D9615C00015 vs D961DC00004"
    ),
    OCC = list(
      description = "Occasion (crossover period) index for between-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by 'etaiov_lcl ~ ... | OCC' in ini(); the occasion effect",
        "enters CL only when STUDY_D9615C00015 = 1. The review does not define",
        "an occasion; a crossover period of Study D9615C00015 is the natural",
        "one. rxode2 draws the occasion effect per subject and occasion only",
        "when at least one subject has two or more OCC levels, so give every",
        "record an integer value and include a second level in the event table."
      ),
      source_name = "IOV (occasion)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 2L,
    disease_state = "Healthy adult volunteers",
    race_ethnicity = "Study D9615C00015: Caucasian (all H. pylori negative); Study D961DC00004: not reported in the review",
    dose_range = "IV esomeprazole 40-120 mg loading infusion over 30 min or 2 h followed by 4-8 mg/h continuous infusion for 23.5 h (D9615C00015); 80 mg over 30 min followed by 8 mg/h (D961DC00004)",
    studies = "D9615C00015 (n = 26, five-period crossover) and D961DC00004 (n = 39, esomeprazole / omeprazole crossover)",
    regions = "Not reported in the review",
    notes = paste(
      "Review Section 3.3 (n = 65 across the two studies); Section 3.1 for",
      "the Study D9615C00015 design (26 subjects; 17 extensive, 8",
      "intermediate and 1 poor CYP2C19 metabolizer); Section 3.5, text after",
      "Table 7, for Study 004 (n = 39 healthy volunteers). Age, weight and sex are not reported.",
      "Fitted by the sponsor; the FDA reviewer accepted the model ('The",
      "Applicant's model of i.v. data is reasonable') without re-estimation."
    )
  )

  ini({
    # Disposition (Table 3, 'iv model (Run36)')
    lcl_study004 <- log(7.31); label("Clearance CL, Study D961DC00004 (L/h)") # Table 3 'CL for study D961DC00004 (L/h)' 7.31 (RSE 4.8%)
    lcl_study015 <- log(6.21); label("Clearance CL, Study D9615C00015 (L/h)") # Table 3 'CL for study D9615C00015 (L/h)' 6.21 (RSE 6.3%)
    lvc <- log(9.86); label("Central volume of distribution V (L)") # Table 3 'V (L)' 9.86 (RSE 4.0%)
    lq <- log(15.81); label("Intercompartmental clearance Q (L/h)") # Table 3 'Q (L/h)' 15.81 (RSE 5.9%)
    lvp <- log(13.82); label("Peripheral volume of distribution VP (L)") # Table 3 'VP (L)' 13.82 (RSE 10.4%)

    # Between-subject variability (Table 3 'IIV % CV'; variance = (CV/100)^2,
    # the convention that reproduces the Table 7 prediction intervals)
    etalcl ~ 0.0784 # Table 3 IIV CL 28% (RSE 32%), 'SAME' for both studies; 0.28^2
    etalvc ~ 0.09 # Table 3 IIV V 30% (RSE 23%); 0.30^2
    etalq ~ 0.1521 # Table 3 IIV Q 39% (RSE 49%); 0.39^2
    etalvp ~ 0.7225 # Table 3 IIV VP 85% (RSE 39%); 0.85^2

    # Between-occasion variability on CL (Table 3 'IOV % CV', Study D9615C00015 row)
    etaiov_lcl ~ 0.0484 | OCC # Table 3 IOV CL 22% (RSE 37%); 0.22^2

    # Proportional residual error per study (Table 3)
    propSd_Cc_study004 <- 0.0985; label("Proportional residual error, Study D961DC00004 (fraction)") # Table 3 'Proportional residual error (%) - for study D961DC00004' 9.85 (RSE 4.8%)
    propSd_Cc_study015 <- 0.175; label("Proportional residual error, Study D9615C00015 (fraction)") # Table 3 '- for study D9615C00015' 17.5 (RSE 9.3%)
  })
  model({
    # Study-specific typical CL; the IOV term enters only for D9615C00015
    lcl_study <- lcl_study004 * (1 - STUDY_D9615C00015) + lcl_study015 * STUDY_D9615C00015
    cl <- exp(lcl_study + etalcl + etaiov_lcl * STUDY_D9615C00015)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L -> umol/L with the esomeprazole parent molecular weight 345.4 g/mol
    # (review label section 11)
    Cc <- central / vc * 1000 / 345.4

    propSd <- propSd_Cc_study004 * (1 - STUDY_D9615C00015) + propSd_Cc_study015 * STUDY_D9615C00015
    Cc ~ prop(propSd)
  })
}
