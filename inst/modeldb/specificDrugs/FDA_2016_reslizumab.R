FDA_2016_reslizumab <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous reslizumab (zero-order",
    "infusion input, first-order elimination) in healthy volunteers and in",
    "patients with asthma or nasal polyposis aged 12-77 years (8 studies,",
    "n = 804), with power body-weight effects on CL and Vc centred on 73 kg, a",
    "correlated 4 x 4 inter-individual variability block on CL, Vc, Q and Vp,",
    "and a log-scale residual error stratified by sampling design and study",
    "phase (full profile, phase 2 sparse, phase 3). Sponsor (Teva) final model",
    "run369, Report CP-11-006, as printed in FDA BLA 761033 Clinical",
    "Pharmacology Review Table 9."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab, add-on maintenance treatment of severe asthma with",
    "an eosinophilic phenotype; applicant Teva). Reference ID 3861614; signed",
    "2015-12-16/17; approval 2016-03-23. Section 4.2 Appendix -",
    "Pharmacometrics Review, Section 2.1, Table 9 (sponsor Report CP-11-006,",
    "page 9). URL:",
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
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL (exponent 0.561) and Vc (exponent 0.606) centred on",
        "73 kg, the median body weight of the PK analysis population (Review",
        "Section 2.1, p. 96). 5th / 95th percentiles 52 / 110 kg."
      ),
      source_name = "WT"
    ),
    SAMPLE_INTENSIVE = list(
      description = "1 = observation from a full-profile (intensively sampled) PK study, 0 = sparse sample",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse sample; the phase is then read from STUDY_PHASE3)",
      notes = paste(
        "Selects the 'RV (log scale, full-profile)' residual SD of Table 9.",
        "Residual error only; no effect on any structural parameter."
      ),
      source_name = "full-profile stratum of the Table 9 residual error"
    ),
    STUDY_PHASE3 = list(
      description = "1 = record from a phase 3 study (3081 or 3082), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with SAMPLE_INTENSIVE = 0 this selects the phase 2 sparse residual SD)",
      notes = paste(
        "Selects the 'RV (log scale, Phase 3)' residual SD of Table 9 for a",
        "sparse sample. Residual error only."
      ),
      source_name = "Phase 3 stratum of the Table 9 residual error"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested and not retained (Review Section 2.1: age, sex, race, renal and hepatic function, concomitant leukotriene antagonists or corticosteroids 'were all not found to be significant sources of IIV')."
    ),
    SEXF = list(
      description = "Sex; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Tested and not retained (Review Sections 1.1.2 and 2.1)."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positive",
      units = "(binary)",
      type = "binary",
      notes = "Review Section 2.1: 'the presence of circulating anti-drug antibodies did not significantly alter the disposition of reslizumab'."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 804L,
    n_studies = 8L,
    n_observations = "10314 serum reslizumab concentrations",
    age_range = "12-77 years",
    weight_median = "73 kg",
    weight_range = "5th-95th percentile 52-110 kg",
    disease_state = "130 healthy volunteers, 16 patients with nasal polyposis and 658 patients with asthma",
    dose_range = "Single and multiple intravenous doses; 0.03-3 mg/kg, including 0.3, 1, 2 and 3 mg/kg every 4 weeks",
    regions = "Global, including Japanese subjects from Studies 1102 and 1107",
    notes = paste(
      "Studies 350, 290, 10, 3081, 3082, 1102, 1107 and 1942 (Review Section",
      "1.1.1, dataset ph123pk3). An operational limit of quantitation of 420",
      "ng/mL was applied to Studies 1102, 1107, 3081 and 3082. Fitted by the",
      "sponsor (Teva) in NONMEM; the FDA reviewer re-ran the final model and",
      "reproduced the estimates (Review Table 16)."
    )
  )

  ini({
    # Structural parameters for a 73 kg subject. Table 9 (Review p. 97 / PDF
    # p. 94) reports CL and Q in mL/h and the volumes in mL; they are
    # converted here to L/h and L so that mg / L = ug/mL.
    lcl <- log(0.00716); label("Clearance CL for a 73 kg subject (L/h)") # Table 9 'CL: clearance (mL/h)' 7.16 (%SEM 1.36) -> 0.00716 L/h
    lvc <- log(3.130); label("Central volume Vc for a 73 kg subject (L)") # Table 9 'Vc: central volume of distribution (mL)' 3130 (%SEM 1.18)
    lq <- log(0.0100); label("Intercompartmental clearance Q (L/h)") # Table 9 'Q: distributional clearance (mL/h)' 10.0 (%SEM 7.51)
    lvp <- log(2.050); label("Peripheral volume Vp (L)") # Table 9 'Vp: peripheral volume of distribution (mL)' 2050 (%SEM 3.35)
    cov_wt_cl <- 0.561; label("Power exponent of WT/73 on CL (unitless)") # Table 9 'Power for weight on CL' 0.561 (%SEM 8.15)
    cov_wt_vc <- 0.606; label("Power exponent of WT/73 on Vc (unitless)") # Table 9 'Power for weight on Vc' 0.606 (%SEM 9.28)

    # Inter-individual variability. Table 9 prints the diagonal as %CV and
    # five covariances on the eta scale. The %CV values are converted with
    # omega^2 = log(1 + CV^2); the printed covariances are used as they are.
    # cov(IIV in Q, IIV in Vc) is not printed and is taken as 0.
    # Diagonal: CL 33.3% -> 0.1052; Vc 26.0% -> 0.06541; Q 97.2% -> 0.6651;
    # Vp 54.8% -> 0.2626.
    etalcl + etalvc + etalq + etalvp ~ c(
      0.1052,
      0.0410, 0.06541,
      0.138, 0, 0.6651,
      0.129, 0.0332, 0.382, 0.2626
    ) # Table 9 '33.3 %CV', '26.0 %CV', '97.2 %CV', '54.8 %CV'; cov(CL,Vc) 0.0410, cov(Vp,Vc) 0.0332, cov(Vp,CL) 0.129, cov(Q,CL) 0.138, cov(Q,Vp) 0.382

    # Log-scale residual error; Table 9 prints the variance and the SD.
    expSd_Cc_intensive <- 0.199; label("Log-scale residual SD, full-profile PK data (unitless)") # Table 9 'RV (log scale, full-profile)' 0.0398 (0.199 SD)
    expSd_Cc_phase2 <- 0.581; label("Log-scale residual SD, phase 2 sparse PK data (unitless)") # Table 9 'RV (log scale, Phase 2 sparse)' 0.337 (0.581 SD)
    expSd_Cc_phase3 <- 0.327; label("Log-scale residual SD, phase 3 PK data (unitless)") # Table 9 'RV (log scale, Phase 3)' 0.107 (0.327 SD)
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

    expSd <- SAMPLE_INTENSIVE * expSd_Cc_intensive +
      (1 - SAMPLE_INTENSIVE) * (STUDY_PHASE3 * expSd_Cc_phase3 +
        (1 - STUDY_PHASE3) * expSd_Cc_phase2)
    Cc ~ lnorm(expSd)
  })
}
