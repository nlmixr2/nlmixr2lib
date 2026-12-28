FDA_2011_ixabepilone <- function() {
  description <- "Two-compartment IV-infusion population PK model for ixabepilone in 16 children and adolescents (2-18 years) with refractory solid tumours from the phase 1 trial CTEP-5425 (sponsor Bristol-Myers Squibb final model, as summarised in the FDA pediatric pharmacometric review of NDA 22-065 S-006, 2011). Linear elimination; clearance scales with body surface area by an estimated power (reference 1.23 m^2); log-normal IIV on CL, VC, Q and VP; proportional residual error."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Ixempra (ixabepilone) for injection, NDA 22-065 Supplement 006",
    "(SDN 080, 082 and 085; Bristol-Myers Squibb): Office of Clinical",
    "Pharmacology Pharmacometric Review (Pediatric Exclusivity / BPCA),",
    "Zirkelbach JF, Garnett C, Liu Q; signed 2011-09-19, action date 2011-10-18.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22065_ixabepilone_clinpharm_BPCA.pdf"
  )
  vignette <- "FDA_2011_ixabepilone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL, CL = CL_TV * (BSA / 1.23)^CL_BSA (review",
        "Section 4.1.6 equation, page 13). The reference 1.23 m^2 is the",
        "approximate median of the PPK dataset (Table 3: median 1.23,",
        "range 0.5-2.16 m^2). The review does not say which BSA formula",
        "was used or whether BSA was baseline or time-varying; the cohort",
        "was sampled over one cycle, so baseline BSA is the natural input."
      ),
      source_name = "BSA"
    )
  )

  compartmentData <- list(
    central = list(analyte = "ixabepilone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ixabepilone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "2-18 years",
    age_median = "12 years (mean 11, SD 5)",
    weight_range = "11.7-95.8 kg",
    weight_median = "37.2 kg (mean 41.3, SD 23.4)",
    bsa_range = "0.5-2.16 m^2 (median 1.23, mean 1.24, SD 0.48)",
    sex_female_pct = 43.75,
    race_ethnicity = "Not reported in the review",
    disease_state = paste(
      "Children and adolescents with refractory solid tumours",
      "(rhabdomyosarcoma and other soft-tissue sarcomas, Ewing's sarcoma,",
      "osteosarcoma, neuroblastoma, Wilms' tumour, primary brain tumours)."
    ),
    dose_range = paste(
      "3, 4.5, 6, 8 or 10 mg/m^2/day as a 1-hour IV infusion on days 1-5",
      "of a 21-day cycle (QD x 5, every 21 days); MTD 8 mg/m^2/day."
    ),
    regions = "United States (NCI CTEP protocol)",
    n_concentrations = 294L,
    notes = paste(
      "Phase 1 dose-escalation trial CTEP-5425; 16 of 21 enrolled",
      "patients had PK data (review Table 2). Baseline demographics from",
      "review Table 3. Dense sampling after the first cycle-1 dose",
      "(pre-dose, 0.5, 1 [end of infusion], 1.25, 1.5, 1.75, 2, 3, 4, 6, 8,",
      "10-12 and 24 h), trough and peak on doses 2-5, and 24 h and 48 h",
      "after dose 5. Nominal doses and times were used in the analysis.",
      "Fitted by the sponsor in NONMEM 6.2.0; LC-MS/MS assay LLOQ 2 ng/mL."
    )
  )

  ini({
    # Structural parameters: sponsor final PPK model, review Table 6
    # (page 15; identical to the summary Table 1, page 2). Reference
    # subject BSA = 1.23 m^2.
    lcl <- log(22.1); label("Clearance at BSA = 1.23 m^2 (L/h)") # Table 6 'CL [L/h]' = 22.1 (RSE 10.5%)
    lvc <- log(18.3); label("Central volume of distribution (L)") # Table 6 'VC [L]' = 18.3 (RSE 31.2%)
    lq <- log(79.0); label("Intercompartmental clearance (L/h)") # Table 6 'Q [L/h]' = 79.0 (RSE 20.9%)
    lvp <- log(432); label("Peripheral volume of distribution (L)") # Table 6 'VP [L]' = 432 (RSE 30.1%)

    # Covariate effect: power of BSA/1.23 on CL (Section 4.1.6 equation, page 13)
    cov_bsa_cl <- 1.01; label("Power exponent of BSA/1.23 on CL (unitless)") # Table 6 'CL~BSA' = 1.01 (RSE 20.5%)

    # IIV: log-normal, diagonal; Table 6 prints variance (SD).
    etalcl ~ 0.127 # Table 6 'omega2 CL' = 0.127 (SD 0.356)
    etalvc ~ 0.219 # Table 6 'omega2 VC' = 0.219 (SD 0.468)
    etalq ~ 0.427 # Table 6 'omega2 Q' = 0.427 (SD 0.653)
    etalvp ~ 0.364 # Table 6 'omega2 VP' = 0.364 (SD 0.603)

    # Residual error: Table 6 prints only a proportional term, read as an SD
    # (see the vignette, Assumptions and deviations).
    propSd <- 0.363; label("Proportional residual error (fraction)") # Table 6 'Proportional error [-]' = 0.363 (RSE 10.7%)
  })

  model({
    cl <- exp(lcl + etalcl) * (BSA / 1.23)^cov_bsa_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L; x 1000 gives ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
