FDA_2023_zanubrutinib <- function() {
  description <- "Two-compartment population PK model with sequential zero-order then first-order absorption for oral zanubrutinib in healthy volunteers and adults with B-cell malignancies (FDA NDA 213217-S007)"
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research.",
    "Multi-disciplinary Review and Evaluation: BRUKINSA (zanubrutinib),",
    "NDA 213217-S007 (SUPPL-7), approval date January 19, 2023.",
    "Section 17.3 / 8.17.1 Pharmacometric Review (Applicant PopPK Analysis, Tables 111-115, pp. 284-292).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/213217Orig1s007.pdf.",
    "Updated sponsor population PK analysis expanding Ou et al. (2021) Clin Transl Sci 14(2):764-772",
    "(doi:10.1111/cts.12948; modellib('Ou_2021_zanubrutinib')).",
    sep = " "
  )
  vignette <- "FDA_2023_zanubrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed). Enters CL/F as (AGE/67)^-0.463 and Vc/F as",
        "(AGE/67)^-0.788, normalized to the cohort median of 67 years",
        "(Table 112: median 67.0, range 19.0-90.0 years; p. 288 equations;",
        "Table 114 theta12 and theta13)."
      ),
      source_name = "Age"
    ),
    ALT = list(
      description = "Baseline serum alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed). Enters CL/F as (ALT/17)^-0.123, normalized",
        "to 17 U/L (Table 112: median 16.9, range 4.00-197 IU/L; p. 288",
        "equation; Table 114 theta11)."
      ),
      source_name = "ALT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator (1 = healthy volunteer, 0 = patient with a B-cell malignancy)",
      units = "(binary)",
      type = "binary",
      reference_category = "patient with a B-cell malignancy (DIS_HEALTHY = 0)",
      notes = paste(
        "The p. 288 equation writes CL/F = exp(4.57 + 0.478 * (PAT = Patient) + ...),",
        "and Table 114 prints exp(theta1 + theta10) = 155 L/h for patients and",
        "exp(theta1) = 96.4 L/h for healthy volunteers. Encoded here using the",
        "canonical DIS_HEALTHY indicator as the patient typical value (155 L/h)",
        "plus a log-ratio shift log(96.4 / 155) for DIS_HEALTHY = 1 (healthy",
        "volunteer). Patients include CLL/SLL, MCL, WM, and other B-cell",
        "malignancies (Table 113)."
      ),
      source_name = "PAT"
    ),
    OCC = list(
      description = "Occasion index for the between-occasion random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Two occasions inherited from the sponsor's prior zanubrutinib PopPK",
        "model (Ou 2021; FDA review p. 284 notes the structural model remained",
        "the same as previous submissions): OCC = 1 for records < 7 days after",
        "the first dose and OCC = 2 for records >= 7 days after the first dose.",
        "Selects the per-occasion IOV etas on CL/F and Vc/F (Table 114).",
        "A single-occasion simulation may use OCC = 1 throughout."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (Table 112: median 74.8, range 36.0-149 kg) via stepwise forward selection (p < 0.01) / backward elimination (p < 0.001) and not retained in the final model (p. 288)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table 113: 419/1291 female, 32.5%) and not retained in the final model (p. 288)."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race (White, Asian, Black, Other; Table 113) screened and not retained in the final model (p. 288)."
    ),
    CRCL_BASE = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Table 112: median 77.9, range 13.5-241 mL/min) and not retained in the final model (p. 288)."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened (Table 112: median 21.0, range 5.00-190 IU/L) and not retained in the final model (p. 288)."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Table 112: median 9.00, range 2.00-54.0 umol/L) and not retained in the final model (p. 288)."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton-pump inhibitor use",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table 113: 135/1291 yes, 10.5%) as acid-reducing agent and not retained in the final model (p. 288)."
    ),
    CONMED_H2RA = list(
      description = "Concomitant H2-receptor-antagonist use",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table 113: 40/1291 yes, 3.1%) as acid-reducing agent and not retained in the final model (p. 288)."
    ),
    TUMTP_MCL = list(
      description = "Mantle cell lymphoma tumor-type indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tumor type (TUMTP: MCL, CLL/SLL, WM, other B-cell malignancies; Table 113) screened and not retained in the final model (p. 288)."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "zanubrutinib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "zanubrutinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "zanubrutinib",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1291,
    n_studies = 11,
    n_observations = 6500,
    age_range = "19.0-90.0 years",
    age_median = "67.0 years (mean 65.1, SD 12.5)",
    weight_range = "36.0-149 kg",
    weight_median = "74.8 kg (mean 76.5, SD 16.9)",
    sex_female_pct = 32.5,
    race_ethnicity = c(White = 74.7, Asian = 18.4, Black = 2.3, Other = 1.9, Missing = 2.7),
    disease_state = paste(
      "90 healthy volunteers (7.0%) and 1,201 patients with B-cell",
      "malignancies (93.0%): CLL/SLL 795 (61.6%), Waldenstrom's",
      "macroglobulinemia 195 (15.1%), mantle cell lymphoma 70 (5.4%),",
      "other B-cell malignancies 141 (10.9%)"
    ),
    dose_range = "20-480 mg orally (mostly 160 mg BID or 320 mg QD across Phase 1-3 studies)",
    hepatic_function = "baseline ALT median 16.9 IU/L (range 4.00-197); AST median 21.0 IU/L (5.00-190); total bilirubin median 9.00 umol/L (2.00-54.0)",
    renal_function = "baseline CrCL median 77.9 mL/min (range 13.5-241); serum creatinine median 83.0 umol/L (35.4-278)",
    co_medication = "proton-pump inhibitors 10.5% (135/1291), H2-receptor antagonists 3.1% (40/1291)",
    regions = "global Phase 1-3 program (studies BGB-3111-103, 104, 105, 106, 205, 206, 1002, AU-003, 302, 304, 305)",
    notes = paste(
      "Demographics from Tables 112-113 and study list from Table 111 of FDA",
      "NDA 213217-S007 Multi-disciplinary Review (pp. 284-288). Expands the",
      "9-study, 632-subject Ou 2021 dataset by adding Phase 3 CLL/SLL studies",
      "BGB-3111-304 (SEQUOIA, n=389) and BGB-3111-305 (ALPINE, n=271)."
    )
  )

  ini({
    # Structural parameters (Table 114, p. 290, final PopPK model estimates).
    # Typical values are for a patient with a B-cell malignancy, ALT = 17 U/L,
    # and Age = 67 years (p. 289 text; Table 115, p. 291).
    lcl <- log(155); label("Apparent oral clearance CL/F, patient (L/h)")                    # Table 114, p. 290, 'exp(theta1+theta10) Apparent oral clearance, CL/F (L/hr), Patient' = 155 (19.5% RSE)
    lvc <- log(73.6); label("Apparent central volume Vc/F (L)")                              # Table 114, p. 290, 'exp(theta2) Apparent central volume, Vc/F (L)' = 73.6 (0.819% RSE)
    lq <- log(15.5); label("Apparent intercompartmental clearance Q/F (L/h)")                # Table 114, p. 290, 'exp(theta3) Apparent inter-compartmental clearance, Q/F (L/hr)' = 15.5 (2.67% RSE)
    lvp <- log(472); label("Apparent peripheral volume Vp/F (L)")                            # Table 114, p. 290, 'exp(theta4) Apparent peripheral volume, Vp/F (L)' = 472 (9.48% RSE)
    lka <- log(0.477); label("First-order absorption rate constant ka (1/h)")                # Table 114, p. 290, 'exp(theta5) Absorption rate constant, ka (hr-1)' = 0.477 (1.59% RSE)
    ld1 <- log(1.26); label("Duration of zero-order input into depot D1 (h)")                # Table 114, p. 290, 'exp(theta6) Duration, D1 (hr)' = 1.26 (1.32% RSE)

    # Covariate effects on CL/F and Vc/F (p. 288 equations; Table 114, p. 290).
    cov_dis_healthy_cl <- log(96.4 / 155); label("Log-ratio of CL/F in healthy volunteers vs patients (unitless)") # Table 114, p. 290, 'exp(theta1) CL/F HV' = 96.4 vs 155; p. 288 eq +0.478 for Patient
    cov_alt_cl <- -0.123; label("Power exponent on (ALT/17) for CL/F (unitless)")              # Table 114, p. 290, 'theta11 Influence of ALT on CL/F' = -0.123 (1.34% RSE)
    cov_age_cl <- -0.463; label("Power exponent on (AGE/67) for CL/F (unitless)")              # Table 114, p. 290, 'theta12 Influence of age on CL/F' = -0.463 (0.302% RSE)
    cov_age_vc <- -0.788; label("Power exponent on (AGE/67) for Vc/F (unitless)")              # Table 114, p. 290, 'theta13 Influence of age on Vc/F' = -0.788 (0.0482% RSE)

    # IIV (Table 114, p. 290). Variances recovered as (CV/100)^2 to match the
    # sponsor's NONMEM reporting convention established in Ou 2021 (where the
    # printed CL/F-Vc/F covariance proved CV% = 100 * sqrt(omega^2)).
    etalcl + etalvc ~ c(0.1369, 0.147, 0.3036)                                               # Table 114, p. 290, IIV CL/F 37.0% (0.370^2), 'Covariance (CL/F,Vc/F)' = 0.147, IIV Vc/F 55.1% (0.551^2)
    etalq ~ 1.5129                                                                           # Table 114, p. 290, IIV Q/F 123% (1.23^2)
    etalvp ~ 0.49                                                                            # Table 114, p. 290, IIV Vp/F 70.0% (0.700^2)
    etald1 ~ 0.3047                                                                          # Table 114, p. 290, IIV D1 55.2% (0.552^2)

    # IOV on CL/F and Vc/F across two occasions (Table 114, p. 290; NONMEM
    # $OMEGA BLOCK(1) SAME convention shared across occasions 1 and 2).
    etaiov_cl_1 ~ 0.1136                                                                     # Table 114, p. 290, IOV CL/F 33.7% (0.337^2)
    etaiov_cl_2 ~ fixed(0.1136)                                                              # same variance as occasion 1 (SAME)
    etaiov_vc_1 ~ 0.3807                                                                     # Table 114, p. 290, IOV Vc/F 61.7% (0.617^2)
    etaiov_vc_2 ~ fixed(0.3807)                                                              # same variance as occasion 1 (SAME)

    # Residual error switched on time after the previous dose (TFDS) at 5 h
    # (Table 114, p. 290; structure carried from Ou 2021): additive only for
    # TFDS < 5 h, combined additive + proportional for TFDS >= 5 h.
    addSd_Cc_early <- 72.4; label("Additive residual error SD, TFDS < 5 h (ng/mL)")          # Table 114, p. 290, 'theta9 Additive residual error (ng/mL, TFDS<5 hr)' = 72.4 (0.659% RSE)
    addSd_Cc_late <- 0.730; label("Additive residual error SD, TFDS >= 5 h (ng/mL)")         # Table 114, p. 290, 'theta7 Additive residual error (ng/mL, TFDS>=5 hr)' = 0.730 (2.33% RSE)
    propSd_Cc_late <- 0.456; label("Proportional residual error SD, TFDS >= 5 h (fraction)") # Table 114, p. 290, 'theta8 Proportional residual error (%)' = 45.6 (0.664% RSE)
  })

  model({
    # 1. Occasion indicators (OCC = 1: < 7 days, OCC = 2: >= 7 days).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2

    # 2. Individual parameters (p. 288 equations):
    #   CL/F = exp(4.57 + 0.478 * (PAT = Patient) - 0.123 * ln(ALT/17) - 0.463 * ln(Age/67) + eta)
    #   Vc/F = exp(4.30 - 0.788 * ln(Age/67) + eta)
    cl <- exp(lcl + cov_dis_healthy_cl * DIS_HEALTHY + cov_alt_cl * log(ALT / 17) + cov_age_cl * log(AGE / 67) + etalcl + iov_cl)
    vc <- exp(lvc + cov_age_vc * log(AGE / 67) + etalvc + iov_vc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka)
    d1 <- exp(ld1 + etald1)

    # 3. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODEs (two-compartment model with sequential zero-order then
    #    first-order absorption). Dose records need rate = -2 so that
    #    dur(depot) is honoured.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    dur(depot) <- d1

    # 5. Observation and error. Dose in mg and volume in L give mg/L; x 1000
    #    converts to ng/mL (assay units).
    Cc <- 1000 * central / vc

    # Time-dependent residual error: additive only before 5 h after the
    # previous dose, combined additive + proportional from 5 h onward.
    tfds <- tad()
    late <- tfds >= 5
    addSdTad <- addSd_Cc_early * (1 - late) + addSd_Cc_late * late
    propSdTad <- propSd_Cc_late * late
    Cc ~ add(addSdTad) + prop(propSdTad)
  })
}
