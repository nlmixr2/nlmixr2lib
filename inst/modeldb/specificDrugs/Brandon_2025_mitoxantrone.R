Brandon_2025_mitoxantrone <- function() {
  description <- "Two-compartment intravenous population PK model for mitoxantrone in children with acute myeloid leukaemia (Brandon 2025, PAGE 33 poster), fitted by SAEM with the M3 method for below-LLOQ data to 44 patients aged 0.9-17 years receiving 1-h infusions of 12 mg/m2/day or 0.4 mg/kg/day for 3-4 days. CL and Q carry a fixed body-weight allometric exponent of 0.75 and Vc and Vp a fixed exponent of 1, referenced to the population median weight of 27.5 kg; Vc is fixed to the literature value of 23.2 L. Interindividual variability on CL and Vp; combined additive (fixed at 2.5 ng/mL) and proportional residual error. An earlier fit than the published Brandon 2026 model of the same cohort."
  reference <- "Brandon A, Huisman-Siebinga H, Barnett S, Ogungbenro K, Huitema A, Veal G. Population pharmacokinetics of mitoxantrone in children with cancer. PAGE 33 (2025) Abstr 11355 [www.page-meeting.org/?abstract=11355]."
  vignette <- "Brandon_2025_mitoxantrone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "mitoxantrone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mitoxantrone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "The only covariate in the final model. Fixed allometric scaling with exponent 0.75 on CL and Q and 1 on Vc and Vp (poster table rows 'WT effect on CL Q' = 0.75 fixed and 'WT effect on V1 V2' = 1 fixed), referenced to the population median body weight of 27.5 kg (abstract Results: 'scaled to the population median body weight of 27.5 kg'; the poster does not restate the reference weight).",
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    age_range = "0.9-17 years",
    weight_median = "27.5 kg",
    race_ethnicity = "Not reported",
    disease_state = "Paediatric acute myeloid leukaemia (phase III clinical trial pharmacology sub-study)",
    dose_range = "Mitoxantrone 12 mg/m2/day (41 patients) or, for children under 12 months, at or under 10 kg, or below 0.5 m2 body surface area, 0.4 mg/kg/day (3 patients), as an approximately 1-h intravenous infusion once daily for 3-4 days.",
    n_observations = "313 plasma samples per the abstract, more than 40% below the assay LLOQ (handled by the M3 method). The poster does not restate the sample count behind its updated parameter table.",
    samples_plasma = "0-24 h after the first infusion, and 48 and 72 h after the end of the final day's infusion.",
    notes = "Abstract Methods and poster Methods. Weight range, sex distribution and other demographics are not reported in the abstract or the poster. Estimation in NONMEM 7.5 by SAEM; NPDE extended to below-LLOQ data for evaluation."
  )

  ini({
    # Structural disposition: poster table 'Mitoxantrone PK final parameter
    # estimates'. The abstract prints an earlier set (CL 37.1 L/h, Q 29.1 L/h,
    # V2 118 L); the poster's updated, complete table is used here (see the
    # vignette Errata).
    lcl <- log(34.9); label("Clearance at the reference body weight of 27.5 kg (L/h)")                        # Poster table: CL = 34.9 L/h, RSE 9.95%
    lq <- log(30.6); label("Intercompartmental clearance at the reference body weight of 27.5 kg (L/h)")      # Poster table: Q = 30.6 L/h, RSE 19.5%
    lvp <- log(133); label("Peripheral volume of distribution at the reference body weight of 27.5 kg (L)")   # Poster table: V2 = 133 L, RSE 26.8%
    lvc <- fixed(log(23.2)); label("Central volume of distribution at the reference body weight of 27.5 kg, a literature value (L)")  # Poster table: V1 = 23.2 L fixed; abstract: 'V1 was fixed to an existing literature value (23.2 L)'

    # Allometric exponents, fixed; each is shared by a clearance pair and a
    # volume pair, hence the shared-exponent names.
    cov_wt_cl_q <- fixed(0.75); label("Shared allometric exponent on CL and Q (unitless)")   # Poster table: 'WT effect on CL Q' = 0.75 fixed
    cov_wt_vc_vp <- fixed(1); label("Shared allometric exponent on Vc and Vp (unitless)")    # Poster table: 'WT effect on V1 V2' = 1 fixed

    # Interindividual variability, printed as CV% only and without a
    # covariance term, so a diagonal omega. Converted to log-normal variances
    # with the exact relation omega^2 = log(CV^2 + 1).
    etalcl ~ 0.2176  # Poster table: 'IIV CL' 49.3% CV (shrinkage 16.45%, RSE 31.3%); log(0.493^2 + 1) = 0.2176
    etalvp ~ 1.1322  # Poster table: 'IIV V2' 145% CV (shrinkage 30.95%, RSE 53.1%); log(1.45^2 + 1) = 1.1322

    # Combined additive + proportional residual error on the ng/mL scale.
    propSd <- 0.377; label("Proportional residual error (fraction)")                                # Poster table: proportional error = 0.377, RSE 6.76%
    addSd <- fixed(2.5); label("Additive residual error, half the assay LLOQ (ng/mL)")   # Poster table: additive error = 2.5 fixed; abstract: 'additive error fixed to 2.5 ng/mL, reflecting 50% of the assay LLOQ'
  })

  model({
    # Fixed allometric scaling to the 27.5 kg population median; IIV on CL
    # and Vp only.
    cl <- exp(lcl + etalcl) * (WT / 27.5)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 27.5)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 27.5)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 27.5)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous infusion into the central compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Amount in mg over volume in L gives mg/L; x 1000 gives ng/mL.
    Cc <- (central / vc) * 1000

    Cc ~ add(addSd) + prop(propSd)
  })
}
