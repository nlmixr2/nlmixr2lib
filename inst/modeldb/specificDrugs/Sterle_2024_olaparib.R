Sterle_2024_olaparib <- function() {
  description <- "Population PK model of oral olaparib in adults (mostly women with BRCA1/2-mutated or HRD-positive ovarian cancer) followed by routine therapeutic drug monitoring (Sterle 2024). One-compartment model with first-order elimination and distinct first-order absorption rate constants for the tablet (depot) and capsule (depot2) formulations; apparent clearance decreases with age (power model centred on the median age of 64.5 years). Log-normal IIV on CL/F and V/F; proportional residual error."
  reference <- paste(
    "Sterle M, Puszkiel A, Burlot C, Pereira E, Bellesoeur A, De Percin S, Beinse G, Fumet JD,",
    "Favier L, Niogret J, Blanchet B, Royer B, Bengrine-Lefevre L, Schmitt A. (2024).",
    "Improving olaparib exposure to optimize adverse effects management.",
    "Therapeutic Advances in Medical Oncology 16:17588359241248328.",
    "doi:10.1177/17588359241248328.",
    sep = " "
  )
  vignette <- "Sterle_2024_olaparib"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  # Unit notes. Table 2 gives CL/F in L/h, V/F in L and both ka values in 1/h.
  # Doses are in mg, so central / vc is in mg/L (= ug/mL). The paper reports
  # concentrations in ng/mL; multiply Cc by 1000 to compare.

  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "olaparib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olaparib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age at olaparib initiation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on the popPK-cohort median 64.5 years (Table 1; Supplemental Material 5 equation Param_i = Param_pop * (Cov_i / Cov_median)^beta; Table 2 row 'beta Cl-logt(Age)' = -0.957, Monolix log-transformed covariate). Missing continuous covariates were imputed with the cohort median (Supplemental Material 5).",
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the popPK parameters (Supplemental Material 4) and not retained. Table 1 median 56 (43-84) kg, missing for 67.4% of patients.",
      source_name = "Weight"
    ),
    CREAT = list(
      description = "Serum creatinine at olaparib initiation",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Supplemental Material 4) and not retained. Table 1 median 64 (38-125.7) umol/L.",
      source_name = "Creatinine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 86L,
    n_studies = 1L,
    age_range = "28-89 years (median 64.5)",
    weight_range = "43-84 kg (median 56; missing for 58 of 86 patients)",
    sex_female_pct = 94.2,
    disease_state = "Patients treated with olaparib in routine care for BRCA1/2-mutated (93%) or HRD-positive/BRCA-wild-type (7%) cancers: ovarian (77.9%), breast (8.3%), prostate (2.3%), pancreatic (1.1%), other or unknown (10.4%).",
    dose_range = "Oral olaparib, tablets (62 patients, 72%) or capsules (24 patients, 28%), at the dose prescribed in routine care (labelled regimens 300 mg twice daily for tablets and 400 mg twice daily for capsules).",
    regions = "France (Georges-Francois Leclerc Centre, Dijon, and hospitals in the Paris area)",
    observations = "198 olaparib plasma concentrations from 86 patients (44 with one sample, 19 with two, 6 with three, 17 with four or more), 0.1-13.3 h after the last dose; mean 3750 ng/mL (SD 2870); no sample below the 170 ng/mL LLOQ.",
    notes = "Retrospective therapeutic-drug-monitoring cohort, March 2015 to December 2021 (Table 1, Supplemental Material 4). Estimated with SAEM in Monolix 2023R1."
  )

  ini({
    # ---- Table 2, 'Final model' columns ----
    lka <- log(1.17); label("First-order absorption rate constant, tablet formulation (1/h)") # Table 2: Ka tablet pop = 1.17 /h (RSE 9.76%)
    lka_depot2 <- log(0.598); label("First-order absorption rate constant, capsule formulation (1/h)") # Table 2: Ka capsule pop = 0.598 /h (RSE 17%)
    lcl <- log(5.95); label("Apparent clearance CL/F at age 64.5 years (L/h)") # Table 2: Cl/Fpop = 5.95 L/h (RSE 5.63%)
    lvc <- log(49.8); label("Apparent volume of distribution V/F (L)") # Table 2: V/Fpop = 49.8 L (RSE 11.3%)
    cov_age_cl <- -0.957; label("Exponent of the (AGE / 64.5 years) power effect on CL/F (unitless)") # Table 2: 'beta Cl-logt(Age)' = -0.957 (RSE 26.3%)

    # Log-normal IIV (Methods: Param_i = Param_pop * exp(eta)); Table 2 gives
    # CV% = sqrt(exp(omega^2) - 1), so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.404^2) # Table 2: IIV CL = 40.4% CV (RSE 13.4%)
    etalvc ~ log(1 + 0.25^2) # Table 2: IIV V = 25% CV (RSE 52.8%)

    propSd <- 0.404; label("Proportional residual error (fraction)") # Table 2: B proportional error = 0.404 (RSE 7.08%)
  })

  model({
    ka <- exp(lka)
    ka_depot2 <- exp(lka_depot2)
    cl <- exp(lcl + etalcl) * (AGE / 64.5)^cov_age_cl
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # Figure 1: tablets and capsules enter central through their own
    # first-order absorption processes.
    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
