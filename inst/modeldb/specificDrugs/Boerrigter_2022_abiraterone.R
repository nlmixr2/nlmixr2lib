Boerrigter_2022_abiraterone <- function() {
  description <- "Two-compartment population PK model for oral abiraterone (administered as abiraterone acetate) in men with metastatic castration-resistant prostate cancer (Boerrigter 2022): first-order absorption through two transit compartments between depot and central (single transit rate constant ktr), linear elimination, binary food effect (continental/light breakfast) increasing relative bioavailability (+85%) and transit rate (+86%), log-normal IIV on CL/F, Vc/F, and ktr, log-normal intra-individual (inter-occasion) variability on relative bioavailability across occasions, and proportional residual error."
  reference <- paste(
    "Boerrigter E, Benoist GE, Overbeek JK, Donders R, Mehra N, van Oort IM,",
    "ter Heine R, van Erp NP. The effect of chemotherapy on the",
    "exposure-response relation of abiraterone in metastatic",
    "castration-resistant prostate cancer. Br J Clin Pharmacol.",
    "2022;88(3):1170-1178. doi:10.1111/bcp.15057. PMC9293353.",
    "Structural model and final re-estimated parameters from Supporting",
    "Information DATA S1 and Table S1 (starting from the Stuyckens et al.",
    "2014 Clin Pharmacokinet 53:1149-1160 abiraterone popPK structure).",
    sep = " "
  )
  vignette <- "Boerrigter_2022_abiraterone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FED = list(
      description = "Fed state at dosing (1 = taken with a continental/light breakfast, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Time-varying across occasions (in the SNACK crossover trial, patients",
        "received 1000 mg once daily fasted and 500 mg once daily with a",
        "continental breakfast; ANDROPS and OPTIMUM patients were instructed",
        "to take abiraterone acetate fasted). Multiplies relative",
        "bioavailability by 1.85 and absorption transit rate ktr by 1.86",
        "when FED = 1 (Supporting Information DATA S1 and Table S1)."
      ),
      source_name = "food"
    ),
    OCC = list(
      description = "Integer pharmacokinetic occasion index (1-4) for intra-individual variability on relative bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a (occasion index; OCC = 1..4 selects equal-variance occasion random effects, OCC = 0 sets occasion deviation to zero)",
      notes = paste(
        "Boerrigter 2022 Table S1 reports log-normal intra-individual",
        "(inter-occasion) variability of 66.2% CV on relative bioavailability",
        "without specifying a maximum occasion count (SNACK had 2 crossover",
        "periods, OPTIMUM sampled at months 1, 3, and 6, and ANDROPS had",
        "routine outpatient visits averaging ~3.6 samples/patient). Four",
        "equal-variance occasion slots (OCC = 1..4, NONMEM $OMEGA BLOCK(1)",
        "SAME) are encoded via occasion indicators so single-occasion",
        "(OCC = 1) and multi-occasion (OCC = 1..4) simulations both draw",
        "independent subject-occasion bioavailabilities without rxode2",
        "single-level nesting errors."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "abiraterone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "abiraterone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "abiraterone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "abiraterone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "abiraterone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 103L,
    n_studies = 3L,
    n_observations = 632L,
    age_range = "IQR 65-76 years (exposure-response subset, n = 98)",
    age_median = "70 years (exposure-response subset, n = 98)",
    bmi_median = "27 kg/m^2 (IQR 25-30; exposure-response subset, n = 98)",
    sex_female_pct = 0,
    race_ethnicity = "Not reported (Dutch centres)",
    disease_state = paste(
      "Men with metastatic castration-resistant prostate cancer (mCRPC):",
      "103 patients with 632 PK samples in the popPK model (Figure 1,",
      "Results); 98 mCRPC patients (78 pre-chemotherapy, 20 post-chemotherapy)",
      "with 487 PK samples in the exposure-response subset (Table 1)."
    ),
    dose_range = paste(
      "Abiraterone acetate 1000 mg orally once daily fasted (standard);",
      "500 mg once daily with a continental breakfast in the SNACK crossover",
      "arm; 2 ANDROPS patients received 500 mg or 750 mg once daily due to",
      "fatigue."
    ),
    regions = "Netherlands (6 centres across ANDROPS, OPTIMUM NCT02426333, and SNACK NCT02883166)",
    notes = paste(
      "Baseline demographics (age, BMI, PSA, LDH, ALP, bilirubin, albumin,",
      "eGFR, ALAT, ASAT, ECOG, Gleason score) are reported in Table 1 for",
      "the 98-patient exposure-response subset. Plasma abiraterone was",
      "quantified by LC-MS/MS (range 1-500 ng/mL = 0.001-0.500 mg/L);",
      "4 samples above HLOQ were excluded. Potent CYP3A4 inhibitors and",
      "inducers were excluded in OPTIMUM and SNACK. Estimated in NONMEM",
      "v7.4 (FOCE-I) with parameter precision via SIR in PsN v4.8.0."
    )
  )

  ini({
    # Structural PK parameters (Supporting Information Table S1, final model)
    lktr <- log(2.41); label("Absorption transit rate constant through two transit compartments (1/h)") # Table S1 'Absorption transit rate (h-1) through two transit compartments' = 2.41 (95% CI 1.82-3.41)
    lvc <- log(3854); label("Apparent central volume of distribution Vc/F (L)") # Table S1 'Central volume of distribution (L)' = 3854 (95% CI 2928-1979; upper CI typo in source)
    lvp <- log(14593); label("Apparent peripheral volume of distribution Vp/F (L)") # Table S1 'Peripheral volume of distribution (L)' = 14593 (95% CI 11409-19956)
    lq <- log(1031); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table S1 'Inter-compartmental clearance (L/h)' = 1031 (95% CI 840-1274)
    lcl <- log(1212); label("Apparent clearance CL/F (L/h)") # Table S1 'Clearance (L/h)' = 1212 (95% CI 1072-1376)
    lfdepot <- fixed(log(1)); label("Relative bioavailability fasted reference anchor (fraction)") # Supporting Information DATA S1; fasted relative bioavailability anchored at 1

    # Covariate effects: continental/light breakfast (Supporting Information Table S1)
    cov_fed_fdepot <- 1.85; label("Food effect multiplicative factor on relative bioavailability (unitless)") # Table S1 'Food effect on relative bioavailability (factor)' = 1.85 (95% CI 1.23-2.72)
    cov_fed_ktr <- 1.86; label("Food effect multiplicative factor on absorption transit rate (unitless)") # Table S1 'Food effect on absorption transit rate (factor)' = 1.86 (95% CI 1.49-2.31)

    # Inter-individual variability (Table S1; log-normal, omega^2 = log(CV^2 + 1))
    etalcl ~ 0.07188243 # Table S1 'Inter-individual variability in clearance (%)' = 27.3 (95% CI 19.8-36.2); log(0.273^2 + 1)
    etalvc ~ 0.07392774 # Table S1 'Inter-individual variability in central volume of distribution (%)' = 27.7 (95% CI 7.75-50.9); log(0.277^2 + 1)
    etalktr ~ 0.33696426 # Table S1 'Inter-individual variability in absorption transit rate (%)' = 63.3 (95% CI 43.2-93.7); log(0.633^2 + 1)

    # Intra-individual (inter-occasion) variability on relative bioavailability
    # (Table S1; log-normal, omega^2 = log(0.662^2 + 1), 4 equal-variance slots)
    etaiov_fdepot_1 ~ 0.36342293 # Table S1 'Intra-individual variability in relative bioavailability (%)' = 66.2 (95% CI 59.8-73.4); log(0.662^2 + 1)
    etaiov_fdepot_2 ~ fixed(0.36342293) # Shared IOV variance for occasion 2 (NONMEM SAME)
    etaiov_fdepot_3 ~ fixed(0.36342293) # Shared IOV variance for occasion 3 (NONMEM SAME)
    etaiov_fdepot_4 ~ fixed(0.36342293) # Shared IOV variance for occasion 4 (NONMEM SAME)

    # Residual error (Table S1; proportional)
    propSd <- 0.275; label("Proportional residual error SD (fraction)") # Table S1 'Residual error (%)' = 27.5 (95% CI 25.4-29.2)
  })

  model({
    # 1. Occasion-level random effect on relative bioavailability
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_fdepot <- oc1 * etaiov_fdepot_1 +
      oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 +
      oc4 * etaiov_fdepot_4

    # 2. Individual PK parameters
    ktr <- exp(lktr + etalktr) * (cov_fed_ktr^FED)
    fdepot <- exp(lfdepot + iov_fdepot) * (cov_fed_fdepot^FED)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system: depot -> transit1 -> transit2 -> central <-> peripheral1
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Relative bioavailability applied to oral depot
    f(depot) <- fdepot

    # 6. Plasma abiraterone concentration (mg/L) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
