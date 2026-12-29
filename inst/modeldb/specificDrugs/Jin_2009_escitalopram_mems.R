Jin_2009_escitalopram_mems <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral escitalopram in adults with major depression, fitted to the 10-day MEMS-recorded dosing history before each sample with absorption rate estimated (Jin 2009, MEMS-input model)"
  reference <- paste(
    "Jin Y, Pollock BG, Frank E, Florian J, Kirshner M, Fagiolini A,",
    "Kupfer DJ, Gastonguay MR, Kepple G, Feng Y, Bies RR.",
    "The effect of reporting methods for dosing times on the estimation of",
    "pharmacokinetic parameters of escitalopram.",
    "J Clin Pharmacol. 2009;49(2):176-184. doi:10.1177/0091270008327538.",
    "PMC2688454.",
    sep = " "
  )
  vignette <- "Jin_2009_escitalopram"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Jin 2009 Methods: oral escitalopram, plasma concentrations measured by
  # HPLC-UV (assay range 2.5-500 ng/mL). One-compartment model with
  # first-order absorption and elimination.
  compartmentData <- list(
    depot = list(analyte = "escitalopram", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "escitalopram", units = "mg", specimen = "plasma", verified = TRUE)
  )

  # No covariate model was reported; Table 3 lists structural, IIV and
  # residual-error parameters only.
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 73,
    n_studies = 1,
    n_observations = 185,
    age_range = "18-66 years",
    age_mean = "39.47 years (SD 11.35)",
    weight_mean = "81.83 (SD 43.81), printed with unit 'lb' in Table 1 (an adult mean of 81.83 lb = 37 kg is implausible; the value is most likely kg)",
    sex_female_pct = 56.2,
    race_ethnicity = c(
      Caucasian = 91.8,
      `African American` = 2.7,
      Asian = 1.4,
      `American Indian and African American` = 1.4,
      `American Indian and Caucasian` = 1.4,
      Unknown = 1.4
    ),
    disease_state = "Non-psychotic major depression (DSM-IV), no other antidepressant treatment",
    dose_range = "10, 15 or 20 mg escitalopram orally once daily for 69-441 days",
    regions = "United States (University of Pittsburgh site of NCT00073697)",
    sampling_design = "Sparse plasma samples at weeks 4, 12, 24 and 36 (185 samples); dosing history recorded by Medication Event Monitoring System (MEMS) caps",
    notes = paste(
      "Demographics from Jin 2009 Table 1 (41 female / 32 male; 67 Caucasian,",
      "2 African American, 1 Asian, 1 American Indian and African American,",
      "1 American Indian and Caucasian, 1 unknown). The model input was the",
      "MEMS-recorded dosing history over the 10 days before each sample.",
      "Sister model: Jin_2009_escitalopram_selfreport (same data, patient-",
      "reported last dose time with a steady-state assumption).",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Jin 2009 Table 3, column 'MEMS records'). Data
    # are oral-only, so CL and V are apparent values (CL/F, V/F).
    lka <- log(0.74);  label("Absorption rate constant (1/h)")                 # Table 3, row 'Ka (hr-1)', MEMS records = 0.74 (SE 45.7%)
    lcl <- log(25.5);  label("Apparent oral clearance CL/F (L/h)")             # Table 3, row 'CL (L/hr)', MEMS records = 25.5 (SE 7.0%)
    lvc <- log(1000);  label("Apparent volume of distribution V/F (L)")        # Table 3, row 'V (L)', MEMS records = 1000 (SE 17.3%)

    # Inter-individual variability, tabulated as omega % (Table 3). The
    # variance is (omega%/100)^2, i.e. the tabulated value is read as
    # sqrt(omega^2) x 100, the same reading the residual-error rows require.
    #   etalcl -- Table 3, row 'omega cl %', MEMS records = 53.5% -> 0.535^2 = 0.286225
    #   etalvc -- Table 3, row 'omega v %',  MEMS records = 64.3% -> 0.643^2 = 0.413449
    #   etalka -- Table 3, row 'omega Ka %', MEMS records = 88.9% -> 0.889^2 = 0.790321
    etalcl ~ 0.286225
    etalvc ~ 0.413449
    etalka ~ 0.790321

    # Residual error: two components. sigma1 is tabulated as a percent
    # (proportional); sigma2 is tabulated without a percent sign, so it is the
    # additive SD in the assay units (ng/mL).
    propSd <- 0.152;   label("Proportional residual error (fraction)")         # Table 3, row 'sigma1 % (SE %)', MEMS records = 15.2%
    addSd  <- 3.61;    label("Additive residual error (ng/mL)")               # Table 3, row 'sigma2 (SE %)', MEMS records = 3.61
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Dose in mg, volume in L -> mg/L; x 1000 -> ng/mL (assay units).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
