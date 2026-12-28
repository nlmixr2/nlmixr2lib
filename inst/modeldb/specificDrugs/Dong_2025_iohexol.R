Dong_2025_iohexol <- function() {
  description <- paste(
    "Three-compartment intravenous population PK model for iohexol in 12 healthy",
    "adult volunteers from a randomized single-dose crossover trial comparing a",
    "low test dose (259 mg) and the standard reference dose (3235 mg), fit",
    "simultaneously to dense plasma concentrations and urinary excretion amounts",
    "up to 24 h (Dong 2025). Linear first-order exclusive renal elimination from",
    "the central compartment into a urinary-excretion compartment (nonrenal",
    "clearance tested and negligible; no dose effect on PK), log-normal IIV on",
    "CLR, V1, V2, and V3, two-occasion IOV on CLR, V1, and Q2, and proportional",
    "residual error on plasma concentration and urinary amount."
  )
  reference <- paste(
    "Dong Q, Chen Z, Boland J, Dokos C, Hagos Y, Kuhne A, Taubert M,",
    "Grundemann D, Fuhr U. Validating Low-Dose Iohexol as a Marker for",
    "Glomerular Filtration Rate by In Vitro and In Vivo Studies.",
    "Clin Transl Sci. 2025;18(2):e70141.",
    "doi:10.1111/cts.70141. PMID: 39895366; PMCID: PMC11788587."
  )
  vignette <- "Dong_2025_iohexol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "iohexol", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Occasion (study period) index for inter-occasion variability: 1 or 2",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each subject received intravenous iohexol on two fasting occasions",
        "(259 mg test dose and 3235 mg reference dose in a randomized crossover",
        "design with a 7-14 day washout; Dong 2025 Methods). Decomposed inside",
        "model() into binary indicators oc1 and oc2 selecting per-occasion etas",
        "on CLR, V1, and Q2 with shared variance across occasions (NONMEM SAME).",
        "Use OCC = 1 for a single-occasion simulation; records with OCC outside",
        "1-2 carry no IOV."
      ),
      source_name = "occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = 661L,
    age_range = "23-48 years",
    age_median = "34 years",
    weight_range = "59.1-95.8 kg",
    weight_median = "77.3 kg",
    sex_female_pct = 58.3,
    disease_state = "Healthy volunteers",
    renal_function = "Normal renal function; screening CKD-EPI 2021 creatinine-cystatin C eGFR median 100 mL/min/1.73 m^2 (range 83.6-134 mL/min/1.73 m^2; Table 1)",
    dose_range = "Single intravenous bolus of 259 mg (0.4 mL over 0.1-0.2 min, test) and 3235 mg (5 mL over 1-2 min, reference) iohexol (Accupaque 300) under fasting conditions, 7-14 day washout",
    regions = "Germany (University Hospital Cologne, single centre)",
    notes = paste(
      "Demographics from Dong 2025 Table 1 (n = 12: 5 men, 7 women; median",
      "height 178 cm [range 163-196 cm], median BMI 24.4 kg/m^2 [range",
      "21.2-28.9 kg/m^2]). German Clinical Trials Register DRKS00029908.",
      "432 postdose plasma samples (up to 24 h) and 238 postdose urine samples",
      "(10 collection intervals up to 24 h) were collected across the two",
      "fasting periods; 9 samples (1.34%) below LLOQ (25 ng/mL plasma, 125",
      "ng/mL urine) were excluded, leaving 661 observations. Dose level was",
      "tested as a categorical covariate on PK parameters and did not",
      "significantly reduce OFV. Estimated in NONMEM 7.5.0 with PsN 5.2.6."
    )
  )

  ini({
    # Structural parameters: Dong 2025 Table 3, 'Fixed effect'.
    # V2 / Q1 is the slowly equilibrating peripheral compartment (peripheral1)
    # and V3 / Q2 is the rapidly equilibrating peripheral compartment (peripheral2).
    lcl  <- log(5.50);  label("Renal clearance CLR (L/h)")                                 # Table 3, 'CLR (L/h)' = 5.50 (RSE 4.22%, bootstrap 5.50 [5.13-6.02])
    lvc  <- log(9.06);  label("Central volume of distribution V1 (L)")                     # Table 3, 'V1 (L)' = 9.06 (RSE 4.88%, bootstrap 9.06 [8.18-10.1])
    lq   <- log(0.221); label("Intercompartmental clearance to peripheral1 Q1 (L/h)")      # Table 3, 'Q1 (L/h)' = 0.221 (RSE 14.7%, bootstrap 0.219 [0.164-0.313])
    lvp  <- log(1.56);  label("Peripheral volume of distribution V2 (L)")                  # Table 3, 'V2 (L)' = 1.56 (RSE 7.74%, bootstrap 1.57 [1.36-1.87])
    lq2  <- log(5.84);  label("Intercompartmental clearance to peripheral2 Q2 (L/h)")      # Table 3, 'Q2 (L/h)' = 5.84 (RSE 18.5%, bootstrap 5.76 [4.11-8.23])
    lvp2 <- log(4.34);  label("Peripheral volume of distribution V3 (L)")                  # Table 3, 'V3 (L)' = 4.34 (RSE 7.37%, bootstrap 4.34 [3.81-4.99])

    # Inter-individual variability: Table 3 'Interindividual variability (CV%)'
    # converted via omega^2 = log(1 + CV^2) per Table 3 footnote.
    etalcl  ~ 0.019410 # Table 3, IIV 'CLR' = 14.0% CV (RSE 29.5%): log(1 + 0.140^2)
    etalvc  ~ 0.027183 # Table 3, IIV 'V1' = 16.6% CV (RSE 24.0%): log(1 + 0.166^2)
    etalvp  ~ 0.019410 # Table 3, IIV 'V2' = 14.0% CV (RSE 21.3%): log(1 + 0.140^2)
    etalvp2 ~ 0.023741 # Table 3, IIV 'V3' = 15.5% CV (RSE 18.8%): log(1 + 0.155^2)

    # Inter-occasion variability (two study periods, shared variance): Table 3
    # 'Interoccasion variability (CV%)' converted via omega^2 = log(1 + CV^2).
    etaiov_cl_1 ~ 0.00062981        # Table 3, IOV 'CLR' = 2.51% CV (RSE 29.1%): log(1 + 0.0251^2)
    etaiov_cl_2 ~ fixed(0.00062981) # same variance as occasion 1 (NONMEM SAME)
    etaiov_vc_1 ~ 0.0038738         # Table 3, IOV 'V1' = 6.23% CV (RSE 39.2%): log(1 + 0.0623^2)
    etaiov_vc_2 ~ fixed(0.0038738)  # same variance as occasion 1 (NONMEM SAME)
    etaiov_q2_1 ~ 0.081823          # Table 3, IOV 'Q2' = 29.2% CV (RSE 50.0%): log(1 + 0.292^2)
    etaiov_q2_2 ~ fixed(0.081823)   # same variance as occasion 1 (NONMEM SAME)

    # Residual error: proportional models on plasma and urine (Results 'Model
    # Building'); Table 3 'Residual unexplained variability (CV%)' converted
    # via sigma = sqrt(log(1 + CV^2)) per Table 3 footnote.
    propSd        <- 0.11264; label("Proportional residual error, plasma concentration (fraction)") # Table 3, RUV 'Plasma' = 11.3% CV (RSE 17.9%): sqrt(log(1 + 0.113^2))
    propSd_Aurine <- 0.24622; label("Proportional residual error, urinary amount (fraction)")       # Table 3, RUV 'Urine' = 25.0% CV (RSE 20.7%): sqrt(log(1 + 0.250^2))
  })

  model({
    # 1. Derived occasion indicators for two-period IOV
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
    iov_q2 <- oc1 * etaiov_q2_1 + oc2 * etaiov_q2_2

    # 2. Individual PK parameters
    cl  <- exp(lcl  + etalcl  + iov_cl)
    vc  <- exp(lvc  + etalvc  + iov_vc)
    q   <- exp(lq)
    vp  <- exp(lvp  + etalvp)
    q2  <- exp(lq2  + iov_q2)
    vp2 <- exp(lvp2 + etalvp2)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. ODE system: three-compartment disposition with exclusive first-order
    # renal elimination accumulating in the urine compartment.
    d/dt(central)     <- -kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(urine)       <- kel * central

    # 5. Outputs and proportional residual error
    # Dose in mg, volume in L -> plasma concentration Cc in mg/L.
    # Aurine is cumulative urinary amount in mg; per-interval urinary excretion
    # is obtained by differencing Aurine across collection boundaries (or
    # resetting the urine compartment at each collection boundary).
    Cc     <- central / vc
    Aurine <- urine

    Cc     ~ prop(propSd)
    Aurine ~ prop(propSd_Aurine)
  })
}
