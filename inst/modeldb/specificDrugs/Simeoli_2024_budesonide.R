Simeoli_2024_budesonide <- function() {
  description <- "Two-compartment population PK model for oral viscous budesonide in 8 children with eosinophilic oesophagitis after repaired oesophageal atresia (Simeoli 2024). Parallel absorption: a fraction of each dose enters the central compartment zero-order over D2 = 7.95 h after a 0.91 h lag (oesophageal route) and the remainder is absorbed first-order (Ka = 11.7 1/h, gastrointestinal route). The zero-order fraction takes one of two values, 0.94 or 0.50, selected per dose by the absorption-class indicator MIX_ZERO_ORDER_ABS. CL/F and Q/F scale with (WT/73)^0.75 and V2/F and V3/F with (WT/73)^1; IIV on CL/F, V2/F, Q/F and V3/F; proportional residual error."
  reference <- paste(
    "Simeoli R, Lava SAG, Di Deo A, Roversi M, Cairoli S, Tambucci R, Rea F,",
    "Malamisura M, Angelino G, Biondi I, Simonetti A, De Angelis P,",
    "Dionisi Vici C, Rossi P, Pontrelli G, Della Pasqua O, Goffredo BM (2024).",
    "Pharmacokinetic Evaluation of Oral Viscous Budesonide in Paediatric",
    "Patients with Eosinophilic Oesophagitis in Repaired Oesophageal Atresia.",
    "Pharmaceutics 16(7):872. doi:10.3390/pharmaceutics16070872.",
    sep = " "
  )
  vignette <- "Simeoli_2024_budesonide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Each administration is two dose records of the same amount: one into
  # depot (first-order arm, scaled by ffo) and one into central with
  # rate = -2 (zero-order arm, scaled by 1 - ffo, duration d2, lag tlag).
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "budesonide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "budesonide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "budesonide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL/F and Q/F with exponent 0.75 and of V2/F and V3/F with exponent 1, reference weight 73 kg (Simeoli 2024 Supplementary Table S1 equations). The 73 kg reference is an adult value carried over with the prior budesonide disposition model; the trial cohort weighed 20-55.9 kg (Table 1).",
      source_name = "Weight"
    ),
    MIX_ZERO_ORDER_ABS = list(
      description = "Absorption-class indicator: 1 = prevalent zero-order (oesophageal) absorption, 0 = prevalent first-order absorption",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (prevalent first-order class; zero-order fraction F2 = 0.50)",
      notes = "Selects the zero-order fraction of the dose: F2 = 0.94 when 1 (Supplementary Table S1 theta7) and F2 = 0.50 when 0 (theta8); the first-order fraction is F1 = 1 - F2. The class is read at each dose record and can change between doses of one subject. Results 3.2 and the Figure S3 caption describe 3 of 8 patients (panels 1-3) with shallower profiles from a prevalent zero-order process at every dose; in Figure S3 the subjects in panels 4 and 8 have first-order-class doses up to 48 h and a zero-order-class dose at 60 h, the dose followed by the sampled profile, so 20 of the 48 doses drawn in Figure S3 are zero-order class. The class was not explained by age, weight, height, dose or sampling schedule (Results 3.2). The paper does not say whether the class was estimated as a NONMEM $MIXTURE or fixed in the dataset, and reports no class probability. For typical-value simulation set it to 0 or 1 to show each class; for a population simulation of a cohort like this one draw it per subject with probability 3/8, or per dose with probability 20/48 to mimic Figure S3.",
      source_name = "group with prevalent zero-order absorption (Supplementary Table S1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "5.1-16.9 years",
    age_median = "9.1 years (IQR 6.5-12.0)",
    weight_range = "20.0-55.9 kg",
    weight_median = "32 kg (IQR 22.6-49.6)",
    height_range = "111.5-155 cm",
    height_median = "135.5 cm",
    sex_female_pct = 62.5,
    disease_state = "Eosinophilic oesophagitis after primary repair of oesophageal atresia (EoE-EA)",
    dose_range = "Oral viscous budesonide 0.2 mg/mL (viscosity >= 2000 mPa s), 0.8 mg twice daily (5-11.9 years, n = 5) or 1 mg twice daily (12-<18 years, n = 3) for 12 weeks; no food or water for 30 min after intake",
    regions = "Italy (Bambino Gesu Children's Hospital, Rome)",
    notes = "Single-centre, open-label, single-arm phase 2 trial (EudraCT 2019-002691-14). Steady-state sparse sampling at week 12, 4 samples per patient (32 in total): pre-dose and 30 min, 2 h and 8 h after the morning dose, or pre-dose and 15 min, 1 h and 4 h. Plasma budesonide by LC-MS, calibration range 0.1-50 ng/mL. Baseline demographics in Simeoli 2024 Table 1. Race and ethnicity were not reported. NONMEM 7.5, FOCE-I with priors (non-informative on CL/F, V2/F and their IIV; informative on Q/F, V3/F and their IIV) from a published budesonide disposition model (Soulele 2018, Pulm Pharmacol Ther 48:168-178)."
  )

  ini({
    # Final estimates: Simeoli 2024 Supplementary Table S1 'Parameter estimates
    # of the final PK model' (population estimate, %RSE). Typical values are
    # for a 73 kg subject.
    lcl <- log(59.5); label("Apparent clearance CL/F at 73 kg (L/h)") # Table S1: CL/F = theta1 = 59.5 (36.6%)
    lvc <- log(389); label("Apparent central volume V2/F at 73 kg (L)") # Table S1: V2/F = theta2 = 389 (64.8%)
    lq <- log(254); label("Apparent intercompartmental clearance Q/F at 73 kg (L/h)") # Table S1: Q/F = theta3 = 254 (6.0%), informative prior
    lvp <- log(183); label("Apparent peripheral volume V3/F at 73 kg (L)") # Table S1: V3/F = theta4 = 183 (6.0%), informative prior
    ld2 <- log(7.95); label("Duration of the zero-order absorption D2 (h)") # Table S1: D2 = theta5 = 7.95 (11.2%)
    lka <- log(11.7); label("First-order absorption rate constant Ka (1/h)") # Table S1: Ka = theta6 = 11.7 (37.0%); unit printed '(h)'
    ltlag <- log(0.91); label("Lag time of the zero-order absorption ALAG2 (h)") # Table S1: ALAG2 = theta9 = 0.91 (3.8%); on the zero-order arm per Methods/Fig 2
    logitf_first_order_prevalent_first <- qlogis(1 - 0.50); label("Logit of the first-order fraction F1 = 1 - F2, prevalent first-order class (unitless)") # Table S1: F2 (group with prevalent first-order absorption) = theta8 = 0.50 (32.6%)
    logitf_first_order_prevalent_zero <- qlogis(1 - 0.94); label("Logit of the first-order fraction F1 = 1 - F2, prevalent zero-order class (unitless)") # Table S1: F2 (group with prevalent zero-order absorption) = theta7 = 0.94 (1.2%)

    # Allometric exponents fixed in the Table S1 equations
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of (WT/73) on CL/F and Q/F (unitless)") # Table S1 equations: (Weight/73)^0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of (WT/73) on V2/F and V3/F (unitless)") # Table S1 equations: (Weight/73)^1

    # IIV: omega^2 values from Table S1 (CV% in brackets = sqrt(exp(omega^2) - 1))
    etalcl ~ 0.878 # Table S1: IIV CL/F omega^2 = 0.878 (17.1%) [118.6%]
    etalvc ~ 0.218 # Table S1: IIV V2/F omega^2 = 0.218 (17.8%) [49.4%]
    etalq ~ 0.12 # Table S1: IIV Q/F omega^2 = 0.12 (10%) [35.7%], informative prior
    etalvp ~ 0.23 # Table S1: IIV V3/F omega^2 = 0.23 (10%) [51%], informative prior

    # Residual error: Table S1 'Proportional error, theta10' = 0.15 (18.1%)
    # with SIGMA(EPS1) = 1 FIX, so theta10 is the proportional SD.
    propSd <- 0.15; label("Proportional residual error (fraction)") # Table S1: theta10 = 0.15 (18.1%), SIGMA 1 FIX
  })

  model({
    # Individual parameters; allometric scaling to 73 kg (Table S1 equations)
    cl <- exp(lcl + etalcl) * (WT / 73)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 73)^cov_wt_vc_vp
    q <- exp(lq + etalq) * (WT / 73)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 73)^cov_wt_vc_vp
    ka <- exp(lka)
    d2 <- exp(ld2)
    tlag <- exp(ltlag)

    # First-order fraction F1 = 1 - F2 for the dose's absorption class
    ffo <- expit(logitf_first_order_prevalent_first) * (1 - MIX_ZERO_ORDER_ABS) +
      expit(logitf_first_order_prevalent_zero) * MIX_ZERO_ORDER_ABS

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Zero-order (oesophageal) arm: fraction 1 - ffo enters central over d2
    # hours after lag tlag (NONMEM F2, D2, ALAG2 on compartment 2).
    # First-order (gastrointestinal) arm: fraction ffo via depot (F1).
    f(depot) <- ffo
    f(central) <- 1 - ffo
    dur(central) <- d2
    alag(central) <- tlag

    # Dose in mg and volumes in L give mg/L; x 1000 for ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
