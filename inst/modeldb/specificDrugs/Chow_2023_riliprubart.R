Chow_2023_riliprubart <- function() {
  description <- paste(
    "Population PK and CH50 PK-PD model for riliprubart (SAR445088), a",
    "humanized anti-activated-C1s monoclonal antibody that selectively",
    "inhibits the classical complement pathway, in healthy adults from the",
    "first-in-human single (IV 2-50 mg/kg, SC 300-1200 mg) and multiple (SC",
    "300 or 600 mg weekly x 4, 600 mg daily x 3) ascending-dose study (Chow",
    "2023). PK is two-compartment with first-order SC absorption after a lag",
    "time, SC bioavailability 75.4% and linear elimination; body weight",
    "scales the peripheral volume (power exponent 1.06, reference 70 kg",
    "assumed). The PK-PD layer is a direct sigmoid inhibitory model of serum",
    "complement-mediated hemolytic capacity (CH50, U/mL) driven by plasma",
    "riliprubart: baseline 55.0 U/mL, maximal fractional inhibition 0.758,",
    "IC50 16.6 ug/mL and Hill coefficient 1.78. The paper's Wieslab",
    "classical-pathway activity PK-PD model is not included because its",
    "baseline and Imax estimates are not published.",
    sep = " "
  )
  reference <- paste(
    "Chow T, Shamszad P, Vinnard C, Yoon E, Belinski J, Karpenko I, Perrin L,",
    "Auwarter K, Storek M, Surks H, Wong N, Cohen YZ. First-in-human study with",
    "SAR445088: A novel selective classical complement pathway inhibitor.",
    "Clin Transl Sci. 2023;16(4):673-685. doi:10.1111/cts.13481.",
    sep = " "
  )
  vignette <- "Chow_2023_riliprubart"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # CH50 has no register entry; a second CH50 model is the trigger to register it.
  paper_specific_compartments <- c("complement_hemolytic_capacity")

  # Plasma riliprubart was measured by immunoaffinity LC-MS/MS (Methods,
  # Quantitation of SAR445088).
  compartmentData <- list(
    depot = list(analyte = "riliprubart", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "riliprubart", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "riliprubart", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the peripheral volume V2 only (Table 3 'Power",
        "coefficient of weight on V2' = 1.06). The paper does not print the",
        "reference weight; 70 kg is assumed (the weight of the paper's own",
        "simulated patient population). Table 1 cohort mean weights are",
        "61.6-88.7 kg; the Results give the PK-population range as",
        "50.4-100.8 kg. Baseline value."
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on PK and on the CH50 PK-PD model by stepwise selection and not retained (Methods, Population modeling; Results).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Gender tested on PK and on the CH50 PK-PD model by stepwise selection and not retained.",
      source_name = "gender"
    ),
    ADA_POS = list(
      description = "Anti-drug-antibody positive indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA negative)",
      notes = paste(
        "ADA status tested on PK and not retained; treatment-related transient",
        "ADA occurred in 4 participants with no apparent impact on exposure."
      ),
      source_name = "ADA status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    n_observations = 1244L,
    age_range = "18-50 years (inclusion criterion); cohort means 28.5-41.7 years",
    weight_range = "50.4-100.8 kg (PK population); inclusion 45.0-110.0 kg",
    sex_female_pct = 38.6,
    race_ethnicity = paste(
      "Part 1 (n = 65): White 52%, Black or African American 28%, Asian",
      "12%, multiple 8%; part 2 (n = 28): White 64%, Black 14%, Asian 18%,",
      "multiple 4% (Table 1; placebo included). Includes a 3-participant",
      "Japanese 300 mg SC cohort."
    ),
    disease_state = "Healthy adult volunteers (body mass index 18-32 kg/m^2).",
    dose_range = paste(
      "Single IV infusions of 2, 4, 8, 16, 30 and 50 mg/kg (median infusion",
      "time 0.6 h); single SC doses of 300 (Japanese), 600 and 1200 mg; SC",
      "300 or 600 mg once weekly x 4 and 600 mg once daily x 3."
    ),
    pkpd_population = paste(
      "CH50 PK-PD model: 93 participants (riliprubart and placebo), 963",
      "CH50 records."
    ),
    notes = paste(
      "Single-centre phase I first-in-human integrated SAD/MAD study",
      "(Chow 2023 Methods); 93 participants enrolled, 70 riliprubart",
      "recipients with 1244 concentrations used for the population PK model",
      "(Results). Female percentage is the riliprubart-treated share from",
      "Table 1 (27 of 70)."
    )
  )

  ini({
    # Structural PK -- Chow 2023 Table 3, 'Final healthy subjects PopPK base
    # model'. Table 3 reports CL and Q in mL/h and V1 and V2 in mL; they are
    # converted to L here so that dose (mg) / volume (L) gives ug/mL.
    lcl <- log(2.12 / 1000); label("Clearance CL (L/h)") # Table 3 'Typical value of CL' = 2.12 mL/h
    lvc <- log(3053 / 1000); label("Central volume V1 (L)") # Table 3 'Typical value of V1' = 3053 mL
    lvp <- log(2394 / 1000); label("Peripheral volume V2 for a 70 kg adult (L)") # Table 3 'Typical value of V2' = 2394 mL
    lq <- log(14.9 / 1000); label("Intercompartmental clearance Q (L/h)") # Table 3 'Typical value of Q' = 14.9 mL/h
    lka <- log(0.0102); label("First-order SC absorption rate constant (1/h)") # Table 3 'Typical value of Ka' = 0.0102 1/h
    lfdepot <- log(0.754); label("SC bioavailability (fraction)") # Table 3 'Typical value of F' = 0.754
    ltlag <- log(2.48); label("SC absorption lag time (h)") # Table 3 'Typical value of LAG' = 2.48 h
    cov_wt_vp <- 1.06; label("Power exponent of body weight on V2 (unitless)") # Table 3 'Power coefficient of weight on V2' = 1.06

    # IIV -- Table 3 reports CV%; omega^2 = log(1 + CV^2).
    etalcl ~ 0.21598 # Table 3 IIV CL 49.1% CV
    etalvc ~ 0.13092 # Table 3 IIV V1 37.4% CV
    etalvp ~ 0.12571 # Table 3 IIV V2 36.6% CV
    etalq ~ 0.31279 # Table 3 IIV Q 60.6% CV
    etalka ~ 0.30660 # Table 3 IIV Ka 59.9% CV
    etalfdepot ~ 0.44629 # Table 3 IIV F 75.0% CV

    # Residual error, PK. Table 3 prints the proportional term as 0.619 but
    # its 95% CI (0.0557, 0.0681) and 5.02% RSE both centre on 0.0619.
    propSd <- 0.0619; label("Proportional residual error (fraction)") # Table 3 'Proportional term' (printed 0.619; CI 0.0557-0.0681 gives 0.0619)
    addSd <- 3.46; label("Additive residual error (ug/mL)") # Table 3 'Additive term' = 3.46 ug/mL

    # CH50 PK-PD -- Table 3, 'Final healthy subjects PopPK and CH50 PopPK/PD
    # base model'.
    le0 <- log(55.0); label("Baseline CH50 (U/mL)") # Table 3 'Typical value of base' = 55.0 U/mL
    imax <- 0.758; label("Maximal fractional inhibition of CH50 (fraction)") # Table 3 'Typical value of Imax' = 0.758
    lic50 <- log(16.6); label("Riliprubart concentration for half-maximal CH50 inhibition (ug/mL)") # Table 3 'Typical value of IC50' = 16.6 ug/mL
    hill <- 1.78; label("Hill coefficient of CH50 inhibition (unitless)") # Table 3 'Typical value of GAM' = 1.78

    etale0 ~ 0.09807 # Table 3 IIV Base 32.1% CV
    etalic50 ~ 0.18216 # Table 3 IIV IC50 44.7% CV
    etahill ~ 0.40254 # Table 3 IIV GAM 70.4% CV

    addSd_complement_hemolytic_capacity <- 0.260; label("Additive residual error on CH50 (U/mL)") # Table 3 'Additive term' = 0.260 U/mL
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq + etalq)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # mg / L = ug/mL
    Cc <- central / vc

    # Direct sigmoid inhibitory model of CH50 (Results, PK/PD modeling:
    # 'direct response model with nonlinear effect'); IC90 = IC50 * 9^(1/GAM)
    # reproduces the reported 57.0 ug/mL.
    e0 <- exp(le0 + etale0)
    ic50 <- exp(lic50 + etalic50)
    hill_i <- hill * exp(etahill)
    complement_hemolytic_capacity <- e0 * (1 - imax * Cc^hill_i / (ic50^hill_i + Cc^hill_i))

    Cc ~ add(addSd) + prop(propSd)
    complement_hemolytic_capacity ~ add(addSd_complement_hemolytic_capacity)
  })
}
