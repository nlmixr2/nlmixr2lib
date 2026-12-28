Hernandez_2020_brexanolone <- function() {
  description <- paste(
    "Two-compartment intravenous PK of allopregnanolone (brexanolone) given as",
    "a 30-minute once-weekly infusion to older adults with early Alzheimer's",
    "disease (mild cognitive impairment due to AD or mild AD). Typical-value",
    "model: the paper fitted a two-compartment model to the MEAN",
    "concentration-time profile of each dose level (2, 4, 6 and 10 mg) and",
    "summarised the four fits as one set of overall estimates; no IIV and no",
    "residual error were reported."
  )
  reference <- paste(
    "Hernandez GD, Solinsky CM, Mack WJ, Kono N, Rodgers KE, Wu CY, Mollo AR,",
    "Lopez CM, Pawluczyk S, Bauer G, Matthews D, Shi Y, Law M, Rogawski MA,",
    "Schneider LS, Brinton RD. Safety, tolerability, and pharmacokinetics of",
    "allopregnanolone as a regenerative therapeutic for Alzheimer's disease:",
    "A single and multiple ascending dose phase 1b/2a clinical trial.",
    "Alzheimers Dement (N Y). 2020;6(1):e12107. doi:10.1002/trc2.12107"
  )
  vignette <- "Hernandez_2020_brexanolone"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  # No covariates: the two-compartment fits were to dose-level mean profiles
  # with absolute (not weight-normalised) clearances and volumes.
  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "allopregnanolone", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "allopregnanolone", units = "ug", specimen = "plasma", verified = TRUE)
  )

  dosing <- "central"

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "55 years or older (inclusion criterion)",
    age_median = "not reported; arm means 72, 76 and 75 years (2 mg, 4 mg, 6-18 mg)",
    weight_range = "not reported",
    sex_female_pct = 50,
    race_ethnicity = c(White = 77.8, Black = 5.6, Asian = 16.7),
    disease_state = paste(
      "Early Alzheimer's disease: mild cognitive impairment due to AD or",
      "probable (mild) AD, MMSE 20-26 at screening"
    ),
    dose_range = paste(
      "Allopregnanolone 2, 4, or 6 mg escalating to 10, 14 or 18 mg, 30-minute",
      "IV infusion once weekly for 12 weeks (formulated with",
      "sulfobutylether-beta-cyclodextrin)"
    ),
    regions = "United States (University of Southern California)",
    notes = paste(
      "Phase 1b/2a randomised, double-blind, placebo-controlled single and",
      "multiple ascending dose trial (NCT02221622); 24 randomised completers",
      "(6 per arm, 18 on allopregnanolone). Demographics from supplement",
      "Table A.1 (race percentages are over the 18 allopregnanolone",
      "participants). PK sampling at week 1 and week 12: predose and 0.25,",
      "0.5, 0.75, 1, 2, 4, 6 and 24 h after the start of infusion; LC-MS/MS",
      "LLOQ 2.5 ng/mL. PK N per mean profile: 6 (2 mg), 5 (4 mg), 6 at week 1",
      "and 3 at week 12 (6 mg, males), 3 (10 mg, females, week 12 only).",
      "Endogenous allopregnanolone was below the LLOQ, and the model carries",
      "no baseline."
    )
  )

  ini({
    # Overall two-compartment estimates stated in the Results text
    # ('Pharmacokinetics', last paragraph): CL 127 L/h, intercompartmental
    # distribution 59 L/h, central volume 36 L, peripheral volume 52 L.
    # They summarise the four per-dose-level fits to mean data in Table 3
    # (CL 134/122/137/115; CL2 80/71/50/37; V 28/50/43/26; V2 35/37/68/33
    # for 2/4/6/10 mg). CL, Q and V1 equal the arithmetic means of the
    # table rows; the V2 table row averages 43.25 L, not 52 L (see the
    # vignette). No standard errors were reported, so nothing is fixed().
    lcl <- log(127); label("Clearance CL (L/h)") # Results text, 'clearance of 127 L/h'
    lvc <- log(36); label("Central volume V1 (L)") # Results text, 'central compartment volume of 36 L'
    lq <- log(59); label("Intercompartmental clearance CL2 (L/h)") # Results text, 'intercompartmental distribution of 59 L/h'
    lvp <- log(52); label("Peripheral volume V2 (L)") # Results text, 'peripheral compartment volume of 52 L'

    # The paper reports no residual error for the mean-data fits.
    propSd <- fixed(0); label("Proportional residual error; not reported by the paper (fraction)") # not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug / L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
