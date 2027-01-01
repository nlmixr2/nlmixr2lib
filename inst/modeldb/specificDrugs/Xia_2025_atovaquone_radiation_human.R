Xia_2025_atovaquone_radiation_human <- function() {
  description <- paste(
    "Translational human projection (virtual 70 kg adult cohort) of the A-204",
    "malignant rhabdoid tumour xenograft model of atovaquone-sensitized",
    "radiotherapy. Structure is identical to the mouse fit",
    "(modellib('Xia_2025_atovaquone_radiation_mouse')): exponential tumour",
    "growth, saturable kill by the radiation dose currently acting on the",
    "tumour, one-compartment atovaquone PK with instantaneous absorption, and",
    "a logistic rise of tumour oxygen saturation with atovaquone exposure that",
    "lowers the radiation dose needed for half-maximal kill. Every parameter is",
    "fixed: the rate constants are the mouse estimates scaled allometrically to",
    "70 kg and the atovaquone PK is the human literature value, so the model is",
    "a forward projection and not a fit to human data."
  )
  reference <- paste(
    "Xia W, Need E, Schiavone C, Singh N, Huang J, Goff M, Cave J,",
    "Gillespie DL, Jensen RL, Pagel MD, Dogra P, Shi S, Goel S.",
    "Image-guided targeting of mitochondrial metabolism sensitizes pediatric",
    "malignant rhabdoid tumors to low-dose radiotherapy.",
    "Sci Adv. 2025;11(21):eadv2930. doi:10.1126/sciadv.adv2930.",
    "PMID 40408469; PMCID PMC12101499."
  )
  vignette <- "Xia_2025_atovaquone_radiation_rhabdoid"
  dosing <- c("central", "rad_depot")
  # Atovaquone is dosed in mg/kg into `central`; each radiation fraction is
  # dosed in Gy into `rad_depot`. Tumour volume is in mm^3.
  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/L")

  paper_specific_parameters <- c("lpow_spo2")

  compartmentData <- list(
    central = list(
      analyte = "atovaquone",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    rad_depot = list(
      analyte = "external-beam radiation dose currently acting on the tumour",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_vol = list(
      analyte = "malignant rhabdoid tumour volume",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (virtual adult cohort; no human data were fitted)",
    n_subjects = 500L,
    n_studies = 0L,
    weight_median = "70 kg",
    disease_state = "Malignant rhabdoid tumour, first-in-patient simulation; tumour response read out as the RECIST 1.1 percentage change in diameter 30 days after the end of treatment (partial response at -30% or less, progressive disease at +20% or more)",
    dose_range = "Atovaquone 10 mg/kg per day for 4 weeks with radiation 2 Gy per fraction, 5 days per week for 4 weeks; optimisation sweeps covered atovaquone 0.1 to 100 mg/kg per day and total radiation 0.1 to 100 Gy in 20 fractions",
    notes = paste(
      "Xia 2025 Results 'Translational modeling predicts efficacy of the",
      "combination treatment in first-in-human settings' and Supplementary",
      "'Interspecies scaling' / 'Virtual Animal and Patient Cohort",
      "Generation'. The 500 virtual patients were drawn by Latin hypercube",
      "sampling over the human parameter ranges of Table S1, which are listed",
      "in each parameter's label below; a single adult of 70 kg was assumed",
      "and the Discussion notes this does not capture paediatric physiology.",
      "The typical values here are Eq. 2 allometric projections of the mouse",
      "atovaquone + radiation estimates, each of which falls inside the",
      "printed human range."
    )
  )

  ini({
    # --- Tumour growth and radiation kill ---
    # Allometric projection, Eq. 2: P_human = P_mouse * (70 / 0.02)^theta,
    # with theta = -0.25 for the rate constants gamma and delta_max.
    lkgrow <- fixed(log(0.0178))
    label("Tumour growth rate gamma (1/day)") # Table S1 'gamma': mouse AVO + Rad 0.137 x 3500^-0.25 = 0.0178; printed human range 0.0169 to 0.02
    lkkill <- fixed(log(0.0673))
    label("Maximum radiation-induced tumour cell death rate delta_max (1/day)") # Table S1 'delta_max': mouse 0.518 x 3500^-0.25 = 0.0673; printed human range 0.057 to 0.07
    led50 <- fixed(log(1))
    label("Theoretical radiation dose for half-maximal cell death under normoxia D50 (Gy)") # Table S1 'D50 theoretical': 1 Gy in both species, from reference 63
    lkdecay <- fixed(log(0.1))
    label("Biological decay rate of radiation efficacy k (1/day)") # Table S1 'k': 0.1 per day in both species, from reference 63

    # --- Oxygen modulation of radiosensitivity ---
    lslope <- fixed(log(1.137))
    label("Steepness alpha of the logistic rise of tumour oxygen saturation with atovaquone exposure (L/mg)") # Table S1 'alpha': mouse 0.0025 x 3500^0.75 = 1.137 (theta = 0.75, a drug parameter); printed human range 0.0033 to 5
    lpow_spo2 <- fixed(log(1.56))
    label("Exponent beta of the oxygen-saturation ratio on the half-maximal radiation dose (unitless)") # Table S1 'beta': dimensionless, no scaling exponent is given, so the mouse AVO + Rad value 1.56 is carried; printed human range 1.4 to 2.1
    bl_spo2 <- fixed(30)
    label("Steady-state oxygen saturation of the untreated hypoxic tumour SpO2basal (%)") # Table S1 'SpO2basal': printed human range 10 to 40; 30% is the value assumed for mice and lies inside it

    # --- Atovaquone one-compartment PK with instantaneous absorption (Eq. S4) ---
    # The units below are Table S1's, and the two are mutually inconsistent:
    # cl / vc has to be a rate. Eq. S4 divides the administered dose by Vd and
    # the paper administers mg/kg, so this model does the same and `Cc` is a
    # dose-normalised exposure index on the scale alpha was fitted against
    # rather than a measured plasma concentration. cl / vc is used as
    # 0.259 per day (half-life 2.7 days), matching the reported atovaquone
    # half-life.
    lcl <- fixed(log(1.5))
    label("Atovaquone clearance Cl (L/day)") # Table S1 'Cl': human 1.2 to 1.8 L/day from reference 60 (midpoint 1.5; equals the mouse 0.0033 x 3500^0.75)
    lvc <- fixed(log(5.8))
    label("Atovaquone volume of distribution Vd (L/kg)") # Table S1 'Vd': human 5.8 from reference 60
    lfcentral <- fixed(log(0.21))
    label("Oral bioavailability of atovaquone F (fraction)") # Table S1 'F': printed human range 0.21 to 0.35; 0.21 is the value shared with the mouse model

    # --- Tumour volume at the start of treatment ---
    # Not reported for the virtual patients. Eq. S1 is linear in V, so the
    # RECIST percentage change in tumour diameter does not depend on V0; this
    # is a nominal placeholder and changes no reported output.
    lrbase_tumor_volume <- fixed(log(1000))
    label("Tumour volume at the start of treatment V0; nominal, not reported (mm^3)") # not reported: no baseline tumour size is given for the virtual patient cohort

    # --- Residual error ---
    propSd <- fixed(0)
    label("Proportional residual error on tumour volume; ZERO - not reported in source (fraction)") # not reported: a simulation-only forward projection with no human data
  })

  model({
    # 1. Individual parameters
    kgrow <- exp(lkgrow)
    kkill <- exp(lkkill)
    slope <- exp(lslope)
    pow_spo2 <- exp(lpow_spo2)
    ed50 <- exp(led50)
    kdecay <- exp(lkdecay)
    cl <- exp(lcl)
    vc <- exp(lvc)
    rbase_tumor_volume <- exp(lrbase_tumor_volume)

    # 2. Atovaquone exposure (Eq. S4)
    d/dt(central) <- -(cl / vc) * central
    f(central) <- exp(lfcentral)
    Cc <- central / vc

    # 3. Radiation dose acting on the tumour (Eq. S2)
    d/dt(rad_depot) <- -kdecay * rad_depot

    # 4. Tumour oxygen saturation (Eq. S3) and the oxygen-modulated
    # half-maximal radiation dose (Eq. S5).
    spo2 <- 100 * bl_spo2 / (bl_spo2 + (100 - bl_spo2) * exp(-slope * Cc))
    d50eff <- ed50 / (spo2 / 100)^pow_spo2

    # 5. Tumour volume (Eq. S1)
    tumor_vol(0) <- rbase_tumor_volume
    d/dt(tumor_vol) <- kgrow * tumor_vol -
      kkill * (rad_depot / (d50eff + rad_depot)) * tumor_vol

    tumor_vol ~ prop(propSd)
  })
}
attr(Xia_2025_atovaquone_radiation_human, "message") <-
  paste(
    "Atovaquone is dosed in mg/kg into `central`; each radiation fraction is",
    "dosed in Gy into `rad_depot`. The observation `tumor_vol` is tumour volume",
    "(mm^3) and `spo2` is the modelled tumour oxygen saturation (%).",
    "Every parameter is fixed. The 500-patient virtual cohort of the paper is",
    "reproduced by sampling the human parameter ranges printed in each",
    "label(), not by between-subject random effects."
  )
Xia_2025_atovaquone_radiation_human
