Krishna_2018_donepezil_rat <- function() {
  description <- paste(
    "Preclinical (rat, Wistar).",
    "Two-compartment intravenous pharmacokinetic model for donepezil",
    "(administered as donepezil hydrochloride) in healthy male Wistar rats",
    "given a single 5 mg/kg intravenous bolus (Krishna 2018).",
    "The authors fitted each of the four rats in Phoenix WinNonlin 8.0",
    "(two-compartment micro-constant model, iterative weighted nonlinear least",
    "squares; AIC 114.06 vs 129.86 for one compartment) and published the",
    "arithmetic mean and SEM of the individual parameter estimates (Table 6).",
    "The packaged typical values are the Table 6 means of central clearance",
    "(Cl = 1087.58 mL/h/kg), central volume (V1 = 10697.06 mL/kg),",
    "intercompartmental clearance (CLD2 = 2070.95 mL/h/kg), and peripheral",
    "volume (V2 = 4424.51 mL/kg). Volumes and clearances are per kg body",
    "weight, so doses are entered in ng/kg (5 mg/kg = 5e6 ng/kg) and",
    "central/vc gives plasma concentration in ng/mL. No between-animal",
    "variability or residual-error magnitude was reported, so no etas are",
    "included and propSd is fixed at 0 for typical-value simulation.",
    "Plasma AChE inhibition (Figure 5) and tissue biodistribution (Figure 6)",
    "were analysed descriptively without a fitted PD or tissue-compartment",
    "model, so only the plasma PK model is packaged.",
    sep = " "
  )
  reference <- paste(
    "Krishna KV, Saha RN, Singhvi G, Dubey SK (2018).",
    "Pre-clinical pharmacokinetic-pharmacodynamic modelling and",
    "biodistribution studies of donepezil hydrochloride by a validated",
    "HPLC method.",
    "RSC Adv 8(44):24740-24749.",
    "doi:10.1039/c8ra03379j. PMID: 35542150. PMCID: PMC9082346.",
    sep = " "
  )
  vignette <- "Krishna_2018_donepezil_rat"

  # Table 6 reports volumes in mL/kg and clearances in mL/h/kg (printed as
  # 'mL h-1 kg', omitting the -1 exponent on kg). Expressing dose in ng/kg
  # (5 mg/kg = 5,000,000 ng/kg) makes central/vc directly ng/mL without a
  # scaling factor.
  units <- list(time = "h", dosing = "ng/kg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "donepezil",
      units = "ng/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "donepezil",
      units = "ng/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "8-10 weeks",
    weight_range = "200-220 g",
    sex_female_pct = 0,
    disease_state = "Healthy male Wistar rats",
    dose_range = "Single 5 mg/kg (5,000,000 ng/kg) IV bolus of donepezil hydrochloride",
    regions = "India (BITS-Pilani, Pilani Campus, Rajasthan)",
    notes = paste(
      "Ethics approval IAEC/RES/22/05 (Institutional Animal Ethics Committee,",
      "BITS-Pilani). PK study (n = 4 rats): blood collected from retro-orbital",
      "plexus at 0, 0.083, 0.166, 0.5, 0.75, 1, 3, 6, 9, 12, 15, 18, 24, 30",
      "and 36 h; plasma assayed by validated HPLC-PDA at 268 nm after SPE",
      "with loratadine internal standard (linear 50-5000 ng/mL, LOD 20 ng/mL,",
      "LLOQ 50 ng/mL, mean recovery 79.86%). Separate tissue biodistribution",
      "arm (n = 3 rats per time point at 0.1666, 0.75, 2 and 6 h after 5 mg/kg",
      "IV) measured brain, heart, lungs, kidney, spleen and liver concentrations",
      "(Figure 6). Plasma AChE activity was measured by the Ellman assay",
      "(Figure 5) without fitting a concentration-effect model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition -- Krishna 2018 Table 6, 'Pharmacokinetic parameters for
    # DNP after i.v. bolus (5 mg kg-1) administration in rats (n = 4)'.
    # Each row is the arithmetic mean +/- SEM of four individual Phoenix
    # WinNonlin 8.0 two-compartment fits, not a population mixed-effects fit.
    # Because the mean of ratios differs from the ratio of means, the four
    # primary clearance/volume means (Cl, V1, CLD2, V2) are taken directly
    # from Table 6; they reproduce C0 (-0.1%), AUC0-inf (-1.2%), MRT (-0.3%),
    # K10 (+0.7%), K12 (-1.2%), t1/2 beta (-3.0%), K21 (-15.5%) and
    # t1/2 alpha (-17.4%). See the vignette for comparison with the Table 6
    # micro-constant means (K10, K12, K21).
    # ------------------------------------------------------------------------
    lcl <- log(1087.58)
    label("Plasmatic clearance Cl (mL/h/kg)") # Krishna 2018 Table 6, row 'Cl (mL h-1 kg)' = 1087.58 +/- 89.00 (SEM; printed unit omits -1 on kg)

    lvc <- log(10697.06)
    label("Central compartment volume of distribution V1 (mL/kg)") # Krishna 2018 Table 6, row 'V1 (mL kg-1)' = 10697.06 +/- 274.35 (SEM)

    lq <- log(2070.95)
    label("Intercompartmental clearance CLD2 (mL/h/kg)") # Krishna 2018 Table 6, row 'CLD2 (mL h-1 kg)' = 2070.95 +/- 599.09 (SEM; printed unit omits -1 on kg)

    lvp <- log(4424.51)
    label("Peripheral compartment volume of distribution V2 (mL/kg)") # Krishna 2018 Table 6, row 'V2 (mL kg-1)' = 4424.51 +/- 816.59 (SEM)

    # ------------------------------------------------------------------------
    # Residual error -- Krishna 2018 Results 'Pharmacokinetic modeling' states
    # iterative weighted nonlinear least squares regression in Phoenix
    # WinNonlin 8.0 without reporting the weighting scheme or residual
    # variance. Proportional residual SD is fixed at 0 for deterministic
    # typical-value simulation.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)") # Krishna 2018 Results 'Pharmacokinetic modeling': residual error not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with IV bolus input into central and linear
    # first-order elimination from central (Krishna 2018 Results
    # 'Pharmacokinetic modeling').
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-   k12 * central        - k21 * peripheral1

    # (ng/kg) / (mL/kg) = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
