Hellinga_2023_tapentadol <- function() {
  description <- paste(
    "Two-compartment population PK model for immediate-release oral tapentadol",
    "in 24 healthy adult volunteers (Hellinga 2023). Input is a zero-order",
    "release from the tablet directly into the central (blood) compartment over",
    "an estimated duration (1.2 h) rather than a first-order absorption",
    "compartment, followed by linear distribution and elimination. Clearance and",
    "volumes are reported for a 70 kg individual. Inter-individual variability is",
    "exponential on clearance only; residual error is proportional. No covariates",
    "were retained. This file packages only the tapentadol PK layer of the",
    "paper: the paper's main contribution, a physiology-based CO2-kinetics /",
    "ventilatory-control model of the hypercapnic ventilatory response with a",
    "sigmoid opioid-effect component, is not reproducible from the on-disk",
    "sources (see the vignette's Assumptions and deviations) and is deferred.",
    sep = " "
  )
  reference <- paste(
    "Hellinga M, Algera MH, van der Schrier R, Sarton E, van Velzen M,",
    "Dahan A, Olofsen E, Niesters M.",
    "A biomarker of opioid-induced respiratory toxicity in experimental studies.",
    "iScience. 2023;26(4):106520.",
    "doi:10.1016/j.isci.2023.106520",
    sep = " "
  )
  vignette <- "Hellinga_2023_tapentadol"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    central = list(analyte = "tapentadol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tapentadol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    n_observations = paste(
      "One pre-dose plus hourly arterial tapentadol concentrations for 7 h per",
      "subject; samples assayed by LC-MS/MS validated 0.1-1900 ng/mL",
      "(Hellinga 2023 STAR Methods, 'Sample collection')"
    ),
    age_range = "19-33 years (mean 23)",
    weight_range = "57-103 kg (mean 74)",
    sex_female_pct = 50,
    disease_state = "Healthy adult volunteers",
    dose_range = "Single oral dose of 100 mg (low) or 200 mg (high) immediate-release tapentadol; 12 subjects per dose",
    regions = "Single-centre study, Leiden, the Netherlands",
    notes = paste(
      "Single-centre, randomized, double-blind study (NTR/Dutch Clinical Trial",
      "Register id 23681), part of a larger project that also tested oxycodone;",
      "only the tapentadol arm is reported here. Each subject received one dose.",
      "Body mass index 19.1-28.7 kg/m2 (mean 23.4). The PK model carried no",
      "covariates (Hellinga 2023 STAR Methods, 'No covariates were included in",
      "the pharmacokinetic model analysis'). Estimation used NONMEM VII with SAEM",
      "followed by importance-sampling objective-function evaluation.",
      sep = " "
    )
  )

  ini({
    # ========================================================================
    # Structural parameters: two-compartment disposition with zero-order input
    # from the tablet straight into the central (blood) compartment -- the
    # authors deliberately used a zero-order infusion duration from intake to
    # blood instead of a first-order absorption compartment (Hellinga 2023 STAR
    # Methods: 'Rather than using an absorption compartment, we used the
    # zero-order infusion duration from tablet into the blood'). Estimates are
    # for a 70 kg individual (Results).
    # ========================================================================
    lvc <- log(90); label("Central volume V1 (L)") # Hellinga 2023 Results: V1 = 90 +/- 6 L/70 kg
    lvp <- log(557); label("Peripheral volume V2 (L)") # Hellinga 2023 Results: V2 = 557 +/- 24 L/70 kg
    lcl <- log(197); label("Elimination clearance CL (L/h)") # Hellinga 2023 Results: CL = 197 L/h for a 70 kg individual
    lq <- log(726); label("Intercompartmental clearance CL2 (L/h)") # Hellinga 2023 Results: CL2 = 726 +/- 34 L/h
    ld1 <- log(1.2); label("Zero-order input duration from tablet into blood (h)") # Hellinga 2023 Results: tapentadol absorption time from intake to blood = 1.2 +/- 0.1 h

    # ========================================================================
    # Inter-individual variability
    # Exponential IIV on clearance only (Hellinga 2023 Results, 'between-subject
    # variance 0.06'). Reported on the NONMEM variance scale -- the same
    # sentence labels it 'variance' -- so the omega^2 value is used verbatim
    # with no log(1 + CV^2) conversion. sqrt(0.06) = 0.245, i.e. ~24.5% apparent
    # CV on CL.
    # ========================================================================
    etalcl ~ 0.06 # Hellinga 2023 Results: between-subject variance on CL = 0.06 +/- 0.02

    # ========================================================================
    # Residual error
    # Proportional residual error (Hellinga 2023 Results, 'residual error
    # 0.015'). Reported on the NONMEM variance scale, consistent with the
    # between-subject 'variance 0.06' in the same sentence, so the proportional
    # SD is sqrt(0.015) = 0.122 (~12.2% CV). The PK fit is shown in Figure 2.
    # ========================================================================
    propSd <- sqrt(0.015); label("Proportional residual error SD (fraction)") # Hellinga 2023 Results: residual error = 0.015 +/- 0.002 (NONMEM variance; SD = sqrt(0.015))
  })

  model({
    # ---- Individual parameters ---------------------------------------------
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    d1 <- exp(ld1)

    # ---- Micro-constants ---------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- ODE system --------------------------------------------------------
    # Dose records target the central compartment with rate = -2 so rxode2 uses
    # the modelled zero-order duration d1 (the tablet-to-blood input time).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    dur(central) <- d1

    # Amounts are in mg and vc is in L, so central / vc is mg/L; multiply by
    # 1000 to report ng/mL, the unit in which tapentadol was assayed
    # (LC-MS/MS validated 0.1-1900 ng/mL).
    Cc <- (central / vc) * 1000

    Cc ~ prop(propSd)
  })
}
