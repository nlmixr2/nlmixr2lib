Herrera_2021_apixaban_dog <- function() {
  description <- "Preclinical (dog). One-compartment PK model for the direct factor-Xa inhibitor apixaban in healthy mixed-breed dogs, fitted to single intravenous (0.18 mg/kg) and single oral (0.2 mg/kg) doses by compartmental analysis. Disposition (CL, central volume, first-order elimination) is taken from the intravenous fit; first-order oral absorption with a dissolution/gastric-emptying lag time and partial oral bioavailability are taken from the oral fit. A direct (instantaneous) Emax function relates the plasma apixaban concentration to the apixaban-calibrated anti-Xa activity (Herrera 2021)"
  reference <- paste(
    "Herrera ND, Birschmann I, Wolny M, Papich MG, Brooks MB, Goggs R.",
    "Pharmacokinetics and Biologic Activity of Apixaban in Healthy Dogs.",
    "Front Vet Sci. 2021;8:702821. doi:10.3389/fvets.2021.702821.",
    sep = " "
  )
  vignette <- "Herrera_2021_apixaban_dog"

  # Body weight linearly scales the per-kilogram clearance and volume reported
  # by the authors (CL in mL/h/kg, Vd in mL/kg; Tables 1 and 3), so doses are
  # given as absolute amounts (mg). central/vc is mg/L = ug/mL; the x1000 in Cc
  # reports ng/mL, the unit of apixaban concentration and anti-Xa activity used
  # throughout the paper.
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      source_name = "body weight",
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Linearly scales CL and central volume (the authors report both per kg:",
        "CL in mL/h/kg, Vd in mL/kg). Study dogs weighed 10.5-17.2 kg."
      )
    )
  )

  compartmentData <- list(
    depot = list(analyte = "apixaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "apixaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "dog (mixed-breed)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "4.1-6.4 years",
    weight_range = "10.5-17.2 kg",
    sex_female_pct = 66.7,
    disease_state = "Healthy",
    dose_range = paste(
      "Single intravenous bolus (over 2 min) of a mean 0.18 mg/kg (custom",
      "2.5 mg/mL formulation), and, after a >=2-week washout, a single oral dose",
      "of a mean 0.20 mg/kg (custom 2-3 mg capsules). Fasted 8 h before dosing."
    ),
    regions = "USA (Cornell University)",
    notes = paste(
      "Six University-owned healthy adult mixed-breed dogs (four female, two",
      "male). Plasma apixaban quantitated by LC-MS/MS; apixaban-calibrated anti-Xa",
      "activity measured by a chromogenic bioassay. Compartmental PK by Phoenix",
      "WinNonlin: a one-compartment model was selected for the IV data (parsimony;",
      "2 of 6 dogs marginally favoured two compartments) and a one-compartment",
      "model with first-order input and a lag time for the oral data (oral fit",
      "n = 5; dog 6 could not be fitted because concentrations were still rising",
      "at the last sample). Parameters are reported as per-dog estimates with the",
      "cohort mean; no mixed-effects random effects or residual error were",
      "estimated, so this is a typical-value (deterministic) structural model."
    )
  )

  ini({
    # ---- Disposition: intravenous fit (Table 1, cohort mean) -----------------
    lcl <- log(0.0338)
    label("Clearance per kg body weight (L/h/kg)")
    # Table 1, CL mean = 33.8 mL/h/kg = 0.0338 L/h/kg (IV, mean dose 0.18 mg/kg)

    lvc <- log(0.177)
    label("Central volume of distribution per kg body weight (L/kg)")
    # Table 1, Vd mean = 177.0 mL/kg = 0.177 L/kg (IV). kel = CL/Vd = 0.191 /h,
    # consistent with Table 1 K10 mean ~0.2 /h and half-life 4.1 h.

    # ---- Absorption: oral fit (Table 3, cohort mean, n = 5) ------------------
    lka <- log(0.5)
    label("First-order oral absorption rate constant (1/h)")
    # Table 3, K01 mean = 0.5 /h (oral, mean dose 0.20 mg/kg)

    ltlag <- log(2.0)
    label("Oral absorption lag time (h)")
    # Table 3, TLag mean = 2.0 h (capsule dissolution and gastric emptying)

    lfdepot <- log(0.284)
    label("Oral bioavailability (fraction)")
    # Results 'Oral Apixaban' and Table 3, F mean = 28.4% = 0.284;
    # F = (AUC_PO/AUC_IV) x (Dose_IV/Dose_PO), Methods 'PK and PD Modeling'.

    # ---- Anti-Xa activity, direct Emax (Table 2, IV data) --------------------
    lemax <- log(1400.5)
    label("Maximal anti-Xa activity, apixaban-equivalent (ng/mL)")
    # Table 2, Emax = 1400.5 ng/mL (SE 66.5)

    lec50 <- log(1344.7)
    label("Plasma apixaban concentration giving half-maximal anti-Xa activity (ng/mL)")
    # Table 2, EC50 = 1344.7 ng/mL (SE 101.6)

    # ---- Residual error ------------------------------------------------------
    # The authors fitted individual dogs and reported cohort means only; no
    # residual-error or random-effect variance is reported for either the PK or
    # the anti-Xa Emax relationship, so both are held at zero (typical-value
    # model). See the vignette Assumptions and deviations section.
    propSd <- fixed(0)
    label("Proportional residual error on plasma apixaban; ZERO - not reported in source (fraction)")
    propSd_aXa <- fixed(0)
    label("Proportional residual error on anti-Xa activity; ZERO - not reported in source (fraction)")
  })

  model({
    # ---- Individual parameters -----------------------------------------------
    # CL and central volume are reported per kg and scale linearly with body
    # weight; ka, lag and F are dose-route properties and are not weight-scaled.
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    ka <- exp(lka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    kel <- cl / vc

    # ---- Plasma concentration ------------------------------------------------
    # central in mg, vc in L -> mg/L = ug/mL; x1000 reports ng/mL (paper unit).
    Cc <- central / vc * 1000

    # ---- Anti-Xa activity ----------------------------------------------------
    # Direct (instantaneous) Emax relating plasma apixaban to the
    # apixaban-calibrated anti-Xa chromogenic bioassay response (Methods 'PK and
    # PD Modeling', Figure 2A). hill = 1.
    aXa <- emax * Cc / (Cc + ec50)

    # ---- One-compartment disposition with first-order oral input -------------
    # IV doses enter central directly; oral doses enter depot (bioavailability
    # fdepot, lag time tlag) and are absorbed first order into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot
    alag(depot) <- tlag

    # ---- Residual error ------------------------------------------------------
    Cc ~ prop(propSd)
    aXa ~ prop(propSd_aXa)
  })
}
