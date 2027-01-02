Soto_2020_abrocitinib <- function() {
  description <- paste(
    "Kinetic-pharmacodynamic (K-PD) model of the platelet time-course after",
    "once-daily oral abrocitinib (JAK1 inhibitor) in adults with",
    "moderate-to-severe atopic dermatitis (Soto 2020, phase IIb dose-ranging",
    "study). No abrocitinib concentrations were used: each dose enters a",
    "virtual one-compartment body amount (depot_kpd, first-order elimination",
    "ke = 0.278 1/h) whose amount in mg, times a linear slope, inhibits",
    "platelet-progenitor proliferation in a Friberg semi-mechanistic chain",
    "(proliferating pool, three transit compartments, circulating platelets;",
    "mean transit time 197 h, feedback exponent 0.314). Lognormal IIV on",
    "baseline platelet count and slope with a small correlation; combined",
    "additive and proportional residual error on platelet count."
  )
  reference <- paste(
    "Soto E, Banfield C, Gupta P, Peterson MC.",
    "Kinetic-Pharmacodynamic Model of Platelet Time Course in Patients With",
    "Moderate-to-Severe Atopic Dermatitis Treated With Oral Janus Kinase 1",
    "Inhibitor Abrocitinib.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(10):553-560.",
    "doi:10.1002/psp4.12548.",
    sep = " "
  )
  vignette <- "Soto_2020_abrocitinib"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "x 1000/uL (platelet count; no drug concentration in this K-PD model)",
    PLT = "x 1000/uL (identical to 10^9/L)"
  )
  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(analyte = "abrocitinib", units = "mg", specimen = "not applicable", verified = TRUE),
    prol = list(analyte = "platelet progenitors", units = "x 1000/uL", specimen = "not applicable", verified = TRUE),
    transit1 = list(
      analyte = "platelet precursors (maturation 1)",
      units = "x 1000/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "platelet precursors (maturation 2)",
      units = "x 1000/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "platelet precursors (maturation 3)",
      units = "x 1000/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(analyte = "platelets", units = "x 1000/uL", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 264L,
    n_studies = 1L,
    n_observations = 2330L,
    age_range = "adults (18 years and older); age distribution not reported in this paper",
    weight_range = "not reported in this paper",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in this paper",
    disease_state = "Moderate-to-severe atopic dermatitis for at least 1 year (affected body surface area >= 10%, EASI >= 12, IGA >= 3) with inadequate response to, or medical inadvisability of, topical treatment",
    dose_range = "Placebo (n = 56) or oral abrocitinib 10 mg (n = 49), 30 mg (n = 51), 100 mg (n = 56) or 200 mg (n = 55) once daily for 12 weeks, then 4 weeks off treatment",
    regions = "Multicenter; sites not listed in this paper",
    baseline_platelets = "Group baselines 268-284 x 1000/uL",
    notes = "Phase IIb randomized, double-blind, placebo-controlled dose-ranging study (Gooderham 2019, JAMA Dermatol 155:1371, the paper's reference 5). 267 treated patients; 5 excluded (3 unreconcilable date/time records, 1 NONMEM numerical difficulty, 1 without platelet counts) and 2 randomized-but-untreated patients added for their screening and baseline counts, giving 2330 platelet counts from 264 patients. Platelets sampled at screening, baseline, weeks 1, 2, 4, 6, 8, 12 (on treatment) and 13, 14, 16 (follow-up). Results 'Data for analysis'."
  )

  ini({
    # K-PD drug input (Methods 'K-PD model'; Table 1).
    lkel <- fixed(log(0.278)); label("K-PD elimination rate constant ke of the virtual compartment (1/h)") # Table 1 'ke, hour-1' = 0.278, RSE 'NA' (not applicable: not estimated)
    lslope <- log(0.00231); label("Linear drug-effect slope on proliferation per mg in depot_kpd (1/mg)") # Table 1 'Slope, mg-1' = 0.00231 (RSE 10.8%)

    # Platelet system parameters (Methods 'PD semimechanistic model'; Table 1).
    lrbase <- log(272); label("Baseline circulating platelet count BASE = CircP0 (1000/uL)") # Table 1 'BASE, x 1,000/uL' = 272 (RSE 1.32%)
    lmtt <- log(197); label("Mean transit time MTT = 4 / ktr (h)") # Table 1 'MTT, hour' = 197 (RSE 5.7%)
    lpow_feedback <- log(0.314); label("Feedback exponent gamma on (CircP0 / CircP) (unitless)") # Table 1 'gamma' = 0.314 (RSE 10.6%)

    # IIV: %CV = sqrt(omega^2) * 100 (Methods 'Random effects model'), so
    # omega^2 = CV^2. BASE 21.2% -> 0.044944; slope 60% -> 0.36;
    # correlation -0.0258 -> cov = -0.0258 * 0.212 * 0.60 = -0.00328176.
    etalrbase + etalslope ~ c(0.044944, -0.00328176, 0.36) # Table 1 'IIV on BASE, %' = 21.2, 'IIV on slope, %' = 60, 'Correlation' = -0.0258

    # Residual error Y = F + eps1 + F * eps2 (Methods 'Random effects model').
    addSd <- 13.6; label("Additive residual SD on platelet count (1000/uL)") # Table 1 'Residual error (additive), x 1,000/uL' = 13.6
    propSd <- 0.0983; label("Proportional residual SD on platelet count (fraction)") # Table 1 'Residual error (proportional), %' = 9.83
  })

  model({
    kel <- exp(lkel)
    slope <- exp(lslope + etalslope)
    rbase <- exp(lrbase + etalrbase)
    mtt <- exp(lmtt)
    pow_feedback <- exp(lpow_feedback)

    # Figure 1: MTT = 4 / ktr with three transit compartments; ksyn = ktr and
    # kel(platelets) = ktr.
    ktr <- 4 / mtt

    # Methods 'K-PD model': dDrugAmount/dt = -ke * DrugAmount (bolus input)
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Methods: Drug effect = DrugAmount * Slope
    edrug <- slope * depot_kpd

    # Methods 'PD semimechanistic model' equations; Rbd = (CircP0 / CircP)^gamma
    d/dt(prol) <- ktr * prol * (rbase / circ)^pow_feedback * (1 - edrug) - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    PLT <- circ
    PLT ~ add(addSd) + prop(propSd)
  })
}
