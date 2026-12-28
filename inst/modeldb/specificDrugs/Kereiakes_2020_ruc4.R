Kereiakes_2020_ruc4 <- function() {
  description <- "Two-compartment population PK with first-order lagged subcutaneous absorption and a direct sigmoidal Emax PK/PD model for inhibition of platelet aggregation (IPA) of the glycoprotein IIb/IIIa inhibitor RUC-4 in healthy volunteers and stable coronary-artery-disease patients"
  reference <- "Kereiakes DJ, Henry TD, DeMaria AN, et al. First Human Use of RUC-4: A Nonactivating Second-Generation Small-Molecule Platelet Glycoprotein IIb/IIIa (Integrin alphaIIbbeta3) Inhibitor Designed for Subcutaneous Point-of-Care Treatment of ST-Segment-Elevation Myocardial Infarction. J Am Heart Assoc. 2020;9(17):e016552. doi:10.1161/JAHA.120.016552"
  vignette <- "Kereiakes_2020_ruc4"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Only significant covariate in the model; shared power exponent on the",
        "clearances (CL, Q) and on the volumes (Vc, Vp). Reference weight not",
        "reported by the paper; centered at 85 kg (the ~86-88 kg geometric-mean",
        "weight of the PK population) so a typical subject reproduces the",
        "reported geometric-mean parameters. See vignette Assumptions."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "RUC-4", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "RUC-4", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "RUC-4", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "18-74 years",
    age_median = "45.1 years (healthy volunteers), 65.0 years (stable CAD)",
    weight_range = "52-120 kg",
    weight_median = "84.3 kg (healthy volunteers), 90.0 kg (stable CAD) mean",
    sex_female_pct = 31.8,
    disease_state = "healthy volunteers and patients with stable coronary artery disease receiving aspirin",
    dose_range = "0.040, 0.050, 0.075 mg/kg single subcutaneous dose",
    regions = "United States",
    notes = paste(
      "Phase 1 dose-escalation study (NCT03844191).",
      "38 RUC-4-treated subjects (14 healthy volunteers, 24 stable CAD) in the",
      "PK/PD analysis; 6 placebo subjects excluded from PK. Whole-blood RUC-4",
      "levels by LC-MS/MS. Demographics from Table 2."
    )
  )

  ini({
    # Structural PK -- 2-compartment, first-order lagged SC absorption.
    # Values are geometric means of individual estimates, final model (all
    # subjects, including subject 2019), Table S6.
    lka <- log(0.135)
    label("Absorption rate constant (1/min)") # Table S6 Ka = 0.135 /min; main text
    ltlag <- log(2.84)
    label("Absorption lag time (min)") # Table S6 Tlag = 2.84 min (main text 2.85)
    lvc <- log(48.4)
    label("Apparent central volume of distribution Vc/F (L)") # Table S6 Vc/F = 48.4 L
    lvp <- log(221)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Table S6 Vp/F = 221 L
    lcl <- log(0.485)
    label("Apparent clearance CL/F (L/min)") # Table S6 CL/F = 0.485 L/min
    lq <- log(0.527)
    label("Apparent intercompartmental clearance Q/F (L/min)") # Table S6 CLd/F = 0.527 L/min

    # Weight effect -- one shared exponent per parameter class (Table S6).
    cov_wt_cl_q <- 0.420
    label("Power exponent of weight on clearances CL and Q (unitless)") # Table S6 'Weight exponent on clearances' = 0.420
    cov_wt_vc_vp <- 0.384
    label("Power exponent of weight on volumes Vc and Vp (unitless)") # Table S6 'Weight exponent on volumes' = 0.384

    # Structural PD -- direct sigmoidal Emax on inhibition of platelet
    # aggregation (IPA, %), driven by whole-blood RUC-4 concentration.
    lemax <- fixed(log(100))
    label("Maximum inhibition of platelet aggregation (%)") # main text: Emax fixed at 100%
    lec50 <- log(33.9)
    label("RUC-4 concentration giving 50% of maximum IPA (ng/mL)") # Table S7 C50 = 33.9 ng/mL
    hill <- 1.31
    label("Hill coefficient of the IPA concentration-response (unitless)") # Table S7 Gamma = 1.31

    # IIV. The paper reports only the geometric CV% of individual estimates
    # (Tables S6/S7), not the NONMEM OMEGA matrix; converted to log-normal
    # variances as omega^2 = log(CV^2 + 1). For weight-affected parameters the
    # CV% also carries weight-explained spread, so IIV may be modestly
    # overstated (see vignette Assumptions).
    etalka ~ 0.2066 # geoCV 47.9%: log(0.479^2 + 1)
    etaltlag ~ 0.02783 # geoCV 16.8%: log(0.168^2 + 1)
    etalvc ~ 0.1785 # geoCV 44.2%: log(0.442^2 + 1)
    etalvp ~ 0.007250 # geoCV 8.53%: log(0.0853^2 + 1)
    etalcl ~ 0.1264 # geoCV 36.7%: log(0.367^2 + 1)
    etalq ~ 0.03620 # geoCV 19.2%: log(0.192^2 + 1)
    etalec50 ~ 0.04684 # geoCV 21.9%: log(0.219^2 + 1)

    # Residual error.
    propSd <- 0.174
    label("Proportional residual error on RUC-4 concentration (fraction)") # main text: PK residual variability 17.4%
    propSd_ipa <- 0.31
    label("Proportional residual error on IPA (fraction)") # main text: PD residual variability ~31%
  })

  model({
    # Individual PK parameters; weight power model centered at 85 kg (reference
    # weight not reported -- see the covariate note / vignette Assumptions).
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl) * (WT / 85)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 85)^cov_wt_vc_vp
    q <- exp(lq + etalq) * (WT / 85)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 85)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Whole-blood concentration (ng/mL): central is in mg, vc in L, so
    # central/vc is mg/L = 1000 ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)

    # Direct sigmoidal Emax PK/PD for inhibition of platelet aggregation (%).
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    ipa <- emax * Cc^hill / (ec50^hill + Cc^hill)
    ipa ~ prop(propSd_ipa)
  })
}
