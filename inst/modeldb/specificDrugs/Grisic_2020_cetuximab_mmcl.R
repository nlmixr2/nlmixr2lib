Grisic_2020_cetuximab_mmcl <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab in adults with metastatic colorectal cancer, with Michaelis-Menten elimination only (MMCL; an alternative to the final model in Grisic 2020, Table 2)"
  reference <- paste(
    "Grisic AM, Khandelwal A, Bertolino M, Huisinga W, Girard P, Kloft C.",
    "Semimechanistic Clearance Models of Oncology Biotherapeutics and",
    "Impact of Study Design: Cetuximab as a Case Study.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(11):628.",
    "doi:10.1002/psp4.12558.",
    sep = " "
  )
  vignette <- "Grisic_2020_cetuximab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "cetuximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cetuximab", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 226L,
    n_studies = 2L,
    n_observations = 3821L,
    age_range = "26-81 years",
    age_median = "61 years",
    weight_range = "41-132 kg",
    weight_median = "72 kg",
    bsa_range = "1.37-2.70 m^2",
    bsa_median = "1.85 m^2",
    sex_female_pct = 36,
    disease_state = "Advanced / metastatic colorectal cancer (mCRC); 36% RAS-mutant; ECOG 0/1/2 in 68/31/1%; 28% achieved a RECIST response.",
    dose_range = "Cetuximab IV 400 mg/m^2 loading (2 h) then 250 mg/m^2 weekly (1 h) (approved regimen), or 400-700 mg/m^2 every 2 weeks (phase I arm B), or weekly escalation by 50 mg/m^2 up to 500 mg/m^2 (EVEREST group B). Combined with FOLFIRI (phase I, from week 7) or irinotecan (EVEREST). Median treatment duration 5.8 months (0.25-27.3).",
    regions = "Not stated (two multicentre trials: a phase I trial, N = 62, and the phase I/II EVEREST trial, N = 164).",
    notes = "Baseline characteristics from Grisic 2020 Table 1. Alternative clearance model fitted to the same data and compared with the final MMCL + TVARCL model (Grisic_2020_cetuximab) in Table 2; it was not retained. Doses are in mg; the paper's mg/m^2 doses need body surface area to convert, but BSA does not enter this base model."
  )

  ini({
    # Structural parameters: Grisic 2020 Table 2, column 'MMCL'.
    lvc <- log(3.75); label("Central volume of distribution (L)") # Table 2: V1 = 3.75 L (RSE 3%)
    lq <- log(0.0332); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0332 L/h (RSE 19%)
    lvp <- log(2.67); label("Peripheral volume of distribution (L)") # Table 2: V2 = 2.67 L (RSE 8%)
    lkm <- log(283); label("Michaelis-Menten constant (mg/L)") # Table 2: KM = 283 mg/L (RSE 26%)
    lvmax <- log(9.48); label("Maximum rate of saturable elimination (mg/h)") # Table 2: Vmax = 9.48 mg/h (RSE 17%)

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)), as for the final model.
    etalvc ~ 0.264^2 # Table 2 column 'MMCL': eta V1 26.4 CV% (RSE 15%, shrinkage 32%)
    etalvp ~ 0.834^2 # Table 2 column 'MMCL': eta V2 83.4 CV% (RSE 17%, shrinkage 29%)
    etalvmax ~ 0.305^2 # Table 2 column 'MMCL': eta Vmax 30.5 CV% (RSE 9%, shrinkage 6%)

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), the log-scale form of a combined additive +
    # proportional error summed in quadrature.
    addSd <- 8.14; label("Additive residual error (mg/L)") # Table 2 column 'MMCL': additive RUV 8.14 mg/L (RSE 13%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.234; label("Residual SD on the log scale, proportional part (unitless)") # Table 2 column 'MMCL': proportional RUV 23.4 CV% (RSE 5%)

  })
  model({
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    km <- exp(lkm)
    vmax <- exp(lvmax + etalvmax)

    Cc <- central / vc

    # Equation 3: Michaelis-Menten elimination only.
    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
