Grisic_2020_cetuximab_lcl_zo <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab in adults with metastatic colorectal cancer, with parallel linear clearance and zero-order elimination (LCL + 0.EL; an alternative to the final model in Grisic 2020, Table 2)"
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
    # Structural parameters: Grisic 2020 Table 2, column 'LCL + 0.EL' (no RSEs
    # printed for this column).
    lcl <- log(0.0206); label("Linear clearance (L/h)") # Table 2: LCL = 0.0206 L/h
    lvc <- log(3.82); label("Central volume of distribution (L)") # Table 2: V1 = 3.82 L
    lq <- log(0.0216); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0216 L/h
    lvp <- log(3.31); label("Peripheral volume of distribution (L)") # Table 2: V2 = 3.31 L
    lk0_elimination <- log(0.0472); label("Zero-order elimination rate from the central compartment (mg/h)") # Table 2: K0 = 0.0472 mg/h

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)), as for the final model.
    etalcl ~ 0.394^2 # Table 2 column 'LCL + 0.EL': eta LCL 39.4 CV% (shrinkage 8%)
    etalvc ~ 0.274^2 # Table 2 column 'LCL + 0.EL': eta V1 27.4 CV% (shrinkage 32%)
    etalvp ~ 1.044^2 # Table 2 column 'LCL + 0.EL': eta V2 104.4 CV% (shrinkage 29%)
    etalk0_elimination ~ 1.503^2 # Table 2 column 'LCL + 0.EL': eta K0 150.3 CV% (shrinkage 57%)

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), the log-scale form of a combined additive +
    # proportional error summed in quadrature.
    addSd <- 8.65; label("Additive residual error (mg/L)") # Table 2 column 'LCL + 0.EL': additive RUV 8.65 mg/L
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.229; label("Residual SD on the log scale, proportional part (unitless)") # Table 2 column 'LCL + 0.EL': proportional RUV 22.9 CV%
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    k0_elimination <- exp(lk0_elimination + etalk0_elimination)

    Cc <- central / vc

    # Equation 6: linear clearance plus a zero-order elimination, as printed
    # (no guard as the amount approaches zero).
    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - cl * Cc - k0_elimination
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
