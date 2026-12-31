Grisic_2020_cetuximab_mmcl_lcl <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab in adults with metastatic colorectal cancer, with parallel linear and Michaelis-Menten elimination (MMCL + LCL; an alternative to the final model in Grisic 2020, Table 2)"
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
    # Structural parameters: Grisic 2020 Table 2, column 'MMCL + LCL'.
    lcl <- log(0.0153); label("Linear clearance (L/h)") # Table 2: LCL = 0.0153 L/h (RSE 4%)
    lvc <- log(3.71); label("Central volume of distribution (L)") # Table 2: V1 = 3.71 L (RSE 2%)
    lq <- log(0.0323); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0323 L/h (RSE 4%)
    lvp <- log(3.25); label("Peripheral volume of distribution (L)") # Table 2: V2 = 3.25 L (RSE 6%)
    lkm <- log(9.81); label("Michaelis-Menten constant (mg/L)") # Table 2: KM = 9.81 mg/L (RSE 5%)
    lvmax <- log(0.882); label("Maximum rate of saturable elimination (mg/h)") # Table 2: Vmax = 0.882 mg/h (RSE 5%)

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)), as for the final model.
    etalcl ~ 0.379^2 # Table 2 column 'MMCL + LCL': eta LCL 37.9 CV% (RSE 8%, shrinkage 19%)
    etalvc ~ 0.259^2 # Table 2 column 'MMCL + LCL': eta V1 25.9 CV% (RSE 11%, shrinkage 32%)
    etalvp ~ 0.612^2 # Table 2 column 'MMCL + LCL': eta V2 61.2 CV% (RSE 9%, shrinkage 27%)
    etalvmax ~ 0.436^2 # Table 2 column 'MMCL + LCL': eta Vmax 43.6 CV% (RSE 10%, shrinkage 34%)

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), the log-scale form of a combined additive +
    # proportional error summed in quadrature.
    addSd <- 5.85; label("Additive residual error (mg/L)") # Table 2 column 'MMCL + LCL': additive RUV 5.85 mg/L (RSE 12%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.24; label("Residual SD on the log scale, proportional part (unitless)") # Table 2 column 'MMCL + LCL': proportional RUV 24.0 CV% (RSE 4%)

  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    km <- exp(lkm)
    vmax <- exp(lvmax + etalvmax)

    Cc <- central / vc

    # Equation 4: parallel linear and Michaelis-Menten elimination.
    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - cl * Cc - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
