Grisic_2020_cetuximab_lcl <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab in adults with metastatic colorectal cancer, with linear clearance only (LCL; an alternative to the final model in Grisic 2020, Table 2)"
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
    # Structural parameters: Grisic 2020 Table 2, column 'LCL'.
    lcl <- log(0.0222); label("Linear clearance (L/h)") # Table 2: LCL = 0.0222 L/h (RSE 3%)
    lvc <- log(3.84); label("Central volume of distribution (L)") # Table 2: V1 = 3.84 L (RSE 3%)
    lq <- log(0.0188); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0188 L/h (RSE 17%)
    lvp <- log(3.38); label("Peripheral volume of distribution (L)") # Table 2: V2 = 3.38 L (RSE 12%)

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)), as for the final model.
    etalcl ~ 0.383^2 # Table 2 column 'LCL': eta LCL 38.3 CV% (RSE 6%, shrinkage 6%)
    etalvc ~ 0.268^2 # Table 2 column 'LCL': eta V1 26.8 CV% (RSE 11%, shrinkage 31%)
    etalvp ~ 1.039^2 # Table 2 column 'LCL': eta V2 103.9 CV% (RSE 13%, shrinkage 27%)

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), the log-scale form of a combined additive +
    # proportional error summed in quadrature.
    addSd <- 9.44; label("Additive residual error (mg/L)") # Table 2 column 'LCL': additive RUV 9.44 mg/L (RSE 11%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.231; label("Residual SD on the log scale, proportional part (unitless)") # Table 2 column 'LCL': proportional RUV 23.1 CV% (RSE 5%)

  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    Cc <- central / vc

    # Equation 1: linear clearance only.
    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - cl * Cc
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
