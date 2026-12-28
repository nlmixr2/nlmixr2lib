Grisic_2020_cetuximab_tvarcl <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab in adults with metastatic colorectal cancer, with a linear clearance that declines sigmoidally with time since the first dose (TVARCL; an alternative to the final model in Grisic 2020, Table 2)"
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
    # Structural parameters: Grisic 2020 Table 2, column 'TVARCL'.
    lcl <- log(0.0262); label("Baseline linear clearance (L/h)") # Table 2: LCL = 0.0262 L/h (RSE 3%)
    lvc <- log(3.67); label("Central volume of distribution (L)") # Table 2: V1 = 3.67 L (RSE 3%)
    lq <- log(0.0282); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0282 L/h (RSE 12%)
    lvp <- log(1.65); label("Peripheral volume of distribution (L)") # Table 2: V2 = 1.65 L (RSE 11%)

    # Time-varying linear clearance (Equation 2):
    #   CL(t) = CL * exp((Imax + eta) * t^gamma / (T50^gamma + t^gamma))
    cl_time_max <- -0.196; label("Maximal change in log linear clearance as time grows large (unitless)") # Table 2: Imax = -19.6 percent (RSE 16%)
    lcl_t50 <- log(7.26 * 168); label("Time since first dose at half-maximal clearance change (h)") # Table 2: T50 = 7.26 weeks (RSE 15%) = 1219.68 h
    lcl_time_hill <- log(2.54); label("Sigmoidicity of the time-varying clearance (unitless)") # Table 2: gamma = 2.54 (RSE 24%)

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)), as for the final model.
    etalcl ~ 0.366^2 # Table 2 column 'TVARCL': eta LCL 36.6 CV% (RSE 6%, shrinkage 6%)
    etalvc ~ 0.273^2 # Table 2 column 'TVARCL': eta V1 27.3 CV% (RSE 10%, shrinkage 31%)
    etalvp ~ 0.841^2 # Table 2 column 'TVARCL': eta V2 84.1 CV% (RSE 9%, shrinkage 39%)
    etacl_time_max ~ 0.252^2 # Table 2 column 'TVARCL': eta Imax (row 'eta Tmax') 25.2 CV% (RSE 11%, shrinkage 29%); additive on Imax

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), the log-scale form of a combined additive +
    # proportional error summed in quadrature.
    addSd <- 7.79; label("Additive residual error (mg/L)") # Table 2 column 'TVARCL': additive RUV 7.79 mg/L (RSE 12%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.228; label("Residual SD on the log scale, proportional part (unitless)") # Table 2 column 'TVARCL': proportional RUV 22.8 CV% (RSE 4%)

  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    cl_t50 <- exp(lcl_t50)
    cl_time_hill <- exp(lcl_time_hill)

    # Linear clearance changes with time since the first dose (NONMEM T, h).
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_lin <- cl * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    Cc <- central / vc

    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - cl_lin * Cc
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
