Grisic_2020_cetuximab <- function() {
  description <- "Two-compartment population PK model for intravenous cetuximab (anti-EGFR chimeric IgG1) in adults with metastatic colorectal cancer, with parallel Michaelis-Menten elimination and a linear clearance that declines sigmoidally with time since the first dose (MMCL + TVARCL; the final base model of Grisic 2020, Table 2)"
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

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper's covariate step added baseline BSA as a power function (exponent held at 0.75 on CL and 1 on the volumes; Results, Covariate model) but did not report the re-estimated parameters, the reference BSA, or the new IIV. The only published parameter set is the base model of Table 2, which the authors also used as the reference model for their simulations, so BSA is not applied here. It is still needed to convert the mg/m^2 doses to mg.",
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the full fixed-effects covariate model; not statistically or clinically relevant (Figure S2).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = NULL,
      notes = "Screened in the full fixed-effects covariate model; not statistically or clinically relevant (Figure S2).",
      source_name = "SEX"
    ),
    WHO_PS = list(
      description = "ECOG performance status (ordinal 0-2 in this population)",
      units = "(score)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened in the full fixed-effects covariate model; not statistically or clinically relevant (Figure S2). RAS mutation status, dose group, irinotecan and 5-fluorouracil/folinic acid co-medication, and serum amphiregulin, EGF, IL-8, TGF-alpha and VEGF were screened the same way and likewise not retained, as was creatinine clearance (mL/min).",
      source_name = "ECOG"
    )
  )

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
    notes = "Baseline characteristics from Grisic 2020 Table 1. The time-varying clearance uses the time since the first cetuximab dose."
  )

  ini({
    # Structural parameters: Grisic 2020 Table 2, column 'MMCL + TVARCL'.
    lcl <- log(0.0174); label("Baseline linear clearance (L/h)") # Table 2: LCL = 0.0174 L/h (RSE 5%)
    lvc <- log(3.65); label("Central volume of distribution (L)") # Table 2: V1 = 3.65 L (RSE 3%)
    lq <- log(0.0368); label("Intercompartmental clearance (L/h)") # Table 2: Q = 0.0368 L/h (RSE 5%)
    lvp <- log(2.65); label("Peripheral volume of distribution (L)") # Table 2: V2 = 2.65 L (RSE 4%)
    lkm <- log(13.3); label("Michaelis-Menten constant (mg/L)") # Table 2: KM = 13.3 mg/L (RSE 21%)
    lvmax <- log(0.861); label("Maximum rate of saturable elimination (mg/h)") # Table 2: Vmax = 0.861 mg/h (RSE 5%)

    # Time-varying linear clearance (Equation 5; supplement NONMEM $DES):
    #   CL(t) = CL * exp((Imax + eta) * t^gamma / (T50^gamma + t^gamma))
    cl_time_max <- -0.231; label("Maximal change in log linear clearance as time grows large (unitless)") # Table 2: Imax = -23.1 percent (RSE 20%); Table S2 calls the estimated quantity ln(Imax)
    lcl_t50 <- log(20.5 * 168); label("Time since first dose at half-maximal clearance change (h)") # Table 2: T50 = 20.5 weeks (RSE 29%) = 3444 h; NONMEM time is in hours (TT50 initial 168)
    cl_time_hill <- fixed(1); label("Sigmoidicity of the time-varying clearance (unitless)") # Table 2: gamma = 1 FIX

    # IIV. Table 2 prints each as a CV% from PsN; the variance is (CV/100)^2
    # (CV% = 100 * sqrt(omega^2)). See the vignette for why that reading,
    # not log(1 + CV^2), was used.
    etalcl ~ 0.361^2 # Table 2: eta LCL 36.1 CV% (RSE 23%, shrinkage 23%)
    etalvc ~ 0.262^2 # Table 2: eta V1 26.2 CV% (RSE 10%, shrinkage 32%)
    etalvp ~ 0.613^2 # Table 2: eta V2 61.3 CV% (RSE 14%, shrinkage 32%)
    etalvmax ~ 0.488^2 # Table 2: eta Vmax 48.8 CV% (RSE 12%, shrinkage 12%)
    etacl_time_max ~ 0.515^2 # Table 2: eta Imax (row 'eta Tmax') 51.5 CV% (RSE 18%, shrinkage 35%); additive on Imax

    # Residual error: log-transform-both-sides with W = sqrt(add^2/F^2 + prop^2)
    # (supplement NONMEM $ERROR), i.e. the log-scale form of a combined
    # additive + proportional error summed in quadrature.
    addSd <- 4.85; label("Additive residual error (mg/L)") # Table 2: additive RUV 4.85 mg/L (RSE 22%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    expSd <- 0.235; label("Residual SD on the log scale, proportional part (unitless)") # Table 2: proportional RUV 23.5 CV% (RSE 4%)
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    km <- exp(lkm)
    vmax <- exp(lvmax + etalvmax)
    cl_t50 <- exp(lcl_t50)

    # Linear clearance changes with time since the first dose (NONMEM T, h).
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_lin <- cl * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    Cc <- central / vc

    d/dt(central) <- -q / vc * central + q / vp * peripheral1 - cl_lin * Cc - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
