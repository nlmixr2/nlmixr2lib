NasiriToosi_2014_tacrolimus <- function() {
  description <- "One-compartment population PK model with first-order absorption (ka fixed at 2 1/h) and first-order elimination for oral tacrolimus in Iranian adult liver transplant recipients (Nasiri-Toosi 2014), fitted in Monolix 3.1 to steady-state whole-blood trough concentrations. Typical values only: the paper reports CL/F and V/F but neither the inter-individual variances nor the magnitude of its constant (additive) residual error, so no IIV is carried and the additive residual SD is held at zero."
  reference <- "Nasiri-Toosi Z, Dashti-Khavidaki S, Nasiri-Toosi M, Jafarian A, Khalili H, Badri S, Sadrai S. Clinical Pharmacokinetics of Tacrolimus in Iranian Liver Transplant Recipients. Iran J Pharm Res. 2014;13(1):279-282. PMID: 24734081; PMCID: PMC3985261."
  vignette <- "NasiriToosi_2014_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = 226L,
    age_mean_sd = "38.0 +/- 12.4 years",
    weight_mean_sd = "66.1 +/- 12.6 kg",
    height_mean_sd = "166.4 +/- 7.8 cm",
    sex_female_pct = 50,
    race_ethnicity = "Iranian (race not otherwise reported)",
    disease_state = "Adult liver transplant recipients (indications: autoimmune liver disease 10, hepatitis B 7, cryptogenic cirrhosis 6, hepatitis C 5, Wilson's disease 2); no rejection episodes.",
    dose_range = "Oral tacrolimus started at 0.1 mg/kg twice daily and adjusted by TDM to troughs of 10-20 ng/mL (first 3 months post-transplant) and 5-15 ng/mL thereafter. Observed doses 0.02-0.14 mg/kg/day (mean 0.062 +/- 0.024 mg/kg/day).",
    regions = "Iran (Imam Khomeini Hospital Complex, Tehran University of Medical Sciences).",
    co_medication = "Mycophenolate mofetil and prednisolone; no patient received a drug known to interfere with tacrolimus metabolism.",
    sampling_design = "Retrospective TDM data: steady-state pre-morning-dose whole-blood troughs (about 7 per patient), 1.8-30 ng/mL (mean 11.1 +/- 6.8 ng/mL).",
    assay = "Dade Behring Emit 2000 tacrolimus immunoassay (whole blood); non-specific, cross-reacts with some metabolites.",
    notes = "Table 1 gives the baseline demographics (mean +/- SD)."
  )

  ini({
    # Methods ('Therapeutic drug monitoring and pharmacokinetic parameters
    # estimation'): ka 'was fixed at two hours-1 as previously reported'.
    lka <- fixed(log(2))
    label("Absorption rate constant ka (1/h)")

    # Results ('Pharmacokinetic results') and Abstract: CL/F = 9.3 +/- 0.96 L/h
    # (mean +/- standard error).
    lcl <- log(9.3)
    label("Apparent oral clearance CL/F (L/h)")

    # Results and Abstract: V/F = 101 +/- 29 L (mean +/- standard error).
    lvc <- log(101)
    label("Apparent volume of distribution V/F (L)")

    # Methods: 'A constant model was used to describe the residual
    # variability'; its magnitude is not reported, so it is held at zero.
    addSd <- fixed(0)
    label("Additive (constant) residual error SD; not reported (ng/mL)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
