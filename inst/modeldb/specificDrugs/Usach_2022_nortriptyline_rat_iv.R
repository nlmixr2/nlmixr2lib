Usach_2022_nortriptyline_rat_iv <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Two-compartment intravenous pharmacokinetic model for nortriptyline (NT)",
    "in rats (0.5 mg IV bolus), fitted in NONMEM to plasma concentration data",
    "from Almudever et al. (2010). Parameterised with total plasma clearance",
    "(CL), central volume (V1), peripheral volume (V2 = VT - V1), and",
    "intercompartmental clearance (CLic). Deterministic typical-value model",
    "(no between-subject variability or residual error reported). Companion",
    "to the in vitro skin permeation (Usach_2022_nortriptyline_rat_invitro)",
    "and in vivo transdermal (Usach_2022_nortriptyline_rat_transdermal) rat",
    "models from the same publication.",
    sep = " "
  )
  reference <- paste(
    "Usach I, Di Marco S, Diez O, Alos M, Peris JE.",
    "The Usefulness of In Vitro Percutaneous Absorption Experiments Applying",
    "the Infinite Dose Technique to Predict In Vivo Plasma Levels: Comparison",
    "of Model-Predicted and Observed Plasma Concentrations of Nortriptyline in",
    "Rats.",
    "Pharmaceutics. 2022;14(7):1457.",
    "doi:10.3390/pharmaceutics14071457.",
    "PMID: 35890351; PMCID: PMC9319520.",
    "IV rat concentration data from Almudever et al. (2010) J Chromatogr B",
    "878:841-844, doi:10.1016/j.jchromb.2010.01.033.",
    sep = " "
  )
  vignette <- "Usach_2022_nortriptyline"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nortriptyline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = "0.5 mg intravenous bolus",
    regions = "Spain (Valencia)",
    notes = paste(
      "Sections 2.7 and 3 (Table 1): two-compartment model fitted in NONMEM",
      "to plasma concentrations from a prior rat IV study (Almudever et al.",
      "2010, ref 27). Exact rat count in the IV dataset is not restated in",
      "Usach et al. (2022). Distribution parameters (V1, VT, CLic) were",
      "subsequently carried into the transdermal rat model."
    )
  )

  ini({
    # Structural PK parameters fitted in NONMEM (Table 1, value +/- SE);
    # no IIV or residual error reported.
    lcl <- log(1580)
    label("Total plasma clearance after IV dosing CL (mL/h)") # Table 1: CL = 1580 +/- 282 mL/h (value +/- SE)
    lvc <- log(488)
    label("Central compartment volume V1 (mL)") # Table 1: V1 = 488 +/- 65 mL (value +/- SE)
    lvp <- log(1080)
    label("Peripheral compartment volume V2, derived as VT - V1 (mL)") # Table 1 and Figure 3: VT = 1568 +/- 160 mL, V1 = 488 +/- 65 mL, V2 = VT - V1 = 1080 mL
    lq <- log(3340)
    label("Intercompartmental clearance CLic (mL/h)") # Table 1: CLic = 3340 +/- 933 mL/h (value +/- SE)

    # Residual error not reported in source; deterministic typical-value model
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)") # Not reported in Usach 2022; deterministic model
  })

  model({
    # 1. Individual parameters (deterministic; no IIV reported)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # 2. Micro-constants (Figure 3: k10 = CL/V1, k12 = CLic/V1, k21 = CLic/V2)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system (two-compartment disposition)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation (mg / mL * 1e6 = ng/mL)
    Cc <- 1e6 * central / vc
    Cc ~ prop(propSd)
  })
}
