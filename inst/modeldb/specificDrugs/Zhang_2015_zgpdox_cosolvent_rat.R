Zhang_2015_zgpdox_cosolvent_rat <- function() {
  description <- paste0(
    "Preclinical (rat). Two-compartment intravenous plasma PK model for ",
    "Z-GP-Dox (an FAP-alpha-activated doxorubicin prodrug) administered as a ",
    "45% propylene-glycerol cosolvent control solution in male Sprague-Dawley ",
    "rats (Zhang et al. 2015, Int J Nanomedicine, Table 1 and Figure 7). ",
    "Fitted in WinNonlin to pooled destructive-sampling plasma data after a ",
    "10 mg/kg IV bolus. Deterministic typical-value model: no inter-individual ",
    "or residual variance magnitude is reported. The mixed-nanomicelle arm ",
    "and whole-body PBPK models from the same study are separate models ",
    "(Zhang_2015_zgpdox_micelles_rat, Zhang_2015_zgpdox_cosolvent_rat_pbpk, ",
    "and Zhang_2015_zgpdox_micelles_rat_pbpk)."
  )
  reference <- paste0(
    "Zhang Y, Zhang X, Liu H, Cai S, Wu B. Mixed nanomicelles as potential ",
    "carriers for systemic delivery of Z-GP-Dox, an FAP-alpha-based ",
    "doxorubicin prodrug: formulation and pharmacokinetic evaluation. Int J ",
    "Nanomedicine. 2015;10:1625-1636. doi:10.2147/IJN.S75954"
  )
  vignette <- "Zhang_2015_zgpdox"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "Z-GP-Dox", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "Z-GP-Dox", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = NULL,
    weight_range = "180-220 g",
    sex_female_pct = 0,
    disease_state = "Healthy rats.",
    dose_range = "10 mg/kg Z-GP-Dox intravenous bolus in 45% propylene-glycerol cosolvent (control).",
    regions = "Jinan University, Guangzhou, China",
    notes = paste0(
      "Destructive sampling: n = 5 rats per time point at 5, 15, and 30 min ",
      "and 1, 2, 4, 6, and 8 h (8 time points; 40 rats in the control arm; ",
      "Methods 'Pharmacokinetic study of Z-GP-Dox'). Plasma Z-GP-Dox was ",
      "assayed by UPLC-QTOF/MS and fitted with a two-compartment IV model in ",
      "WinNonlin (Table 1, Figure 7)."
    )
  )

  ini({
    # Two-compartment plasma PK parameters -- Table 1, 'Cosolvent' column
    # (mean +/- SD from WinNonlin fit; dose in mg/kg divided by volume in
    # L/kg gives plasma concentration in mg/L = ug/mL).
    lcl <- log(1.53)
    label("Clearance (L/h/kg)") # Table 1, row 'CL', Cosolvent = 1.53 +/- 0.194 L/h/kg
    lvc <- log(0.678)
    label("Central volume of distribution (L/kg)") # Table 1, row 'V', Cosolvent = 0.678 +/- 0.215 L/kg
    lq <- log(6.44)
    label("Intercompartmental clearance (L/h/kg)") # Table 1, row 'CL2', Cosolvent = 6.44 +/- 0.758 L/h/kg
    lvp <- log(4.84)
    label("Peripheral volume of distribution (L/kg)") # Table 1, row 'V2', Cosolvent = 4.84 +/- 0.620 L/kg

    # Residual error -- magnitude not reported in source; encoded as zero
    # for typical-value simulation.
    propSd <- fixed(0)
    label("Proportional residual error; zero because not reported in source (fraction)") # Table 1 reports parameter SDs only, no residual error magnitude
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
