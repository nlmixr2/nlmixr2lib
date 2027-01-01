Zhang_2015_zgpdox_micelles_rat <- function() {
  description <- paste0(
    "Preclinical (rat). Two-compartment intravenous plasma PK model for ",
    "Z-GP-Dox (an FAP-alpha-activated doxorubicin prodrug) administered as ",
    "lecithin/sodium-oleate mixed nanomicelles (ZGD-MNs, 86.6 nm) in male ",
    "Sprague-Dawley rats (Zhang et al. 2015, Int J Nanomedicine, Table 1 ",
    "and Figure 7). Fitted in WinNonlin to pooled destructive-sampling plasma ",
    "data after a 10 mg/kg IV bolus. Deterministic typical-value model: no ",
    "inter-individual or residual variance magnitude is reported. The ",
    "cosolvent control arm and whole-body PBPK models from the same study ",
    "are separate models (Zhang_2015_zgpdox_cosolvent_rat, ",
    "Zhang_2015_zgpdox_cosolvent_rat_pbpk, and ",
    "Zhang_2015_zgpdox_micelles_rat_pbpk)."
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
    dose_range = "10 mg/kg Z-GP-Dox intravenous bolus as lecithin/sodium-oleate mixed nanomicelles (ZGD-MNs).",
    regions = "Jinan University, Guangzhou, China",
    notes = paste0(
      "Destructive sampling: n = 5 rats per time point at 5, 15, and 30 min ",
      "and 1, 2, 4, 6, and 8 h (8 time points; 40 rats in the micelle arm; ",
      "Methods 'Pharmacokinetic study of Z-GP-Dox'). Plasma Z-GP-Dox was ",
      "assayed by UPLC-QTOF/MS and fitted with a two-compartment IV model in ",
      "WinNonlin (Table 1, Figure 7)."
    )
  )

  ini({
    # Two-compartment plasma PK parameters -- Table 1, 'Micelles' column
    # (mean +/- SD from WinNonlin fit; dose in mg/kg divided by volume in
    # L/kg gives plasma concentration in mg/L = ug/mL).
    lcl <- log(4.01)
    label("Clearance (L/h/kg)") # Table 1, row 'CL', Micelles = 4.01 +/- 0.661 L/h/kg
    lvc <- log(0.983)
    label("Central volume of distribution (L/kg)") # Table 1, row 'V', Micelles = 0.983 +/- 0.446 L/kg
    lq <- log(1.87)
    label("Intercompartmental clearance (L/h/kg)") # Table 1, row 'CL2', Micelles = 1.87 +/- 0.713 L/h/kg
    lvp <- log(2.67)
    label("Peripheral volume of distribution (L/kg)") # Table 1, row 'V2', Micelles = 2.67 +/- 0.782 L/kg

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
