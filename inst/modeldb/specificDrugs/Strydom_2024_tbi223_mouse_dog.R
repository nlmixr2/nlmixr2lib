Strydom_2024_tbi223_mouse_dog <- function() {
  description <- paste(
    "Preclinical (mouse + beagle dog). Interspecies population PK model of the oxazolidinone",
    "TBI-223 fitted jointly to C57BL/6 and BALB/c mice and beagle dogs: two-compartment",
    "model with first-order oral absorption (or intravenous bolus into central) and",
    "Michaelis-Menten elimination parameterised as intrinsic clearance CLint = Vmax/Km,",
    "allometric body-weight scaling of CLint and Q (exponent 0.75) and of both volumes",
    "(exponent 1) around the 10.3 kg median weight, a species-invariant Km, and an oral",
    "bioavailability estimated separately for each oral dose level (25, 100, 250 and 500",
    "mg/kg). Typical-value model (no between-animal variability reported). Appendix A",
    "(2018 translational report) of the supporting information."
  )
  reference <- paste(
    "Strydom N, Ernest JP, Imperial M, Solans BP, Wang Q, Tasneen R, Tyagi S, Soni H,",
    "Garcia A, Bigelow K, Gengenbacher M, Zimmerman M, Xie M, Sarathy JP, Yang TJ,",
    "Dartois V, Nuermberger EL, Savic RM. Dose optimization of TBI-223 for enhanced",
    "therapeutic benefit compared to linezolid in antituberculosis regimen.",
    "Nat Commun. 2024;15:7311. doi:10.1038/s41467-024-50781-4",
    "(Supplementary Appendix A, Strydom N, Savic R, Translational modelling of linezolid",
    "and a new oxazolidinone antibiotic, TBI-223, UCSF report, 23 October 2018)"
  )
  vignette <- "Strydom_2024_tbi223_linezolid_tuberculosis"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CLint, Q, Vc and Vp around the 10.3 kg median weight of the pooled animals (Appendix A Eq. 6, Table 1A). Mice about 0.025-0.030 kg, beagle dogs about 10 kg.",
      source_name = "Wt"
    ),
    DOSE_TBI223_MGKG = list(
      description = "Oral TBI-223 dose of the record's dose group, in mg/kg",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Selects the dose-level bioavailability (Appendix A Table 1A F25 / F100 / F250 / F500 mg/kg). Doses below 100 mg/kg take F25, below 250 take F100, below 500 take F250, and 500 or more take F500. Not used for intravenous doses into central.",
      source_name = "DOSE (mg/kg)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "TBI-223", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBI-223", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "TBI-223", units = "mg", specimen = "plasma", verified = TRUE)
  )
  population <- list(
    species = "mouse (C57BL/6, BALB/c) + beagle dog",
    n_observations = "330 plasma concentrations: 141 C57BL/6 mice, 45 BALB/c mice, 144 beagle dogs (Appendix A section 4.1)",
    weight_range = "about 0.025 kg (BALB/c), 0.030 kg (C57BL/6) and 10 kg (beagle dogs); median 10.3 kg",
    sex_female_pct = "BALB/c mice female; C57BL/6 mice male; dogs male and female (no sex difference in PK)",
    disease_state = "Uninfected animals (IND toxicology and PK studies, BioDuro Inc.)",
    dose_range = paste(
      "BALB/c mice: 5 mg/kg IV, 100, 250 and 500 mg/kg oral. C57BL/6 mice: 5 mg/kg IV, 100",
      "mg/kg oral. Beagle dogs: 3 mg/kg IV, 25, 100, 250 and 500 mg/kg oral. Single doses."
    ),
    regions = "BioDuro Inc., Shanghai and Beijing, China",
    notes = paste(
      "Fitted in Monolix 2018R1 with BLQ data handled by the M3 method. Below-limit data",
      "and the between-animal variability and residual-error estimates are not reported.",
      "The report projects human parameters to a 60 kg adult with ka fixed to 1.34 1/h and",
      "F = 1 or 0.638 (Table 1A, Table 4)."
    )
  )

  ini({
    lclint <- log(5.73); label("Intrinsic clearance CLint = Vmax/Km at the 10.3 kg median weight (L/h)") # Appendix A Table 1A 'CLint (L/hr)' = 5.73 (33.8)
    lkm <- log(5.32); label("Michaelis-Menten constant Km, species-invariant (mg/L)") # Appendix A Table 1A 'Km (mg/L)' = 5.32 (30.2)
    lvc <- log(6.50); label("Central volume at the 10.3 kg median weight (L)") # Appendix A Table 1A 'Vc (L)' = 6.50 (5.91)
    lvp <- log(0.20); label("Peripheral volume at the 10.3 kg median weight (L)") # Appendix A Table 1A 'Vp (L)' = 0.20 (5.66)
    lq <- log(0.026); label("Intercompartmental clearance at the 10.3 kg median weight (L/h)") # Appendix A Table 1A 'Q (L/hr)' = 0.026 (2.85)
    lka <- log(3.9); label("Absorption rate constant (1/h)") # Appendix A Table 1A 'ka (hr-1)' = 3.9 (58.0)
    cov_wt_clint_q <- fixed(0.75); label("Allometric exponent of body weight on CLint and Q (unitless)") # Appendix A Table 1A 'beta-scaling factor' 0.75 for CLint and Q (no RSE; text: exponents fixed, Delta OFV 4.41 if estimated)
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on Vc and Vp (unitless)") # Appendix A Table 1A 'beta-scaling factor' 1.00 for Vc and Vp (no RSE; text: linear scaling)
    lfdepot_dose25mgkg <- log(0.638); label("Oral bioavailability at 25 mg/kg, relative to IV (fraction)") # Appendix A Table 1A 'F25 mg/kg' = 0.638 (52.0)
    lfdepot_dose100mgkg <- log(0.317); label("Oral bioavailability at 100 mg/kg, relative to IV (fraction)") # Appendix A Table 1A 'F100 mg/kg' = 0.317 (27.1)
    lfdepot_dose250mgkg <- log(0.150); label("Oral bioavailability at 250 mg/kg, relative to IV (fraction)") # Appendix A Table 1A 'F250 mg/kg' = 0.150 (12.6)
    lfdepot_dose500mgkg <- log(0.0955); label("Oral bioavailability at 500 mg/kg, relative to IV (fraction)") # Appendix A Table 1A 'F500 mg/kg' = 0.0955 (5.60)

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    # Allometric scaling around the median weight (Appendix A Eq. 6).
    clint <- exp(lclint) * (WT / 10.3)^cov_wt_clint_q
    q <- exp(lq) * (WT / 10.3)^cov_wt_clint_q
    vc <- exp(lvc) * (WT / 10.3)^cov_wt_vc_vp
    vp <- exp(lvp) * (WT / 10.3)^cov_wt_vc_vp
    km <- exp(lkm)
    ka <- exp(lka)

    # Dose-level bioavailability, estimated categorically per oral dose group.
    fdepot <- exp(lfdepot_dose25mgkg)
    if (DOSE_TBI223_MGKG >= 100) fdepot <- exp(lfdepot_dose100mgkg)
    if (DOSE_TBI223_MGKG >= 250) fdepot <- exp(lfdepot_dose250mgkg)
    if (DOSE_TBI223_MGKG >= 500) fdepot <- exp(lfdepot_dose500mgkg)

    # Michaelis-Menten elimination with Vmax = CLint * Km (Appendix A Eq. 1-5).
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    f(depot) <- fdepot

    Cc ~ prop(propSd)
  })
}
