Strydom_2024_linezolid_mouse_rat_dog <- function() {
  description <- paste(
    "Preclinical (mouse + rat + beagle dog). Interspecies population PK model of linezolid",
    "fitted jointly to BALB/c mice, Sprague-Dawley rats and beagle dogs: two-compartment",
    "model with first-order oral absorption (or intravenous bolus into central) and",
    "Michaelis-Menten elimination parameterised as intrinsic clearance CLint = Vmax/Km,",
    "with estimated allometric body-weight exponents on CLint (0.67), Q (0.5) and both",
    "volumes (0.9) around the 3.8 kg median weight and a species-invariant Km. Typical-value",
    "model (no between-animal variability reported). Appendix A (2018 translational",
    "report) of the supporting information."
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
      notes = "Allometric scaling of CLint, Q, Vc and Vp around the 3.8 kg median weight of the pooled animals (Appendix A Eq. 6, Table 1B). Mice about 0.025 kg, rats about 0.25 kg, beagle dogs about 10 kg.",
      source_name = "Wt"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c) + rat (Sprague-Dawley) + beagle dog",
    n_observations = "238 plasma concentrations: 140 mice, 45 rats, 53 beagle dogs (Appendix A section 4.1)",
    weight_range = "about 0.025 kg (mice), 0.25 kg (rats) and 10 kg (beagle dogs); median 3.8 kg",
    sex_female_pct = "BALB/c mice female; rats and dogs male and female (no sex difference in PK)",
    disease_state = "Uninfected animals (IND toxicology and PK studies, BioDuro Inc.)",
    dose_range = paste(
      "BALB/c mice: 5 mg/kg IV, 100, 250 and 500 mg/kg oral. Rats: 3 mg/kg IV, 100 mg/kg",
      "oral. Beagle dogs: 3 mg/kg IV, 25 mg/kg oral. Single doses."
    ),
    regions = "BioDuro Inc., Shanghai and Beijing, China",
    notes = paste(
      "Fitted in Monolix 2018R1 with BLQ data handled by the M3 method. The between-animal",
      "variability and residual-error estimates are not reported. The report projects",
      "human parameters to a 60 kg adult with ka fixed to 1.34 1/h (Table 1B, Table 3)."
    )
  )

  ini({
    lclint <- log(1.74); label("Intrinsic clearance CLint = Vmax/Km at the 3.8 kg median weight (L/h)") # Appendix A Table 1B 'CLint (L/hr)' = 1.74 (2.88)
    lkm <- fixed(log(8.03)); label("Michaelis-Menten constant Km, species-invariant (mg/L)") # Appendix A Table 1B 'Km (mg/L)' = 8.03 (no RSE printed alongside estimated rows; encoded as fixed)
    lvc <- log(2.00); label("Central volume at the 3.8 kg median weight (L)") # Appendix A Table 1B 'Vc (L)' = 2.00 (23.1)
    lvp <- log(0.94); label("Peripheral volume at the 3.8 kg median weight (L)") # Appendix A Table 1B 'Vp (L)' = 0.94 (9.02)
    lq <- log(0.06); label("Intercompartmental clearance at the 3.8 kg median weight (L/h)") # Appendix A Table 1B 'Q (L/hr)' = 0.06 (23.1)
    lka <- fixed(log(10)); label("Absorption rate constant (1/h)") # Appendix A Table 1B 'ka (hr-1)' = 10 FIX
    lfdepot <- log(0.82); label("Oral bioavailability relative to IV (fraction)") # Appendix A Table 1B 'F' = 0.82 (8.31)
    cov_wt_clint <- 0.67; label("Allometric exponent of body weight on CLint (unitless)") # Appendix A Table 1B 'beta-scaling factor' CLint = 0.67 (1.72)
    cov_wt_q <- 0.5; label("Allometric exponent of body weight on Q (unitless)") # Appendix A Table 1B 'beta-scaling factor' Q = 0.5 (19.1)
    cov_wt_vc_vp <- 0.9; label("Allometric exponent of body weight on Vc and Vp (unitless)") # Appendix A Table 1B 'beta-scaling factor' Vc = 0.9 (7.09), Vp = 0.9 (13.6); text '0.9 for both volumes'

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    # Allometric scaling around the median weight (Appendix A Eq. 6).
    clint <- exp(lclint) * (WT / 3.8)^cov_wt_clint
    q <- exp(lq) * (WT / 3.8)^cov_wt_q
    vc <- exp(lvc) * (WT / 3.8)^cov_wt_vc_vp
    vp <- exp(lvp) * (WT / 3.8)^cov_wt_vc_vp
    km <- exp(lkm)
    ka <- exp(lka)

    # Michaelis-Menten elimination with Vmax = CLint * Km (Appendix A Eq. 1-5).
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    f(depot) <- exp(lfdepot)

    Cc ~ prop(propSd)
  })
}
