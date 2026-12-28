Jiang_2026_voriconazole <- function() {
  description <- "One-compartment population pharmacokinetic model with linear elimination for intravenous voriconazole in Chinese adults under routine therapeutic drug monitoring, fitted to steady-state trough concentrations only (Jiang 2026); clearance carries power effects of creatinine clearance and C-reactive protein, and concomitant omeprazole multiplies the volume of distribution 1.79-fold"
  reference <- "Jiang L, Lin Z. Population pharmacokinetic modeling of voriconazole based on real-world data for dosing regimen optimization. Front Pharmacol. 2026;17:1979373. doi:10.3389/fphar.2026.1979373"
  vignette <- "Jiang_2026_voriconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  # Every dose in the analysis was an intravenous infusion (Jiang 2026
  # Methods, 'Study population' inclusion criterion 1), so dosing enters
  # central directly. Concentrations were measured in plasma/serum by EMIT
  # (Methods, 'Method for detecting voriconazole in plasma').
  compartmentData <- list(
    central = list(analyte = "voriconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance, raw and NOT body-surface-area normalized; estimating equation not stated by the source (Cockcroft-Gault is the usual hospital convention)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Jiang 2026 Table 1 reports CCr in mL/min (median 85.16, P25-P75 62.27-115.19), so supply a raw mL/min value, not the BSA-normalized mL/min/1.73 m^2 scale that is the CRCL canonical's default. Enters CL as (CRCL / 87)^0.427 (Results equation for CL); the 87 mL/min divisor is printed in the equation and differs slightly from the Table 1 median of 85.16. Recorded with the other laboratory values 'before and during drug administration' (Methods, 'Information gathering'), so it may be supplied time-varying.",
      source_name = "CCr"
    ),
    CRP = list(
      description = "C-reactive protein concentration, standard clinical assay (high-sensitivity not stated)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL as (CRP / 48.9)^-0.155 (Results equation for CL; restated in the Discussion as exp(-0.155 * ln(CRP / 48.9))). The 48.9 mg/L divisor is the Table 1 cohort median of 48.86 rounded. A doubling of CRP lowers CL to 2^-0.155 = 0.898 of its value, the 'about 10%' decrease the Discussion quotes. Recorded 'before and during drug administration' (Methods), so it may be supplied time-varying. The power form is undefined at CRP = 0; supply CRP > 0.",
      source_name = "CRP"
    ),
    CONMED_OMEPRAZOLE = list(
      description = "Concomitant omeprazole (1 = co-administered, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no omeprazole)",
      notes = "Jiang 2026 prints V = 75.9 * 1.79^(omeprazole - 1), i.e. a NONMEM indicator coded 1 = no omeprazole, 2 = omeprazole, so the canonical 0/1 indicator is CONMED_OMEPRAZOLE = omeprazole - 1 and V = 75.9 * 1.79^CONMED_OMEPRAZOLE. The coding is not stated in the paper; see the vignette Assumptions section for the evidence (the paper reports 75.9 L as THE population V for a cohort in which 74% did not take omeprazole, and the Table 4 dose-adjustment PTA and the observed trough median are reproduced better under this reading). 25 of 96 patients (26.04%) received omeprazole (Table 1).",
      source_name = "omeprazole"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Significant on CL in univariate screening (Table 3, dOFV -6.011; supplement step 1 model A01, dOFV -6.646) but not retained after forward inclusion on top of CCr (supplement model C01, dOFV -1.687)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Significant on CL in univariate screening (Table 3, dOFV -10.078) but collinear with CCr (r = -0.7); only CCr, the larger OFV drop, was carried forward (Table 3 footnote). Table 1 labels the unit mmol/L, but a median of 58.3 is only plausible in umol/L."
    ),
    CONMED_METHYLPREDNISOLONE = list(
      description = "Concomitant methylprednisolone",
      units = "(binary)",
      type = "binary",
      notes = "Significant on CL in univariate screening (Table 3, dOFV -6.404; supplement model A15, dOFV -8.017) but not retained after CCr entered (supplement model C13, dOFV -0.092)."
    ),
    CONMED_ESOMEPRAZOLE = list(
      description = "Concomitant esomeprazole",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL and V (supplement models A13, B13, C11, E10, F13, G10, H13) and never significant."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 96,
    n_studies = 1,
    n_observations = 240,
    age_range = "median 64 years (P25-P75 55-74); adults >= 15 years, or adolescents 12-14 years weighing >= 50 kg",
    weight_range = "median 55 kg (P25-P75 50-61)",
    sex_female_pct = 22.92,
    race_ethnicity = "Chinese (single centre in China; not tabulated)",
    disease_state = "Hospitalised adults receiving intravenous voriconazole with routine therapeutic drug monitoring (indication not tabulated; invasive fungal infection). Median CRP 48.86 mg/L, median CCr 85.16 mL/min, median albumin 29.3 g/L.",
    co_medication = "Omeprazole 26.04%, esomeprazole 19.79%, methylprednisolone 33.33% (Table 1); rifampin and other contraindicated co-medications excluded.",
    dose_range = "IV 6 mg/kg q12h loading then 4 mg/kg q12h maintenance (actual body weight), with subsequent TDM-guided adjustment; troughs drawn at steady state, first usually before the fifth dose.",
    regions = "Quanzhou First Hospital, China; retrospective real-world data May 2018 - January 2025.",
    notes = "Trough concentrations only (240 troughs, median 3.7 mg/L, P25-P75 1.43-6.68), measured by EMIT (linear range 0.5-16 mg/L). Clinical validation cohort of 67 further patients (Table 6) not used in the fit."
  )

  ini({
    # Structural parameters (Jiang 2026 Table 5, final model).
    lcl <- log(4.2); label("Clearance at CCr 87 mL/min and CRP 48.9 mg/L (L/h)") # Table 5 CL 4.2 L/h (RSE 10.1%, bootstrap median 4.12, 95% CI 3.17-5.10)
    lvc <- log(75.9); label("Volume of distribution without omeprazole (L)") # Table 5 V 75.9 L (RSE 21.7%, bootstrap median 79.89, 95% CI 45.80-119.00)

    # Covariate effects (Jiang 2026 Table 5 and the Results equations for CL and V).
    cov_crcl_cl <- 0.427; label("Power exponent of CRCL/87 on CL (unitless)") # Table 5 THETACCr 0.427 (RSE 39.8%, bootstrap median 0.485, 95% CI 0.156-0.993)
    cov_crp_cl <- -0.155; label("Power exponent of CRP/48.9 on CL (unitless)") # Table 5 THETACRP 0.155 (RSE 46.1%) entered with the negative sign printed in the CL equation, (CRP/48.9)^-0.155
    cov_conmed_omeprazole_vc <- log(1.79); label("Log fold-change in V with concomitant omeprazole (unitless)") # Table 5 THETAOMEP 1.79 (RSE 23.5%, bootstrap median 1.961, 95% CI 1.08-3.61); V equation 75.9 * 1.79^(omeprazole - 1)

    # IIV: exponential, P = theta * exp(eta) (Methods, 'Development of base
    # model'). Table 5 OMEGA values are NONMEM variances; the SD reading is
    # rejected in the vignette (it fails to reproduce the Table 4 PTA).
    etalcl ~ 0.604 # Table 5 OMEGA1 'IIV-CL' 0.604 (RSE 18.0%, eta-shrinkage 9.9%)
    etalvc ~ 0.393 # Table 5 OMEGA2 'IIV-V' 0.393 (RSE 35.9%, eta-shrinkage 58.7%)

    # Residual error: combined, Cobs = Cpred * (1 + eps1) + eps2 (Methods,
    # 'Development of base model'). Table 5 EPS(1) and EPS(2) are read as
    # NONMEM SIGMA variances, EPS(1) the proportional and EPS(2) the
    # additive component in the order of that equation.
    propSd <- sqrt(0.169); label("Proportional residual error (fraction)") # Table 5 EPS(1) 0.169 variance (RSE 18.9%, eps-shrinkage 19.3%) -> SD 0.411
    addSd <- sqrt(0.247); label("Additive residual error (mg/L)") # Table 5 EPS(2) 0.247 variance (RSE 44.1%) -> SD 0.497 mg/L
  })
  model({
    # Results equations: CL = 4.2 * (CCr/87)^0.427 * (CRP/48.9)^-0.155 * exp(eta_CL)
    # and V = 75.9 * 1.79^(omeprazole - 1) * exp(eta_V), with the omeprazole
    # indicator recoded to the canonical 0/1 CONMED_OMEPRAZOLE.
    cl <- exp(lcl + etalcl) * (CRCL / 87)^cov_crcl_cl * (CRP / 48.9)^cov_crp_cl
    vc <- exp(lvc + cov_conmed_omeprazole_vc * CONMED_OMEPRAZOLE + etalvc)

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # mg / L = mg/L, the reported concentration unit.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
