Alsultan_2022_busulfan <- function() {
  description <- "One-compartment IV-infusion population PK model for busulfan in pediatric patients undergoing allogeneic hematopoietic stem cell transplantation with allometric body-weight scaling (Alsultan 2022)."
  reference <- paste(
    "Alsultan A, Albassam AA, Alturki A, Alsultan A, Essa M, Almuzzaini B,",
    "Alfadhel S. Can First-Dose Therapeutic Drug Monitoring Predict the Steady",
    "State Area Under the Blood Concentration-Time Curve of Busulfan in",
    "Pediatric Patients Undergoing Hematopoietic Stem Cell Transplantation?",
    "Front Pediatr. 2022;10:834773. doi:10.3389/fped.2022.834773.",
    sep = " "
  )
  vignette <- "Alsultan_2022_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight scaled to 20 kg with allometric exponents of 0.75 on CL and 1 on V (Alsultan 2022 Methods and Table 2 footnote).",
      source_name        = "weight"
    )
  )

  compartmentData <- list(
    central = list(
      analyte  = "busulfan",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 127L,
    n_studies      = 1L,
    age_range      = "0-14 years (inclusion criteria; mean +/- SD 6.4 +/- 3.6 years in Table 1, 6.5 +/- 3.6 years in Results text)",
    weight_mean_sd = "21.4 +/- 10.7 kg (Table 1; 21.5 +/- 10.5 kg in Results text)",
    sex_female_pct = 52.8,
    disease_state  = "Pediatric patients undergoing allogeneic hematopoietic stem cell transplantation (HSCT) receiving busulfan conditioning",
    dose_range     = "1 +/- 0.14 mg/kg (Table 1; 1 +/- 0.13 mg/kg in Results text) as a 2-h IV infusion every 6 h for 4 days",
    regions        = "Saudi Arabia (King Abdullah Specialist Children's Hospital, Riyadh)",
    sampling       = "762 first-dose plasma samples across 127 patients (6 samples per patient at 2, 2.25, 2.5, 3, 4, and 6 h after start of the first 2-h IV infusion); 33 patients also sampled at steady state (usually after dose 5) for Bayesian AUC forecasting evaluation.",
    genotyping     = "69 patients genotyped for GSTA1 (rs1131965: 89.9% *A/*A, 10.1% *A/*B, 0% *B/*B), GSTP1 (rs8191448: 100% *A/*A), and GSTM1 (rs2071487: 42 positive, 27 neither positive nor null); no reduced-clearance genotypes present.",
    notes          = "Alsultan 2022 Table 1 and Results ('Patients'); data collected January 2016 to June 2020 (includes 59 patients from prior publication Alsultan et al., Int J Clin Pharm 2020;42:703-712). Steady-state subset (n = 33, Table 1): age 5.88 +/- 4.25 years, weight 21.64 +/- 14.19 kg, 14 female (42.4%), dose 1.00 +/- 0.166 mg/kg."
  )

  ini({
    # Structural PK parameters scaled to a 20 kg reference patient (Table 2, Final model)
    lcl <- log(5.02); label("Typical clearance scaled to 20 kg (L/h)")                    # Alsultan 2022 Table 2, Final model: Cl = 5.02 L/h (RSE 2.52%)
    lvc <- log(16.1); label("Typical central volume of distribution scaled to 20 kg (L)") # Alsultan 2022 Table 2, Final model: V = 16.1 L (RSE 2.73%)

    # Allometric exponents held constant in the final model (Methods, Results 'Population PK', and Table 2 footnote)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)")      # Alsultan 2022 Results 'Population PK' & Table 2 footnote: exponent 0.75 on Cl
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on central volume (unitless)") # Alsultan 2022 Results 'Population PK' & Table 2 footnote: exponent 1 on V

    # Inter-individual variability (Table 2, Final model; Monolix diagonal OMEGA, no correlation reported)
    # Table 2 footnote: BSV expressed as CV%; converted via omega^2 = log(CV^2 + 1)
    etalcl ~ 0.074442 # Alsultan 2022 Table 2, Final model: 'BSV for Cl' = 27.8% CV (RSE 6.6%), omega^2 = log(0.278^2 + 1)
    etalvc ~ 0.083986 # Alsultan 2022 Table 2, Final model: 'BSV for V' = 29.6% CV (RSE 6.8%), omega^2 = log(0.296^2 + 1)

    # Proportional residual error (Monolix parameter b; Results 'Population PK' and Table 2, Final model)
    propSd <- 0.1; label("Proportional residual error (fraction)") # Alsultan 2022 Table 2, Final model: 'Residual variability (b)' = 0.1 (RSE 3.17%)
  })

  model({
    # Individual PK parameters with allometric weight scaling referenced to 20 kg (Table 2 footnote)
    cl <- exp(lcl + etalcl) * (WT / 20)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 20)^cov_wt_vc

    # Elimination rate constant (1/h)
    kel <- cl / vc

    # One-compartment IV infusion ODE (amount in mg, time in h)
    d/dt(central) <- -kel * central

    # Plasma concentration (mg/L, numerically identical to ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
