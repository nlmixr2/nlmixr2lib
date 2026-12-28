Qin_2026_onradivir <- function() {
  description <- "Two-compartment population PK model with first-order absorption for oral onradivir (ZSP1273, a PB2 cap-binding inhibitor) granules in children and adolescents aged 2-17 years with acute uncomplicated influenza A, with fixed allometric body-weight scaling of all clearances and volumes (Qin 2026)"
  reference <- "Qin Y, et al. Pharmacokinetics, Safety, and Exploratory Efficacy of Onradivir in Children with Acute Uncomplicated Influenza: A Multicenter, Dose-Ranging, Phase 2 Study. Infect Dis Ther. 2026. doi:10.1007/s40121-026-01432-2"
  vignette <- "Qin_2026_onradivir"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Amounts in mg and volumes in L, so central / vc is in mg/L = ug/mL.
  compartmentData <- list(
    depot = list(analyte = "onradivir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "onradivir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "onradivir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling centred on 33.03 kg, the mean body weight of the PK analysis set (Qin 2026 Table 2 footnote). Exponents fixed at 0.75 on CL/F and Q/F and 1 on V2/F and V3/F.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Candidate covariate in the stepwise search; not retained in the final model (Qin 2026 Supplementary Material section 5.5; Table 2)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Candidate covariate in the stepwise search; not retained in the final model (Qin 2026 Supplementary Material section 5.5; Table 2)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Candidate covariate in the stepwise search; not retained in the final model (Qin 2026 Supplementary Material section 5.5; Table 2)."
    ),
    FED = list(
      description = "Fed dosing condition",
      units = "(binary)",
      type = "binary",
      notes = "Fed/fasted status was a candidate covariate but was not retained; Figure S3 shows no clinically meaningful exposure difference between fed and fasted dosing (Qin 2026 Results; Supplementary Material section 5.5)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72,
    n_studies = 1,
    age_range = "2-17 years",
    age_median = "8.0 years",
    weight_range = "13.5-94.0 kg",
    weight_median = "27.0 kg (mean 33.18 kg in the full analysis set; 33.03 kg in the PK analysis set, the allometric reference)",
    sex_female_pct = 41.7,
    race_ethnicity = c(Han = 93.1, Other = 5.6, Missing = 1.4),
    disease_state = "Acute uncomplicated influenza A (95.8% A(H1N1)) presenting within 72 h of symptom onset",
    dose_range = "Oral onradivir granules once daily for 5 days. High dose: 200 mg (2 to <6 y), 300 mg (6 to <12 y), 400 mg (12-17 y, <50 kg), 600 mg (12-17 y, >=50 kg). Low dose: half of each (100, 150, 200, 300 mg).",
    regions = "China (31 sites)",
    notes = "Multicenter randomized open-label phase 2 dose-ranging study (NCT06656026). Sparse PK sampling around the first and fifth doses in two sampling cohorts (Supplementary Material section 4.6). Baseline demographics in Qin 2026 Table 1; all 72 randomized participants were in the PK analysis set."
  )

  ini({
    # Structural parameters, typical values for a 33.03 kg child
    lcl <- log(20.9); label("Apparent clearance CL/F (L/h)") # Qin 2026 Table 2: CL/F = 20.9 L/h (RSE 7.30%)
    lvc <- log(76.3); label("Apparent central volume V2/F (L)") # Qin 2026 Table 2: V2/F = 76.3 L (RSE 24.5%)
    lq <- log(16.3); label("Apparent intercompartmental clearance Q/F (L/h)") # Qin 2026 Table 2: Q/F = 16.3 L/h (RSE 22.9%)
    lvp <- log(145); label("Apparent peripheral volume V3/F (L)") # Qin 2026 Table 2: V3/F = 145 L (RSE 15.3%)
    lka <- log(1.06); label("First-order absorption rate constant (1/h)") # Qin 2026 Table 2: Ka = 1.06 1/h (RSE 20.8%)

    # Allometric exponents, fixed
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on (WT/33.03) shared by CL/F and Q/F (unitless)") # Qin 2026 Table 2: 'WT for CL and Q' = 0.75 FIX
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/33.03) shared by V2/F and V3/F (unitless)") # Qin 2026 Table 2: 'WT for V2 and V3' = 1 FIX

    # Inter-individual variability (exponential). Table 2 prints CV%;
    # omega^2 = log(1 + CV^2), see the vignette for the scale check.
    etalcl ~ 0.2005 # Qin 2026 Table 2: IIV CL/F = 47.2 CV% (RSE 18.2%); log(1 + 0.472^2) = 0.2005
    etalvc ~ 0.9603 # Qin 2026 Table 2: IIV V2/F = 127 CV% (RSE 9.00%); log(1 + 1.27^2) = 0.9603

    # Residual error, combined additive + proportional
    propSd <- 0.612; label("Proportional residual error (fraction)") # Qin 2026 Table 2: proportional = 61.2% (RSE 5.60%)
    addSd <- 0.0174; label("Additive residual error (ug/mL)") # Qin 2026 Table 2: additive = 17.4, printed 'ug/ml' but on the ng/mL scale of the analysis (Figures S1-S2 axes); 17.4 ng/mL = 0.0174 ug/mL
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 33.03)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 33.03)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 33.03)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 33.03)^cov_wt_vc_vp
    ka <- exp(lka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
