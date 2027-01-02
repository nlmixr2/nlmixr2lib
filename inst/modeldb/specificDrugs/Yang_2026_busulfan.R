Yang_2026_busulfan <- function() {
  description <- "One-compartment IV population PK model for busulfan in 67 children (age 0.6-17.4 years) receiving once-daily 3-h busulfan infusions as conditioning before haematopoietic stem cell transplantation in Copenhagen, Denmark (Yang 2026). Total body weight enters CL and V as estimated power effects normalized to the cohort median of 22.8 kg (exponents 0.83 and 0.898), and clearance is time-varying by infusion number: 10.4% lower on the second infusion and 13% lower on the third and later infusions than on the first. Exponential IIV on CL and V with a correlated block, and a combined proportional + additive residual error."
  reference <- "Yang T, Thastrup M, Masmas TN, Uhlving HH, Nersting J, Petersen MJ, Rasmussen ASB, Schmiegelow K, Lund TM (2026) Comparing the Predictive Performance of Machine Learning Models with a Newly Developed Population Pharmacokinetic Model for Busulfan in Paediatric Patients. Clin Pharmacokinet 65(11):1745-1758. doi:10.1007/s40262-026-01702-9"
  vignette <- "Yang_2026_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL and V normalized to the Danish cohort median of 22.8 kg (Yang 2026 Table 2 equations; Results 'with the weight relative to the median weight of 22.8 kg'). Covariate column BW in the authors' mrgsolve model code.",
      source_name = "WT"
    ),
    CYCLE = list(
      description = "Busulfan infusion number within the 4-day once-daily conditioning course (1 = first infusion)",
      units = "(count)",
      type = "count",
      notes = paste(
        "Time-varying. Selects the clearance factor beta of Yang 2026 Table 2: beta = 1 on the first infusion, (1 + theta_infu2-CL) on the second and (1 + theta_infu3-CL) on the third and every later infusion. With once-daily dosing the infusion number equals the conditioning day, which is how the Results describe the effect ('Compared with Day 1, CL decreased by an average of 10.4% on Day 2 and 13% on Day 3'). The authors' mrgsolve code names the column INFUNO ('Number of infusions') and codes the same piecewise form: CLINFUNO = 1, 1 + CLIN2 if INFUNO == 2, 1 + CLIN3 if INFUNO >= 3. Increment at the start of each infusion and carry the value on every record until the next infusion.",
        "Reference as the source reports it: 1 (first infusion)."
      ),
      source_name = "INFUNO"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Candidate covariate in the stepwise covariate search; not retained in the final model (Yang 2026 Methods 'Population PK Model: Development'; Results)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Candidate covariate in the stepwise covariate search; not retained in the final model (Yang 2026 Methods 'Population PK Model: Development'; Results)."
    )
  )

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 67,
    n_studies = 1,
    n_observations = 637,
    age_range = "0.6-17.4 years",
    age_mean_sd = "8 +/- 5.3 years",
    weight_range = "6.8-99.6 kg",
    weight_mean_sd = "31 +/- 20.8 kg",
    weight_median = "22.8 kg",
    sex_female_pct = 47.8,
    disease_state = "Children undergoing busulfan-based conditioning before haematopoietic stem cell transplantation; 45/67 haematological malignancies, 11 immunodeficiencies, 5 metabolic diseases, 4 solid tumours, 2 haemoglobinopathies (Supplementary Table S2.1).",
    dose_range = "Busulfan 14-290 mg per infusion (mean 129 mg), infused over 3 h once daily for 4 consecutive days, individualised by therapeutic drug monitoring towards a total 4-day AUC of 75-90 mg*h/L.",
    co_medication = "ATG 46, melphalan 37, cyclophosphamide 35, fludarabine 28, thiotepa 14, etoposide 1 patients (Table 1); not tested as covariates.",
    regions = "Denmark (single centre: Copenhagen University Hospital, Rigshospitalet, 2014-2024)",
    notes = "Model development (Danish) data set from Yang 2026 Table 1: 35 male / 32 female, 637 concentrations; 67 patients sampled on the first infusion, 31 on the second and 4 on the third. Samples at 0, 0.5, 1, 2, 4 and 6 h after the end of the 3-h infusion, plus a pre-infusion sample on later infusion days. Fitted in NONMEM 7.5.0 with FOCE-I. External evaluation in 171 Dutch children (Utrecht, 1871 concentrations) is not part of the fit."
  )

  ini({
    # Structural parameters -- typical values for a 22.8 kg child on the first infusion
    lcl <- log(5.5); label("Clearance at WT 22.8 kg on the first infusion (L/h)") # Yang 2026 Table 2: theta_CL = 5.5 L/h (RSE 4.7%; bootstrap 90% CI 5.12-5.95)
    lvc <- log(17.5); label("Volume of distribution at WT 22.8 kg (L)") # Yang 2026 Table 2: theta_V = 17.5 L (RSE 4.4%; bootstrap 90% CI 16.36-18.84)

    # Covariate effects
    cov_wt_cl <- 0.83; label("Power exponent of (WT / 22.8 kg) on CL (unitless)") # Yang 2026 Table 2: theta_WT-CL = 0.83 (RSE 8.2%)
    cov_wt_vc <- 0.898; label("Power exponent of (WT / 22.8 kg) on V (unitless)") # Yang 2026 Table 2: theta_WT-V = 0.898 (RSE 7%)
    cov_cycle2_cl <- -0.104; label("Fractional change in CL on the second infusion (fraction)") # Yang 2026 Table 2: theta_infu2-CL = -0.104 (RSE 16.2%)
    cov_cycle3_cl <- -0.13; label("Fractional change in CL on the third and later infusions (fraction)") # Yang 2026 Table 2: theta_infu3-CL = -0.13 (RSE 25.8%)

    # IIV -- exponential on CL and V, full 2x2 block
    etalcl + etalvc ~ c(
      0.119,
      0.0923, 0.0961
    ) # Yang 2026 Table 2: omega2_CL = 0.119 (CV 35.5%), omega2_CL-V = 0.0923, omega2_V = 0.0961 (CV 31.8%); same $OMEGA BLOCK in the authors' mrgsolve code

    # Residual error -- combined proportional + additive; Table 2 reports variances
    propSd <- 0.0502; label("Proportional residual error (fraction)") # Yang 2026 Table 2: sigma2_prop = 0.00252 -> sqrt = 0.0502
    addSd <- 0.0581; label("Additive residual error (mg/L)") # Yang 2026 Table 2: sigma2_add = 0.00337 (footnote: unit of sigma_add is mg/L) -> sqrt = 0.0581 mg/L
  })

  model({
    # Infusion-number factor on clearance (Yang 2026 Table 2 'beta'):
    # 1 on the first infusion, (1 + cov_cycle2_cl) on the second, (1 + cov_cycle3_cl)
    # on the third and later infusions.
    cycle2 <- 0
    cycle3 <- 0
    if (CYCLE == 2) cycle2 <- 1
    if (CYCLE >= 3) cycle3 <- 1
    beta_cl <- 1 + cov_cycle2_cl * cycle2 + cov_cycle3_cl * cycle3

    cl <- exp(lcl + etalcl) * (WT / 22.8)^cov_wt_cl * beta_cl
    vc <- exp(lvc + etalvc) * (WT / 22.8)^cov_wt_vc

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg and volume in L, so central / vc is in mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
