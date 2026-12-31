Lim_2026_osimertinib <- function() {
  description <- "Integrated one-compartment parent-metabolite population PK model for osimertinib and its active metabolite AZ5104 in virtual adults with EGFR-mutation-positive non-small cell lung cancer (NSCLC) (Lim 2026). The model was fitted in NONMEM to a virtual cohort simulated from four published osimertinib popPK models (Brown 2017, Rodier 2022, Agema 2022, Ishikawa 2023). First-order oral absorption (ka fixed) into a parent central compartment, first-order parent elimination with a fixed fraction forming AZ5104 in a one-compartment metabolite model. Body weight and serum albumin (power form, median-centred) act on parent CL/F and V/F and on AZ5104 CL/F; sex acts on AZ5104 CL/F (linear) and AZ5104 V/F (exponential)."
  reference <- "Lim JW, Kim H, Lee H, Kim H, Kim K, Ryu K, Chang MJ. Osimertinib Optimal Dosing Through Population Pharmacokinetics in Virtual Patients with NSCLC: An Approach Integrating Multiple Studies. Pharmaceutics. 2026;18(10):1332. doi:10.3390/pharmaceutics18101332. PMC13708703."
  vignette <- "Lim_2026_osimertinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "osimertinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "osimertinib", units = "mg", specimen = "plasma", verified = TRUE),
    central_az5104 = list(analyte = "AZ5104", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-form effects on parent CL/F (exponent 0.105), parent V/F (0.249) and AZ5104 CL/F (0.36), centred on the median 64.57 kg (Lim 2026 Section 3.2).",
      source_name = "BW"
    ),
    ALB = list(
      description = "Serum albumin concentration.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Lim 2026 reports albumin in g/dL and centres it on the median 3.87 g/dL (Section 3.2); the canonical column is g/L, so the reference is written as 38.7 g/L. The power-form ratio ALB / reference is unit-free, so the exponents 0.458 (parent CL/F), 0.199 (parent V/F) and 0.879 (AZ5104 CL/F) apply unchanged.",
      source_name = "ALB"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male) in the canonical column; the paper's reference is female (SEX = 0)",
      notes = "Lim 2026 codes SEX = 1 for male and 0 for female (Section 3.2). The model uses the male indicator (1 - SEXF): AZ5104 CL/F is multiplied by (1 - 0.217 * (1 - SEXF)) and AZ5104 V/F by exp(-0.457 * (1 - SEXF)), so females carry the typical values.",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; did not meet the SCM criteria (Lim 2026 Section 3.2)."
    ),
    ALT = list(
      description = "Alanine aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; did not meet the SCM criteria (Lim 2026 Section 3.2)."
    ),
    AST = list(
      description = "Aspartate aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Met the SCM criteria but was not retained: its effect did not reproduce in the validation subset and its magnitude was clinically negligible (Lim 2026 Section 3.2)."
    ),
    CREAT = list(
      description = "Serum creatinine.",
      units = "umol/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; did not meet the SCM criteria (Lim 2026 Section 3.2)."
    )
  )

  population <- list(
    species = "human (virtual)",
    n_subjects = 4000,
    n_studies = 4,
    age_range = "simulated mean 64.41 years (SD 12.24)",
    weight_range = "simulated mean 64.63 kg (SD 12.72); median 64.57 kg",
    sex_female_pct = 55,
    disease_state = "Virtual adults with EGFR-mutation-positive NSCLC, reconstructed from the AURA phase I/II and FLAURA based popPK analyses.",
    dose_range = "Osimertinib 80 mg orally once daily for 19 days (all virtual subjects).",
    regions = "Source cohorts: multiregional (Brown 2017), France (Rodier 2022), the Netherlands (Agema 2022), Japan (Ishikawa 2023).",
    notes = "All observations are simulated, not measured. 1000 virtual patients per source model (Brown 2017, Rodier 2022, Agema 2022, Ishikawa 2023) were simulated in mrgsolve from each source's final model, with covariates drawn from the reported marginal summaries (Lim 2026 Table 1) and a common 15% proportional residual error. Metabolite (AZ5104) concentrations come only from Brown 2017 and Ishikawa 2023. The final model was estimated on an 80% model-building subset (n = 3200). Simulated albumin mean 3.87 g/dL (SD 0.46)."
  )

  ini({
    lka <- fixed(log(0.284)); label("First-order absorption rate constant ka (1/h)") # Table 3: ka = 0.284 FIX
    lcl <- log(14.8); label("Apparent osimertinib clearance CL/F at 64.57 kg and 3.87 g/dL albumin (L/h)") # Table 3: CL/F = 14.8
    lvc <- log(1110); label("Apparent osimertinib volume V/F at 64.57 kg and 3.87 g/dL albumin (L)") # Table 3: V/F = 1110
    lcl_az5104 <- log(40.1); label("Apparent AZ5104 clearance CLm/F, female, 64.57 kg, 3.87 g/dL (L/h)") # Table 3: CLm/F = 40.1
    lvc_az5104 <- log(432); label("Apparent AZ5104 volume Vm/F, female (L)") # Table 3: Vm/F = 432

    fm_az5104 <- fixed(0.15); label("Fraction of osimertinib elimination forming AZ5104, mass basis (unitless)") # Not printed in Lim 2026; back-solved by the maintainers from the Section 3.4 AZ5104 AUCss range 233-443 ng*h/mL (see vignette)

    cov_wt_cl <- 0.105; label("Power exponent of body weight on CL/F (unitless)") # Table 3: BW on CL/F = 0.105
    cov_wt_vc <- 0.249; label("Power exponent of body weight on V/F (unitless)") # Table 3: BW on V/F = 0.249
    cov_wt_cl_az5104 <- 0.36; label("Power exponent of body weight on CLm/F (unitless)") # Table 3: BW on CLm/F = 0.36
    cov_alb_cl <- 0.458; label("Power exponent of albumin on CL/F (unitless)") # Table 3: ALB on CL/F = 0.458
    cov_alb_vc <- 0.199; label("Power exponent of albumin on V/F (unitless)") # Table 3: ALB on V/F = 0.199
    cov_alb_cl_az5104 <- 0.879; label("Power exponent of albumin on CLm/F (unitless)") # Table 3: ALB on CLm/F = 0.879
    cov_sexm_cl_az5104 <- -0.217; label("Linear male effect on CLm/F, (1 + theta * male) (unitless)") # Table 3: SEX on CLm/F = -0.217
    cov_sexm_vc_az5104 <- -0.457; label("Exponential male effect on Vm/F, exp(theta * male) (unitless)") # Table 3: SEX on Vm/F = -0.457

    # Table 3 IIV values are NONMEM OMEGA variances (log-normal IIV).
    etalcl ~ 0.0124 # Table 3: IIV CL/F = 0.0124
    etalvc ~ 0.0208 # Table 3: IIV V/F = 0.0208
    etalcl_az5104 ~ 0.346 # Table 3: IIV CLm/F = 0.346
    etalvc_az5104 ~ 0.763 # Table 3: IIV Vm/F = 0.763

    # Table 3 residual-error values are NONMEM SIGMA variances; one
    # residual model is reported and is applied to both analytes.
    propSd <- 0.30199; label("Proportional residual error, osimertinib, sqrt(0.0912) (fraction)") # Table 3: proportional error 0.0912 (variance)
    addSd <- fixed(0.00028267); label("Additive residual error, osimertinib, sqrt(7.99e-8) (ng/mL)") # Table 3: additive error 7.99e-8 FIX (variance)
    propSd_az5104 <- 0.30199; label("Proportional residual error, AZ5104, sqrt(0.0912) (fraction)") # Table 3: proportional error 0.0912 (variance), shared
    addSd_az5104 <- fixed(0.00028267); label("Additive residual error, AZ5104, sqrt(7.99e-8) (ng/mL)") # Table 3: additive error 7.99e-8 FIX (variance), shared
  })

  model({
    # Covariate centring values: medians stated in Lim 2026 Section 3.2
    # (64.57 kg; 3.87 g/dL = 38.7 g/L).
    ref_wt <- 64.57
    ref_alb <- 38.7
    sexm <- 1 - SEXF

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / ref_wt)^cov_wt_cl * (ALB / ref_alb)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc * (ALB / ref_alb)^cov_alb_vc
    cl_az5104 <- exp(lcl_az5104 + etalcl_az5104) *
      (WT / ref_wt)^cov_wt_cl_az5104 *
      (ALB / ref_alb)^cov_alb_cl_az5104 *
      (1 + cov_sexm_cl_az5104 * sexm)
    vc_az5104 <- exp(lvc_az5104 + etalvc_az5104) * exp(cov_sexm_vc_az5104 * sexm)

    kel <- cl / vc
    kel_az5104 <- cl_az5104 / vc_az5104

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(central_az5104) <- fm_az5104 * kel * central - kel_az5104 * central_az5104

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_az5104 <- 1000 * central_az5104 / vc_az5104

    Cc ~ prop(propSd) + add(addSd)
    Cc_az5104 ~ prop(propSd_az5104) + add(addSd_az5104)
  })
}
