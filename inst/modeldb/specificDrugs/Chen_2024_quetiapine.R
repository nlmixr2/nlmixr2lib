Chen_2024_quetiapine <- function() {
  description <- "One-compartment population PK model for oral immediate-release quetiapine with first-order absorption in Chinese adult patients with schizophrenia, built from routine therapeutic-drug-monitoring samples (Chen 2024). Apparent oral clearance and volume scale allometrically with body weight (reference 70 kg; exponents 0.75 and 1), and clearance is reduced multiplicatively by 53.6% with concomitant fluvoxamine and by 53.7% with concomitant duloxetine; ka is held at 1.46 1/h. Inter-individual variability on CL/F and combined additive plus proportional residual error."
  reference <- paste(
    "Chen X, Zhang Y, Yin D, Jin YW, He SM, Liu CX, Zhang C, Wang DD.",
    "Optimization of initial dosage of quetiapine in schizophrenic patients:",
    "effects of fluvoxamine or duloxetine coadministration.",
    "Front Pharmacol. 2024;15:1496043.",
    "doi:10.3389/fphar.2024.1496043.",
    "PMID:39635430; PMCID:PMC11614649.",
    "Final model equations in Section 3.2 (Equations 6-7); parameter estimates in Table 3.",
    "Absorption rate constant (1.46 1/h) from Zhou D, Bui KH, Li J, Al-Huniti N (2015),",
    "cited in Section 2.2.",
    sep = " "
  )
  vignette <- "Chen_2024_quetiapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "quetiapine", units = "mg", specimen = "administration site", verified = TRUE),
    # The source reports routine TDM quetiapine concentrations in ng/mL without
    # explicitly stating plasma vs serum; specimen = "plasma" is marked
    # verified = FALSE accordingly.
    central = list(analyte = "quetiapine", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1)",
        "relative to a 70 kg reference weight (Section 2.2 Eq. 3; Section 3.2 Eq. 6-7).",
        "Cohort mean 70.88 kg, SD 16.84 kg (Table 1; n = 96)."
      ),
      source_name = "weight"
    ),
    CONMED_FLUVOXAMINE = list(
      description = "Concomitant fluvoxamine indicator (1 = coadministered, 0 = not coadministered)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant fluvoxamine)",
      notes = paste(
        "The paper's FLU covariate (Section 3.2 Eq. 6; Table 2 'Fluvoxamine maleate tablets').",
        "Only 2 of 96 patients (2.1%) were exposed to fluvoxamine.",
        "Enters CL/F multiplicatively as (1 + cov_conmed_fluvoxamine_cl * CONMED_FLUVOXAMINE)",
        "with cov_conmed_fluvoxamine_cl = -0.536 (53.6% reduction in CL/F).",
        "Attributed to CYP3A4 inhibition by fluvoxamine (Section 4 Discussion)."
      ),
      source_name = "FLU"
    ),
    CONMED_DULOXETINE = list(
      description = "Concomitant duloxetine indicator (1 = coadministered, 0 = not coadministered)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant duloxetine)",
      notes = paste(
        "The paper's DUL covariate (Section 3.2 Eq. 6; Table 2 'Duloxetine hydrochloride enteric-coated capsules').",
        "Only 2 of 96 patients (2.1%) were exposed to duloxetine.",
        "Enters CL/F multiplicatively as (1 + cov_conmed_duloxetine_cl * CONMED_DULOXETINE)",
        "with cov_conmed_duloxetine_cl = -0.537 (53.7% reduction in CL/F).",
        "Attributed to CYP2D6 inhibition by duloxetine (Section 4 Discussion)."
      ),
      source_name = "DUL"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened via stepwise covariate modeling (Section 2.2; p < 0.05 inclusion, p < 0.01 exclusion) and not retained. Cohort: 52 men / 44 women (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened via stepwise covariate modeling and not retained. Cohort mean 43.53 years, SD 14.17 years (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened and not retained. Cohort mean 41.39 g/L, SD 3.27 g/L (Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened and not retained. Cohort mean 29.57 IU/L, SD 24.97 IU/L (Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened and not retained. Cohort mean 22.02 IU/L, SD 11.78 IU/L (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened and not retained. Cohort mean 63.64 umol/L, SD 15.19 umol/L (Table 1)."
    ),
    TBIL = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened and not retained. Cohort mean 8.07 umol/L, SD 3.36 umol/L (Table 1). Other screened Table 1 labs (globulin, urea, total protein, total cholesterol, triglyceride, direct bilirubin, hematocrit, hemoglobin, MCH, MCHC) and 24 additional concomitant drugs in Table 2 were also not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 96,
    n_studies = 1,
    n_observations = 154,
    age_mean = "43.53 years (SD 14.17)",
    weight_mean = "70.88 kg (SD 16.84)",
    sex_female_pct = 45.8,
    race_ethnicity = "Chinese (single-center hospital cohort in Xuzhou, China; ethnicity not further tabulated)",
    disease_state = "Schizophrenia",
    formulation = "Immediate-release quetiapine tablets",
    dose_range = "Not tabulated for the observed TDM cohort; Monte Carlo simulations evaluate 1-28 mg/kg/day across 40-120 kg (Section 2.4, Table 4)",
    regions = "China (single center: Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University)",
    co_medication = "26 concomitant drugs tabulated in Table 2; 2/96 (2.1%) received fluvoxamine maleate tablets and 2/96 (2.1%) received duloxetine hydrochloride enteric-coated capsules",
    notes = paste(
      "Retrospective single-center TDM cohort collected July 2020 - November 2023",
      "(Section 2.1, Section 3.1, Tables 1-2). 96 patients (52 men, 44 women)",
      "contributing 154 sparse quetiapine TDM concentrations; Table 1 reports",
      "mean +/- SD without min-max ranges. Estimation in NONMEM; evaluated by",
      "GOF plots (Figure 1), individual fits (Figure 2), VPC (Figure 1G), and",
      "bootstrap validation (Table 3)."
    )
  )

  ini({
    # Structural PK parameters at 70 kg without fluvoxamine or duloxetine
    lcl <- log(118); label("Apparent oral clearance CL/F at 70 kg without fluvoxamine or duloxetine (L/h)") # Table 3, Eq. 6: CL/F = 118 L/h (SE 6.9%; bootstrap median 117 [100, 130])
    lvc <- log(2460); label("Apparent central volume of distribution V/F at 70 kg (L)") # Table 3, Eq. 7: V/F = 2460 L (SE 33.5%; bootstrap median 2505 [1222, 5163])
    lka <- fixed(log(1.46)); label("First-order absorption rate constant ka, from Zhou 2015 (1/h)") # Section 2.2, Table 3: Ka = 1.46 h-1 (Zhou et al., 2015)

    # Allometric weight scaling exponents (Anderson and Holford, 2008)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Section 2.2 Eq. 3, Section 3.2 Eq. 6: N = 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Section 2.2 Eq. 3, Section 3.2 Eq. 7: N = 1

    # Drug-drug interaction covariate effects on CL/F
    cov_conmed_fluvoxamine_cl <- -0.536; label("Fractional change in CL/F with concomitant fluvoxamine (fraction)") # Table 3, Eq. 6: theta_FLU = -0.536 (SE 4.7%; bootstrap median -0.535 [-0.579, -0.487])
    cov_conmed_duloxetine_cl <- -0.537; label("Fractional change in CL/F with concomitant duloxetine (fraction)") # Table 3, Eq. 6: theta_DUL = -0.537 (SE 12.0%; bootstrap median -0.533 [-0.642, -0.417])

    # Inter-individual variability (exponential model, Eq. 1).
    # Table 3 reports omega_CL/F = 0.333 (SE 12.9%, bootstrap 90% CI [0.230, 0.410])
    # on the SD scale (verified against Table 4 and Figures 7-8 target attainment);
    # variance = 0.333^2 = 0.110889 (approx. 34.2% CV).
    etalcl ~ 0.110889 # Table 3: omega_CL/F = 0.333 SD (variance = 0.333^2 = 0.110889; SE 12.9%)

    # Combined residual error (Section 2.2 Eq. 2: Di = Fi + Fi * eps1 + eps2)
    propSd <- 0.267; label("Proportional residual error SD (fraction)") # Table 3, Eq. 2: sigma1 = 0.267 (SE 15.3%; bootstrap median 0.258 [0.168, 0.327])
    addSd <- 29.917; label("Additive residual error SD (ng/mL)") # Table 3, Eq. 2: sigma2 = 29.917 ng/mL (SE 34.7%; bootstrap median 31.780 [2.380, 49.785])
  })

  model({
    # 1. Derived covariate terms (Section 3.2, Eq. 6)
    flu_cl <- 1 + cov_conmed_fluvoxamine_cl * CONMED_FLUVOXAMINE
    dul_cl <- 1 + cov_conmed_duloxetine_cl * CONMED_DULOXETINE

    # 2. Individual PK parameters (Section 2.2 Eq. 1, 3, 5; Section 3.2 Eq. 6-7)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * flu_cl * dul_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment oral PK ODE system (amounts in mg, time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Observation and combined residual error (Section 2.2 Eq. 2).
    #    Dose in mg and vc in L give mg/L; * 1000 converts to ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
