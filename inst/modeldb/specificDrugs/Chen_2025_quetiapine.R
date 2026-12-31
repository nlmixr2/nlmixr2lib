Chen_2025_quetiapine <- function() {
  description <- "One-compartment population PK model for oral quetiapine with first-order absorption in Chinese patients with depression, built from routine therapeutic-drug-monitoring concentrations (Chen 2025). Apparent oral clearance is allometrically scaled on body weight (fixed exponent 0.75, 70 kg reference) and reduced by 46.0% with concomitant paroxetine and by 51.8% with concomitant fluvoxamine (multiplicative, so 74% with both); apparent volume scales linearly with weight. The absorption rate constant is fixed at 1.46 1/h from the literature. Between-subject variability on CL/F only; combined proportional and additive residual error."
  reference <- paste(
    "Chen X, Zhang Y, Yin D, Jin YW, He SM, Zhang C, Wang DD.",
    "Drug-Drug Interactions and Initial Dosage Optimization of Quetiapine in",
    "Patients with Depression: A Real-World Study.",
    "Drug Des Devel Ther. 2025;19:8051-8067. doi:10.2147/DDDT.S538856.",
    "Final model Equations (vi) and (vii); parameter estimates Table 3;",
    "covariate-screening steps Supplementary Table S1.",
    "The fixed absorption rate constant is quoted from the paper's reference 38:",
    "Zheng ZQ, Jin YW, Yin D, et al. Model-informed precision dosing of quetiapine",
    "in bipolar affective disorder patients: initial dose recommendation.",
    "Front Psychiatry. 2024;15:1497119. doi:10.3389/fpsyt.2024.1497119.",
    sep = " "
  )
  vignette <- "Chen_2025_quetiapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "quetiapine", units = "mg", specimen = "administration site", verified = TRUE),
    # The paper states neither the matrix nor the assay; quetiapine TDM
    # (the 100-500 ng/mL window it cites from the AGNP consensus guideline,
    # reference 27) is run on plasma or serum.
    central = list(analyte = "quetiapine", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with a 70 kg standard weight, exponent 0.75 on CL/F and 1 on V/F,",
        "both fixed to the Anderson & Holford (2008) values rather than estimated (Methods,",
        "Equation iii, and Results, Equations vi-vii). Cohort mean 65.35 kg (SD 16.63), median",
        "65.00, range 39.00-117.00 (Table 1). Treated as a baseline, time-fixed covariate."
      ),
      source_name = "weight"
    ),
    CONMED_PAROXETINE = list(
      description = "Concomitant paroxetine (1 = co-administered, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Results Equation (vi): 'When patients with depression received paroxetine ...,",
        "PAR ... was 1; If not, PAR ... was 0.' Linear-shift effect on CL/F,",
        "(1 - 0.460 * PAR); the Discussion attributes it to CYP2D6 inhibition.",
        "5 of 64 patients took paroxetine hydrochloride tablets (Table 2)."
      ),
      source_name = "PAR"
    ),
    CONMED_FLUVOXAMINE = list(
      description = "Concomitant fluvoxamine (1 = co-administered, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Results Equation (vi): FLU = 1 when fluvoxamine was co-administered, else 0.",
        "Linear-shift effect on CL/F, (1 - 0.518 * FLU); the Discussion attributes it to",
        "CYP3A4 inhibition. 4 of 64 patients took fluvoxamine maleate tablets (Table 2)."
      ),
      source_name = "FLU"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64,
    n_studies = 1,
    age_mean = "23.29 years (SD 13.79)",
    age_median = "17.05 years",
    age_range = "12.05-65.29 years",
    weight_mean = "65.35 kg (SD 16.63)",
    weight_median = "65.00 kg",
    weight_range = "39.00-117.00 kg",
    sex_female_pct = 62.5,
    disease_state = "Depression treated with oral quetiapine (adolescents and adults).",
    dose_range = "Not reported. Concentrations came from routine therapeutic drug monitoring and the paper tabulates no administered quetiapine doses or dosing frequencies.",
    regions = "China (single centre: Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University, Jiangsu)",
    co_medication = "Paroxetine 5/64, fluvoxamine 4/64 (Table 2); 19 other concomitant drugs screened and not retained (Supplementary Table S1).",
    notes = paste(
      "Retrospective analysis of quetiapine therapeutic-drug-monitoring concentrations",
      "collected between March 2021 and January 2024 (Methods, Data Collection); 24 men and",
      "40 women. More than half the cohort were adolescents (median age 17.05 years).",
      "Baseline laboratory values are Table 1 (albumin 41.80 g/L, ALT 31.58 IU/L, AST",
      "24.79 IU/L, creatinine 59.98 umol/L, urea 4.10 mmol/L, total protein 67.42 g/L,",
      "haematocrit 39.34%, haemoglobin 130.51 g/L, means); Supplementary Table S1 records",
      "the stepwise screening of the 21 concomitant medications of Table 2 only. Forward",
      "step 1 retained paroxetine (dOFV -8.006), fluvoxamine (-5.831) and sodium valproate",
      "sustained-release tablets (-3.970); valproate dropped out at forward step 2 (-3.613)",
      "and backward elimination kept both fluvoxamine (+7.547) and paroxetine (+9.722).",
      "Sertraline (34 patients) gave dOFV -3.536 and was not retained.",
      "The model was qualified by goodness-of-fit plots, a VPC (Figure 1), individual",
      "plots (Figure 2) and a bootstrap (Table 3). The dosing simulations (Figures 3-8,",
      "Table 4) cover 40-120 kg with and without paroxetine and/or fluvoxamine."
    )
  )

  ini({
    # Structural parameters -- Results, Equations (vi) and (vii); point
    # estimates also in Table 3. Reference subject: 70 kg, no paroxetine, no
    # fluvoxamine.
    lcl <- log(141); label("Apparent oral clearance CL/F at 70 kg (L/h)") # Table 3 / Eq. vi: CL/F = 141 L/h (SE 19.7%; bootstrap median 118 [10, 166])
    lvc <- log(1460); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 3 / Eq. vii: V/F = 1460 L (SE 53.5%; bootstrap median 1060 [23, 2468])

    # Ka was not estimated. Methods, Modeling: Ka "fixed at 1.46/h", citing
    # reference 38 (Zheng 2024, quetiapine in bipolar disorder, same group);
    # Table 3 prints "1.46 (fixed)" with no SE or bootstrap row.
    lka <- fixed(log(1.46)); label("First-order oral absorption rate constant ka (1/h)") # Table 3: Ka = 1.46 1/h (fixed)

    # Allometric exponents. Methods, Equation (iii): "O was an allometric
    # coefficients of 0.75 and 1 for CL/F and V/F, respectively", citing
    # Anderson & Holford 2008 (reference 39). Asserted, not estimated.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F for WT/70 (unitless)") # Methods Eq. iii and Results Eq. vi exponent 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F for WT/70 (unitless)") # Methods Eq. iii and Results Eq. vii exponent 1

    # Concomitant-medication effects on CL/F, in the linear-shift form of
    # Methods Equation (v), P_i = TV(P) * (1 + theta * Q_i). Results Equation
    # (vi) prints the assembled terms as (1 - 0.460 * PAR) * (1 - 0.518 * FLU);
    # the Abstract's clearance ratios 1.00:0.54:0.48:0.26 are 1, 1 - 0.460,
    # 1 - 0.518 and their product 0.260.
    cov_par_cl <- -0.460; label("Proportional change in CL/F with concomitant paroxetine (fraction)") # Table 3: theta_PAR = -0.460 (SE 29.8%; bootstrap median -0.322 [-0.637, -0.090])
    cov_fluvox_cl <- -0.518; label("Proportional change in CL/F with concomitant fluvoxamine (fraction)") # Table 3: theta_FLU = -0.518 (SE 43.4%; bootstrap median -0.350 [-0.748, -0.034])

    # Between-subject variability. Methods Equation (i): D_i = TV(D) * exp(eta_i).
    # Table 3 labels the row 'omega_CL/F' (not omega^2); 0.322 is read as the
    # STANDARD DEVIATION. With that reading the model reproduces the paper's
    # target-attainment and upper-limit-exceedance curves (Figures 7 and 8) to
    # within about one percentage point on average; reading 0.322 as a variance
    # (SD 0.567) misses Figure 7 by about 11 points on average. See the vignette.
    etalcl ~ 0.322^2 # Table 3: omega_CL/F = 0.322 (SE 28.1%; bootstrap median 0.198 [0.058, 0.401]), read as an SD

    # No IIV on V/F or ka: Table 3 reports a single omega row, for CL/F only.

    # Residual error. Methods Equation (ii): G_i = J_i + J_i * eps_1 + eps_2,
    # combined proportional plus additive. Table 3 footnote: 'sigma_1, residual
    # variability, proportional error; sigma_2, residual variability, additive
    # error'. Both read as standard deviations, on the same reading as omega.
    propSd <- 0.365; label("Proportional residual error (fraction)") # Table 3: sigma_1 = 0.365 (SE 18.7%; bootstrap median 0.358 [0.236, 0.462])
    addSd <- 15.199; label("Additive residual error (ng/mL)") # Table 3: sigma_2 = 15.199 (SE 50.2%; bootstrap median 12.787 [0.080, 31.819])
  })

  model({
    # Results Equations (vi) and (vii):
    #   CL/F = 141 * (weight/70)^0.75 * (1 - 0.460 * PAR) * (1 - 0.518 * FLU)
    #   V/F  = 1460 * (weight/70)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_par_cl * CONMED_PAROXETINE) *
      (1 + cov_fluvox_cl * CONMED_FLUVOXAMINE)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    # One-compartment model with first-order oral absorption. Oral-only TDM
    # data, so cl and vc are the apparent quantities and no F is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and vc in L give mg/L; x1000 converts to the ng/mL in which
    # the paper reports quetiapine (therapeutic window 100-500 ng/mL).
    Cc <- 1000 * central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
