Huang_2026_colistinSulfate <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous colistin sulfate in",
    "critically ill adults with microbiologically confirmed",
    "carbapenem-resistant Gram-negative infections (Huang 2026; n = 55 Chinese",
    "ICU patients, 277 plasma concentrations of total colistin = colistin A +",
    "colistin B by UPLC-MS/MS). Linear elimination from the central",
    "compartment with intravenous-infusion input. Cockcroft-Gault creatinine",
    "clearance enters clearance as a power function centred on the cohort",
    "median of 76.9 mL/min (exponent 0.648); exponential inter-individual",
    "variability on clearance only and a proportional residual error.",
    "DOSE SCALE: the fitted parameters, and every simulation the paper",
    "reports (probability-of-target-attainment grid, loading-dose AUC and",
    "the precision-dosing calculator), correspond to 100 mg of dose per",
    "million units (MU), although the Methods state 1 MU = 44 mg. Supply",
    "doses as MU x 100 to reproduce the paper's concentrations; see",
    "population$notes and the vignette. The companion exposure-response",
    "model is Huang_2026_colistinSulfate_clinical_success. Colistin sulfate",
    "is administered as the active drug and must not be confused with",
    "colistimethate sodium (CMS), the inactive prodrug."
  )
  reference <- paste(
    "Huang T, Niu L, Qin L, Feng H, Wei M, Zhu D, Wen H, Hu J, Chen Z,",
    "Zhang Z, Wu Y, Liu T (2026).",
    "Population Pharmacokinetics and Model-Informed Precision Dosing of",
    "Colistin Sulfate in Critically Ill Patients with Carbapenem-Resistant",
    "Gram-Negative Infections: A Prospective Pharmacokinetic-Pharmacodynamic",
    "Study.",
    "Drug Des Devel Ther 20:641015.",
    "doi:10.2147/DDDT.S641015. PMCID PMC13744153.",
    sep = " "
  )
  vignette <- "Huang_2026_colistinSulfate"
  units <- list(
    time = "h",
    dosing = "mg (on the paper's fitted dose scale of 100 mg per MU of colistin sulfate; see population$notes)",
    concentration = "mg/L"
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance by the Cockcroft-Gault equation, RAW and NOT",
        "BSA-normalised (mL/min). Huang 2026 names the Cockcroft-Gault",
        "equation as the source of CrCL (Results, Covariate Distribution and",
        "Base Model: 'CrCL is derived from serum creatinine'; the research",
        "calculator of Figure 4 asks for 'CrCL from the Cockcroft-Gault",
        "equation -- the covariate used in model development') but does not",
        "state which body weight enters it."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL centred on 76.9 mL/min, 'the modeling-cohort",
        "median CrCL' (Results, Covariate Model and Final Model). This is",
        "the MEDIAN and is distinct from the Table 1 cohort MEAN of 90 +/- 54",
        "mL/min. The paper's simulations span 10-150 mL/min. Because this",
        "column is raw mL/min and not normalised to 1.73 m2 -- the default",
        "convention for the CRCL canonical -- supplying a BSA-normalised value",
        "rescales clearance by (BSA / 1.73)^0.648. Same raw-mL/min convention",
        "as modellib('Sun_2025_colistinSulfate') and",
        "modellib('Jin_2026_colistinSulfate')."
      ),
      source_name = "CrCL"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reduced the OFV when added alone (dOFV = 5.786, P < 0.05) but had",
        "no independent effect once CrCL was in the model (Results,",
        "Covariate Model and Final Model; Supplementary Table S1). Missing",
        "in 9% of patients and imputed with the cohort median."
      ),
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; weak association with the CL random effect (Supplementary Figure S3); not retained.",
      source_name = "Age"
    ),
    SCR = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Not carried forward because it is strongly correlated with CrCL (Spearman r ~ -0.7; Supplementary Figure S2).",
      source_name = "SCR"
    ),
    APACHE_II = list(
      description = "APACHE II score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the PK parameters; weak association with the CL random effect; not retained in the PK model. It IS a predictor in the companion efficacy model Huang_2026_colistinSulfate_clinical_success.",
      source_name = "APACHE II"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; weak association with the CL random effect; not retained.",
      source_name = "SOFA"
    )
  )

  compartmentData <- list(
    # Methods 'Bioanalytical Method': colistin A and B were quantified
    # separately by UPLC-MS/MS and summed to give total colistin; total
    # (not unbound) concentration (Discussion, limitations).
    central = list(
      analyte = "colistin, total (sum of colistin A and colistin B)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "colistin, total (sum of colistin A and colistin B)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_studies = 1L,
    n_observations = 277L,
    age_range = "adults >= 18 years; mean 59 +/- 15 years (Table 1)",
    weight_range = "mean 65 +/- 11 kg (Table 1)",
    sex_female_pct = 100 * 10 / 55,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Critically ill ICU adults with microbiologically confirmed",
      "carbapenem-resistant Gram-negative bacterial infection treated with",
      "intravenous colistin sulfate for >= 48 h. Infection sites: pulmonary",
      "92.7%, bloodstream 40.0%, multisite 50.9%. Pathogens: Acinetobacter",
      "baumannii 78.2%, Pseudomonas aeruginosa 38.2%, Klebsiella pneumoniae",
      "25.5%. APACHE II 23.7 +/- 5.7; SOFA 7.8 +/- 3.0. Patients on",
      "continuous renal replacement therapy or ECMO were excluded."
    ),
    dose_range = paste(
      "Colistin sulfate (Shanghai Shangyao Xinya) 1.0-1.5 MU daily in two",
      "or three intravenous infusions of 0.5-2.0 h; 72.7% received 1.5",
      "MU/day, 58.2% on a q8h schedule. Adjunctive aerosolised colistin",
      "sulfate 0.25 MU q12h in 50.9%."
    ),
    renal_function = "Cockcroft-Gault CrCL 90 +/- 54 mL/min (mean +/- SD), median 76.9 mL/min; serum creatinine 98 +/- 75 umol/L.",
    sampling = paste(
      "At steady state (>= 48 h): one trough within 30 min before a dose and",
      "4-6 post-dose samples, principally at 0.5, 1, 2, 4 and 6 h.",
      "Concentrations below the lower limit of quantification (0.027 mg/L",
      "colistin A, 0.053 mg/L colistin B) were excluded."
    ),
    regions = "China (single-centre ICU of a tertiary teaching hospital; May 2023 - September 2025; ChiCTR2300072191).",
    notes = paste(
      "Baseline demographics from Huang 2026 Table 1 (modelling cohort).",
      "A further 15 patients / 82 concentrations formed an independent",
      "predictive-evaluation cohort (rRMSE 37.4%, F30 53.7%; Table 3).",
      "",
      "DOSE SCALE. Methods state '1 MU = 44 mg', but every quantitative",
      "output the paper derives from the model is reproduced only with 100",
      "mg per MU: (i) the steady-state AUCtau of 11.24 mg*h/L for 0.75 MU",
      "q12h in a typical patient equals 75 mg / 6.67 L/h; (ii) the",
      "calculator's 'daily dose for target' of 2.05 MU at CL 5.05 L/h equals",
      "40.53 mg*h/L x 5.05 L/h / 100 mg per MU; (iii) the Figure 3 PTA grid",
      "is reproduced to within Monte Carlo error at 100 mg/MU and is off by",
      "up to 64 percentage points at 44 mg/MU. The fit itself is consistent",
      "with the same scale: at the typical 1.5 MU/day, 150 mg/day / 6.67 L/h",
      "gives an average steady-state concentration of 0.94 mg/L, matching",
      "the pcVPC observed medians of ~0.6-1.2 mg/L (Figure 2), whereas 66",
      "mg/day would give 0.41 mg/L. Expressed per mg of colistin sulfate at",
      "44 mg/MU the clearance would be ~2.9 L/h, close to the 2.66 L/h of",
      "modellib('Sun_2025_colistinSulfate'), which back-solved ~44-46 mg/MU",
      "from its own data. The parameters are packaged as published; dose",
      "this model in MU x 100."
    )
  )

  ini({
    # Structural parameters: Huang 2026 Table 2 (final model) and the final
    # model equation 'CL (L/h) = 6.67 x (CrCL/76.9)^0.648 x exp(etaCL)' with
    # 'V1 = 0.57 L, V2 = 58.70 L, and Q = 47.10 L/h' (Results, Covariate
    # Model and Final Model). NONMEM ADVAN3 TRANS4.
    lcl <- log(6.67); label("Clearance at CrCL 76.9 mL/min (L/h)")               # Table 2 final CL 6.67 L/h (RSE 6.7%; bootstrap median 6.81, 95% CI 5.77-7.92); final-model equation
    lvc <- log(0.57); label("Central volume of distribution (L)")                # Table 2 final V1 0.57 L (RSE 15.8%; bootstrap median 0.65, 95% CI 0.17-24.03); Results text 'V1 = 0.57 L'
    lvp <- log(58.70); label("Peripheral volume of distribution (L)")            # Table 2 final V2 58.70 L (RSE 4.2%; bootstrap median 59.17, 95% CI 48.24-74.65)
    lq <- log(47.10); label("Inter-compartmental clearance (L/h)")               # Table 2 final Q 47.10 L/h (RSE 6.3%; bootstrap median 49.72, 95% CI 28.49-91.98)

    cov_crcl_cl <- 0.648; label("Power exponent of CrCL on CL (unitless)")         # Table 2 final thetaCrCL 0.648 (RSE 12.9%; bootstrap median 0.64, 95% CI 0.42-0.93); final-model equation exponent

    # IIV on CL only ('IIV was supported only on CL'). Table 2 prints IIV-CL
    # as 46.70 %CV. Encoded as omega^2 = 0.467^2 = 0.2181 (the NONMEM
    # sqrt(omega^2) x 100 reporting convention). The alternative
    # log(1 + 0.467^2) = 0.1973 is the less faithful reading: the paper's
    # Figure 3 PTA grid is reproduced with sum of squared z-scores 97 over
    # the 55 informative cells at 0.2181 against 182 at 0.1973 (see the
    # vignette).
    etalcl ~ 0.2181 # Table 2 final IIV-CL 46.70 %CV (RSE 19.0%; bootstrap median 44.49, 95% CI 31.14-60.82); 0.467^2

    # Proportional residual error ('a proportional residual-error model was
    # selected'); Table 2 RSV 23.60 %CV.
    propSd <- 0.236; label("Proportional residual error (fraction)")             # Table 2 final RSV 23.60 %CV (RSE 8.2%; bootstrap median 23.02, 95% CI 18.97-27.02)
  })

  model({
    # Creatinine clearance on CL as a power function centred on the cohort
    # median (76.9 mL/min). V1, V2 and Q carry no covariate and no IIV.
    cl <- exp(lcl + etalcl) * (CRCL / 76.9)^cov_crcl_cl
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous infusion into central (0.5-2.0 h in the study).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total colistin (A + B) plasma concentration, mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
