Li_2022_topotecan <- function() {
  description <- "Three-compartment population PK model for intravenous topotecan in adult patients with extensive-stage small-cell lung cancer, with power-function effects of body weight on central volume and creatinine clearance on systemic clearance (Li 2022)"
  reference <- "Li C, Horton JK, Sale M, Curd L, Goti V, Tao W, Beelen A. Pharmacokinetic Drug-Drug Interaction Studies Between Trilaciclib and Midazolam, Metformin, Rifampin, Itraconazole, and Topotecan in Healthy Volunteers and Patients with Extensive-Stage Small-Cell Lung Cancer. Clin Drug Investig. 2022;42(8):679-692. doi:10.1007/s40261-022-01179-x"
  vignette <- "Li_2022_topotecan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "topotecan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "topotecan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "topotecan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-function scaling on central volume of distribution V1 centered on the Study G1T28-03 cohort median of 73 kg: TVV1 = 25.4 * (WT / 73)^1.36 (ESM Table 4, row 1 and footnote a).",
      source_name = "body weight"
    ),
    CRCL = list(
      description = "Creatinine clearance (mL/min, raw; estimating equation not stated in paper)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-function scaling on systemic clearance CL centered on the Study G1T28-03 cohort median of 87 mL/min: TVCL = 18.0 * (CRCL / 87)^0.433 (ESM Table 4, row 2 and footnote b). Stored under the canonical CRCL column per inst/references/covariate-columns.md; units are raw mL/min as tabulated in ESM Table 4.",
      source_name = "CrCL"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area (Du Bois method using actual body weight)",
      units = "m^2",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model. Cohort mean (SD) 1.85 (0.248) m^2 (ESM Table 3)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model. Cohort mean (SD) 25.9 (5.0) kg/m^2 (ESM Table 3)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model. 46 of 114 patients (40.4%) were female (ESM Table 3)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model. Cohort median (range) 64.0 (46-82) years (ESM Table 3)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened during covariate modeling (Methods, PopPK Model for Topotecan) and not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 1L,
    n_observations = 1007L,
    age_range = "46-82 years",
    age_median = "64.0 years",
    weight_median = "73 kg",
    bmi_mean_sd = "25.9 (5.0) kg/m^2",
    bsa_mean_sd = "1.85 (0.248) m^2 (Du Bois method using actual body weight)",
    sex_female_pct = 40.4,
    race_ethnicity = c(White = 92.1, Black = 5.3, Asian = 0.9, Other = 1.8),
    disease_state = "Previously treated extensive-stage small-cell lung cancer (ES-SCLC)",
    dose_range = "IV topotecan 0.75-1.5 mg/m^2 once daily on days 1-5 of each 21-day cycle, given after IV trilaciclib 200-280 mg/m^2 (n = 89) or placebo (n = 25; topotecan 1.5 mg/m^2)",
    renal_function = "Median CrCL 87 mL/min (ESM Table 4); NCI renal function class: normal 102 (89.5%), mild 10 (8.8%), moderate 2 (1.8%) (ESM Table 3)",
    hepatic_function = "NCI hepatic function class: normal A 95 (83.3%), mild B1 12 (10.5%), mild B2 6 (5.3%), moderate C 1 (0.9%) (ESM Table 3)",
    co_medication = "Trilaciclib 200-280 mg/m^2 IV prior to topotecan in 89/114 patients (25/114 received placebo); trilaciclib dose, AUC, and clearance, H2 antagonists, and ondansetron/5HT3 antagonists were screened and showed no significant effect on topotecan PK",
    notes = "Study G1T28-03 (NCT02514447), multicenter phase Ib/IIa trial: Part 1 open-label dose-finding (n = 31) and Part 2 randomized double-blind placebo-controlled (n = 83). Total 1007 plasma topotecan concentrations (10 missing values, ~1%, excluded). Demographics from ESM Table 3; final parameter estimates from ESM Table 4."
  )

  ini({
    # Structural PK parameters (Li 2022 ESM Table 4, final three-compartment
    # model for topotecan; NONMEM 7.3 FOCE-I). All parameters estimated with
    # %RSE and 1000-replicate non-parametric bootstrap 95% CI.
    lcl  <- log(18.0); label("Clearance for a subject with CrCL of 87 mL/min (L/h)")       # ESM Table 4: CL = 18.0 L/h (2.98% RSE; bootstrap 18.0 [17.0-19.0])
    lvc  <- log(25.4); label("Central volume of distribution for a 73-kg subject (L)")     # ESM Table 4: V1 = 25.4 L (11.9% RSE; bootstrap 26.2 [20.8-32.5])
    lvp  <- log(39.6); label("Peripheral volume of distribution V2 (L)")                   # ESM Table 4: V2 = 39.6 L (4.46% RSE; bootstrap 39.3 [34.0-44.5])
    lq   <- log(146);  label("Intercompartmental clearance Q2 (L/h)")                      # ESM Table 4: Q2 = 146 L/h (18.4% RSE; bootstrap 137 [94.0-214.0])
    lvp2 <- log(36.4); label("Second peripheral volume of distribution V3 (L)")            # ESM Table 4: V3 = 36.4 L (5.65% RSE; bootstrap 36.6 [32.5-54.6])
    lq2  <- log(2.59); label("Second intercompartmental clearance Q3 (L/h)")               # ESM Table 4: Q3 = 2.59 L/h (12.0% RSE; bootstrap 2.49 [2.04-3.00])

    # Covariate power exponents (ESM Table 4, footnotes a and b)
    cov_wt_vc   <- 1.36;  label("Power exponent of body weight on central volume V1 (unitless)")        # ESM Table 4: theta1 = 1.36 (19.5% RSE; bootstrap 1.32 [0.880-1.80])
    cov_crcl_cl <- 0.433; label("Power exponent of creatinine clearance on clearance CL (unitless)")    # ESM Table 4: theta2 = 0.433 (11.3% RSE; bootstrap 0.423 [0.298-0.561])

    # Inter-individual variability (ESM Table 4).
    # ESM Table 4 footnote defines CV% = sqrt(ETA) * 100 and correlation =
    # OMEGA(2,1) / (sqrt(ETA1) * sqrt(ETA2)), where ETA denotes the OMEGA
    # variance diagonal. Inverting CV% = sqrt(omega^2) * 100 directly recovers
    # the fitted NONMEM OMEGA variances and covariance:
    #   var(CL)     = 0.265^2 = 0.070225   (26.5% CV, 8.24% RSE, 4.7% shrinkage)
    #   var(V1)     = 0.532^2 = 0.283024   (53.2% CV, 13.7% RSE, 14.6% shrinkage)
    #   cov(CL, V1) = 0.732 * 0.265 * 0.532 = 0.10319736 (r = 0.732, 11.9% RSE)
    #   var(Q2)     = 0.820^2 = 0.6724     (82.0% CV, 21.3% RSE, 33.0% shrinkage)
    #   var(Q3)     = 0.716^2 = 0.512656   (71.6% CV, 11.4% RSE, 24.9% shrinkage)
    etalcl + etalvc ~ c(0.070225, 0.10319736, 0.283024)  # ESM Table 4: CL 26.5% CV, V1 53.2% CV, r(V1,CL) = 0.732
    etalq           ~ 0.6724                             # ESM Table 4: Q2 82.0% CV (0.820^2)
    etalq2          ~ 0.512656                           # ESM Table 4: Q3 71.6% CV (0.716^2)

    # Residual unexplained variability (ESM Table 4)
    propSd <- 0.196; label("Proportional residual error (fraction)")  # ESM Table 4: Proportional residual variability = 19.6% (1.16% RSE; bootstrap 19.5% [15.9-23.0%])
  })

  model({
    # Individual PK parameters (ESM Table 4 footnotes a and b)
    cl  <- exp(lcl  + etalcl) * (CRCL / 87)^cov_crcl_cl
    vc  <- exp(lvc  + etalvc) * (WT / 73)^cov_wt_vc
    vp  <- exp(lvp)
    q   <- exp(lq   + etalq)
    vp2 <- exp(lvp2)
    q2  <- exp(lq2  + etalq2)

    # Micro-constants for the three-compartment mammillary system
    kel <- cl  / vc
    k12 <- q   / vc
    k21 <- q   / vp
    k13 <- q2  / vc
    k31 <- q2  / vp2

    # Three-compartment IV ODE system (ESM structural schematic)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-                                                      k13 * central - k31 * peripheral2

    # Plasma concentration: central amount (mg) / vc (L) = mg/L; multiply by
    # 1000 to yield ng/mL (matching ESM Table 2 bioanalytical assay range
    # 0.1-100 ng/mL and ESM GOF/VPC figures).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
