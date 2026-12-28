Yu_2021_polymyxinB <- function() {
  description <- "One-compartment intravenous population PK model for polymyxin B in adult patients with various renal functions (Yu 2021). Cockcroft-Gault creatinine clearance is the sole retained covariate, entering clearance as a power term normalized to 80 mL/min with exponent 0.408. Exponential inter-individual variability on CL (none on V); proportional residual error."
  reference <- paste(
    "Yu X-B, Jiao Z, Zhang C-H, Dai Y, Zhou Z-Y, Han L, Wen X, Sheng C-C, Lin G-Y, Pan J-Y.",
    "Population pharmacokinetic and optimization of polymyxin B dosing in adult patients",
    "with various renal functions.",
    "Br J Clin Pharmacol. 2021;87:1869-1877.",
    "doi:10.1111/bcp.14576. PMID 33002196.",
    sep = " "
  )
  vignette <- "Yu_2021_polymyxinB"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # What each ODE state holds, in what amount units, in what biological
  # matrix. Verified against Yu 2021: Methods 2.2 quantifies plasma and urine
  # polymyxin B by LC-MS/MS (citing Meng et al. 2016 plasma/urine assay; LLOQ
  # 0.1 mg/L), while Methods 2.1, 2.3 and Figure 1 refer to serum
  # concentrations interchangeably. Results 3.2 selects a one-compartment model
  # with linear elimination.
  compartmentData <- list(
    central = list(analyte = "polymyxinB", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance calculated with the Cockcroft-Gault equation. NOT body-surface-area normalized: the source reports raw Cockcroft-Gault mL/min.",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Yu 2021 Methods 2.2 and Table 1 footnote: 'CrCL, estimated creatinine clearance calculated using the Cockcroft-Gault equation'. The body-weight convention inside the Cockcroft-Gault equation is not stated. Applied as a power covariate on CL, CL = 1.59 * (CrCL / 80)^0.408 (Results Eq. 1 and Table 2), normalized to 80 mL/min (the normal renal function cutoff; 15 patients >= 80 mL/min and 17 patients < 80 mL/min per Discussion). Table 1 cohort CrCL mean 86.58 (SD 53.00) mL/min; overall range 5.91-244 mL/min (Discussion; 9.12-146.7 mL/min in 29 patients plus 3 patients with serum creatinine < 35 umol/L per Results 3.1). Stored under the canonical CRCL column with raw mL/min units.",
      source_name = "CrCL"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      notes = "Yu 2021 Methods 2.3 and Results 3.2: screened during stepwise covariate modeling (forward p < 0.05, backward p < 0.01) and not retained in the final model. Table 1 cohort mean 63.63 (SD 12.92) years."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "binary",
      type = "categorical",
      notes = "Yu 2021 Methods 2.3 and Results 3.2: sex/gender screened during stepwise covariate modeling and not retained in the final model. Table 1 cohort: 6 female (18.75%), 26 male (printed as 82.25%, exact 81.25%)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Yu 2021 Methods 2.3, Results 3.2, and Discussion: total body weight (TBW), including models with allometric weight scaling, was screened and did not improve model fit; not retained in the final model. Table 1 cohort mean 61.73 (SD 11.77) kg."
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      notes = "Yu 2021 Methods 2.3 and Results 3.2: screened during stepwise covariate modeling and not retained in the final model. Table 1 cohort mean 30.15 (SD 5.76) g/L."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    n_observations = "112 steady-state polymyxin B concentrations (45 peaks, 47 troughs, and 20 other samples) from routine TDM collected >= 48 h after starting therapy (Results 3.2)",
    age_range = "adults >= 18 years; mean 63.63 (SD 12.92) years (Table 1)",
    weight_range = "mean 61.73 (SD 11.77) kg (Table 1)",
    height_range = "mean 167.97 (SD 6.69) cm (Table 1)",
    sex_female_pct = 18.75,
    race_ethnicity = "Chinese (single-centre cohort in Wenzhou, China)",
    disease_state = "Adult patients receiving intravenous polymyxin B for > 48 h; 23 of 32 (71.9%) critically ill in ICU. Isolated pathogens: carbapenem-resistant Enterobacteriaceae 24 (75%) and Pseudomonas aeruginosa 8 (25%). Infection sites: respiratory tract 13 (40.63%), sepsis/bacteremia 11 (34.38%), intra-abdominal 8 (25%). Excluded renal replacement therapy, ECMO, and death within 24 h (Methods 2.1, Table 1).",
    dose_range = "Physician-selected intravenous polymyxin B sulfate 100-200 mg/day (1.04-3.45 mg/kg/day; mean 136.6 +/- 25.48 mg/day, 2.26 +/- 0.49 mg/kg/day), mostly administered every 12 h (Results 3.1, Table 1).",
    regions = "China (First Affiliated Hospital of Wenzhou Medical University, Wenzhou), June 2018 to May 2019",
    renal_function = "Cockcroft-Gault CrCL mean 86.58 (SD 53.00) mL/min (Table 1): < 20 (n = 3), 20 to < 60 (n = 6), 60 to < 90 (n = 11), >= 90 (n = 12); overall range 5.91-244 mL/min (Discussion; 9.12-146.7 mL/min in 29 patients plus 3 patients with serum creatinine < 35 umol/L per Results 3.1). Serum creatinine mean 116.69 (SD 127.60) umol/L; serum albumin mean 30.15 (SD 5.76) g/L (Table 1).",
    notes = "Retrospective single-centre routine TDM study. NONMEM 7.4 (FOCE-I) with Pirana 2.9.7. Validated LC-MS/MS assay (LLOQ 0.1 mg/L, intra-/inter-day CV < 10%). Urinary recovery over 0-12 h in 4 patients averaged 23.56% (SD 0.10; Discussion). Mean (SD) individual EBE CL was 1.75 (0.43) L/h (Abstract, Results 3.2, Table 4). Internal evaluation by GOF (Figure 3), 1000-replicate pvcVPC (Figure S1), and NPDE (Figure S2). Demographics from Table 1."
  )

  ini({
    # Structural parameters -- Yu 2021 Table 2 (final model) and Results Eq. 1-2.
    # Typical clearance is normalized to CrCL = 80 mL/min.
    lcl <- log(1.59) ; label("Clearance CL at CRCL = 80 mL/min (L/h)") # Table 2, row 'TVCL (theta1)' = 1.59 L/h (RSE 5.1%); Eq. 1
    lvc <- log(20.5) ; label("Volume of distribution V (L)")            # Table 2, row 'V (theta3)' = 20.5 L (RSE 11.6%); Eq. 2

    # Covariate effect on CL -- Yu 2021 Eq. 1 and Table 2:
    # CL (L/h) = TVCL * (CrCL / 80)^theta2.
    cov_crcl_cl <- 0.408 ; label("Power exponent on (CRCL / 80 mL/min) for CL (unitless)") # Table 2, row 'CrCL on CL (theta2)' = 0.408 (RSE 18.7%); Eq. 1

    # Inter-individual variability -- Yu 2021 Methods 2.3 (exponential BSV) and
    # Table 2. Table 2 footnote a prints BSV = sqrt(exp(omega^2) - 1) (with the
    # trailing '1' dropped by typesetter), so omega^2 = log(0.13^2 + 1).
    # BSV on V was excluded during model development (OFV +14.71, RSE > 100%).
    etalcl ~ 0.01675878 # Table 2, row 'BSV CL' = 13% (RSE 59.7%, shrinkage 38%); omega^2 = log(0.13^2 + 1)

    # Residual variability -- Yu 2021 Results 3.2 ('Proportional error model was
    # selected') and Table 2. Table 2 prints '40.5' without a percent sign,
    # interpreted as 40.5% CV (propSd = 0.405).
    propSd <- 0.405 ; label("Proportional residual error (fraction)") # Table 2, row 'Proportional error' = 40.5% (RSE 18.2%, shrinkage 4%)
  })

  model({
    # Individual parameters -- Yu 2021 Eq. 1-2 and Table 2.
    cl <- exp(lcl + etalcl) * (CRCL / 80)^cov_crcl_cl
    vc <- exp(lvc)

    # Micro-constant
    kel <- cl / vc

    # One-compartment disposition with first-order elimination.
    # Polymyxin B is administered by intravenous infusion into central.
    d/dt(central) <- -kel * central

    # Observation and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
