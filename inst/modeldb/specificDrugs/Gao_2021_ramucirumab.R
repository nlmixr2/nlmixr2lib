Gao_2021_ramucirumab <- function() {
  description <- "Two-compartment population PK model for ramucirumab with sigmoid time-varying clearance in patients with advanced solid tumours (Gao 2021)"
  reference <- "Gao L, Lau YK, Wei R, O'Brien L, Long A, Piao Y, Abada P. Evaluating clinical impact of a shortened infusion duration for ramucirumab: a model-based approach. Cancer Chemother Pharmacol. 2021;87(5):635-645. doi:10.1007/s00280-020-04223-9"
  vignette <- "Gao_2021_ramucirumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Ramucirumab is measured in serum (the assay of the O'Brien 2017 analysis
  # that this model updates). Amounts are in mg; mg / L = ug/mL.
  compartmentData <- list(
    central = list(analyte = "ramucirumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ramucirumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (not time-varying) body weight; the only covariate in the final model.",
        "Power function on CL and V1 normalised to 68 kg, the median baseline body weight",
        "(Table S1 footnotes a and b). Weight also sets the mg/kg dose.",
        sep = " "
      ),
      source_name = "body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2522L,
    n_studies = 17L,
    weight_median = "68 kg (the covariate-model reference weight; Table S1 footnotes a and b)",
    weight_range = "37-137 kg in the 500 weights resampled from the analysis population for the simulations (Table S3 footnote b; mean 70 kg)",
    disease_state = paste(
      "Advanced/metastatic solid tumours: gastric or gastro-oesophageal junction adenocarcinoma,",
      "hepatocellular carcinoma, non-small-cell lung cancer, colorectal carcinoma, urothelial",
      "carcinoma, breast cancer and other solid tumours (Table S2).",
      sep = " "
    ),
    dose_range = paste(
      "8 mg/kg Q2W, 12 mg/kg Q2W, 6 mg/kg QW, 8 mg/kg on days 1 and 8 Q3W, or 10 mg/kg Q3W,",
      "each as an approximately 60 min IV infusion.",
      sep = " "
    ),
    regions = "Global (17 Phase 1-3 studies including REGARD, RAINBOW, REVEL, RAISE, REACH, REACH-2, RANGE, JVDB and JVCZ; Table S2)",
    notes = paste(
      "Update of the O'Brien 2017 ramucirumab model (11 studies, 1639 patients) with a sigmoid",
      "time-varying clearance. Age, sex, race, ECOG performance status, cancer type and measures",
      "of liver and renal function were screened against the O'Brien 2017 criteria and none was",
      "retained. Baseline demographics are not tabulated in the paper; the data are on file at",
      "Eli Lilly and Company.",
      sep = " "
    )
  )

  ini({
    # Structural parameters, typical values at the 68 kg reference weight.
    lcl <- log(0.0205); label("Clearance at the first dose, CL0, at 68 kg (L/h)") # Table S1, row 'Parameter for CL (L/hr)' = 0.0205 (3.23% SEE)
    lvc <- log(3.31); label("Central volume of distribution at 68 kg (L)") # Table S1, row 'Parameter for V1 (L)' = 3.31 (0.671% SEE)
    lq <- log(0.0269); label("Intercompartmental clearance (L/h)") # Table S1, row 'Inter-compartmental clearance (L/hr)' = 0.0269 (12.9% SEE)
    lvp <- log(1.23); label("Peripheral volume of distribution (L)") # Table S1, row 'Peripheral volume of distribution; V2 (L)' = 1.23 (8.70% SEE)

    # Body-weight power exponents, estimated (not fixed).
    cov_wt_cl <- 0.487; label("Power exponent on (WT/68) for CL (unitless)") # Table S1, row 'Effect of body weight on CL' = 0.487 (6.49% SEE); footnote a: CL = 0.0205 * (body weight/68)^0.487
    cov_wt_vc <- 0.572; label("Power exponent on (WT/68) for Vc (unitless)") # Table S1, row 'Effect of body weight on V1' = 0.572 (4.93% SEE); footnote b: V1 = 3.31 * (body weight/68)^0.572

    # Sigmoid time-varying clearance, Methods equation:
    # CL = CL0 * exp(Emax * Time^gamma / (T50^gamma + Time^gamma)), Time since the first dose.
    # Emax is negative and carries an additive eta, so it stays on the linear scale.
    cl_time_max <- -0.418; label("Maximal change in log(CL), Emax (unitless)") # Table S1, row 'Maximum change in CL; Emax' = -0.418 (12.2% SEE)
    lcl_t50 <- log(647); label("Time to half-maximal change in CL, T50 (h)") # Table S1, row 'Time to half-maximal change in CL; T50 (hr)' = 647 (10.4% SEE)
    lcl_time_hill <- log(1.67); label("Hill coefficient of time on CL (unitless)") # Table S1, row 'Hill coefficient' = 1.67 (18.5% SEE)

    # Interpatient variability. Exponential etas on CL, V1 and V2 and an
    # ADDITIVE eta on Emax, with correlations CL-V1 and CL-Emax (Results).
    # The lognormal percentages are read as 100 * omega (omega = percent / 100),
    # the reading the same group's O'Brien 2017 ramucirumab table requires.
    # The additive Emax percentage is read as a CV relative to |Emax|
    # (SD = 0.676 * 0.418 = 0.2826); reading it as the SD itself (0.676) makes
    # the simulated steady-state trough 90% interval roughly twice as wide as
    # Table S3's. Table S1 labels the CL-Emax correlation 'CL and Tmax' and the
    # Emax shrinkage 'Tmax'; the Results text names Emax.
    # Block: var(CL) = 0.366^2; cov(CL,V1) = 0.567*0.366*0.230;
    # var(V1) = 0.230^2; cov(CL,Emax) = -0.474*0.366*0.2826; cov(V1,Emax) = 0;
    # var(Emax) = 0.2826^2.
    etalcl + etalvc + etacl_time_max ~ c(
      0.133956,
      0.04773066,
      0.0529,
      -0.04902487,
      0,
      0.07984976
    ) # Table S1: CL 36.6%, V1 23.0%, Emax 67.6%; correlations CL-V1 0.567, 'CL and Tmax' -0.474
    etalvp ~ 0.783225 # 0.885^2; Table S1, row 'V2' interpatient variability = 88.5% (22.7% SEE)

    # Combined additive + proportional residual error (Results).
    propSd <- 0.211; label("Proportional residual error (fraction)") # Table S1, row 'Proportional' = 21.1% (6.03% SEE)
    addSd <- 2.34; label("Additive residual error (ug/mL)") # Table S1, row 'Additive (ug/mL)' = 2.34 (12.5% SEE)
  })
  model({
    # Clearance at the first dose and V1 scale with baseline body weight
    # (68 kg reference); Q and V2 carry no covariate.
    cl_base <- exp(lcl + etalcl) * (WT / 68)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 68)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Sigmoid change in clearance with time since the first dose (h).
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_t50 <- exp(lcl_t50)
    cl_time_hill <- exp(lcl_time_hill)
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Linear two-compartment disposition; the IV infusion is given into
    # `central` by the event table (rate or dur).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
