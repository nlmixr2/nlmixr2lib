Jaspers_2022_nadroparin <- function() {
  description <- "Two-compartment intravenous bolus population pharmacodynamic (anti-Xa activity) model for nadroparin thromboprophylaxis during 4-hour chronic intermittent hemodialysis and post-dilution hemodiafiltration in 137 adult dialysis patients (Jaspers 2022). Disposition is described by apparent anti-Xa clearance (CL = 7.4 mL/min), central volume (V1 = 3864.2 mL), intercompartmental clearance (Q = 7.1 mL/min), and peripheral volume (V2 = 34554.7 mL) normalized to 65 kg Janmahasatian lean body mass (canonical FFM) with fixed allometric exponents (0.75 on CL and Q; 1.0 on V1 and V2). Post-dilution hemodiafiltration (with FX800 high-flux dialyzer) proportionally increases CL and Q by 142% and V1 by 31%, while the smaller low-flux F6HPS dialyzer decreases CL by 54% relative to the reference F8HPS dialyzer. Correlated log-normal inter-individual variability is included on CL and V1, with log-scale additive residual error."
  reference <- paste(
    "Jaspers TCC, Meijer CE, Vleming LJ, Franssen CFM, Diepstraten J, Lukens MV,",
    "van den Bemt PMLA, Maat B, Khorsand N, Touw DJ, Koomen JV.",
    "Optimising the Nadroparin Dose for Thromboprophylaxis During Hemodialysis",
    "by Developing a Population Pharmacodynamic Model Using Anti-Xa Levels.",
    "Clin Pharmacokinet. 2022;61(11):1559-1569.",
    "doi:10.1007/s40262-022-01162-x",
    sep = " "
  )
  vignette <- "Jaspers_2022_nadroparin"

  units <- list(
    time = "min",
    dosing = "IU",
    concentration = "IU/mL"
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass (called lean body mass, LBM, in Jaspers 2022), calculated from total body weight (TBW, kg) and BMI (kg/m^2) via the Janmahasatian et al. 2005 equations: Male = 9270 * TBW / (6680 + 216 * BMI); Female = 9270 * TBW / (8780 + 244 * BMI)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to 65 kg with fixed allometric exponents of 0.75 on CL and Q and 1.0 on V1",
        "and V2 (Jaspers 2022 Methods 'Development of the Population Pharmacodynamic Model',",
        "Table 2 footnote). Mapped to canonical FFM per the formula-based register rule because",
        "Methods cites Janmahasatian et al. 2005 (ref 13). Cohort distribution (Table 1 and",
        "Results 'Demographics'): mean (SD) 64.9 (11.7) kg, range 45.0-89.0 kg.",
        sep = " "
      ),
      source_name = "LBM (Jaspers 2022 Methods, Table 1, Table 2)"
    ),
    RRT_HDF_STATUS = list(
      description = "Intermittent hemodiafiltration (HDF) modality indicator; 1 = post-dilution intermittent hemodiafiltration (FX800 high-flux dialyzer), 0 = standard intermittent hemodialysis (HD, low-flux F8HPS or F6HPS dialyzer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard intermittent hemodialysis)",
      notes = paste(
        "Enters proportionally on CL and Q as (1 + 1.42 * RRT_HDF_STATUS) and on V1 as",
        "(1 + 0.31 * RRT_HDF_STATUS) (Jaspers 2022 Table 2). Cohort distribution (Table 1):",
        "21/137 (15.3%) on post-dilution HDF (all from Haga hospital, all using FX800 high-flux",
        "dialyzer with surface area 1.8 m^2, KUF 63 mL/h/mmHg, dialysate flow 500 mL/min, target",
        "convection volume >= 20 L/session) vs 116/137 (84.7%) on standard HD. As noted in",
        "Discussion, HDF modality and the FX800 high-flux dialyzer are completely confounded in",
        "this cohort.",
        sep = " "
      ),
      source_name = "Mode of dialysis (hemodiafiltration) (Jaspers 2022 Table 1 and Table 2)"
    ),
    FILT_SA_SMALL = list(
      description = "Smaller-surface-area low-flux dialyzer indicator; 1 = Fresenius F6HPS low-flux dialyzer (effective surface area 1.3 m^2, KUF 13 mL/h/mmHg), 0 = standard 1.8 m^2 dialyzer (F8HPS low-flux, KUF 18 mL/h/mmHg; or FX800 high-flux, KUF 63 mL/h/mmHg)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (F8HPS 1.8 m^2 reference dialyzer; or FX800 1.8 m^2 in HDF)",
      notes = paste(
        "Enters proportionally on CL as (1 + (-0.54) * FILT_SA_SMALL), decreasing nadroparin",
        "clearance by 54% for F6HPS relative to F8HPS (Jaspers 2022 Table 2 and Discussion).",
        "Cohort distribution (Table 1): 9/137 (6.6%) on F6HPS (all HD patients at Haga hospital),",
        "107/137 (78.1%) on F8HPS (60 UMCG, 47 Haga hospital), and 21/137 (15.3%) on FX800 (all",
        "HDF patients at Haga hospital). Only applicable during standard HD (RRT_HDF_STATUS = 0",
        "when FILT_SA_SMALL = 1).",
        sep = " "
      ),
      source_name = "Type of dialyzer (F6HPS) (Jaspers 2022 Table 1 and Table 2)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in forward selection (Jaspers 2022 Methods and Results) and not retained after inclusion of LBM, mode of dialysis, and dialyzer. Table 1 mean (SD): 67.5 (14.2) years.",
      source_name = "Age (Jaspers 2022 Table 1)"
    ),
    SEXF = list(
      description = "Sex; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in forward selection and not retained as a direct covariate; sex enters indirectly via the Janmahasatian FFM (LBM) formula. Table 1: 48/137 (35.0%) female, 89/137 (65.0%) male.",
      source_name = "Sex (Jaspers 2022 Table 1)"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated normalized to 70 kg with fixed allometric exponents (0.75 on CL/Q, 1.0 on V1/V2); outperformed by LBM (FFM) by 17.3 OFV points and not retained in the final model. Table 1 mean (SD): 76.3 (16.9) kg; Results range 48.4-126.3 kg.",
      source_name = "TBW (Jaspers 2022 Methods and Table 1)"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in forward selection and not retained as a direct covariate; BMI enters indirectly via the Janmahasatian FFM (LBM) formula. Table 1 mean (SD): 25.8 (4.9) kg/m^2.",
      source_name = "BMI (Jaspers 2022 Table 1)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "nadroparin",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nadroparin",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 137L,
    n_studies = 2L,
    n_observations = "406 quantifiable anti-Xa levels from 137 patients (475 collected; 69 BLQ excluded: 60 pre-dose and 9 post-dose; observed range 0.01-1.54 IU/mL)",
    age_range = "mean 67.5 +/- 14.2 years (adults >= 18 years; UMCG 64.5 +/- 15.3, Haga 69.8 +/- 12.9)",
    weight_range = "48.4-126.3 kg (mean 76.3 +/- 16.9 kg); LBM/FFM 45.0-89.0 kg (mean 64.9 +/- 11.7 kg)",
    sex_female_pct = 35.0,
    disease_state = "Adults undergoing routine chronic intermittent hemodialysis (84.7%; F8HPS 78.1%, F6HPS 6.6%) or post-dilution hemodiafiltration (15.3%; FX800) with 4-hour dialysis sessions",
    dose_range = "1430-8550 IU nadroparin single IV bolus at start of dialysis (most frequent: 2850 IU in 51.8% and 3800 IU in 35.0%)",
    regions = "The Netherlands (UMCG Groningen n = 60; Haga hospital The Hague n = 77)",
    renal_function = "Residual kidney function median 0 mL/min (IQR 0-4 mL/min); diuresis > 200 mL/24 h defined RKF",
    co_medication = "Platelet inhibitors 46.7%, oral anticoagulants 22.6%, calcium antagonists 16.8% (Table 1)",
    notes = paste(
      "Post hoc pooled analysis of UMCG clinical trial cohort (n = 60, sampled at 0, 60, 180,",
      "240 min; Siemens chromogenic anti-Xa assay, LLOQ 0.08 IU/mL) and Haga hospital routine",
      "care cohort (n = 77, sampled at 5, 30, 240 min; Hyphen BioMed two-stage chromogenic",
      "anti-Xa assay, LLOQ 0.01 IU/mL). Baseline demographics in Jaspers 2022 Table 1.",
      "Ultrafiltration volume 2419 +/- 858 mL, blood flow rate 313 +/- 40 mL/min, dialysate",
      "flow rate 533 +/- 76 mL/min.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- reference 65 kg FFM (LBM), standard HD with F8HPS dialyzer
    lcl <- log(7.4);     label("Apparent anti-Xa clearance at 65 kg FFM on HD with F8HPS dialyzer (mL/min)")        # Jaspers 2022 Table 2: CL = 7.4 mL/min (RSE 15.9%)
    lvc <- log(3864.2);  label("Apparent central volume of distribution at 65 kg FFM on HD (mL)")                    # Jaspers 2022 Table 2: V1 = 3864.2 mL (RSE 0.3%)
    lq  <- log(7.1);     label("Apparent intercompartmental clearance at 65 kg FFM on HD (mL/min)")                  # Jaspers 2022 Table 2: Q = 7.1 mL/min (RSE 16.4%)
    lvp <- log(34554.7); label("Apparent peripheral volume of distribution at 65 kg FFM (mL)")                       # Jaspers 2022 Table 2: V2 = 34,554.7 mL (RSE 18.1%)

    # Allometric scaling on FFM (paper LBM, Janmahasatian 2005), normalized to 65 kg
    cov_ffm_cl_q  <- fixed(0.75); label("Allometric exponent of FFM on CL and Q (unitless)")                           # Jaspers 2022 Methods: fixed scaling exponent 0.75 for clearance parameters (LBM / 65 kg)
    cov_ffm_vc_vp <- fixed(1);    label("Allometric exponent of FFM on V1 and V2 (unitless)")                          # Jaspers 2022 Methods: fixed scaling exponent 1.0 for volume of distribution parameters (LBM / 65 kg)

    # Proportional covariate effects (Jaspers 2022 Table 2)
    cov_rrt_hdf_status_cl_q <- 1.42;  label("Proportional effect of intermittent hemodiafiltration on CL and Q (fraction)")  # Jaspers 2022 Table 2: Mode of dialysis on CL and Q (hemodiafiltration) = 1.42 (+142%, RSE 15.9%)
    cov_rrt_hdf_status_vc   <- 0.31;  label("Proportional effect of intermittent hemodiafiltration on V1 (fraction)")        # Jaspers 2022 Table 2: Mode of dialysis on V1 (hemodiafiltration) = 0.31 (+31%, RSE 39.0%)
    cov_filt_sa_small_cl    <- -0.54; label("Proportional effect of F6HPS small low-flux dialyzer on CL (fraction)")         # Jaspers 2022 Table 2: Type of dialyzer on CL (F6HPS) = -0.54 (-54%, RSE 42.9%)

    # Inter-individual variability -- correlated exponential IIV on CL and V1
    etalcl + etalvc ~ c(0.57, 0.10, 0.07)  # Jaspers 2022 Table 2: BSV CL 0.57 (87.4% CV, RSE 46.8%, shrinkage 11.8%), cov(CL,V1) 0.10 (r=0.5, RSE 35.5%), BSV V1 0.07 (28.2% CV, RSE 29.4%, shrinkage 12.5%)

    # Residual variability -- log-scale additive error (variance = 0.16 in Table 2 -> SD = sqrt(0.16) = 0.40)
    expSd <- sqrt(0.16); label("Log-scale additive residual error SD on anti-Xa activity (unitless)")                # Jaspers 2022 Table 2: Additive (Log) variance = 0.16 (42.2% CV, RSE 27.1%, shrinkage 27.4%)
  })

  model({
    # 1. Allometric and categorical covariate scaling (reference: 65 kg FFM, HD, F8HPS)
    allom_cl <- (FFM / 65)^cov_ffm_cl_q
    allom_v  <- (FFM / 65)^cov_ffm_vc_vp

    hdf_cl_q <- 1 + cov_rrt_hdf_status_cl_q * RRT_HDF_STATUS
    hdf_vc   <- 1 + cov_rrt_hdf_status_vc * RRT_HDF_STATUS
    filt_cl  <- 1 + cov_filt_sa_small_cl * FILT_SA_SMALL

    # 2. Individual disposition parameters
    cl <- exp(lcl + etalcl) * allom_cl * hdf_cl_q * filt_cl
    vc <- exp(lvc + etalvc) * allom_v * hdf_vc
    q  <- exp(lq) * allom_cl * hdf_cl_q
    vp <- exp(lvp) * allom_v

    # 3. Micro-constants (1/min)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system (IV bolus into central, amount in IU)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Anti-Xa plasma activity (IU / mL = IU/mL) and log-additive residual error
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
