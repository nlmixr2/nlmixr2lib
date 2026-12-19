Hong_2008_metformin <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral metformin in adults with type 2 diabetes mellitus, coupled to a Type I indirect-response PD model for fasting plasma glucose (FPG, inhibition of zero-order hepatic glucose production) and a linear direct-effect PD model for fasting lactic acid (FLA). Creatinine clearance enters apparent clearance as a power covariate normalized to 80 mL/min. Plasma metformin concentration (Cc, ng/mL) simultaneously drives FPG (mg/dL) and FLA (mM)."
  reference <- paste(
    "Hong Y, Rohatagi S, Habtemariam B, Walker JR, Schwartz SL, Mager DE.",
    "Population Exposure-Response Modeling of Metformin in Patients With",
    "Type 2 Diabetes Mellitus. J Clin Pharmacol. 2008;48(6):696-707.",
    "doi:10.1177/0091270008316884.",
    sep = " "
  )
  vignette <- "Hong_2008_metformin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot   = list(analyte = "metformin", units = "mg",    specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg",    specimen = "plasma",              verified = TRUE),
    fpg     = list(analyte = "glucose",   units = "mg/dL", specimen = "plasma",              verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Calculated creatinine clearance (Cockcroft-Gault with weight corrected by lean body weight)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline covariate. Enters CL/F as the power scaling (CRCL / 80)^0.822 (Hong 2008 Abstract, Table II Model 3, Table III); 80 mL/min is the paper's reference value near the cohort median of 78 mL/min (mean 83, SD 23, range 52-135 mL/min; Table I). Raw mL/min, not BSA-normalized.",
      source_name = "CLCR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at entry",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened univariately against individual posterior Bayes estimates of CL/F and V/F (Hong 2008 Methods p. 698, Results p. 699, Figure 2) and not retained in the final model (p >= 0.01). Cohort mean 56 (SD 5), median 57, range 45-63 years (Table I).",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight at entry",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened univariately against individual posterior Bayes estimates of CL/F and V/F (Hong 2008 Methods p. 698, Results p. 699, Figure 2) and not retained in the final model (p >= 0.01). Cohort mean 89 (SD 16), median 83, range 70-127 kg (Table I).",
      source_name = "WT"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 12L,
    n_studies      = 1L,
    age_range      = "45-63 years",
    age_median     = "57 years",
    age_mean_sd    = "56 (5) years",
    weight_range   = "70-127 kg",
    weight_median  = "83 kg",
    weight_mean_sd = "89 (16) kg",
    height_range   = "1.5-1.8 m",
    bmi_range      = "26.8-39.2 kg/m^2",
    sex_female_pct = 75.0,
    race_ethnicity = c(Hispanic = 83.3, Caucasian = 16.7),
    disease_state  = "Type 2 diabetes mellitus (naive to antihyperglycemic medication or washed out 7-14 days; insulin-requiring T2DM excluded)",
    dose_range     = "500 mg oral BID (7 AM and 10 PM) on days 1-5, escalated to 850 mg oral BID on days 6-10",
    renal_function = "CLCR mean 83 (SD 23), median 78, range 52-135 mL/min (Cockcroft-Gault with lean body weight)",
    baseline_fpg   = "Mean 244 (SD 34), median 250, range 197-290 mg/dL",
    baseline_hba1c = "Mean 9.5 (SD 1.6), median 9.2, range 7.4-12.9%",
    baseline_fla   = "Mean 1.4 (SD 0.5), median 1.4, range 0.8-2.1 mM",
    regions        = "USA (single center: Diabetes & Glandular Disease Clinic, San Antonio, Texas)",
    notes          = "Per Table I of Hong et al. (2008): 12 T2DM patients (3 male, 9 female; 2 Caucasian, 10 Hispanic) contributing 480 total observations (216 metformin plasma concentrations: morning troughs on days 7-9 plus 15-point rich sampling 0-15 h on day 10; 132 daily predose FPG concentrations on days 0-10; 132 daily predose FLA concentrations on days 0-10). Baseline liver enzymes: ALT mean 18 (SD 4, range 14-27) U/L, AST mean 17 (SD 4, range 13-26) U/L, TBIL mean 0.5 (SD 0.2, range 0.3-0.9) mg/dL."
  )

  ini({
    # Structural PK parameters (Hong 2008 Table III, simultaneous PK/FPG fit)
    lka       <- log(2.15); label("Absorption rate constant ka (1/h)")               # Table III: ka = 2.15 h^-1 (RSE 20.8%)
    lcl       <- log(79.0); label("Apparent clearance CL/F at CRCL = 80 mL/min (L/h)") # Table III: CL/F = 79.0 L/h (RSE 6.8%)
    lvc       <- log(648);  label("Apparent volume of distribution V/F (L)")         # Table III: V/F = 648 L (RSE 13.8%)
    e_crcl_cl <- 0.822;     label("Power exponent of (CRCL / 80) on CL/F (unitless)") # Table III: POW = 0.822 (RSE 21.4%); Table II Model 3

    # Structural PD parameters for fasting plasma glucose (Hong 2008 Eq. 1, Table III)
    lrbase_fpg <- log(241);       label("Baseline fasting plasma glucose FPG0 (mg/dL)")         # Table III: FPG0 = 241 mg/dL (RSE 4.6%)
    lkout      <- fixed(log(0.8)); label("First-order rate constant of glucose utilization kout; literature value (1/h)") # Table III footnote b & Methods p. 698: kout = 0.8 h^-1 fixed (Bergman 1979)
    lic50      <- log(4230);      label("Metformin concentration producing 50% inhibition of glucose production IC50 (ng/mL)") # Table III: IC50 = 4230 ng/mL (RSE 31.0%; Abstract: 4.23 mg/L)

    # Structural PD parameters for fasting lactic acid (Hong 2008 Eq. 2, Table IV)
    lslope         <- log(0.0005); label("Linear slope coefficient r for fasting lactic acid response (mmol/L/(ng/mL))") # Table IV: r = 0.0005 mM*mL/ng (RSE 38.1%)
    lrbase_lactate <- log(1.3);    label("Baseline fasting lactic acid FLA0 (mmol/L)")          # Table IV: FLA0 = 1.3 mM (RSE 7.8%)

    # Inter-individual variability (Hong 2008 Tables III and IV; reported as CV%,
    # converted to log-normal variance via omega^2 = log(1 + CV^2); diagonal OMEGA)
    etalka            ~ log(1 + 0.576^2)  # Table III: ka IIV = 57.6% CV (RSE 50.3%)
    etalcl            ~ log(1 + 0.230^2)  # Table III: CL/F IIV = 23.0% CV (RSE 60.3%)
    etalvc            ~ log(1 + 0.427^2)  # Table III: V/F IIV = 42.7% CV (RSE 46.9%)
    etalrbase_fpg     ~ log(1 + 0.169^2)  # Table III: FPG0 IIV = 16.9% CV (RSE 18.8%)
    etalic50          ~ log(1 + 0.694^2)  # Table III: IC50 IIV = 69.4% CV (RSE 89.0%)
    etalslope         ~ log(1 + 0.447^2)  # Table IV: slope r IIV = 44.7% CV (RSE 128%)
    etalrbase_lactate ~ log(1 + 0.242^2)  # Table IV: FLA0 IIV = 24.2% CV (RSE 50.9%)

    # Residual variability (Hong 2008 Tables III and IV)
    addSd          <- 209;    label("Additive residual SD for metformin plasma concentration (ng/mL)") # Table III: Additive PK error = 209 ng/mL (RSE 16.3%)
    propSd_fpg     <- 0.0612; label("Proportional residual SD for fasting plasma glucose (fraction)")  # Table III: Proportional PD error = 6.12% (RSE 15.4%)
    propSd_lactate <- 0.247;  label("Proportional residual SD for fasting lactic acid (fraction)")     # Table IV: Proportional error = 24.7% (RSE 24.1%)
  })

  model({
    # 1. Individual PK parameters (Hong 2008 Table II Model 3, Table III)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (CRCL / 80)^e_crcl_cl
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. PK ODE system (one-compartment, first-order absorption)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Dose in mg divided by V/F in L yields mg/L; multiply by 1000 for ng/mL
    Cc <- 1000 * central / vc

    # 4. Indirect-response PD model for fasting plasma glucose (Hong 2008 Eq. 1)
    # Stationary baseline: kin = kout * FPG0; Imax = 1 (implicit in Eq. 1)
    rbase_fpg <- exp(lrbase_fpg + etalrbase_fpg)
    kout      <- exp(lkout)
    ic50      <- exp(lic50 + etalic50)
    kin       <- kout * rbase_fpg

    fpg(0)    <- rbase_fpg
    d/dt(fpg) <- kin * (1 - Cc / (ic50 + Cc)) - kout * fpg

    # 5. Linear direct-effect PD model for fasting lactic acid (Hong 2008 Eq. 2)
    rbase_lactate <- exp(lrbase_lactate + etalrbase_lactate)
    slope         <- exp(lslope + etalslope)
    lactate       <- rbase_lactate + slope * Cc

    # 6. Residual error models (Hong 2008 Tables III and IV)
    Cc      ~ add(addSd)
    fpg     ~ prop(propSd_fpg)
    lactate ~ prop(propSd_lactate)
  })
}
