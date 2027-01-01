Majid_2014_eribulin_tumor <- function() {
  description <- "Tumor growth-inhibition model for eribulin in women with locally advanced or metastatic breast cancer previously treated with anthracyclines and taxanes (Majid 2014, phase 3 Study 301 eribulin arm). The sum of the longest diameters of the target lesions grows exponentially at rate KG and shrinks at a rate KD * AUC * exp(-lambda * t) that wanes as resistance appears; AUC is the per-administration eribulin exposure, dose (mg) / individual clearance (L/h), with clearance from the Majid 2014 population PK model (fixed, including its IIV). Exponential IIV on KG and KD; lognormal residual error (fitted on log-transformed sizes) with a separate, larger log-scale SD for the first zero-length measurement. Time is in weeks."
  reference <- paste(
    "Majid O, Gupta A, Reyderman L, Olivo M, Hussein Z.",
    "Population pharmacometric analyses of eribulin in patients with locally",
    "advanced or metastatic breast cancer previously treated with anthracyclines",
    "and taxanes. J Clin Pharmacol. 2014;54(10):1134-1143. doi:10.1002/jcph.315.",
    "Tumor growth-inhibition estimates from Table 2; clearance model from Table 1",
    "(see modellib('Majid_2014_eribulin')), with the covariate medians printed in",
    "Kawamura T, et al. Cancer Sci. 2018;109(9):2822-2829. doi:10.1111/cas.13708 (section 2.3).",
    sep = " "
  )
  vignette <- "Majid_2014_eribulin"
  units <- list(
    time = "week",
    dosing = "mg",
    concentration = "mm (the observed variable is tumor size, the sum of the longest diameters of the target lesions, not a drug concentration)"
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumor size (sum of the longest diameters of the target lesions)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    TUM_SLD = list(
      description = "Observed baseline sum of the longest diameters of all target lesions (RECIST v1.0, independent review)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Initial condition of the tumor-size ODE, y(0) = observed tumor size at baseline (Majid 2014 Methods). Median 77.5 mm, range 10-429 mm in the 142 analysed patients (Majid 2014 Results).",
      source_name = "y(0)"
    ),
    DOSE_ERIBULINMESYLATE_MG = list(
      description = "Eribulin mesylate dose per administration (mg, as administered) in force at the time of the tumor assessment",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Numerator of the exposure 'Tumor size PK exposure AUC (ng.h/mL) = Dose (mg) at time of assessment / Individual clearance (L/h)' (Majid 2014 Methods; the x 1000 converts mg.h/L to ng.h/mL). Expressed as the mesylate dose: the paper's median exposure of 785 ng.h/mL is 1.4 mg/m^2 x 1.74 m^2 = 2.436 mg / 3.11 L/h = 783 ng.h/mL, whereas the free-base dose would give 688 ng.h/mL. Time-varying when the dose is reduced; locf.",
      source_name = "Dose"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the individual clearance of the Majid 2014 PK model: CL scales as (WT/68.7)^0.75 (Table 1; median from Kawamura 2018 section 2.3).",
      source_name = "WGT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the individual clearance: (ALB/4.0 g/dL)^0.946. model() converts g/L to g/dL (x 0.1).",
      source_name = "ALB"
    ),
    ALP = list(
      description = "Serum alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the individual clearance: (ALP/132)^-0.209.",
      source_name = "ALP"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the individual clearance: (BILI/0.5 mg/dL)^-0.180. model() converts umol/L to mg/dL (/ 17.1).",
      source_name = "BILI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 142L,
    n_studies = 1L,
    n_observations = 585L,
    sex_female_pct = 100,
    disease_state = "Locally advanced or metastatic breast cancer previously treated with an anthracycline and a taxane, up to three prior chemotherapy regimens",
    dose_range = "Eribulin mesylate 1.4 mg/m^2 (1.23 mg/m^2 free base) IV over 2-5 minutes on days 1 and 8 of each 21-day cycle (Study 301 eribulin arm), with protocol dose reductions",
    regions = "Multinational",
    notes = "585 tumor-size observations from 142 of the 173 eribulin-arm patients of phase 3 Study 301 (NCT00337103) who were in the combined PK analysis and had evaluable tumor data. Tumor size is the sum of the longest diameters of the target lesions by independent review (RECIST v1.0), assessed at baseline and every second cycle for 12 cycles, then every third cycle. Median baseline tumor size 77.5 mm (range 10-429 mm). Only the first zero-length measurement per patient was kept; 39 further zero measurements (6.6% of observations) were excluded. No patient or disease covariate was significant on the tumor model."
  )

  ini({
    # Table 2 (phase 3 data, n = 142), log-transformed tumor sizes, FOCE with interaction.
    lkgrow <- log(0.0022); label("Tumor growth rate constant KG (1/week)")                                          # Table 2: KG = 0.0022 /week (RSE 21.7%, 95% CI 0.0013-0.0031)
    lkkill <- log(0.000017); label("Tumor size-reduction rate constant KD per unit exposure (mL/(ng*h*week))") # Table 2: KD = 0.000017 mL [ng h week]^-1 (RSE 17.9%, 95% CI 0.000011-0.000022)
    lkdecay_drug_effect <- log(0.025); label("Rate constant for the appearance of resistance lambda (1/week)")                 # Table 2: lambda = 0.025 /week (RSE 43.7%, 95% CI 0.0036-0.047)

    # Clearance model of the population PK analysis (Table 1), held fixed here:
    # the tumor model used 'individual clearance ... predicted by the population
    # PK model' (Methods). Only CL is needed because exposure is dose / CL.
    lcl <- fixed(log(3.11)); label("Eribulin clearance CL at the median covariates (L/h)")                     # Table 1: Theta1CL = 3.11 L/h
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on CL (unitless)")                            # Table 1 equation: WGT^0.75
    cov_alb_cl <- fixed(0.946); label("Power exponent of serum albumin on CL (unitless)")                         # Results: exponent = 0.946 (Table 1: 0.95)
    cov_alp_cl <- fixed(-0.209); label("Power exponent of alkaline phosphatase on CL (unitless)")                  # Results: exponent = -0.209 (Table 1: -0.21)
    cov_tbili_cl <- fixed(-0.180); label("Power exponent of total bilirubin on CL (unitless)")                    # Results: exponent = -0.180 (Table 1: -0.18)

    # Table 2 CVs equal sqrt(omega^2) (3.31 -> 182%, 2.46 -> 157%).
    etalkgrow ~ 3.31  # Table 2: omega2 KG = 3.31 (RSE 23.7%), CV 182.0%
    etalkkill ~ 2.46  # Table 2: omega2 KD = 2.46 (RSE 20.8%), CV 157.0%
    etalcl ~ fixed(0.2704)  # Table 1: omega2 CL = 0.27, CV 52.0% -> 0.520^2 (population PK model)

    expSd_tumor_size <- 0.188; label("Residual SD on the log scale, tumor size > 0 mm (unitless)")           # Table 2: sigma2 prop error (tumor > 0 mm) = 0.04 (RSE 16.6%), CV 18.8% -> SD 0.188
    expSd_tumor_size_zero <- 2.20; label("Residual SD on the log scale, zero-length tumor measurement (unitless)") # Table 2: sigma2 prop error (tumor = 0 mm) = 4.85 (RSE 20.3%), CV 220.0% -> SD 2.20
  })

  model({
    alb_gdl <- ALB * 0.1 # g/L -> g/dL
    tbili_mgdl <- TBILI / 17.1 # umol/L -> mg/dL

    # Individual clearance from the population PK model (L/h).
    cl <- exp(lcl + etalcl) * (WT / 68.7)^cov_wt_cl * (alb_gdl / 4.0)^cov_alb_cl * (ALP / 132)^cov_alp_cl * (tbili_mgdl / 0.5)^cov_tbili_cl

    # Per-administration exposure, ng.h/mL: mg / (L/h) = ug.h/mL, x 1000.
    auc_dose <- DOSE_ERIBULINMESYLATE_MG * 1000 / cl

    kgrow <- exp(lkgrow + etalkgrow)
    kkill <- exp(lkkill + etalkkill)
    kdecay_drug_effect <- exp(lkdecay_drug_effect)

    # dy/dt = KG * y - KD * Exposure(t) * exp(-lambda * t) * y; y(0) = y0,
    # with t the time since the first dose in weeks.
    tumor_size(0) <- TUM_SLD
    d/dt(tumor_size) <- kgrow * tumor_size - kkill * auc_dose * exp(-kdecay_drug_effect * t) * tumor_size

    # Zero-length measurements (only the first one per patient was modelled)
    # carry their own, larger residual error; such records select the second
    # endpoint (dvid = 2). The source does not say what value replaced zero
    # before log transformation; DV must be positive on these records.
    tumor_size_zero <- tumor_size
    tumor_size ~ lnorm(expSd_tumor_size)
    tumor_size_zero ~ lnorm(expSd_tumor_size_zero)
  })
}
