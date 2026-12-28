FDA_2014_gadobutrol_sponsor <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for gadobutrol (Gadavist)",
    "in pediatric patients aged 0 to <2 years, fitted by the sponsor (Bayer",
    "HealthCare Pharmaceuticals) to Study 91741 (NDA 201277 Supplement 8",
    "Pediatric Clinical Pharmacology Review, 2014)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology Review (Pediatric; PREA): Gadavist",
    "1.0 (gadobutrol injection), NDA 201277, Supplement 8 (SE 08 / SUPPL-8),",
    "Reference ID 3661632, decision date December 29, 2014 (submission date",
    "June 30, 2014), Section 3.2.3 and Table 1 (pp. 23-24; sponsor analysis",
    "of Study 91741 by Bayer HealthCare Pharmaceuticals, Inc.).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/201277s008%20gadobutrol%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2014_gadobutrol"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    central = list(
      analyte  = "gadobutrol",
      units    = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte  = "gadobutrol",
      units    = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight; allometric scaling WT^0.75 on CL and WT^1 on Vc without a reference-weight divisor (CL and Vc are parameterized per kg^0.75 and per kg, respectively).",
      source_name        = "WGHT"
    ),
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Used as a binary threshold at 2 months (AGE < 2/12 years vs AGE >= 2/12 years) to assign separate weight-normalized typical clearance values for infants aged 0 to <2 months (AGEG_1) and >=2 to 23 months (AGEG_2).",
      source_name        = "AGEG"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description        = "Baseline BSA-normalized estimated glomerular filtration rate (eGFR)",
      units              = "mL/min/1.73 m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Present in the sponsor's previous 2-17 year model, but excluded during refinement of the 0 to <2 year model in favor of the categorical <2 months vs >=2 months age effect on CL (Section 3.2.3, p. 24); retained in the FDA reviewer's pooled 0-17 year model (FDA_2014_gadobutrol_reviewer).",
      source_name        = "eGFR"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 43L,
    n_studies      = 1L,
    age_range      = "0.2-23 months",
    age_median     = "7 months",
    weight_range   = "2.80-14.2 kg",
    weight_median  = "7.2 kg",
    renal_function = "Baseline eGFR median 69.0 mL/min/1.73 m^2 (range 33.4-121) for 0-<2 months; median 127 mL/min/1.73 m^2 (range 54.2-282) for 2-23 months",
    disease_state  = "Pediatric patients aged 0 to <2 years (term newborn infants to 23-month-old toddlers) undergoing contrast-enhanced MRI",
    dose_range     = "0.1 mmol/kg (100 umol/kg) single IV bolus",
    notes          = "Study 91741 (per-protocol set: N=43 subjects, 127 Gd plasma concentrations; 9 subjects aged 0-<2 months with 25 samples and 34 subjects aged 2-23 months with 102 samples); sex and race/ethnicity not reported in the FDA review (Section 3.2.1, p. 21)."
  )

  ini({
    # Structural PK parameters (Sponsor's Final Model, Table 1, p. 24)
    lcl     <- log(0.224);       label("Systemic clearance normalized to body weight^0.75 for age >= 2 months (L/h/kg^0.75)")  # Table 1 (p. 24): CL/WGHT^0.75_AGEG_2 = 0.224 L/h/kg^0.75 (RSE 3.92%, 95% CI 0.207-0.241)
    cov_age_cl <- 0.129 / 0.224;   label("Clearance multiplier for age 0 to <2 months relative to >= 2 months (unitless)")        # Table 1 (p. 24): CL/WGHT^0.75_AGEG_1 = 0.129 L/h/kg^0.75 (RSE 5.60%, 95% CI 0.115-0.143); ratio 0.129/0.224 = 0.5759
    cov_wt_cl <- fixed(0.75);      label("Allometric exponent of body weight on clearance (unitless)")                            # Section 3.2.3 (p. 23) and Table 1 (p. 24): allometric scaling coefficient of 0.75 for CL
    lvc     <- log(0.193);       label("Central volume of distribution normalized to body weight (L/kg)")                       # Table 1 (p. 24): V1/WGHT = 0.193 L/kg (RSE 8.81%, 95% CI 0.160-0.226)
    cov_wt_vc <- fixed(1);         label("Allometric exponent of body weight on central volume (unitless)")                       # Section 3.2.3 (p. 23) and Table 1 (p. 24): allometric scaling coefficient of 1 for V1
    lq      <- fixed(log(1.32)); label("Inter-compartmental clearance, taken from previous 2-17 year model (L/h)")              # Table 1 (p. 24): Q = 1.32 FIX L/h; Section 3.2.3 (p. 24): fixed to estimate from previous 2-17 year analysis
    lvp     <- log(0.604);       label("Peripheral volume of distribution (L)")                                                 # Table 1 (p. 24): V2 = 0.604 L (RSE 13.8%, 95% CI 0.441-0.767)

    # Inter-individual variability (Table 1, p. 24; omega^2 = log(CV^2 + 1))
    etalcl ~ 0.025905  # Table 1 (p. 24): 'IIV_CL (CV)' = 16.2% (RSE 24.6%, 95% CI 11.7-19.8%); log(0.162^2 + 1) = 0.025905

    # Residual error (Table 1, p. 24)
    propSd <- 0.198; label("Proportional residual error (fraction)")  # Table 1 (p. 24): SIGMA prop (CV) = 19.8% (RSE 29.4%, 95% CI 12.9-24.8%)
  })

  model({
    # 1. Age-group indicator: 1 for infants aged 0 to <2 months, 0 for >= 2 months
    age_lt2m <- (AGE < 2 / 12)
    age_cl   <- 1 - age_lt2m + age_lt2m * cov_age_cl

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * age_cl * WT^cov_wt_cl
    vc <- exp(lvc) * WT^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (IV bolus into central compartment)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Plasma concentration (umol / L = umol/L; 1 mol gadolinium = 1 mol gadobutrol)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
