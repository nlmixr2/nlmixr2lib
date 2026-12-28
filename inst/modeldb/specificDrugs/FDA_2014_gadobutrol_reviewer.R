FDA_2014_gadobutrol_reviewer <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for gadobutrol (Gadavist)",
    "in pediatric patients aged 0 to 17 years, fitted by the FDA",
    "pharmacometrics reviewer (Run84) to pooled Studies 91741 and 310788",
    "(NDA 201277 Supplement 8 Pediatric Clinical Pharmacology Review, 2014)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology Review (Pediatric; PREA): Gadavist",
    "1.0 (gadobutrol injection), NDA 201277, Supplement 8 (SE 08 / SUPPL-8),",
    "Reference ID 3661632, decision date December 29, 2014 (submission date",
    "June 30, 2014), Section 4.3.1 and Table 5 (pp. 32-35; FDA reviewer",
    "independent pooled analysis Run84 of Studies 91741 and 310788).",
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
      notes              = "Baseline body weight; scales CL via WT^0.75 (fixed) and Vc via WT^0.742 (estimated SV) without a reference-weight divisor (Table 5, p. 35).",
      source_name        = "WGHT"
    ),
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Used as a binary threshold at 2 months (AGE < 2/12 years vs AGE >= 2/12 years) to assign separate weight-normalized typical clearance values for infants aged 0 to <2 months and children/adolescents aged >=2 months to 17 years (Table 5, p. 35).",
      source_name        = "AGE"
    ),
    CRCL = list(
      description        = "Baseline BSA-normalized estimated glomerular filtration rate (eGFR)",
      units              = "mL/min/1.73 m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline eGFR obtained prior to gadobutrol injection; enters CL as a linear fractional deviation relative to the median of 130 mL/min/1.73 m^2: 1 + 0.421 * (CRCL - 130) / 130 (Table 5, p. 35).",
      source_name        = "eGFR"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 173L,
    n_studies      = 2L,
    age_range      = "0.2 months-17 years",
    age_median     = "Group medians: 0.9 months (0-<2 mo), 10.2 months (2-23 mo), 4 years (2-6 yr), 9 years (7-11 yr), 15 years (12-17 yr)",
    weight_range   = "2.80 kg to adolescent range (Study 91741: 2.80-14.2 kg; Study 310788 range not printed)",
    weight_median  = "Group medians: 4.4 kg (0-<2 mo), 8.2 kg (2-23 mo), 16 kg (2-6 yr), 31.1 kg (7-11 yr), 55.1 kg (12-17 yr)",
    renal_function = "Reference baseline eGFR 130 mL/min/1.73 m^2; Study 91741 medians 69.0 (range 33.4-121) for 0-<2 mo and 127 (range 54.2-282) for 2-23 mo",
    disease_state  = "Pediatric patients aged 0 to 17 years (term neonates through adolescents) undergoing contrast-enhanced MRI",
    dose_range     = "0.1 mmol/kg (100 umol/kg) single IV bolus",
    notes          = "Pooled pediatric dataset analyzed by the FDA pharmacometrics reviewer (Run84): Study 91741 (N=43 aged 0-<2 years: 9 aged 0-<2 mo, 34 aged 2-23 mo) and Study 310788 / A43735 (N=130 aged 2-17 years: 45 aged 2-6 yr, 39 aged 7-11 yr, 46 aged 12-17 yr); sex and race/ethnicity not reported in the FDA review (Section 4.2.1, p. 31; Table 7, p. 42; Table 8, p. 43)."
  )

  ini({
    # Structural PK parameters (FDA Reviewer's Final Model Run84, Table 5, p. 35)
    # Note on Table 5 row-label transposition: Table 5 prints 0.224 (RSE 2.20%) on the
    # 'Age < 2 months' row and 0.110 (RSE 13.2%) on the 'Age >= 2 months' row. The RSEs
    # (N=164 vs N=9), Table 7 (p. 42), Table 8 (p. 43), Figure 21 (p. 43), and the
    # sponsor's Table 1 (0.224 for >=2 months) confirm the two row labels were transposed
    # in Table 5; 0.224 applies to age >= 2 months and 0.110 applies to age 0 to <2 months.
    lcl       <- log(0.224);   label("Systemic clearance normalized to body weight^0.75 for age >= 2 months at eGFR 130 mL/min/1.73 m^2 (L/h/kg^0.75)")  # Table 5 (p. 35): 0.224 L/h/kg^0.75 (RSE 2.20%, 95% CI 0.214-0.234; row label transposed with Age < 2 months)
    cov_age_cl  <- 0.110 / 0.224; label("Clearance multiplier for age 0 to <2 months relative to >= 2 months (unitless)")                                # Table 5 (p. 35): 0.110 L/h/kg^0.75 (RSE 13.2%, 95% CI 0.082-0.138; row label transposed with Age >= 2 months); ratio 0.110/0.224 = 0.4911
    cov_wt_cl   <- fixed(0.75);  label("Allometric exponent of body weight on clearance (unitless)")                                                     # Section 4.3.1.1 (p. 33) and Table 4 (p. 34, Run68/Run84): fixed to 0.75 (delta OFV +0.164 vs estimated 0.735)
    cov_crcl_cl <- 0.421;        label("Fractional change in clearance per fractional change in baseline eGFR relative to 130 mL/min/1.73 m^2 (unitless)")  # Table 5 (p. 35): eGFR_CL = 0.421% per 1% change relative to 130 mL/min/1.73 m^2 (RSE 14.8%, 95% CI 0.299-0.544)
    lvc       <- log(0.440);   label("Central volume of distribution normalized to body weight^SV (L/kg^0.742)")                                       # Table 5 (p. 35): V1/WGHT^SV = 0.440 (RSE 7.10%, 95% CI 0.379-0.501)
    cov_wt_vc   <- 0.742;        label("Power exponent of body weight on central volume (unitless)")                                                     # Table 5 (p. 35): SV = 0.742 (RSE 4.00%)
    lq        <- log(0.272);   label("Inter-compartmental clearance (L/h)")                                                                            # Table 5 (p. 35): Q = 0.272 L/h (RSE 9.90%, 95% CI 0.219-0.325)
    lvp       <- log(1.95);    label("Peripheral volume of distribution (L)")                                                                          # Table 5 (p. 35): V2 = 1.95 L (RSE 14.4%, 95% CI 1.399-2.501)

    # Inter-individual variability (Table 5, p. 35; omega^2 = log(CV^2 + 1))
    etalcl ~ 0.034733  # Table 5 (p. 35): 'IIV_CL' = 18.8% CV (RSE 26.5%, shrinkage 17%); log(0.188^2 + 1) = 0.034733
    etalvc ~ 0.047265  # Table 5 (p. 35): 'IIV_V1' = 22.0% CV (RSE 36.5%, shrinkage 34%); log(0.220^2 + 1) = 0.047265

    # Residual error (Table 5, p. 35)
    propSd <- 0.275; label("Proportional residual error (fraction)")  # Table 5 (p. 35): SIGMA prop = 27.5% CV (RSE 14.5%, shrinkage 18%)
  })

  model({
    # 1. Derived covariate terms
    age_lt2m <- (AGE < 2 / 12)
    age_cl   <- 1 - age_lt2m + age_lt2m * cov_age_cl
    egfr_cl  <- 1 + cov_crcl_cl * (CRCL - 130) / 130

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * age_cl * egfr_cl * WT^cov_wt_cl
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc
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
