Sam_2017_metformin <- function() {
  description <- "One-compartment population PK model for oral immediate-release metformin at steady state in severely obese, insulin-resistant children aged 7-13 years (Sam 2017). Two parallel first-order absorption sites: a fraction f of the dose is absorbed at ka1 from the dose time and the remaining 1 - f at ka2 after a delay tx. Apparent clearance CL/F scales allometrically with body weight (exponent 0.75, fixed) and as a power of eGFR (revised bedside Schwartz); apparent volume V/F scales linearly with body weight (exponent 1, fixed), both at a 77.6 kg reference. Correlated IIV on CL/F and V/F, independent IIV on ka1 and ka2; additive residual error on natural-log concentrations."
  reference <- "Sam WJ, Roza O, Hon YY, Alfaro RM, Calis KA, Reynolds JC, Yanovski JA. Effects of SLC22A1 Polymorphisms on Metformin-Induced Reductions in Adiposity and Metformin Pharmacokinetics in Obese Children With Insulin Resistance. J Clin Pharmacol. 2017;57(2):219-229. doi:10.1002/jcph.796"
  vignette <- "Sam_2017_metformin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Each administration is two dose records with the same amt, one into depot
  # and one into depot2; f() splits the dose and alag() delays the second site.
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power on CL/F (exponent 0.75, fixed) and V/F (exponent 1, fixed), each normalised to 77.6 kg (Eqs. 1-2). Cohort median 77 kg (range 50.5-118 kg) at the PK visit. Body weight entered the structural model a priori, before covariate screening (Discussion).",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by the revised (bedside) Schwartz equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (eGFR / 116)^1.10. The paper's power models are 'scaled to the population median covariate value' (Methods) and reports the cohort median baseline eGFR as 116 mL/min/1.73 m^2 (range 93.0-180), which is used as the reference. Paediatric revised Schwartz equation (0.413 x height / serum creatinine), BSA-normalised.",
      source_name = "eGFR"
    )
  )

  covariatesDataExcluded <- list(
    SLC22A1_VAR = list(
      description = "Carrier of at least one presumably low-activity SLC22A1 (OCT1) variant (Arg61Cys, Trp95Cys, His115Tyr, Gly401Ser, Met420del or Val519Phe)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild type at all six positions)",
      notes = "Screened as a categorical covariate on the PK parameters and not retained: SLC22A1 genotype did not significantly affect metformin PK (Abstract; Results). 10 variant carriers and 18 wild-type subjects.",
      source_name = "genotype group (variant / reference)"
    ),
    GLU = list(
      description = "Fasting plasma glucose",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on V/F in the univariate screen (Table 2, dMOFV -4.674) but removed in the backward deletion; not in the final model.",
      source_name = "GLU"
    ),
    LAMF = list(
      description = "Left arm fat by DEXA",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on ka1 in the univariate screen (Table 2, dMOFV -6.587) but removed in the backward deletion; not in the final model.",
      source_name = "LAMF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "7.7-13.5 years at the PK visit",
    age_median = "11.2 years",
    weight_range = "50.5-118 kg",
    weight_median = "77 kg (77.6 kg is the reference weight in the covariate equations)",
    race_ethnicity = c(White = 56.7, `Black or African American` = 40.0, Asian = 3.3),
    disease_state = "Severely obese (BMI >= 95th percentile; median BMI 33.5 kg/m^2), hyperinsulinaemic, insulin-resistant but non-diabetic, prepubertal or early-pubertal children with normal renal function (median eGFR 116, range 93.0-180 mL/min/1.73 m^2)",
    dose_range = "Oral immediate-release metformin hydrochloride 1000 mg twice daily (one subject 500 mg twice daily) for 6 months, as NIH Clinical Center 250 mg capsules; PK sampled at steady state at the end of treatment",
    regions = "United States (NIH Clinical Center, Bethesda, Maryland)",
    notes = "Secondary analysis of a 6-month randomised placebo-controlled trial (NCT00005669). 328 concentrations from 28 of the 30 metformin-treated children with PK samples (pre-dose and 0.25-12 h after the morning dose). Race percentages are of the 30 subjects with PK samples (17 White, 12 African American, 1 Asian; Results). Sex distribution not reported."
  )

  ini({
    # Table 3 'Estimate (%RSE)' column, final model (NONMEM 7.2, FOCE-I,
    # ADVAN5 TRANS1). Typical values at WT = 77.6 kg and eGFR = 116.
    lcl <- log(68.1); label("Apparent clearance CL/F at 77.6 kg and eGFR 116 mL/min/1.73 m^2 (L/h)") # Table 3: CL/F = 68.1 L/h (RSE 5.48%)
    lvc <- log(28.8); label("Apparent volume of distribution V/F at 77.6 kg (L)") # Table 3: V/F = 28.8 L (RSE 17.5%)
    lka <- log(0.335); label("Absorption rate constant at the first site ka1 (1/h)") # Table 3: ka1 = 0.335 1/h (RSE 17.1%)
    lka_depot2 <- log(0.139); label("Absorption rate constant at the second, delayed site ka2 (1/h)") # Table 3: ka2 = 0.139 1/h (RSE 13.6%)
    ltlag <- log(2.28); label("Delay tx before absorption at the second site begins (h)") # Table 3: tx = 2.28 h (RSE 3.48%)
    lfdepot <- log(0.446); label("Fraction f of the dose absorbed at the first site (fraction)") # Table 3: 'F' = 0.446 (RSE 13.4%); the footnote defines it as f, the fraction absorbed at the first site

    # Covariate effects
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Methods Eq. 1: exponent 0.75, fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Methods Eq. 2: exponent 1, fixed
    cov_crcl_cl <- 1.10; label("Power exponent of eGFR on CL/F (unitless)") # Table 3: Effect of eGFR on CL/F = 1.10 (RSE 34.5%)

    # IIV: Table 3 reports omega^2; the CV% column is 100 * sqrt(omega^2)
    # (sqrt(0.406) = 0.637, sqrt(0.0804) = 0.284, sqrt(0.103) = 0.321,
    # sqrt(0.324) = 0.569). The table's V/F-CL/F covariance belongs to the
    # final model although the Methods text describes the two etas as independent.
    etalcl + etalvc ~ c(0.0804, 0.129, 0.406) # Table 3: omega2 CL/F = 0.0804, cov V/F-CL/F = 0.129, omega2 V/F = 0.406
    etalka ~ 0.103 # Table 3: omega2 ka1 = 0.103 (CV 32.1%)
    etalka_depot2 ~ 0.324 # Table 3: omega2 ka2 = 0.324 (CV 56.9%)

    # Residual error: additive on natural-log concentrations (Methods).
    # Table 3 prints 'Standard deviation (mg/L)' = 1.58 (RSE 16.9%), bootstrap
    # median 1.14 (95% CI 1.09-1.24). Taken literally (or as a variance, SD
    # 1.26) the 95% band is ~3x wider than the Figure 3 VPC. Both printed
    # numbers read as 10 x a variance fall inside the VPC band: sqrt(0.158) =
    # 0.397 (estimate) and sqrt(0.114) = 0.338 (bootstrap). The estimate's
    # reading is encoded; see the vignette's Assumptions and deviations.
    expSd <- sqrt(0.158); label("Additive residual SD on natural-log concentrations (unitless)") # Table 3: 1.58 read as misprinted variance 0.158 -> SD 0.397
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 77.6)^cov_wt_cl * (CRCL / 116)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 77.6)^cov_wt_vc
    ka <- exp(lka + etalka)
    ka_depot2 <- exp(lka_depot2 + etalka_depot2)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central

    f(depot) <- fdepot
    f(depot2) <- 1 - fdepot
    alag(depot2) <- tlag

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
