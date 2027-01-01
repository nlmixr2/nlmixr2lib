Sutter_2026_gadoquatrane_pediatric <- function() {
  description <- "Two-compartment population PK model for gadoquatrane (a tetrameric macrocyclic gadolinium-based MRI contrast agent) in pediatric patients aged 0 to < 18 years from the QUANTI Pediatric study (Sutter 2026 final pediatric model). Linear elimination from the central compartment; lean-body-mass power scaling on all disposition parameters centred on the adult median LBM, and a sigmoid postmenstrual-age maturation function on CL. Doses and concentrations are in micromoles of gadolinium (4 Gd per gadoquatrane molecule)."
  reference <- paste(
    "Sutter G, Vendel E, Vis P, Zisowsky J, Feldmueller M, Hofmann BM.",
    "Pharmacokinetics of Gadoquatrane in Patients of all Ages: Characterization",
    "within an Integrated Population Pharmacokinetic Modeling Framework.",
    "Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70579. PMID:43099266. PMCID:PMC13811993.",
    sep = " "
  )
  vignette <- "Sutter_2026_gadoquatrane"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    central = list(analyte = "gadoquatrane", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gadoquatrane", units = "umol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL and Q (shared exponent cov_lbm_cl) and on Vc and Vp (shared exponent cov_lbm_vc), centred on the ADULT median LBM 51.0 kg (Sutter 2026 Table 1 footnote 'at median population LBM for adults (REFLBM)'; the adult analysis-population median is 51.0 kg, Table S8). Recentring on the pediatric median (Table S7 model K) changed nothing and was not retained. The formula used for children is not stated; the adult analysis cites Hallynck et al. 1981 (James formulae).",
      source_name = "LBM"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are DAYS in this model (the register default is months): the source estimates the maturation half-time TM50 = 462 postmenstrual days. Sigmoid maturation PAGE^hill_cl / (PAGE^hill_cl + TM50^hill_cl) on CL, after Rhodin et al. 2009. A term infant at birth has PAGE ~ 280 days.",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "The a priori adult eGFR effect on CL was removed from the pediatric model (Table S7 model H); only children with eGFR >= 80% of age-adjusted normal were enrolled."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Sex on CL was tested after graphical analysis and was not significant (Supplement B)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested and not retained; used only for the weight-based dose (0.04 mmol Gd/kg) and LBM."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tested and not retained; used only to compute LBM."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 92L,
    n_studies = 1L,
    n_observations = 275L,
    age_range = "0 to < 18 years (youngest participant 29 days)",
    age_groups = c("0-<2 years" = 23L, "2-<12 years" = 45L, "12-<18 years" = 24L),
    egfr_range = "72.9-226 mL/min/1.73 m^2 (median 134); eGFR >= 80% of age-adjusted normal required",
    disease_state = "Pediatric patients with a clinical indication for contrast-enhanced MRI of any body region, normal renal function",
    dose_range = "Single IV injection of 0.04 mmol Gd/kg (0.01 mmol gadoquatrane/kg)",
    regions = "Multinational (QUANTI Pediatric, NCT05915026)",
    notes = "Three samples per participant in 10-45 min, 2-4 h and 6-8 h windows; one outlier excluded (276 -> 275 observations). Weight, height, LBM and sex distributions of the pediatric cohort are not reported. Sutter 2026 Results and Table S1B."
  )

  ini({
    # Typical values at the adult median LBM (51.0 kg) and full maturation.
    lcl <- log(7.40); label("Mature clearance at the adult median LBM (L/h)") # Table 1 pediatric: TVCL = 7.40 L/h
    lvc <- log(9.16); label("Central volume of distribution V1 at the adult median LBM (L)") # Table 1 pediatric: TVV1 = 9.16 L
    lq <- log(2.63); label("Intercompartmental clearance Q2 at the adult median LBM (L/h)") # Table 1 pediatric: TVQ2 = 2.63 L/h
    lvp <- log(3.46); label("Peripheral volume V2 at the adult median LBM (L)") # Table 1 pediatric: TVV2 = 3.46 L

    ltmat50 <- log(462); label("Postmenstrual age at 50% of mature CL, TM50 (day)") # Table 1 pediatric: TM50 = 462 PMA days
    hill_cl <- 1.34; label("Hill coefficient of the CL maturation function (unitless)") # Table 1 pediatric: Hill = 1.34

    cov_lbm_cl <- 0.656; label("Power exponent of LBM on CL and Q2 (unitless)") # Table 1 pediatric: 'LBM on CL/Q2' = 0.656
    cov_lbm_vc <- 0.939; label("Power exponent of LBM on V1 and V2 (unitless)") # Table 1 pediatric: 'LBM on V1/V2' = 0.939

    etalcl ~ 0.0178 # Table 1 pediatric: omega^2 CL = 0.0178 (CV 13.4%)

    # Log-transformed data (Supplement B): additive error on the log scale.
    expSd <- sqrt(0.260); label("Residual error SD on the log scale (unitless)") # Table 1 pediatric: sigma^2 'Prop error' = 0.260 (CV 51.0%)
  })
  model({
    lbm_ratio <- LBM / 51.0
    tm50_cl <- exp(ltmat50)
    fmat_cl <- PAGE^hill_cl / (PAGE^hill_cl + tm50_cl^hill_cl)

    cl <- exp(lcl + etalcl) * lbm_ratio^cov_lbm_cl * fmat_cl
    vc <- exp(lvc) * lbm_ratio^cov_lbm_vc
    q <- exp(lq) * lbm_ratio^cov_lbm_cl
    vp <- exp(lvp) * lbm_ratio^cov_lbm_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in umol Gd and volumes in L give umol Gd/L, the assay unit.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
