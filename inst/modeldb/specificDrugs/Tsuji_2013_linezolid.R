Tsuji_2013_linezolid <- function() {
  description <- paste(
    "One-compartment IV population PK model for linezolid in Japanese low body",
    "weight adult patients with MRSA infection and renal dysfunction",
    "(eGFR < 60 mL/min/1.73 m^2; Tsuji 2013). Total body clearance (CL) scales",
    "linearly with body weight (WT), by power functions of Japanese revised",
    "eGFR (CRCL) and hemoglobin (HGB), and by a 0.283 multiplier when",
    "ALT >= 100 IU/L; volume of distribution (Vc) scales linearly with WT.",
    "Diagonal IIV on CL and Vc; proportional residual error."
  )
  reference <- paste(
    "Tsuji Y, Yukawa E, Hiraki Y, Matsumoto K, Mizoguchi A, Morita K,",
    "Kamimura H, Karube Y, To H. Population Pharmacokinetic Analysis of",
    "Linezolid in Low Body Weight Patients With Renal Dysfunction.",
    "J Clin Pharmacol. 2013;53(9):967-973. doi:10.1002/jcph.133"
  )
  vignette <- "Tsuji_2013_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "linezolid",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear (proportional) body-weight scaling on both CL and Vc",
        "(uncentered; power exponent on CL was tested in Table 2 model 2,",
        "LLD = 0.252, NS, and not retained): CL = theta1 * WT * CRCL^theta3 *",
        "HGB^theta4 * theta5^(ALT >= 100), Vc = theta2 * WT. Cohort mean",
        "53.4 +/- 12.0 kg (range 32.5-69.7 kg; Tsuji 2013 Table 1)."
      ),
      source_name = "TBW"
    ),
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate (eGFR) calculated by the",
        "Japanese Society of Nephrology revised equation (Matsuo 2009):",
        "eGFR = 194 * SCR^(-1.094) * AGE^(-0.287) * 0.739 (if female)"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Uncentered power function CRCL^0.428 on CL (Tsuji 2013 Methods",
        "Eq. 3, Results p. 969, Table 4). All study subjects had renal",
        "dysfunction with pre-treatment eGFR < 60 mL/min/1.73 m^2 (Table 1",
        "mean 28 +/- 16, range 9-54 mL/min/1.73 m^2). Biochemical",
        "measurements were obtained from the same blood samples as serum",
        "linezolid concentrations (time-varying)."
      ),
      source_name = "eGFR"
    ),
    HGB = list(
      description = "Blood hemoglobin concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Uncentered power function HGB^0.502 on CL (Tsuji 2013 Results",
        "p. 969, Table 4). Cohort mean 9.2 +/- 1.9 g/dL (range 6.7-12.5",
        "g/dL; Table 1). Measured from the same blood samples as serum",
        "linezolid concentrations (time-varying)."
      ),
      source_name = "HB"
    ),
    ALT = list(
      description = "Serum alanine aminotransferase activity",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Thresholded at 100 IU/L inside model(): when ALT >= 100 IU/L, CL",
        "is multiplied by theta5 = 0.283; when ALT < 100 IU/L, the",
        "multiplier is 1 (Tsuji 2013 Abstract, Results p. 969, Table 2 Full",
        "model, Table 3, Table 4, Figure 2). Discussion p. 971 contains a",
        "typographical reversal '(0.63 L/h in ALT of <100 IU/L)'; the",
        "equations, tables, and Figure 2 confirm 0.63 L/h applies to",
        "ALT >= 100 IU/L. Cohort mean 163 +/- 299 IU/L (range 16-1,037 IU/L;",
        "Table 1). Measured from the same blood samples as serum linezolid",
        "concentrations (time-varying)."
      ),
      source_name = "ALT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on CL in Tsuji 2013 Table 2 model 3 (LLD = 0.705 vs",
        "model 1, NS) and not retained directly; age enters indirectly only",
        "through the Matsuo 2009 eGFR formula (Eq. 3)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL in Tsuji 2013 Table 2 model 4 (source 'SEX=female',",
        "LLD = 0.290 vs model 1, NS) and not retained directly; sex enters",
        "indirectly only through the Matsuo 2009 eGFR formula (Eq. 3)."
      )
    ),
    PLT = list(
      description = "Blood platelet count",
      units = "10^3/mm^3",
      type = "continuous",
      notes = paste(
        "Significant on CL in univariate screening (Tsuji 2013 Table 2",
        "model 6, LLD = 10.087 vs model 1, p < 0.01) but not retained in",
        "the multivariate final model."
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Significant on CL in univariate screening (source 'SCR', Tsuji 2013",
        "Table 2 model 9, LLD = 31.702 vs model 1, p < 0.01), superseded by",
        "eGFR (model 10, LLD = 32.421, p < 0.01) in the final model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_observations = 68L,
    n_studies = 1L,
    age_range = "42-84 years",
    age_mean = "67 +/- 12 years",
    weight_range = "32.5-69.7 kg",
    weight_mean = "53.4 +/- 12.0 kg",
    sex_female_pct = 35.7,
    race_ethnicity = "Japanese (single-centre hospital cohort)",
    disease_state = paste(
      "Hospitalized adult patients with methicillin-resistant Staphylococcus",
      "aureus (MRSA) infection, low body weight, and renal dysfunction",
      "(eGFR < 60 mL/min/1.73 m^2 prior to linezolid therapy). Patients",
      "receiving dialysis therapy or with cancer, disseminated intravascular",
      "coagulation (DIC), or multiple organ failure (MOF) were excluded."
    ),
    dose_range = paste(
      "600 mg IV drip infusion over 60-90 min approximately every 12 h",
      "(1,200 mg/day) for 2-53 days (mean 13.3 +/- 12.8 days)"
    ),
    renal_function = paste(
      "eGFR 28 +/- 16 (range 9-54) mL/min/1.73 m^2; serum creatinine",
      "2.4 +/- 1.3 (range 1.1-4.3) mg/dL; BUN 66.2 +/- 36.1 (range",
      "26.9-134.6) mg/dL"
    ),
    hepatic_function = "ALT 163 +/- 299 (range 16-1,037) IU/L",
    hematology = paste(
      "Hemoglobin 9.2 +/- 1.9 (range 6.7-12.5) g/dL; platelets 232 +/- 96",
      "(range 44-366) x 10^3/mm^3"
    ),
    regions = "Japan (Sasebo Chuo Hospital, Nagasaki, September 2008 - August 2011)",
    notes = paste(
      "Baseline demographics from Tsuji 2013 Table 1 (p. 968). 9 males",
      "(48 observations) and 5 females (20 observations). Serum linezolid",
      "concentrations were 24.3 +/- 19.3 (range 1.3-90.9) ug/mL, collected",
      "in the elimination phase near trough and assayed by HPLC. Duration",
      "of administration (DURA, 13.3 +/- 12.8 days, range 2-53 days) was",
      "also screened on CL (Table 2 model 5, LLD = 0.417, NS) and not",
      "retained."
    )
  )

  ini({
    # Structural PK parameters (Tsuji 2013 Table 4, p. 972; Results equations, p. 969)
    # CL (L/h) = theta1 * TBW * eGFR^theta3 * HB^theta4 * theta5^(ALT >= 100)
    # Vd (L)   = theta2 * TBW
    lcl <- log(0.00327); label("Clearance coefficient per kg body weight at unit eGFR and HGB, ALT < 100 IU/L (L/h/kg)")  # Table 4 theta1 = 0.00327 (SE 0.0016)
    lvc <- log(1.310);   label("Central volume of distribution per kg body weight (L/kg)")                                # Table 4 theta2 = 1.310 (SE 0.217)

    # Covariate effects on CL (Tsuji 2013 Table 4, p. 972; Table 2 Full model, p. 969)
    cov_crcl_cl <- 0.428;  label("Power exponent of eGFR on CL (unitless)")                                                 # Table 4 theta3 = 0.428 (SE 0.062)
    cov_hgb_cl  <- 0.502;  label("Power exponent of hemoglobin on CL (unitless)")                                           # Table 4 theta4 = 0.502 (SE 0.152)
    cov_alt_cl  <- 0.283;  label("Multiplicative factor on CL when ALT >= 100 IU/L (unitless)")                             # Table 4 theta5 = 0.283 (SE 0.042)

    # Inter-individual variability (Tsuji 2013 Table 4, p. 972; Results, p. 969).
    # Methods Eq. 1 uses proportional IIV P_j = P'_j * (1 + eta_j) under NONMEM FO;
    # encoded as log-normal exp(eta) with identical FO variance omega^2 to guarantee
    # strictly positive CL and Vc during simulation.
    etalcl ~ 0.098  # Table 4 omega^2 CL = 0.098 (SE 0.048); Results p. 969 reports 31.3% CV (sqrt(0.098) = 0.313)
    etalvc ~ 0.115  # Table 4 omega^2 Vd = 0.115 (SE 0.060); Results p. 969 reports 33.9% CV (sqrt(0.115) = 0.339)

    # Residual variability (Tsuji 2013 Eq. 2, p. 968; Results, p. 969; Table 4, p. 972).
    # Table 4 reports sigma^2 = 0.047 (SE 0.016; sqrt(0.047) = 0.2168); Results p. 969
    # reports 21.6% CV (0.216^2 = 0.0467, rounding to 0.047).
    propSd <- 0.216; label("Proportional residual error SD on serum concentration (fraction)")  # Results p. 969: 21.6% CV; Table 4 sigma^2 = 0.047 (SE 0.016)
  })

  model({
    # 1. Derived covariate terms (Tsuji 2013 Results p. 969; Table 2 Full model)
    f_alt <- ifelse(ALT >= 100, cov_alt_cl, 1)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * WT * (CRCL^cov_crcl_cl) * (HGB^cov_hgb_cl) * f_alt
    vc <- exp(lvc + etalvc) * WT

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system (one-compartment IV model; NONMEM ADVAN1 TRANS2)
    d/dt(central) <- -kel * central

    # 5. Observation and residual error (1 mg / 1 L = 1 ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
