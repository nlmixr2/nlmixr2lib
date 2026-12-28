Barry_2026_vancomycin <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous vancomycin in 52",
    "adolescents and adults with cystic fibrosis treated for acute pulmonary",
    "exacerbations with MRSA (Barry 2026; 103 dosing occasions, 590 serum",
    "concentrations). Clearance scales as a power of Cockcroft-Gault",
    "creatinine clearance centred at 114.13 mL/min and carries",
    "between-subject and inter-occasion variability; volume carries",
    "between-subject variability; the residual error is combined additive",
    "plus proportional. A cumulative-AUC state integrates the serum",
    "concentration, as in the published NONMEM control stream, and supplies",
    "the cumulative exposure for the companion nephrotoxicity model",
    "Barry_2026_vancomycin_aki."
  )
  reference <- paste(
    "Barry J, Nunes LG, Sainte-Agathe C, Wallace R, Dunitz J, Hirsch EB,",
    "Shockley S, Illamola SM. Population Pharmacokinetic and",
    "Exposure-Response Analysis of Vancomycin Nephrotoxicity in Cystic",
    "Fibrosis Patients. Pediatr Pulmonol. 2026;61(8):e71748.",
    "doi:10.1002/ppul.71748"
  )
  vignette <- "Barry_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    auc_central = list(analyte = "vancomycin", units = "mg*h/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance by the Cockcroft-Gault equation, in raw mL/min",
        "(NOT indexed to 1.73 m^2). Time-varying."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column CLCR in the Supplement 1 control stream. Methods",
        "'Dosing and Sampling': CrCL 'was calculated from the patient's",
        "measured SCr and patient's demographics using the Cockcroft-Gault",
        "equation'; the weight entering the equation and any capping are not",
        "stated. Methods 'Pharmacokinetic Model Development': time-varying",
        "measures were updated over time from the clinical record. Enters",
        "CL as (CRCL / 114.13)^1.04 (Equation 1; the centring value 114.13 is",
        "from the control stream line 'CLCLCR = ((CLCR/114.13)**THETA(3))').",
        "Equation 1 calls the centring value 'CrCL median' while Table 1",
        "prints a per-patient median of 108.2 mL/min (range 18.8-251.3);",
        "114.13 is presumably the median over records."
      ),
      source_name = "CLCR"
    ),
    OCC = list(
      description = "Dosing-occasion index (1, 2, ..., 9); a new occasion starts after more than 14 days without vancomycin.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lcl ~ ... | OCC', not",
        "by a model() expression. The control stream carries nine occasion",
        "etas (ETA(3)-ETA(11), $OMEGA BLOCK(1) SAME), one per occasion;",
        "Results 'Study Data': occasions per individual ranged from 1 to 9.",
        "rxode2 draws an occasion effect per subject and occasion only when",
        "at least one subject in the event table has two or more OCC levels."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age. Screened; not retained.",
      units = "years",
      type = "continuous",
      notes = "Table 1: median 32.5 years, range 15.8-73.8."
    ),
    WT = list(
      description = "Total body weight (time-varying). Screened; not retained.",
      units = "kg",
      type = "continuous",
      notes = "Table 1: median 65 kg, range 39-102 (at the start of treatment)."
    ),
    HT = list(
      description = "Height. Screened; not retained.",
      units = "cm",
      type = "continuous",
      notes = "Table 1: median 167.1 cm, range 147.3-189.2."
    ),
    SEXF = list(
      description = "Female sex indicator. Screened; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 1: 25 female / 27 male."
    ),
    RACE_WHITE = list(
      description = "Race (screened as race). Not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other or missing)",
      notes = "Table 1: White 47 (90%), American Indian/Alaskan Native 1, Black 1, Asian 1, missing 2."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic ethnicity. Screened; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not Hispanic)",
      notes = "Table 1: Hispanic 1, not Hispanic 51."
    ),
    ALT = list(
      description = "Alanine aminotransferase. Screened; not retained.",
      units = "U/L",
      type = "continuous",
      notes = "Table 1: median 28.5, range 13.8-500.8 (units not printed)."
    ),
    AST = list(
      description = "Aspartate aminotransferase. Screened; not retained.",
      units = "U/L",
      type = "continuous",
      notes = "Table 1: median 24.1, range 11.8-208.9 (units not printed)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    n_observations = 590L,
    n_occasions = 103L,
    age_range = "15.8-73.8 years (median 32.5); inclusion age >= 12 years",
    weight_range = "39-102 kg (median 65) at the start of treatment",
    sex_female_pct = 48,
    race_ethnicity = c(White = 90, AmericanIndianAlaskaNative = 2, Black = 2, Asian = 2, Missing = 4),
    disease_state = "Cystic fibrosis, hospitalised for an acute pulmonary exacerbation with an MRSA-positive culture within 30 days; intravenous vancomycin (inhaled vancomycin and pregnancy excluded).",
    dose_range = "Weight- and CrCL-based institutional protocol; daily dose mean 2000 mg (SD; range 500-6000 mg); dosing interval mean 11.7 h inpatient, 8.26 h outpatient (Table 2). Trough-guided therapeutic drug monitoring, no AUC-guided dosing.",
    regions = "United States (Minnesota Cystic Fibrosis Center, University of Minnesota), January 2011 - June 2020",
    renal_function = "Cockcroft-Gault CrCL median 108.2 mL/min, range 18.8-251.3 (Table 1)",
    notes = paste(
      "Retrospective electronic-health-record study. 590 trough-dominated",
      "serum concentrations (immunoassay, LLOQ 0.8 or 5.0 mg/L, all above",
      "LLOQ); occasions per subject 1-9, median occasion length 10.7 days",
      "(1.2-137.5). NONMEM 7, FOCE-I; 2000-sample nonparametric bootstrap.",
      "Demographics Table 1, treatment Table 2, estimates Table 3."
    )
  )

  ini({
    # Structural parameters -- Barry 2026 Table 3 'Final model'. The
    # Supplement 1 control stream $THETA block holds near-final values from
    # an earlier run (5.04094, 95.1049, 1.04051); the Table 3 estimates are
    # used here.
    lcl <- log(5.06); label("Clearance at CRCL = 114.13 mL/min (L/h)") # Table 3: CL = 5.06 L/h (RSE 4.4%)
    lvc <- log(92.7); label("Volume of distribution (L)") # Table 3: V = 92.7 L (RSE 12.4%)
    cov_crcl_cl <- 1.04; label("Power exponent of CRCL (reference 114.13 mL/min) on CL (unitless)") # Table 3: theta CrCL~CL = 1.04 (RSE 8.5%); Equation 1

    # Between-subject variability. Table 3 prints %CV; converted with
    # omega^2 = log(CV^2 + 1). The control stream's $OMEGA values (0.0694,
    # 0.365, 0.0339) back-transform to 26.8%, 66.4% and 18.6% under this
    # reading against 26.3%, 60.4% and 18.4% as sqrt(omega^2), closer to the
    # Table 3 figures (26.9%, 67.1%, 18.5%) for all three.
    etalcl ~ 0.069863 # Table 3: IIV CL = 26.9 %CV -> log(0.269^2 + 1)
    etalvc ~ 0.371730 # Table 3: IIV V = 67.1 %CV -> log(0.671^2 + 1)

    # Inter-occasion variability on CL: one eta per occasion with a shared
    # variance (control stream ETA(3)-ETA(11), $OMEGA BLOCK(1) SAME).
    etaiov_lcl ~ 0.033652 | OCC # Table 3: IOV CL = 18.5 %CV -> log(0.185^2 + 1)

    # Residual error: control stream $ERROR 'Y = IPRED * (1 + EPS(1)) + EPS(2)'
    # with two independent epsilons, i.e. variances add (combined2).
    propSd <- 0.187; label("Proportional residual error (fraction)") # Table 3: Proportional = 18.7%
    addSd <- 2.6; label("Additive residual error (mg/L)") # Table 3: Additive = 2.6 mg/L
  })

  model({
    cl <- exp(lcl + etalcl + etaiov_lcl) * (CRCL / 114.13)^cov_crcl_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d / dt(central) <- -kel * central
    Cc <- central / vc
    # Cumulative AUC (control stream $DES 'DADT(2) = A(1)/V'). Barry 2026
    # uses it per occasion, so it must start from zero at each occasion
    # (simulate each occasion separately, or reset the state).
    d / dt(auc_central) <- Cc

    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
