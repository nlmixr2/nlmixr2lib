Jin_2010_escitalopram <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for oral escitalopram",
    "in adults with major depression (Pittsburgh, USA and Pisa, Italy sites of NCT00073697).",
    "Apparent clearance has one typical value per CYP2C19 group (rapid/extensive, intermediate/",
    "poor, genotype missing) and power effects of age and body weight; apparent volume has a",
    "power effect of BMI. CL, V and Ka carry a full 3x3 correlated IIV block (Jin 2010).",
    sep = " "
  )
  reference <- paste(
    "Jin Y, Pollock BG, Frank E, Cassano GB, Rucci P, Muller DJ, Kennedy JL, Forgione RN,",
    "Kirshner M, Kepple G, Fagiolini A, Kupfer DJ, Bies RR.",
    "Effect of age, weight, and CYP2C19 genotype on escitalopram exposure.",
    "J Clin Pharmacol. 2010;50(1):62-72. doi:10.1177/0091270009337946. PMC3571021.",
    sep = " "
  )
  vignette <- "Jin_2010_escitalopram"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Jin 2010 Methods: oral escitalopram; plasma escitalopram by HPLC-UV,
  # linear range 2.5-500 ng/mL. One-compartment model, first-order absorption
  # and elimination (ADVAN2 TRANS2).
  compartmentData <- list(
    depot = list(analyte = "escitalopram", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "escitalopram", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred power model on CL/F with reference 40 years: Jin 2010 Results",
        "'CL/F = CL0*(age/40)^-0.336' and Table 3 row 'Age on Clearance' CL1 = CL0*(Age/40)^-0.336.",
        "Cohort mean 39.52 years (range 20.41-65; Table 1).",
        sep = " "
      ),
      source_name = "Age (Jin 2010 Table 1, Table 3)"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred power model on CL/F with reference 76 kg: Jin 2010 Results",
        "'CL/F = CL0*(Wgt/76)^0.333' and Table 3 row 'Weight on Clearance'",
        "CL2 = CL1*(Wgt/76)^0.333. Cohort mean 76.25 kg (range 31.9-139.7; Table 1).",
        "Not retained on V/F (Table 2, model M8).",
        sep = " "
      ),
      source_name = "Wgt (Jin 2010 Table 1, Table 3)"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred power model on V/F with reference 27 kg/m^2: Jin 2010 Results",
        "'V/F = V0*(BMI/27)^1.11' and Table 3 row 'BMI on V'. Table 1 prints the BMI unit as",
        "'lbs/in2', but the values (mean 26.93, range 15.55-48.26) are kg/m^2; see vignette",
        "Errata. Not retained on CL/F (Table 2, model M4).",
        sep = " "
      ),
      source_name = "BMI (Jin 2010 Table 1, Table 3)"
    ),
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metabolizer phenotype indicator; 1 = IM, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rapid or extensive metabolizer, when CYP2C19_PM and CYP2C19_MISSING are also 0)",
      notes = paste(
        "Jin 2010 Methods grouped CYP2C19 into three levels (RM/EM = 1, IM/PM = 2, missing = 3)",
        "and estimated one typical CL/F per level (Table 3: 26, 19.8 and 21.5 L/h). Phenotypes",
        "follow Rudberg et al.: RM = *17/*17; EM = *1/*1 or *1/*17; IM = *1/*2, *1/*3, *17/*2 or",
        "*17/*3; PM = *2/*2, *2/*3 or *3/*3. The rapid metabolizers (CYP2C19 *17/*17) are pooled",
        "into the extensive-metabolizer reference, so CYP2C19_RM is not used. IM and PM share one",
        "estimate, so cov_cyp2c19_im_cl and cov_cyp2c19_pm_cl carry the same value. Cohort: 43 IM",
        "of 172 (Table 1).",
        sep = " "
      ),
      source_name = "Intermediate Metabolizers (Jin 2010 Table 1); 'IM/PM = 2' (Methods)"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metabolizer phenotype indicator; 1 = PM, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (rapid or extensive metabolizer, when CYP2C19_IM and CYP2C19_MISSING are also 0)",
      notes = paste(
        "Companion to CYP2C19_IM; IM and PM share the single pooled clearance estimate 19.8 L/h",
        "(Jin 2010 Table 3). Cohort: 3 PM of 172 (Table 1).",
        sep = " "
      ),
      source_name = "Poor Metabolizers (Jin 2010 Table 1); 'IM/PM = 2' (Methods)"
    ),
    CYP2C19_MISSING = list(
      description = "CYP2C19 genotype-missing indicator; 1 = genotype not determined, 0 = genotype known",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (genotype known)",
      notes = paste(
        "Jin 2010 estimated a separate typical CL/F (21.5 L/h, Table 3) for the 44 of 172",
        "patients with no DNA sample (16 Pittsburgh, 28 Pisa; Table 1) rather than imputing",
        "them. The value describes the CYP2C19 mixture of this cohort and does not transfer to",
        "populations with other allele frequencies. When CYP2C19_MISSING = 1, CYP2C19_IM and",
        "CYP2C19_PM must be 0.",
        sep = " "
      ),
      source_name = "Missing (Jin 2010 Table 1); 'CL for 2C19 missing' (Table 3)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Tested on CL/F (Jin 2010 Table 2, model M5) and not retained.",
      source_name = "Sex"
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Race tested on CL/F (Jin 2010 Table 2, model M6; 93 percent of patients were white) and not retained.",
      source_name = "Race"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 172,
    n_studies = 1,
    n_observations = 473,
    age_range = "20.41-65 years",
    age_mean = "39.52 years (SD 11.73)",
    weight_range = "31.9-139.7 kg",
    weight_mean = "76.25 kg (SD 19.45)",
    bmi_mean = "26.93 kg/m^2 (SD 6.20; range 15.55-48.26)",
    sex_female_pct = 69,
    race_ethnicity = c(White = 93, `Black/African American` = 5, Asian = 2),
    disease_state = "Non-psychotic major depression (DSM-IV), no other antidepressant treatment",
    dose_range = "5, 10, 15 or 20 mg escitalopram orally once daily for at least 32 weeks",
    regions = "United States (Pittsburgh, n = 105) and Italy (Pisa, n = 67)",
    cyp2c19_phenotype = c(RM = 5, EM = 77, IM = 43, PM = 3, missing = 44),
    sampling_design = "Sparse plasma samples at weeks 4, 12, 24 and 36 (320 Pittsburgh + 153 Pisa); time after dose broadly distributed (mean about 12 h, SD about 11.5 h)",
    notes = paste(
      "Demographics from Jin 2010 Table 1. Dosing history from MEMS caps for 73 Pittsburgh",
      "patients and patient-reported last-dose time for the rest.",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Jin 2010 Table 3, final model M12). Oral data
    # only, so CL and V are apparent values (CL/F, V/F). The reference subject
    # is a CYP2C19 rapid/extensive metabolizer aged 40 years weighing 76 kg
    # with BMI 27 kg/m^2.
    lka <- fixed(log(0.8))
    label("Absorption rate constant (1/h)") # Table 3, row 'Ka (hr-1)' = 0.8, SE 'N/A' (not estimated)
    lcl <- log(26)
    label("Apparent clearance CL/F for a CYP2C19 RM/EM aged 40 y and 76 kg (L/h)") # Table 3, row 'CL for 2C19 Rapid and Extensive (L/Hr)' = 26 (SE 7.2%)
    lvc <- log(947)
    label("Apparent volume of distribution V/F at BMI 27 kg/m^2 (L)") # Table 3, row 'V (L)' = 947 (SE 10.2%)

    # CYP2C19: Table 3 estimates one typical CL/F per group; encoded as ratios
    # to the RM/EM value.
    cov_cyp2c19_im_cl <- 19.8 / 26
    label("CL/F ratio, CYP2C19 IM vs RM/EM (unitless)") # Table 3, row 'CL for 2C19 IM and PM (L/Hr)' = 19.8 (SE 8.5%) / 26
    cov_cyp2c19_pm_cl <- 19.8 / 26
    label("CL/F ratio, CYP2C19 PM vs RM/EM (unitless)") # Table 3, same pooled IM/PM estimate 19.8 / 26
    cov_cyp2c19_missing_cl <- 21.5 / 26
    label("CL/F ratio, CYP2C19 genotype missing vs RM/EM (unitless)") # Table 3, row 'CL for 2C19 missing (L/Hr)' = 21.5 (SE 7.8%) / 26

    cov_age_cl <- -0.336
    label("Power exponent of (AGE/40) on CL/F (unitless)") # Table 3, row 'Age on Clearance' CL1 = CL0*(Age/40)^-0.336 (SE 42.0%)
    cov_wt_cl <- 0.333
    label("Power exponent of (WT/76) on CL/F (unitless)") # Table 3, row 'Weight on Clearance' CL2 = CL1*(Wgt/76)^0.333 (SE 54.1%)
    cov_bmi_vc <- 1.11
    label("Power exponent of (BMI/27) on V/F (unitless)") # Table 3, row 'BMI on V' V*(BMI/27)^1.11 (SE 49.5%)

    # IIV, full 3x3 block on CL, V and Ka (Table 3). The diagonal rows are
    # 'omega %' = coefficient of variation (Table 3 footnote), read as
    # sqrt(omega^2) x 100, so omega^2 = (CV/100)^2:
    #   CL 48.5% -> 0.235225; V 62.0% -> 0.3844; Ka 78.9% -> 0.622521.
    # The off-diagonal rows ('omega cl,v %' 9.4, 'omega cl,Ka %' 47.8,
    # 'omega V,Ka %' 81.3) are correlations: read as covariances (on any
    # scale of the diagonal) the block is not positive definite (negative
    # eigenvalue; implied r(V,Ka) up to 2.05), whereas as correlations it is
    # under every diagonal reading. Covariance
    # = r x omega_i x omega_j:
    #   CL-V  0.094 x 0.485 x 0.620 = 0.0282658
    #   CL-Ka 0.478 x 0.485 x 0.789 = 0.18291387
    #   V-Ka  0.813 x 0.620 x 0.789 = 0.39770334
    etalcl + etalvc + etalka ~ c(
      0.235225,
      0.0282658, 0.3844,
      0.18291387, 0.39770334, 0.622521
    )

    propSd <- 0.289
    label("Proportional residual error (fraction)") # Table 3, row 'sigma1 %' = 28.9% (SE 8.8%)
  })

  model({
    # 1. Covariate terms on CL/F. The CYP2C19 groups are mutually exclusive,
    #    so at most one indicator is 1 and the product picks one ratio.
    cyp2c19_cl <- cov_cyp2c19_im_cl^CYP2C19_IM *
      cov_cyp2c19_pm_cl^CYP2C19_PM *
      cov_cyp2c19_missing_cl^CYP2C19_MISSING

    # 2. Individual parameters (Table 3 covariate equations)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * cyp2c19_cl * (AGE / 40)^cov_age_cl * (WT / 76)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (BMI / 27)^cov_bmi_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODEs
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Observation: dose mg / volume L = mg/L; x 1000 gives ng/mL (assay units)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
