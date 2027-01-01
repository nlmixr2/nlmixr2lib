Hanan_2019_sertraline <- function() {
  description <- paste(
    "One-compartment oral population PK model with elimination-anchored",
    "first-order absorption (ka = kel + ka_excess) for steady-state",
    "sertraline in HIV-infected and HIV-uninfected children, adolescents,",
    "and young adults (IMPAACT P1080; Hanan 2019). Fitted in NONMEM 7.4",
    "(ADVAN2 TRANS2, FOCE with interaction) to 181 plasma concentrations",
    "from 31 participants aged 9.1-24.7 years (weight 31.5-118.2 kg)",
    "receiving 12.5-150 mg sertraline once daily across three cohorts",
    "(16 HIV-uninfected, 12 HIV-infected on ritonavir-boosted protease",
    "inhibitors, and 3 HIV-infected on efavirenz). Apparent clearance",
    "scales allometrically with body weight (WT^0.75) and carries an age",
    "power term centred on 21.8 years; apparent central volume scales",
    "linearly with weight (WT^1). The age exponent (theta4), CL/F IIV",
    "variance (omega^2 for eta1), and combined additive-plus-proportional",
    "residual-error magnitudes are not reported in the paper and are",
    "held at 0 as placeholders; predictions are exact only at the",
    "reference age of 21.8 years until the authors supply theta4.",
    sep = " "
  )
  reference <- paste(
    "Hanan NJ, Paul ME, Huo Y, Kapetanovic S, Smith E, Siberry G,",
    "Brouwers P, Graham B, Johnston B, Capparelli EV, Best BM;",
    "The IMPAACT P1080 Protocol Team.",
    "Sertraline Pharmacokinetics in HIV-Infected and Uninfected Children,",
    "Adolescents, and Young Adults.",
    "Front Pediatr. 2019;7:16. doi:10.3389/fped.2019.00016.",
    "PMID:30788337. PMCID:PMC6372542.",
    sep = " "
  )
  vignette <- "Hanan_2019_sertraline"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "sertraline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sertraline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Unnormalised allometric weight scaling directly matching Hanan 2019",
        "Table 3: CL/F = theta1 * ALWT^0.75 * exp(eta1) * (Age/21.8)^theta4",
        "(theta1 in L/h/kg^0.75) and V/F = theta2 * WT (theta2 in L/kg).",
        "Cross-check: base theta1 = 4.77 L/h/kg^0.75 gives",
        "4.77 * 70^0.75 = 115.4 L/h, reproducing the Discussion's '115 L/h",
        "(for a typical 70 kg patient)'; final theta1 = 4.35 L/h/kg^0.75",
        "gives 105.3 L/h at 70 kg and 21.8 years. Cohort median (range)",
        "69.5 (31.5-118.2) kg (Abstract; Table 1).",
        sep = " "
      ),
      source_name = "WT / ALWT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred on the cohort median age of 21.8 years in Hanan 2019",
        "Table 3 final model: CL/F proportional to (AGE / 21.8)^cov_age_cl",
        "(Table 3 prints '((Age/21.8)exp(theta4))' without superscript",
        "markup; read as the standard NONMEM power form (AGE/21.8)^theta4).",
        "Adding age on CL/F reduced the objective function value by 8.053",
        "relative to the base model (p < 0.01), but the numeric estimate of",
        "theta4 is not reported anywhere in the paper and there is no",
        "supplement. cov_age_cl is held at 0 as a placeholder, so the packaged",
        "model is exact only at AGE = 21.8 years until the authors provide",
        "theta4. Cohort median (range) 21.8 (9.1-24.7) years (Abstract;",
        "Results text gives 9-24.7; Discussion notes 14-23 years).",
        sep = " "
      ),
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened individually on CL/F and V/F (p < 0.05 univariate,",
        "p < 0.01 backward elimination) and not retained (Discussion).",
        "Cohort: 20 female (64.5%) and 11 male (35.5%) across all 31",
        "participants (Table 1: HIV(-) 10/16, PI/r 8/12, EFV 2/3 female).",
        sep = " "
      ),
      source_name = "gender"
    ),
    RACE_BLACK = list(
      description = "Self-reported Black race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = paste(
        "Race was screened on CL/F and V/F and not retained (Discussion).",
        "Table 1 distribution across N = 31: Black 15 (48.4%: 2 HIV(-),",
        "11 PI/r, 2 EFV), White 13 (41.9%: 12 HIV(-), 0 PI/r, 1 EFV),",
        "American Indian 1 (3.2%), Asian 1 (3.2%), Unknown 1 (3.2%).",
        sep = " "
      ),
      source_name = "race"
    ),
    HIV_POS = list(
      description = "HIV-1 infection status / study cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-uninfected)",
      notes = paste(
        "Study cohort (HIV(-) n = 16, HIV+ PI/r n = 12, HIV+ EFV n = 3)",
        "was screened on CL/F and V/F and did not meet retention criteria",
        "in the population PK model (Discussion), despite lower",
        "non-compartmental exposures in PI/r and EFV cohorts (Table 2).",
        sep = " "
      ),
      source_name = "cohort"
    ),
    CONMED_RTV = list(
      description = "Concomitant ritonavir-boosted protease inhibitor indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no PI/r)",
      notes = paste(
        "Screened as part of the three-level cohort covariate (n = 12:",
        "5 atazanavir/r, 5 darunavir/r, 2 lopinavir/r) and not retained",
        "in the final population PK model (Discussion).",
        sep = " "
      ),
      source_name = "cohort (PI/r)"
    ),
    CONMED_EFV = list(
      description = "Concomitant efavirenz indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no efavirenz)",
      notes = paste(
        "Screened as part of the three-level cohort covariate (n = 3)",
        "and not retained in the final population PK model (Discussion);",
        "the small EFV sample size limited statistical power.",
        sep = " "
      ),
      source_name = "cohort (EFV)"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metabolizer phenotype (urinary ln(DXM/DXO) > -0.5)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extensive metabolizer, ln(DXM/DXO) <= -0.5)",
      notes = paste(
        "Measured via dextromethorphan/dextrorphan urinary molar ratio in",
        "19 of 31 participants (12 HIV(-), 6 PI/r, 1 EFV); 4/12 HIV(-) and",
        "0/6 PI/r were poor metabolizers. Screened on CL/F and V/F and not",
        "retained (Results and Discussion).",
        sep = " "
      ),
      source_name = "CYP2D6 phenotype"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F and not retained (Discussion); baseline",
        "summary statistics were not tabulated in the paper.",
        sep = " "
      ),
      source_name = "aspartate aminotransferase"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F and not retained (Discussion); baseline",
        "summary statistics were not tabulated in the paper.",
        sep = " "
      ),
      source_name = "alanine aminotransferase"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL/F and V/F and not retained (Discussion); baseline",
        "summary statistics were not tabulated in the paper.",
        sep = " "
      ),
      source_name = "serum creatinine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    n_concentrations = 181L,
    age_range = "9.1-24.7 years (Abstract; Results text states 9-24.7; Discussion notes 14-23 years)",
    age_median = "21.8 years (HIV(-): 22.8 [IQR 18.2-23.3]; PI/r: 21.8 [20.9-22.7]; EFV: 19.3 [range 14.2-19.5])",
    weight_range = "31.5-118.2 kg",
    weight_median = "69.5 kg (HIV(-): 65 [IQR 58-77]; PI/r: 73 [69-77]; EFV: 58 [range 45-82])",
    height_median = "167.2 cm (HIV(-): 166 [IQR 163-172]; PI/r: 169 [165-175]; EFV: 152 [range 145-165])",
    sex_female_pct = 64.5,
    race_ethnicity = c(
      Black = 48.4,
      White = 41.9,
      "American Indian" = 3.2,
      Asian = 3.2,
      Unknown = 3.2
    ),
    disease_state = paste(
      "Children, adolescents, and young adults receiving clinical sertraline:",
      "16 HIV-uninfected (HIV(-)), 12 HIV-1-infected taking ritonavir-boosted",
      "protease inhibitors (PI/r), and 3 HIV-1-infected taking efavirenz (EFV)",
      sep = " "
    ),
    dose_range = paste(
      "12.5-150.0 mg once daily oral sertraline (median 75.0 mg QD; weight-",
      "normalized median [IQR]: HIV(-) 1.3 [0.9-1.5], PI/r 0.9 [0.6-1.4],",
      "EFV 0.7 [range 0.6-1.1] mg/kg); stable for >= 2 weeks prior to enrollment",
      sep = " "
    ),
    co_medication = paste(
      "Antiretroviral therapy stable >= 4 weeks in HIV-infected cohorts:",
      "PI/r (n = 12: 5 atazanavir/ritonavir, 5 darunavir/ritonavir,",
      "2 lopinavir/ritonavir); EFV (n = 3: efavirenz)",
      sep = " "
    ),
    regions = "United States (IMPAACT P1080 multicenter clinical sites)",
    sampling = paste(
      "Single steady-state PK visit with witnessed dose; plasma drawn at",
      "pre-dose and 2, 4, 6, 12, and 24 h post-dose (181 concentrations;",
      "2 missed 24 h samples and 3 took next dose before 24 h draw).",
      "LC-ESI-MS assay linear over 1-320 ng/mL for sertraline and",
      "N-desmethylsertraline.",
      sep = " "
    ),
    notes = paste(
      "Demographics from Hanan 2019 Abstract, Results, and Table 1. The",
      "N-desmethylsertraline/sertraline AUC0-24 ratio was also screened as",
      "a covariate on CL/F and V/F and not retained (Discussion). CYP2C19",
      "genotype was not determined.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Structural PK parameters -- Hanan 2019 Table 3, 'Final model' column.
    # Fitted in NONMEM 7.4 (ADVAN2 TRANS2, FOCE with interaction) at steady
    # state. CL/F is scaled per kg^0.75 (unnormalised ALWT^0.75) and V/F
    # per kg (WT); ka uses the elimination-anchored form ka = kel + theta3
    # to prevent flip-flop kinetics.
    # =====================================================================
    lcl <- log(4.35)
    label("Apparent oral clearance per kg^0.75 at age 21.8 years (L/h/kg^0.75)") # Hanan 2019 Table 3 final model: theta1 = 4.35 L/hr/kg^0.75 (10.6% SE); base model theta1 = 4.77 (12% SE)
    lvc <- log(44.6)
    label("Apparent central volume of distribution per kg (L/kg)") # Hanan 2019 Table 3 final model: theta2 = 44.6 L/kg (10.3% SE); base model theta2 = 53.8 (20.1% SE)
    lka_excess <- log(0.42)
    label("Excess first-order absorption rate constant above kel (1/h)") # Hanan 2019 Table 3 final model: 'k + theta3', theta3 = 0.42 1/h (14.7% SE); base model ka = 0.45 (16.2% SE)

    # =====================================================================
    # Allometric exponents -- Hanan 2019 Table 3 equations
    # CL/F = theta1 * ALWT^0.75 * exp(eta1) * (Age/21.8)^theta4
    # V/F  = theta2 * WT
    # =====================================================================
    cov_wt_cl <- fixed(0.75)
    label("Allometric body-weight exponent on CL/F (unitless)") # Hanan 2019 Table 3: ALWT^0.75 on CL/F
    cov_wt_vc <- fixed(1)
    label("Allometric body-weight exponent on V/F (unitless)") # Hanan 2019 Table 3: linear WT scaling on V/F

    # =====================================================================
    # Age power exponent on CL/F -- Hanan 2019 Table 3 final model equation
    # includes ((Age/21.8)^theta4) (dOFV = -8.053 vs base model, p < 0.01),
    # but the numerical estimate of theta4 is not printed anywhere in the
    # article and no supplement exists. Held at 0 as a placeholder so the
    # published covariate structure is preserved and exact at AGE = 21.8 y.
    # =====================================================================
    cov_age_cl <- fixed(0)
    label("Power exponent of age on CL/F; unreported in source, placeholder (unitless)") # Hanan 2019 Table 3 final model '((Age/21.8)exp(theta4))': theta4 value not reported anywhere in source

    # =====================================================================
    # Inter-individual variability -- Hanan 2019 Table 3 declares exp(eta1)
    # on CL/F ('eta1, inter-individual variability on clearance'), but the
    # variance omega^2 (or %CV) is not reported for either base or final
    # model. Held at 0 as a placeholder; does NOT imply zero BSV in the
    # underlying cohort.
    # =====================================================================
    etalcl ~ fixed(0) # Hanan 2019 Table 3: eta1 on CL/F declared in equation and footnote, variance magnitude unreported in source

    # =====================================================================
    # Residual unexplained variability -- Hanan 2019 Materials and Methods
    # states 'A combined (additive and proportional) residual error model
    # was used', but neither magnitude is reported. Both are held at 0 as
    # placeholders.
    # =====================================================================
    propSd <- fixed(0)
    label("Proportional residual error; unreported in source, placeholder (fraction)") # Hanan 2019 Materials and Methods: combined residual error model stated, proportional magnitude unreported
    addSd <- fixed(0)
    label("Additive residual error; unreported in source, placeholder (ng/mL)") # Hanan 2019 Materials and Methods: combined residual error model stated, additive magnitude unreported
  })

  model({
    # Individual PK parameters (Hanan 2019 Table 3, Final model)
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl * (AGE / 21.8)^cov_age_cl
    vc <- exp(lvc) * WT^cov_wt_vc

    # Micro-constant and elimination-anchored absorption rate (ka = k + theta3)
    kel <- cl / vc
    ka_excess <- exp(lka_excess)
    ka <- kel + ka_excess

    # One-compartment oral absorption and linear elimination (NONMEM ADVAN2 TRANS2)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose is in mg and vc is in L, so central/vc is mg/L; multiply by 1000
    # to match the paper's ng/mL concentration scale (Methods, Table 2, Fig. 1).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
