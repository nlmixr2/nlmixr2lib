Li_2025a_proteinC <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous human protein C",
    "concentrate (Ceprotin) in patients with severe congenital or severe",
    "acquired protein C deficiency (Li 2025). Plasma protein C activity is",
    "described by a central compartment that receives the IV dose and a",
    "constant endogenous protein C production rate and is cleared linearly,",
    "with fixed allometric weight scaling of CL and V (reference 70 kg),",
    "power age effects on V and on endogenous production (reference",
    "4.1 years), and fractional effects of congenital versus acquired",
    "deficiency on CL and on endogenous production."
  )
  reference <- paste(
    "Li Z, Sorribes IC, Schneider J, Taylor A.",
    "Evaluation of pharmacokinetics of intravenous protein C concentrate in",
    "protein C deficiency: implications for treatment initiation and",
    "maintenance. Res Pract Thromb Haemost. 2025;9(3):102859.",
    "doi:10.1016/j.rpth.2025.102859"
  )
  vignette <- "Li_2025a_proteinC"
  units <- list(
    time = "h",
    dosing = "IU",
    concentration = "IU/dL"
  )

  compartmentData <- list(
    central = list(
      analyte = "protein C",
      units = "IU",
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
        "Allometric scaling with fixed exponents 0.75 on CL and 1 on V,",
        "reference 70 kg (Table 4 footnote; Supplementary Methods formulas)."
      ),
      source_name = "BWT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on V (exponent -0.112) and on the endogenous",
        "production rate (exponent 0.589), reference age 4.1 years",
        "(Table 4 footnote; Supplementary Methods formulas). Must be strictly",
        "positive: AGE = 0 makes the V term infinite."
      ),
      source_name = "AGE"
    ),
    DIS_PROTEIN_C_DEFICIENCY_CONGENITAL = list(
      description = paste(
        "Severe congenital protein C deficiency indicator (1 = severe",
        "congenital, 0 = severe acquired protein C deficiency)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (severe acquired protein C deficiency, SAPCD)",
      notes = paste(
        "Table 4 footnote: effects of SCPCD indication are fractional changes",
        "relative to the SAPCD reference; Supplementary Methods formulas apply",
        "them as (1 - {0 if acquired; 0.575 if congenital}) on CL and",
        "(1 - {0 if acquired; 0.967 if congenital}) on endogenous production,",
        "i.e. (1 + effect * indicator) with the negative estimates of Table 4."
      ),
      source_name = "Indication (SCPCD vs SAPCD)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 58L,
    n_studies = 4L,
    n_observations = 417L,
    age_range = "0.197-30.1 years (study medians 1.70-15.8 years)",
    weight_range = "5.00-90.0 kg (study medians 10.0-45.7 kg)",
    sex_female_pct = 45.1,
    disease_state = paste(
      "Severe congenital protein C deficiency (SCPCD; studies 1 and 2,",
      "19 asymptomatic patients, homozygous or compound heterozygous) or",
      "severe acquired protein C deficiency (SAPCD; studies 3 and 4,",
      "symptomatic children with sepsis-associated purpura fulminans or",
      "meningococcal septic shock; 39 patients who received protein C",
      "concentrate)."
    ),
    dose_range = paste(
      "IV protein C concentrate: 80 IU/kg single dose (SCPCD studies 1-2);",
      "100 IU/kg initial then 100 IU/kg every 6 h for 72 h and twice daily",
      "for 4 days (study 3); 50, 100 or 150 IU/kg every 6 h on days 1-3 and",
      "every 12 h on days 4-7 (study 4)."
    ),
    regions = "International (four prospective trials, 1996-2005)",
    notes = paste(
      "Baseline demographics by study in Table 3; dosing and sampling in",
      "Supplementary Table 1. Protein C activity by chromogenic assay where",
      "both chromogenic and anticoagulant assays were available. Placebo",
      "patients (3 in study 3, 10 in study 4) were excluded. Female",
      "percentage computed from Table 3 (39 male of 71 listed, including",
      "the placebo patients)."
    )
  )

  ini({
    lcl <- log(7.14)
    label("Clearance for a 70 kg patient with severe acquired protein C deficiency (dL/h)") # Table 4: CL 7.14 dL/h (RSE 6.76%)
    lvc <- log(60.7)
    label("Volume of distribution for a 70 kg, 4.1-year-old patient (dL)") # Table 4: Vd 60.7 dL (RSE 5.07%)
    lksyn <- log(203)
    label("Endogenous protein C production rate at 4.1 years, acquired deficiency (IU/h)") # Table 4: ENDO 203 IU/h (RSE 11.1%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Table 4 footnote: fixed exponent 0.75, reference 70 kg
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)") # Table 4 footnote: fixed exponent 1, reference 70 kg
    cov_age_vc <- -0.112
    label("Power exponent of age on V (unitless)") # Table 4: Effect of age on Vd -0.112 (RSE 32.8%); reference age 4.1 y
    cov_age_ksyn <- 0.589
    label("Power exponent of age on endogenous production (unitless)") # Table 4: Effect of age on ENDO 0.589 (RSE 12.7%); reference age 4.1 y
    cov_dis_protein_c_deficiency_congenital_cl <- -0.575
    label("Fractional change in CL for congenital vs acquired deficiency (fraction)") # Table 4: Effect of SCPCD indication on CL -0.575 (RSE 14.8%)
    cov_dis_protein_c_deficiency_congenital_ksyn <- -0.967
    label("Fractional change in endogenous production for congenital vs acquired deficiency (fraction)") # Table 4: Effect of SCPCD indication on ENDO -0.967 (RSE 1.5%)

    etalcl ~ 0.0992 # Table 4: IIV variance on CL 0.0992 (footnote CV 31.5%)
    etalvc ~ 0.0505 # Table 4: IIV variance on Vd 0.0505 (footnote CV 22.5%)
    etalksyn ~ 0.103 # Table 4: IIV variance on ENDO 0.103 (footnote CV 32.1%)

    propSd <- 0.185
    label("Proportional residual error (fraction)") # Table 4: Proportional residual error CV 0.185 (RSE 3.14%)
    addSd <- fixed(2.5)
    label("Additive residual error (IU/dL)") # Table 4: Additive residual error SD 2.5 IU/dL (fixed)
  })

  model({
    # Individual parameters (Supplementary Methods, 'Formulas for the final
    # population pharmacokinetics model')
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_dis_protein_c_deficiency_congenital_cl * DIS_PROTEIN_C_DEFICIENCY_CONGENITAL)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 4.1)^cov_age_vc
    ksyn <- exp(lksyn + etalksyn) * (AGE / 4.1)^cov_age_ksyn *
      (1 + cov_dis_protein_c_deficiency_congenital_ksyn * DIS_PROTEIN_C_DEFICIENCY_CONGENITAL)

    kel <- cl / vc

    # Supplementary Figure 1: IV dose and a constant endogenous source into
    # the central compartment, first-order elimination (CL). The central
    # compartment starts at 0, as in the paper's simulated profiles
    # (Figure 3A); the endogenous steady state it approaches is ksyn / cl.
    d/dt(central) <- ksyn - kel * central

    # Protein C activity in IU/dL (central in IU, vc in dL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
