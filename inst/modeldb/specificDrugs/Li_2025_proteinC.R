Li_2025_proteinC <- function() {
  description <- paste(
    "One-compartment population PK model for subcutaneous human protein C",
    "concentrate (Ceprotin) in patients with severe protein C deficiency",
    "(Li 2025). A zero-order input of duration D into a subcutaneous depot",
    "is followed by first-order absorption into the central compartment,",
    "which also receives a constant endogenous protein C production rate",
    "and is cleared linearly. Disposition, endogenous production, IIV and",
    "residual error are fixed from the authors' intravenous popPK model",
    "(allometric weight scaling of CL and V, power age effects on V and",
    "on endogenous production, and fractional effects of congenital versus",
    "acquired deficiency on CL and production); only ka, F and D were",
    "estimated from the subcutaneous data."
  )
  reference <- paste(
    "Li Z, Sorribes IC, Schneider J, Taylor A.",
    "Pharmacokinetic Evidence Supporting Subcutaneous Use of Protein C",
    "Concentrate in Patients with Protein C Deficiency.",
    "TH Open. 2025;9. doi:10.1055/a-2731-5372.",
    "Fixed disposition parameters from: Li Z, Sorribes IC, Schneider J,",
    "Taylor A. Evaluation of pharmacokinetics of intravenous protein C",
    "concentrate in protein C deficiency: implications for treatment",
    "initiation and maintenance. Res Pract Thromb Haemost 2025;9(3):102859."
  )
  vignette <- "Li_2025_proteinC"
  units <- list(
    time = "h",
    dosing = "IU",
    concentration = "IU/dL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "protein C",
      units = "IU",
      specimen = "administration site",
      verified = TRUE
    ),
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
        "reference 70 kg (Table 3 footnote)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on V (exponent -0.112) and on the endogenous",
        "production rate (exponent 0.589), reference age 4.1 years",
        "(Table 3 footnote). Must be strictly positive: AGE = 0 makes the",
        "V term infinite. The authors imputed an age of 1 day for neonates",
        "whose age was not reported (Supplementary Methods)."
      ),
      source_name = "AGE"
    ),
    DIS_PROTEIN_C_CONGENITAL = list(
      description = paste(
        "Severe congenital protein C deficiency indicator (1 = severe",
        "congenital, 0 = severe acquired protein C deficiency)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (severe acquired protein C deficiency, SAPCD)",
      notes = paste(
        "Table 3: effects of SCPCD indication are fractional changes",
        "relative to the SAPCD reference, applied as (1 + effect * indicator).",
        "All 13 patients in the subcutaneous dataset had SCPCD; the effects",
        "were estimated in the intravenous model (58 patients with SCPCD or",
        "SAPCD) and fixed here."
      ),
      source_name = "SCPCD indication"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 6L,
    n_observations = 86L,
    age_range = "0.003-18.0 years (median 0.169)",
    weight_range = "mean 10.3 kg (SD 15.6); 1.64-60 kg across sources",
    sex_female_pct = 53.8,
    disease_state = paste(
      "Symptomatic severe congenital protein C deficiency (SCPCD), all 13",
      "patients. Mean baseline protein C activity 22.8 IU/dL (SD 22.1)."
    ),
    dose_range = paste(
      "Subcutaneous protein C concentrate as reported in six published case",
      "reports / case series (Boey 2016, de Kort 2011, Minford 2014,",
      "Olivieri 2009, Piccini 2014, Sanz-Rodriguez 1999)."
    ),
    notes = paste(
      "Subcutaneous data extracted from the literature (Table 2) with",
      "imputations listed in the Supplementary Methods. The disposition model",
      "was developed on intravenous data from four prospective studies of",
      "SCPCD or severe acquired protein C deficiency (58 patients; Li 2025",
      "Res Pract Thromb Haemost) and fixed. Simulations in the paper used a",
      "fixed 10% CV IIV on the subcutaneous absorption parameters."
    )
  )

  ini({
    # Disposition and endogenous production: fixed from the intravenous popPK
    # model (Table 3 footnote a: 'Fixed values were derived from the
    # intravenous population pharmacokinetic model').
    lcl <- fixed(log(7.14))
    label("Clearance for a 70 kg patient with severe acquired protein C deficiency (dL/h)") # Table 3: Clearance 7.14 dL/h (fixed)
    lvc <- fixed(log(60.7))
    label("Volume of distribution for a 70 kg, 4.1-year-old patient (dL)") # Table 3: Volume of distribution 60.7 dL (fixed)
    lksyn <- fixed(log(203))
    label("Endogenous protein C production rate at 4.1 years, acquired deficiency (IU/h)") # Table 3: Rate of endogenous protein C production 203 IU/h (fixed)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Table 3 footnote: fixed exponent 0.75, reference 70 kg
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)") # Table 3 footnote: fixed exponent 1, reference 70 kg
    cov_age_vc <- fixed(-0.112)
    label("Power exponent of age on V (unitless)") # Table 3: Effect of age on volume of distribution -0.112 (fixed); reference age 4.1 y
    cov_age_ksyn <- fixed(0.589)
    label("Power exponent of age on endogenous production (unitless)") # Table 3: Effect of age on the rate of endogenous protein C production 0.589 (fixed); reference age 4.1 y
    cov_dis_protein_c_congenital_cl <- fixed(-0.575)
    label("Fractional change in CL for congenital vs acquired deficiency (fraction)") # Table 3: Effect of SCPCD indication on clearance -0.575 (fixed)
    cov_dis_protein_c_congenital_ksyn <- fixed(-0.967)
    label("Fractional change in endogenous production for congenital vs acquired deficiency (fraction)") # Table 3: Effect of SCPCD indication on rate of endogenous protein C production -0.967 (fixed)

    # Subcutaneous absorption: estimated from the 13-patient SC dataset.
    lka <- log(0.0379)
    label("First-order absorption rate constant from the SC depot (1/h)") # Table 3: First-order absorption rate constant 0.0379 1/h (RSE 4.26%)
    lfdepot <- log(0.79)
    label("Subcutaneous bioavailability (fraction)") # Table 3: Bioavailability 0.79 (RSE 5.37%)
    ld1 <- log(4.49)
    label("Duration of zero-order input into the SC depot (h)") # Table 3: Duration of administration 4.49 h (RSE 20.3%)

    # IIV: log-normal variances fixed from the intravenous model.
    etalcl ~ fixed(0.0992) # Table 3: IIV variance on clearance 0.0992 (approx. CV 31.5%)
    etalvc ~ fixed(0.0505) # Table 3: IIV variance on volume of distribution 0.0505 (approx. CV 22.5%)
    etalksyn ~ fixed(0.103) # Table 3: IIV variance on endogenous production 0.103 (approx. CV 32.1%)
    # No IIV was estimated on the SC absorption parameters. The paper's
    # simulations added a fixed 10% CV (Methods, Simulations); encoded here as
    # log(1 + 0.1^2) on ka, F and D. Set to zero to recover the fitted model.
    etalka ~ fixed(0.00995) # Methods 'Simulations': 10% CV IIV on SC absorption parameters, log(1 + 0.1^2)
    etalfdepot ~ fixed(0.00995) # Methods 'Simulations': 10% CV IIV on SC absorption parameters, log(1 + 0.1^2)
    etald1 ~ fixed(0.00995) # Methods 'Simulations': 10% CV IIV on SC absorption parameters, log(1 + 0.1^2)

    # Residual error: fixed from the intravenous model.
    propSd <- fixed(0.185)
    label("Proportional residual error (fraction)") # Table 3: Proportional error CV 0.185 (fixed)
    addSd <- fixed(2.5)
    label("Additive residual error (IU/dL)") # Table 3: Additive error SD 2.5 IU/dL (fixed)
  })

  model({
    # Individual parameters (Table 3 and footnotes)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_dis_protein_c_congenital_cl * DIS_PROTEIN_C_CONGENITAL)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 4.1)^cov_age_vc
    ksyn <- exp(lksyn + etalksyn) * (AGE / 4.1)^cov_age_ksyn *
      (1 + cov_dis_protein_c_congenital_ksyn * DIS_PROTEIN_C_CONGENITAL)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)
    d1 <- exp(ld1 + etald1)

    kel <- cl / vc

    # Supplementary Fig. S1: dose -> (zero-order, duration D) -> SC site ->
    # (KA) -> central (Vd), with a constant endogenous source into central
    # and first-order elimination (CL). The central compartment starts at 0
    # (the paper's simulated profiles start at 0 IU/dL at t = 0).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ksyn + ka * depot - kel * central

    f(depot) <- fdepot
    dur(depot) <- d1

    # Protein C activity in IU/dL (central in IU, vc in dL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
