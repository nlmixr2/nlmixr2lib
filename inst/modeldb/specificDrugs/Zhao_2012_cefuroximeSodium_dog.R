Zhao_2012_cefuroximeSodium_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Three-compartment population PK model for",
    "cefuroxime given as cefuroxime sodium by 30-min intravenous infusion",
    "(20, 40 or 80 mg/kg as cefuroxime) to 18 healthy beagle dogs, fitted in",
    "NONMEM 7.1 (FOCE) separately from the cefuroxime lysine arm of the same",
    "crossover study. Log-normal between-dog variability on CL, V1, Q2, V2 and V3;",
    "combined proportional plus additive residual error; no covariates retained.",
    "Table 5 prints the units as mL/h, mL and mL/min; the values are encoded as",
    "L/h, L and L/h, the only reading that reproduces the paper's own",
    "noncompartmental Cmax, AUC and half-life (Zhao 2012)",
    sep = " "
  )
  reference <- paste(
    "Zhao Y, Zhang L, Chen J, Gong J, Wang X, Wang Y, Gao Y, Li J, Liu F, Zhong D.",
    "Bioequivalence and population pharmacokinetic modeling of two forms of",
    "antibiotic, cefuroxime lysine and cefuroxime sodium, after intravenous",
    "infusion in beagle dogs. J Biomed Biotechnol. 2012;2012:507294.",
    "doi:10.1155/2012/507294.",
    sep = " "
  )
  vignette <- "Zhao_2012_cefuroxime_dog"

  # Dose is the absolute amount of cefuroxime (mg/kg x body weight); there is no
  # weight term in the final model, so the per-kg dose must be multiplied by
  # the dog's weight in the event table. Time is in hours from the start of the
  # 30-min infusion (the paper reports sampling times relative to the end of
  # infusion). mg / L = mg/L, the ug/mL of the UPLC-MS/MS assay.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "cefuroxime", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefuroxime", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "cefuroxime", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened as a fixed-effect covariate in NONMEM (Methods 2.4.3: 'with the",
        "fixed factors of dose, age, body weight, and gender as covariates') but",
        "Table 5, the final model, carries no covariate effect. Range 10.40-14.25 kg",
        "(Methods 2.1). Needed only to convert the mg/kg dose to mg.",
        sep = " "
      ),
      source_name = "body weight"
    ),
    AGE = list(
      description = "Age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened (Methods 2.4.3) but not in the final model (Table 5). Range 9-14",
        "months (Methods 2.1).",
        sep = " "
      ),
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened (Methods 2.4.3); Discussion: 'the gender as a covariate was not",
        "included in the final model'. Nine male and nine female dogs.",
        sep = " "
      ),
      source_name = "gender"
    ),
    DOSE = list(
      description = "Administered dose level",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened (Methods 2.4.3) but not in the final model; the paper concludes",
        "that cefuroxime PK is linear over 20-80 mg/kg (Results 3.2, Figure 1).",
        sep = " "
      ),
      source_name = "dose"
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 18L,
    n_studies = 1L,
    n_observations = 252L,
    age_range = "9-14 months",
    weight_range = "10.40-14.25 kg",
    sex_female_pct = 50,
    disease_state = "healthy",
    dose_range = paste(
      "20, 40 or 80 mg/kg cefuroxime (as cefuroxime sodium, GlaxoSmithKline) by 30-min",
      "intravenous infusion, single dose; the reference salt; six dogs (3 male, 3 female) per dose",
      "level",
      sep = " "
    ),
    regions = "China (Guangzhou / Shenyang)",
    notes = paste(
      "Randomised two-period crossover with a one-week washout: each dog received",
      "cefuroxime lysine and cefuroxime sodium at the same dose level. Plasma was",
      "sampled at -0.5 (pre-dose), -0.42, -0.33, -0.25, 0 (end of infusion), 0.25,",
      "0.5, 1, 1.5, 2, 4, 6, 8, 10 and 12 h relative to the end of infusion; the",
      "504 samples of the population analysis cover both salts, i.e. 252 per salt.",
      "UPLC-MS/MS, LLOQ 0.01 ug/mL. Demographics in Table 1 (means by dose and",
      "sex).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural parameters. Table 5, 'Cefuroxime sodium', column 'Value'.
    # Table 5 (and the abstract) print the units as CL 'mL/h', V 'mL' and
    # Q 'mL/min'. Those units are impossible for 10-14 kg dogs (a 1.0 mL
    # central volume) and are encoded instead as L/h, L and L/h:
    #   - CL in L/h: Dose / CL = 13 kg x 20 mg/kg / 4.10 L/h = 63.4 mg*h/L,
    #     against the observed AUC0-inf 65.41 mg*h/L (Table 2) and the
    #     noncompartmental CL 0.31-0.34 L/h/kg (x 13 kg = 4.0-4.4 L/h).
    #   - V in L: V1 + V2 = 5.19 L (0.40 L/kg) against the noncompartmental
    #     V of 0.46-0.66 L/kg (Tables 2-3).
    #   - Q in L/h (not mL/min): with Q2 = 38.5 L/h the typical-value solve
    #     gives Cmax 45/90/179 mg/L and t1/2 0.93 h at 20/40/80 mg/kg against
    #     the observed 41.1/84.2/186.9 mg/L and 1.01-1.50 h (Tables 2-3);
    #     reading Q2 as 38.5 mL/min (2.31 L/h) doubles both Cmax (81/162/324)
    #     and t1/2 (2.0 h).
    # The NONMEM run was therefore in mg, L and h with absolute doses.
    # ------------------------------------------------------------------------
    lcl <- log(4.10)
    label("Clearance CL (L/h)")
    # Table 5, row 'Cl (mL/h)' = 4.10 (RSE 18.2%); unit read as L/h, see above

    lvc <- log(1.00)
    label("Central volume V1 (L)")
    # Table 5, row 'V1 (mL)' = 1.00 (RSE 19.1%); unit read as L

    lq <- log(38.5)
    label("Intercompartmental clearance to peripheral1, Q2 (L/h)")
    # Table 5, row 'Q2 (mL/min)' = 38.5 (RSE 25.7%); unit read as L/h

    lvp <- log(4.19)
    label("First peripheral volume V2 (L)")
    # Table 5, row 'V2 (mL)' = 4.19 (RSE 9.5%); unit read as L

    lq2 <- log(0.0587)
    label("Intercompartmental clearance to peripheral2, Q3 (L/h)")
    # Table 5, row 'Q3 (mL/min)' = 0.0587 (RSE 29.1%); abstract rounds to 0.06; unit read as L/h

    lvp2 <- log(13.6)
    label("Second (deep) peripheral volume V3 (L)")
    # Table 5, row 'V3 (mL)' = 13.6 (RSE 27.6%); unit read as L

    # ------------------------------------------------------------------------
    # Between-dog variability. Table 5, sodium column headed 'sigma' (printed
    # for CL, V1, Q2, V2 and V3; Q3 shows a dash, i.e. no eta). The scale is
    # not stated. The values are encoded as NONMEM OMEGA diagonal VARIANCES of
    # exponential etas, the quantity NONMEM reports: a 2000-dog simulation at
    # 40 mg/kg gives an AUC CV of 16% under the variance reading against 10%
    # under an SD reading, and the observed AUC0-inf CV across the three dose
    # groups is 13-20% (Table 2). The abstract's 'inter-individual variability
    # ... less than 29.1%' cannot be reconciled with V1 or Q2 under either
    # reading; 29.1% is the largest RSE in Table 5. The V3 entry (0.0029) is
    # the same number as the lysine sigma2 and may be a transcription slip; it
    # is kept as printed.
    # ------------------------------------------------------------------------
    etalcl ~ 0.0173 # Table 5, sodium, row 'Cl', column 'sigma' = 0.0173 (read as omega^2)
    etalvc ~ 0.626 # Table 5, sodium, row 'V1', column 'sigma' = 0.626 (read as omega^2)
    etalq ~ 0.47 # Table 5, sodium, row 'Q2', column 'sigma' = 0.47 (read as omega^2)
    etalvp ~ 0.0056 # Table 5, sodium, row 'V2', column 'sigma' = 0.0056 (read as omega^2)
    etalvp2 ~ 0.0029 # Table 5, sodium, row 'V3', column 'sigma' = 0.0029 (read as omega^2)

    # ------------------------------------------------------------------------
    # Residual error. Table 5, 'Residual variability': sigma1 = 0.0686 with
    # '26.2 (CV%)' and sigma2 = 0.0038 with '0.0619 (SD)'. Both sigmas are
    # NONMEM SIGMA variances: sqrt(0.0686) = 0.262 and sqrt(0.0038) = 0.0616,
    # matching the printed CV and SD, so sigma1 is proportional and sigma2
    # additive (mg/L).
    # ------------------------------------------------------------------------
    propSd <- 0.262
    label("Proportional residual SD (fraction)")
    # Table 5, row 'sigma1' = 0.0686 variance, printed as 26.2 CV%

    addSd <- 0.0619
    label("Additive residual SD (mg/L)")
    # Table 5, row 'sigma2' = 0.0038 variance, printed as 0.0619 SD
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2 + etalvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Three-compartment mammillary model with elimination from central
    # (Results 3.3, 'A 3-compartment open model'); dosing is a 30-min zero-order
    # infusion into central.
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
