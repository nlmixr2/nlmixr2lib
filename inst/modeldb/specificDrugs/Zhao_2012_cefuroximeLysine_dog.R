Zhao_2012_cefuroximeLysine_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Three-compartment population PK model for",
    "cefuroxime given as cefuroxime lysine by 30-min intravenous infusion",
    "(20, 40 or 80 mg/kg as cefuroxime) to 18 healthy beagle dogs, fitted in",
    "NONMEM 7.1 (FOCE) separately from the cefuroxime sodium arm of the same",
    "crossover study. Log-normal between-dog variability on CL, V1 and Q2;",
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
      "20, 40 or 80 mg/kg cefuroxime (as cefuroxime lysine) by 30-min",
      "intravenous infusion, single dose; six dogs (3 male, 3 female) per dose",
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
    # Structural parameters. Table 5, 'Cefuroxime lysine', column 'Value'.
    # Table 5 (and the abstract) print the units as CL 'mL/h', V 'mL' and
    # Q 'mL/min'. Those units are impossible for 10-14 kg dogs (a 1.7 mL
    # central volume) and are encoded instead as L/h, L and L/h:
    #   - CL in L/h: Dose / CL = 13 kg x 20 mg/kg / 3.74 L/h = 69.5 mg*h/L,
    #     against the observed AUC0-inf 66.04 mg*h/L (Table 2) and the
    #     noncompartmental CL 0.31 L/h/kg (x 13 kg = 4.0 L/h).
    #   - V in L: V1 + V2 = 5.28 L (0.41 L/kg) against the noncompartmental
    #     V of 0.41-0.65 L/kg (Tables 2-3).
    #   - Q in L/h (not mL/min): with Q2 = 29.5 L/h the typical-value solve
    #     gives Cmax 44/89/178 mg/L and t1/2 0.97 h at 20/40/80 mg/kg against
    #     the observed 40.4/92.5/175.7 mg/L and 0.90-1.46 h (Tables 2-3);
    #     reading Q2 as 29.5 mL/min (1.77 L/h) doubles both Cmax (77/154/308)
    #     and t1/2 (2.1 h).
    # The NONMEM run was therefore in mg, L and h with absolute doses.
    # ------------------------------------------------------------------------
    lcl <- log(3.74)
    label("Clearance CL (L/h)")
    # Table 5, row 'Cl (mL/h)' = 3.74 (RSE 13.5%); unit read as L/h, see above

    lvc <- log(1.70)
    label("Central volume V1 (L)")
    # Table 5, row 'V1 (mL)' = 1.70 (RSE 6.3%); unit read as L

    lq <- log(29.5)
    label("Intercompartmental clearance to peripheral1, Q2 (L/h)")
    # Table 5, row 'Q2 (mL/min)' = 29.5 (RSE 3.5%); unit read as L/h

    lvp <- log(3.58)
    label("First peripheral volume V2 (L)")
    # Table 5, row 'V2 (mL)' = 3.58 (RSE 14.2%); unit read as L

    lq2 <- log(0.308)
    label("Intercompartmental clearance to peripheral2, Q3 (L/h)")
    # Table 5, row 'Q3 (mL/min)' = 0.308 (RSE 26.4%); abstract rounds to 0.31; unit read as L/h

    lvp2 <- log(158)
    label("Second (deep) peripheral volume V3 (L)")
    # Table 5, row 'V3 (mL)' = 158 (RSE 22.1%); unit read as L

    # ------------------------------------------------------------------------
    # Between-dog variability. Table 5, lysine column headed 'sigma' (the
    # second sigma column is printed only for CL, V1 and Q2; V2, Q3 and V3 show
    # a dash, i.e. no eta). The scale is not stated. The values are encoded as
    # NONMEM OMEGA diagonal VARIANCES of exponential etas, the quantity NONMEM
    # reports: a 2000-dog simulation at 40 mg/kg gives an AUC CV of 21% under
    # the variance reading against 10% under an SD reading, and the observed
    # AUC0-inf CV across the three dose groups is 10-22% (Table 2). The
    # abstract's 'inter-individual variability ... less than 29.1%' cannot be
    # reconciled with V1 or Q2 under either reading; 29.1% is the largest RSE
    # in Table 5.
    # ------------------------------------------------------------------------
    etalcl ~ 0.035 # Table 5, lysine, row 'Cl', column 'sigma' = 0.035 (read as omega^2)
    etalvc ~ 0.881 # Table 5, lysine, row 'V1', column 'sigma' = 0.881 (read as omega^2)
    etalq ~ 1.77 # Table 5, lysine, row 'Q2', column 'sigma' = 1.77 (read as omega^2)

    # ------------------------------------------------------------------------
    # Residual error. Table 5, 'Residual variability': sigma1 = 0.0501 with
    # '22.4 (CV%)' and sigma2 = 0.0029 with '0.0541 (SD)'. Both sigmas are
    # NONMEM SIGMA variances: sqrt(0.0501) = 0.224 and sqrt(0.0029) = 0.0539,
    # matching the printed CV and SD, so sigma1 is proportional and sigma2
    # additive (mg/L).
    # ------------------------------------------------------------------------
    propSd <- 0.224
    label("Proportional residual SD (fraction)")
    # Table 5, row 'sigma1' = 0.0501 variance, printed as 22.4 CV%

    addSd <- 0.0541
    label("Additive residual SD (mg/L)")
    # Table 5, row 'sigma2' = 0.0029 variance, printed as 0.0541 SD
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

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
