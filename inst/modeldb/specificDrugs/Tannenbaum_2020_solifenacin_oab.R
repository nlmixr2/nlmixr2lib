Tannenbaum_2020_solifenacin_oab <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model with first-order",
    "absorption and an absorption lag time for oral solifenacin succinate",
    "suspension in children and adolescents (5 to <18 years) with overactive",
    "bladder (Tannenbaum 2020, LION phase III trial pooled with the GIRAFFE",
    "single-ascending-dose trial). Fat-free mass scales CL/F, V2/F and V3/F",
    "and serum alpha-1-acid glycoprotein scales CL/F and V2/F, all as power",
    "functions with estimated exponents; a relative bioavailability applies",
    "to formulation B of the single-dose trial; combined proportional and",
    "additive residual error with separate magnitudes for the two trials."
  )
  reference <- paste(
    "Tannenbaum S, den Adel M, Krauwinkel W, Meijer J, Hollestein-Havelaar A,",
    "Verheggen F, Newgreen D. Pharmacokinetics of solifenacin in pediatric",
    "populations with overactive bladder or neurogenic detrusor overactivity.",
    "Pharmacol Res Perspect. 2020;8(6):e00684. doi:10.1002/prp2.684.",
    "Parameter estimates are from Table 3A and its footnotes."
  )
  vignette <- "Tannenbaum_2020_solifenacin"
  # Doses are mg of solifenacin free base: every row of Table 4 satisfies
  # (AUC/D) x (CL/F) = 754 = 1000 x 362.5/480.6, the free-base/succinate
  # molecular-weight ratio, so CL/F refers to the free-base dose while AUC/D
  # is per mg of solifenacin succinate. Convert a succinate dose with x 0.7543.
  units <- list(time = "h", dosing = "mg (solifenacin free base)", concentration = "ng/mL")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F, V2/F and V3/F normalised to 24 kg (Table 3A",
        "footnotes a and c). Tannenbaum 2020 cites Janmahasatian 2005 for",
        "fat-free mass but does not print the formula or the reference",
        "value's origin. Baseline value."
      ),
      source_name = "FFM"
    ),
    AAG = list(
      description = "Serum alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F and V2/F normalised to 0.67 g/L. Table 3A",
        "footnote a prints the reference as 'AGP = 67 ng/mL'; the Methods",
        "state the immunoturbidimetric AGP assay range as 20-600 mg/dL, so",
        "the reference is 67 mg/dL = 0.67 g/L (a printed ng/mL would be",
        "five orders of magnitude below the assay range). Measured once, at",
        "the week-12 PK visit."
      ),
      source_name = "AGP"
    ),
    STUDY_GIRAFFE = list(
      description = "Record from the GIRAFFE single-ascending-dose trial (905-CL-075); 1 = GIRAFFE, 0 = LION phase III trial",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (LION trial, 905-CL-076, sparse sampling)",
      notes = paste(
        "Selects the residual-error magnitudes only (Table 3A 'Proportional",
        "(single-dose trial)' and 'Additive (single-dose trial)' rows). It",
        "changes no structural or covariate parameter."
      ),
      source_name = "Trial (LION vs GIRAFFE single-dose trial)"
    ),
    FORM_SOLIFENACIN_B = list(
      description = "Solifenacin suspension formulation B of the GIRAFFE single-dose trial; 1 = formulation B, 0 = formulation A",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (formulation A)",
      notes = paste(
        "Table 3A 'F1' = 1.12 with footnote d 'Bioavailability of",
        "formulation B (single-dose trial) relative to formulation A",
        "(single-dose trial)'. The paper does not describe the two",
        "formulations or state which one the LION trial used; LION records",
        "take the reference value 0 here."
      ),
      source_name = "Formulation (A vs B, single-dose trial)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "solifenacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "solifenacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "solifenacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 95L,
    n_studies = 2L,
    age_range = "5 to <18 years",
    age_mean = "7.6 years (children, n = 73); 14.2 years (adolescents, n = 22)",
    weight_mean = "29.32 kg (children); 55.70 kg (adolescents)",
    sex_female_pct = 64.2,
    race_ethnicity = c(White = 82.1, Black = 4.2, Asian = 9.5, `American Indian or Alaska Native` = 4.2),
    disease_state = "Overactive bladder (OAB), after a urotherapy run-in",
    dose_range = paste(
      "LION: once-daily oral solifenacin succinate suspension titrated",
      "every 3 weeks between weight-adjusted pediatric equivalent doses",
      "PED2.5, PED5, PED7.5 and PED10 (equivalent to 2.5-10 mg in adults);",
      "GIRAFFE: one oral dose three times the PED2.5, PED5 or PED10."
    ),
    regions = "Multinational",
    notes = paste(
      "Demographics are for the 95 LION patients who received solifenacin",
      "(Table 1A); 84 contributed PK (Table 4A). The PK dataset was pooled",
      "with the 42 children and adolescents with OAB of the richly sampled",
      "GIRAFFE single-ascending-dose trial (Methods). LION PK samples:",
      "week 12, pre-dose and 1-3, 4-5, 7-10 h and 2-3 days after the last",
      "dose."
    )
  )

  # Tannenbaum 2020 estimated a separate combined residual-error model for the
  # LION and the GIRAFFE trial; the trial-specific SDs are separate ini()
  # parameters combined inside model() with the STUDY_GIRAFFE indicator,
  # declared here so checkModelConventions() does not read the suffixes as
  # deviant residual-error names.
  paper_specific_residual_sds <- c(
    "propSdLion",
    "addSdLion",
    "propSdGiraffe",
    "addSdGiraffe"
  )

  ini({
    # Structural parameters (Table 3A); typical values for FFM = 24 kg and
    # AGP = 0.67 g/L (footnote a) or FFM = 24 kg (footnote c, V3/F).
    lcl <- log(8.81); label("Apparent clearance CL/F (L/h)") # Table 3A 'CL/F (L h-1)' = 8.81
    lvc <- log(162); label("Apparent central volume V2/F (L)") # Table 3A 'V2/F (L)' = 162
    lka <- log(0.742); label("First-order absorption rate constant ka (1/h)") # Table 3A 'ka (h-1)' = 0.742
    ltlag <- log(0.834); label("Absorption lag time ALAG (h)") # Table 3A 'ALAG (h)' = 0.834
    lq <- log(98.1); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 3A 'Q/F (L h-1)' = 98.1
    lvp <- log(174); label("Apparent peripheral volume V3/F (L)") # Table 3A 'V3/F (L)' = 174
    lfdepot <- log(1.12); label("Bioavailability of single-dose-trial formulation B relative to formulation A (unitless)") # Table 3A 'F1' = 1.12, footnote d

    # Covariate effects (power-model exponents, Table 3A footnote b)
    cov_aag_cl <- -0.649; label("Power exponent of AGP on CL/F (unitless)") # Table 3A 'AGP on CL/F' = -0.649
    cov_ffm_cl <- 0.652; label("Power exponent of FFM on CL/F (unitless)") # Table 3A 'FFM on CL/F' = 0.652
    cov_aag_vc <- -1.06; label("Power exponent of AGP on V2/F (unitless)") # Table 3A 'AGP on V2/F' = -1.06
    cov_ffm_vc <- 1.18; label("Power exponent of FFM on V2/F (unitless)") # Table 3A 'FFM on V2/F' = 1.18
    cov_ffm_vp <- 1.07; label("Power exponent of FFM on V3/F (unitless)") # Table 3A 'FFM on V3/F' = 1.07

    # IIV: Table 3A prints NONMEM OMEGA variances.
    etalcl ~ 0.209 # Table 3A IIV 'CL/F' = 0.209
    etalvc ~ 0.389 # Table 3A IIV 'V2/F' = 0.389
    etalka ~ 0.175 # Table 3A IIV 'ka' = 0.175

    # Residual error: Table 3A prints NONMEM SIGMA variances; nlmixr2 takes
    # SDs, so each is square-rooted.
    propSd_lion <- sqrt(0.0174); label("Proportional residual SD, LION trial (fraction)") # Table 3A 'Proportional' = 0.0174 (variance)
    addSd_lion <- sqrt(1.64); label("Additive residual SD, LION trial (ng/mL)") # Table 3A 'Additive' = 1.64 (variance)
    propSd_giraffe <- sqrt(0.015); label("Proportional residual SD, GIRAFFE single-dose trial (fraction)") # Table 3A 'Proportional (single-dose trial)' = 0.015 (variance)
    addSd_giraffe <- fixed(0); label("Additive residual SD, GIRAFFE single-dose trial (ng/mL)") # Table 3A 'Additive (single-dose trial)' = 0 FIX
  })

  model({
    # Individual parameters (Table 3A; power covariate models, footnote b)
    cl <- exp(lcl + etalcl) * (FFM / 24)^cov_ffm_cl * (AAG / 0.67)^cov_aag_cl
    vc <- exp(lvc + etalvc) * (FFM / 24)^cov_ffm_vc * (AAG / 0.67)^cov_aag_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    q <- exp(lq)
    vp <- exp(lvp) * (FFM / 24)^cov_ffm_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # F1 = 1.12 for formulation B of the single-dose trial (footnote d)
    f(depot) <- exp(lfdepot * FORM_SOLIFENACIN_B)
    alag(depot) <- tlag

    # Dose in mg solifenacin free base, volume in L -> mg/L; x1000 gives ng/mL
    Cc <- 1000 * central / vc

    # Trial-specific combined error
    propSd <- propSd_giraffe * STUDY_GIRAFFE + propSd_lion * (1 - STUDY_GIRAFFE)
    addSd <- addSd_giraffe * STUDY_GIRAFFE + addSd_lion * (1 - STUDY_GIRAFFE)
    Cc ~ add(addSd) + prop(propSd)
  })
}
