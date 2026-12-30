Salinger_2010_busulfan <- function() {
  description <- "One-compartment IV popPK model for once-daily intravenous busulfan (3-h infusion) in adult hematopoietic cell transplant recipients, with clearance and volume proportional to adjusted ideal body weight (AIBW-normalized dosing), correlated lognormal IIV on CL and V, and combined additive + proportional residual error (Salinger 2010)."
  reference <- paste(
    "Salinger DH, Vicini P, Blough DK, O'Donnell PV, Pawlikowski MA, McCune JS.",
    "Development of a population pharmacokinetics-based sampling schedule to",
    "target daily intravenous busulfan for outpatient clinic administration.",
    "J Clin Pharmacol. 2010;50(11):1292-1300.",
    "doi:10.1177/0091270009357430.",
    sep = " "
  )
  vignette <- "Salinger_2010_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    ABW = list(
      description = "Adjusted ideal body weight (AIBW), the busulfan dosing weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Salinger 2010 Methods (Patient Population): AIBW = IBW + 0.25 * (actual weight - IBW)",
        "when actual weight exceeds IBW, and actual body weight otherwise; IBW = 50 kg (male)",
        "or 45.5 kg (female) + 2.3 kg per inch of height over 5 feet. The interpolation",
        "factor is 0.25, not the 0.4 of the register's general description. The final",
        "model used AIBW-normalized dosing (dose / AIBW, in mg/kg) with CL and V",
        "estimated per kg; this is encoded as CL and V directly proportional to AIBW,",
        "which gives identical concentrations. Cohort AIBW 72 +/- 12 kg (range 45-104).",
        "Time-fixed."
      ),
      source_name = "AIBW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37,
    n_studies = 1,
    age_range = "19-66 years",
    age_mean = "47 years (SD 12)",
    weight_range = "45-171 kg (actual body weight); 45-104 kg (AIBW)",
    weight_mean = "86 kg (SD 25) actual body weight; 72 kg (SD 12) AIBW",
    sex_female_pct = 43.2,
    disease_state = "Adults with hematologic diseases or malignancies receiving targeted once-daily IV busulfan as part of myeloablative conditioning for hematopoietic cell transplantation (35 busulfan/fludarabine + thymoglobulin, 1 busulfan/cyclophosphamide, 1 busulfan/melphalan).",
    dose_range = "Once-daily 3-h IV infusion. First dose 3.2 mg/kg (n = 25) or 4.0 mg/kg (n = 12) of AIBW; doses 2-4 individually targeted by therapeutic drug monitoring to a physician-specified Css.",
    regions = "United States (Fred Hutchinson Cancer Research Center / Seattle Cancer Care Alliance, Seattle, WA)",
    notes = "Salinger 2010 Methods and Results (Patient Population). 21 male / 16 female. Plasma sampled after doses 1, 2 and 3 at 3 (end of infusion), 3.25, 4.5, 6, 8, 11 and 24 h after the start of infusion (21 samples per patient); GC-MS assay, range 25-4500 ng/mL. Fitted in NONMEM and SPK; no covariate analysis beyond AIBW-normalized dosing."
  )

  ini({
    # Table I reports CL and V per kg of AIBW because the final model used
    # AIBW-normalized dosing (dose / AIBW).
    lcl <- log(0.179) ; label("Clearance per kg AIBW (L/h/kg)")              # Salinger 2010 Table I (CL 0.179 L/h/kg, SE 3.3%)
    lvc <- log(0.723) ; label("Volume of distribution per kg AIBW (L/kg)")   # Salinger 2010 Table I (Vd 0.723 L/kg, SE 2.7%)

    # Table I between-subject variability: CL 19.7%, Vd 15.6% (lognormal, full
    # covariance matrix per Methods), correlation of Vd and CL 0.78. Converted
    # with omega^2 = log(CV^2 + 1): CL 0.038075, Vd 0.024045; covariance
    # 0.78 * sqrt(0.038075 * 0.024045) = 0.023601.
    etalcl + etalvc ~ c(0.038075, 0.023601, 0.024045) # Salinger 2010 Table I (BSV 19.7% and 15.6%, r = 0.78)

    propSd <- 0.086 ; label("Proportional residual error (fraction)") # Salinger 2010 Table I (proportional error 8.6%)
    # Table I prints the additive error as 0.0571 umol/L; converted to mg/L
    # with the busulfan molecular weight 246.30 g/mol (the paper's own
    # Css-to-AUC conversion, 900 ng/mL = 5260 uM*min over 24 h, implies
    # 246.4 g/mol): 0.0571 * 0.24630 = 0.014064 mg/L.
    addSd <- 0.014064 ; label("Additive residual error (mg/L)") # Salinger 2010 Table I (additive error 0.0571 umol/L)
  })

  model({
    # CL and V scale linearly with AIBW (the paper's AIBW-normalized dosing).
    cl <- exp(lcl + etalcl) * ABW
    vc <- exp(lvc + etalvc) * ABW

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
