FDA_2022_selpercatinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral selpercatinib (RETEVMO,",
    "a selective RET kinase inhibitor) in patients aged 12 years and older",
    "with RET-altered advanced solid tumors (N = 844 patients, 8205",
    "concentrations pooled from LIBRETTO-001, data cut-off 15 June 2021,",
    "and the China study J2G-GH-JZJK, data to 12 April 2021). Sponsor",
    "(Eli Lilly / Loxo Oncology) model cupallo11u21 as printed in the FDA",
    "multi-disciplinary review of NDA 213246 SUPPL-8 (tissue-agnostic RET",
    "fusion-positive solid tumors, 2022). Absorption is sequential",
    "zero-order (Dur = 1.1 h) into a gut depot then first-order",
    "(ka = 1.42 1/h); typical apparent values are CL/F = 6.03 L/h,",
    "Vc/F = 102 L, Q/F = 30.5 L/h and Vp/F = 93.5 L. CL/F falls linearly",
    "with the administered dose (-0.3% per mg, centred on 160 mg); Asian",
    "race raises relative bioavailability by 18.4%; body weight enters",
    "allometrically (fixed 0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F,",
    "reference 70 kg). IIV on CL/F, Vc/F, ka and Dur; combined",
    "proportional (25.9%) plus additive (54.5 ng/mL) residual error.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. NDA/BLA Multi-disciplinary Review and Evaluation:",
    "NDA 213246 SUPPL-8, Retevmo (selpercatinib) capsules, for adult",
    "patients with locally advanced or metastatic RET fusion-positive",
    "solid tumors. Review (Reference ID 5048789); decision date",
    "2022-09-21. Section 19.4.1 'Population PK Analysis', Table 19-3.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/213246Orig1s008.pdf.",
    "Covariate-function forms (70 kg allometric reference with fixed",
    "exponents; linear dose effect on CL/F centred on 160 mg) as stated",
    "for the same sponsor model lineage in: Liu D, van der Walt JS.",
    "Population Pharmacokinetics Modeling of Selpercatinib to Support",
    "Posology in Pediatric Patients With RET-Altered Metastatic Thyroid",
    "Cancer or Solid Tumors. CPT Pharmacometrics Syst Pharmacol.",
    "2025;14(11):1848-1856. doi:10.1002/psp4.70042.",
    sep = " "
  )
  vignette <- "FDA_2022_selpercatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "selpercatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "selpercatinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "selpercatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline, time-fixed. Analysis population median 66.7 kg (range",
        "26.8-179.4), mean 70.5 (SD 19.4) (FDA review Table 18-1, Overall",
        "column). The review states only that the model carries",
        "'allometric body weight scaling'; it prints neither the exponents",
        "nor the reference weight. The 70 kg reference and the fixed",
        "exponents (0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F) are those",
        "stated for the same sponsor model lineage by Liu 2025 (Methods,",
        "'body weight was normalized to 70 kg with exponents fixed at 0.75",
        "(CL/F and Q/F) or 1 (Vc/F and Vp/F)'), which describes its weight",
        "terms as carried over from the earlier adult model."
      ),
      source_name = "Body weight"
    ),
    DOSE = list(
      description = "Administered selpercatinib dose per administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying, per administration (not per day). Dose levels in the",
        "analysis: 20, 40, 60, 80, 120, 160, 200 and 240 mg (FDA review",
        "Table 19-2, 'Subject nonspecific categorical covariates'), 75.5% of",
        "subjects at 160 mg. Table 19-3 prints the effect as '-0.3%' per mg",
        "on CL/F without the covariate function; the linear form",
        "(1 + theta * (DOSE - 160)) centred on the 160 mg twice-daily dose",
        "is the one Liu 2025 prints for the same sponsor model lineage",
        "(Table 2 covariate functions; Table S2 footnote 'Effect of dose is",
        "relative to a 160 mg dose'). Keep DOSE within the studied",
        "20-240 mg range: the linear multiplier reaches zero at about 493 mg."
      ),
      source_name = "Dose"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "1 = Asian (including the Japanese and Chinese subgroups), 0 = other.",
        "Analysis population: 260/844 Asian (30.8%), including all 77",
        "J2G-GH-JZJK subjects (FDA review Table 19-2). Effect on relative",
        "bioavailability: Table 19-3 'Effect of Asian race on Frel (%)'",
        "= 18.4%, i.e. Frel = 1.184 for Asian subjects."
      ),
      source_name = "Asian ethnicity"
    )
  )

  covariatesDataExcluded <- list(
    TUMTP_NSCLC = list(
      description = "RET fusion-positive non-small-cell lung cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = paste(
        "Tumor type (RET-mutant MTC, RET fusion NSCLC, Other) was the one",
        "new static covariate tested in this update and 'was not found to be",
        "a significant covariate to any of the tested PK parameters' (FDA",
        "review Section 19.4.1.2). 374/844 subjects (44.3%)."
      ),
      source_name = "Tumor type"
    ),
    TUMTP_MTC = list(
      description = "RET-mutant medullary thyroid cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Screened and not retained (see TUMTP_NSCLC). 334/844 subjects (39.6%).",
      source_name = "Tumor type"
    ),
    TUMTP_OTHER = list(
      description = "Other tumor type indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = paste(
        "Screened and not retained (see TUMTP_NSCLC). 136/844 subjects",
        "(16.1%), of whom 37 had tissue-agnostic RET fusion-positive tumors",
        "(Table 19-2 footnote b)."
      ),
      source_name = "Tumor type"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 844,
    n_observations = 8205,
    n_studies = 2,
    studies = paste(
      "LIBRETTO-001 (LOXO-RET-17001, NCT03157128), phase 1/2, N = 767,",
      "data cut-off 15 June 2021; J2G-GH-JZJK (China), N = 77, data",
      "available up to 12 April 2021.",
      sep = " "
    ),
    age_range = "15-92 years (median 58.0); no patients under 12 years",
    weight_range = "26.8-179.4 kg (median 66.7)",
    sex_female_pct = 48.3,
    race_ethnicity = paste(
      "Caucasian 61.6%, Asian 30.8% (Japanese 9.1%, Chinese 9.1%), Black",
      "or African American 3.0%, other 3.7%, American Indian/Alaska Native",
      "0.2%, Native Hawaiian or Other Pacific Islander 0.1%, missing 0.6%.",
      sep = " "
    ),
    disease_state = paste(
      "Advanced or metastatic RET-altered solid tumors: RET-mutant",
      "medullary thyroid cancer 39.6%, RET fusion-positive NSCLC 44.3%,",
      "other 16.1% (including 37 tissue-agnostic RET fusion-positive",
      "solid tumors).",
      sep = " "
    ),
    dose_range = "Oral selpercatinib 20-240 mg once or twice daily; 160 mg twice daily in 75.5% of subjects.",
    regions = "Multinational (LIBRETTO-001) and China (J2G-GH-JZJK).",
    notes = paste(
      "Sponsor analysis (NONMEM 7.4.3), reviewed and accepted by the FDA",
      "Office of Clinical Pharmacology. 155 post-dose BLQ records (1.85%)",
      "were excluded. Demographics from FDA review Tables 18-1 and 19-2.",
      sep = " "
    )
  )

  ini({
    # FDA review Table 19-3, 'Parameters of the Final Population PK Model
    # (cupallo11u21)', PDF p. 180 (review p. 145), 'Typical Value' column.
    # All disposition parameters are apparent (/F): oral dosing only.
    lcl <- log(6.03); label("Apparent clearance CL/F at 160 mg and 70 kg (L/h)") # Table 19-3 'CL/F (L/h)' 6.03
    lvc <- log(102); label("Apparent central volume Vc/F at 70 kg (L)") # Table 19-3 'Vc/F (L)' 102
    lvp <- log(93.5); label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table 19-3 'Vp/F (L)' 93.5
    lq <- log(30.5); label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table 19-3 'Q/F (L/h)' 30.5

    lka <- log(1.42); label("First-order absorption rate constant (1/h)") # Table 19-3 'ka (1/h)' 1.42
    ld1 <- log(1.1); label("Duration of zero-order absorption into the depot (h)") # Table 19-3 'Dur (h)' 1.1
    lfdepot <- fixed(log(1)); label("Relative bioavailability in non-Asian patients (fraction)") # reference Frel; Table 19-3 'Effect of Asian race on Frel' is relative to it

    # Allometric exponents and 70 kg reference: not printed in the review
    # ('allometric body weight scaling', Section 19.4.1.2); values from
    # Liu 2025 Methods for the same sponsor model lineage.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F and Q/F, reference 70 kg (unitless)") # Liu 2025 Methods 'exponents fixed at 0.75 (CL/F and Q/F)'
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vc/F and Vp/F, reference 70 kg (unitless)") # Liu 2025 Methods 'or 1 (Vc/F and Vp/F)'

    cov_dose_cl <- -0.003; label("Linear effect of dose on CL/F per mg from 160 mg (1/mg)") # Table 19-3 'Effect of dose on CL/F (%/mg)' -0.3%, /100
    cov_race_asian_fdepot <- 0.184; label("Fractional effect of Asian race on relative bioavailability (fraction)") # Table 19-3 'Effect of Asian race on Frel (%)' 18.4%, /100

    # IIV printed as CV%; omega^2 = log(CV^2 + 1).
    etalcl ~ 0.1997 # Table 19-3 CL/F IIV 47.01%: log(0.4701^2 + 1)
    etalvc ~ 0.3805 # Table 19-3 Vc/F IIV 68.04%: log(0.6804^2 + 1)
    etalka ~ 0.4504 # Table 19-3 ka IIV 75.43%: log(0.7543^2 + 1)
    etald1 ~ 0.2822 # Table 19-3 Dur IIV 57.1%: log(0.571^2 + 1)

    propSd <- 0.259; label("Proportional residual error (fraction)") # Table 19-3 'Proportional residual error' 25.9%
    addSd <- 54.5; label("Additive residual error (ng/mL)") # Table 19-3 'Additive residual error SD (ng/mL)' 54.5
  })

  model({
    cl <- exp(lcl + etalcl) * (1 + cov_dose_cl * (DOSE - 160)) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    ka <- exp(lka + etalka)
    d1 <- exp(ld1 + etald1)
    fdepot <- exp(lfdepot) * (1 + cov_race_asian_fdepot * RACE_ASIAN)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Sequential zero-order (into depot over d1) then first-order absorption;
    # dose records need rate = -2 so rxode2 applies dur(depot).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    dur(depot) <- d1

    # mg / L -> ng/mL
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
