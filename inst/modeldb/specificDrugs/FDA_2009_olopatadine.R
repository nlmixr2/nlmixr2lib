FDA_2009_olopatadine <- function() {
  description <- paste(
    "Sponsor's simultaneous parent-and-metabolite one-compartment population PK",
    "model for intranasal olopatadine (PATANASE nasal spray 0.6%) and its two",
    "major plasma metabolites N-desmethylolopatadine (M1) and olopatadine",
    "N-oxide (M3) in pediatric patients aged 2 to <6 years with a history of",
    "allergic rhinitis (Alcon Study C-07-02), from the FDA Office of Clinical",
    "Pharmacology pharmacometric review of NDA 21-861/S-002 (2009, Table 4",
    "Model 1 / Table 5 Run AL17*). First-order absorption and linear",
    "elimination; fixed allometric body-weight scaling on apparent clearances",
    "(WT/70)^0.75 and volumes (WT/70) shared across parent, M1, and M3; fixed",
    "10% metabolic conversion fractions to M1 and M3; shared inter-individual",
    "variability between clearance and volume within each metabolite. Residual",
    "error magnitudes were not printed in the review and are held fixed at 0."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Xu Y, Zhu H, Wang Y, Roy P). Clinical Pharmacology Review and Appendix",
    "4.1 Office of Clinical Pharmacology: Pharmacometric Review,",
    "NDA 21-861/S-002 (PATANASE / olopatadine hydrochloride nasal spray 0.6%;",
    "Alcon Inc.), pediatric supplement submitted 2009-06-01, signed",
    "2009-11-05 (posted under Drugs@FDA NDA021861, original approval",
    "2008-04-15). Sponsor population PK analysis of Study C-07-02, Section",
    "3.1, Table 4 (Model 1, pp. 28-29) and Table 5 (Run AL17*, p. 31).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21861%20patanase%20clinpharm%20both.pdf"
  )
  vignette <- "FDA_2009_olopatadine"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight, scaled to a 70 kg adult reference.",
        "Applied with fixed allometric exponents of 0.75 on apparent",
        "clearance and 1.0 on apparent central volume for olopatadine,",
        "M1, and M3 (Table 4 Model 1, pp. 28-29). Study C-07-02 median",
        "17 kg (5th-95th percentile 12-23 kg; Table 10, correcting",
        "transposed Age and Body weight row labels)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested both as a continuous covariate and as a binary age group",
        "(Group 1: 2-3 years, n = 37; Group 2: 4-5 years, n = 29) on CL",
        "and V of olopatadine, M1, and M3 in Table 5 Runs AL3-AL14",
        "(p. 31); none was retained in the final model (Run AL17*)."
      ),
      source_name = "Age"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "olopatadine",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "olopatadine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    central_m1 = list(
      analyte = "N-desmethylolopatadine (M1)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    central_m3 = list(
      analyte = "olopatadine N-oxide (M3)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    age_range = "2-5 years (2 to <6 years; 5th-95th percentile 2-5 years)",
    age_median = "3 years",
    weight_range = "12-23 kg (5th-95th percentile; Figure 6 spans ~11-30 kg)",
    weight_median = "17 kg",
    disease_state = "Pediatric patients aged 2 to <6 years with a history of allergic rhinitis",
    dose_range = "1200 ug (1.2 mg; 1 spray of 0.6% nasal spray per nostril) twice daily for >=14 days plus 1 morning dose on Day 15 (2400 ug/day)",
    regions = "not reported",
    notes = paste(
      "Alcon Study C-07-02 (marketed povidone-free 0.6% nasal spray): 132",
      "enrolled, 66 randomized to olopatadine (37 aged 2-3 years, 29 aged",
      "4-5 years) and 66 to vehicle; ~320 PK observations in dataset",
      "Data.090415-084029.csv (Day 1 at 15-30 min, 1.5-2.5 h, 5-8 h; Day 15",
      "pre-dose and 1.5-2.5 h post-dose; LLOQ 0.05 ng/mL for olopatadine,",
      "M1, and M3; M2 < 0.25 ng/mL LLOQ and not modeled). Review Table 10",
      "(p. 38) transposes the Age and Body weight labels; Figure 6 confirms",
      "Age = 2-5 years and Body weight = ~11-30 kg. Figure 2 prints N = 68",
      "while Section 3.1, Figure 3, and Table 10 report N = 66. Sex, race,",
      "and BSA were absent from the submitted NONMEM dataset."
    )
  )

  ini({
    # Olopatadine structural PK parameters at 70 kg (Table 4 Model 1, p. 29)
    lka <- log(3.42)
    label("Olopatadine first-order absorption rate constant (1/h)") # Table 4 Model 1: ka = 3.42 1/hr (SE 0.403)
    lcl <- log(49.5)
    label("Olopatadine apparent clearance CL/F at 70 kg (L/h)") # Table 4 Model 1: CL/F = 49.5 (WT/70 kg)^0.75 L/hr (SE 2.58)
    lvc <- log(375)
    label("Olopatadine apparent central volume Vc/F at 70 kg (L)") # Table 4 Model 1: V/F = 375 (WT/70 kg) L (SE 30.3)

    # M1 (N-desmethylolopatadine) structural PK parameters at 70 kg (Table 4 Model 1, p. 29)
    fm_m1 <- fixed(0.1)
    label("Fraction of olopatadine clearance forming M1 (fraction)") # Table 4 Model 1: Fraction metabolized to M1 = 0.1 (FIXED)
    lcl_m1 <- log(239)
    label("N-desmethylolopatadine (M1) apparent clearance CL/(F*fm) at 70 kg (L/h)") # Table 4 Model 1: M1 CL = 239 (WT/70 kg)^0.75 L/hr (SE 13.3)
    lvc_m1 <- log(393)
    label("N-desmethylolopatadine (M1) apparent central volume Vc/(F*fm) at 70 kg (L)") # Table 4 Model 1: M1 V = 393 (WT/70 kg) L (SE 32.4)

    # M3 (olopatadine N-oxide) structural PK parameters at 70 kg (Table 4 Model 1, p. 29)
    fm_m3 <- fixed(0.1)
    label("Fraction of olopatadine clearance forming M3 (fraction)") # Table 4 Model 1: Fraction metabolized to M3 = 0.1 (FIXED)
    lcl_m3 <- log(191)
    label("Olopatadine N-oxide (M3) apparent clearance CL/(F*fm) at 70 kg (L/h)") # Table 4 Model 1: M3 CL = 191 (WT/70 kg)^0.75 L/hr (SE 11.8)
    lvc_m3 <- log(100)
    label("Olopatadine N-oxide (M3) apparent central volume Vc/(F*fm) at 70 kg (L)") # Table 4 Model 1: M3 V = 100 (WT/70 kg) L (SE 11.3)

    # Fixed allometric exponents shared by olopatadine, M1, and M3 (Section 3.1 p. 28; Table 4 Model 1 p. 29)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of (WT/70) on CL for olopatadine, M1, and M3 (unitless)") # Section 3.1 p. 28 & Table 4 Model 1: (WT/70 kg)^0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of (WT/70) on Vc for olopatadine, M1, and M3 (unitless)") # Table 4 Model 1: (WT/70 kg)^1

    # Inter-individual variability (Table 4 Model 1, p. 29; Table 5 Runs AL16 & AL17*, p. 31)
    # Log-normal variance omega^2 = log(1 + CV^2).
    # Per Table 5 Runs AL16 and AL17* and Reviewer comment 2 (p. 31), M1 CL and
    # M1 V share a single OMEGA term (39.20% CV), and M3 CL and M3 V share a
    # single OMEGA term (49.90% CV).
    etalka ~ log(1 + 0.639^2)    # Table 4 Model 1: Olopatadine ka IIV = 63.90% CV; log(1 + 0.639^2) = 0.342390
    etalcl ~ log(1 + 0.374^2)    # Table 4 Model 1: Olopatadine CL IIV = 37.40% CV; log(1 + 0.374^2) = 0.130918
    etalvc ~ log(1 + 0.541^2)    # Table 4 Model 1: Olopatadine V IIV = 54.10% CV; log(1 + 0.541^2) = 0.256723
    etalcl_m1 ~ log(1 + 0.392^2) # Table 4 Model 1 & Table 5 Run AL16: shared M1 CL and V IIV = 39.20% CV; log(1 + 0.392^2) = 0.142945
    etalcl_m3 ~ log(1 + 0.499^2) # Table 4 Model 1 & Table 5 Run AL17*: shared M3 CL and V IIV = 49.90% CV; log(1 + 0.499^2) = 0.222344

    # Residual error: Section 3.1 Reviewer comment 3 (p. 32) notes a proportional
    # error model, but the review does not print residual-error estimates.
    propSd <- fixed(0)
    label("Olopatadine proportional residual error; not reported (fraction)") # not reported in review; see vignette Assumptions and deviations
    propSd_m1 <- fixed(0)
    label("M1 proportional residual error; not reported (fraction)") # not reported in review; see vignette Assumptions and deviations
    propSd_m3 <- fixed(0)
    label("M3 proportional residual error; not reported (fraction)") # not reported in review; see vignette Assumptions and deviations
  })

  model({
    # 1. Allometric size terms shared across olopatadine, M1, and M3 (Table 4 Model 1)
    allom_cl <- (WT / 70)^cov_wt_cl
    allom_v  <- (WT / 70)^cov_wt_vc

    # 2. Individual PK parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * allom_cl
    vc <- exp(lvc + etalvc) * allom_v

    # M1 and M3 each share one eta across CL and V (Table 5 Runs AL16 & AL17*)
    cl_m1 <- exp(lcl_m1 + etalcl_m1) * allom_cl
    vc_m1 <- exp(lvc_m1 + etalcl_m1) * allom_v

    cl_m3 <- exp(lcl_m3 + etalcl_m3) * allom_cl
    vc_m3 <- exp(lvc_m3 + etalcl_m3) * allom_v

    # 3. Micro-constants
    kel    <- cl / vc
    kel_m1 <- cl_m1 / vc_m1
    kel_m3 <- cl_m3 / vc_m3

    # 4. ODE system: simultaneous 1-compartment parent + M1 + M3 (Section 3.1, p. 28)
    d/dt(depot)      <- -ka * depot
    d/dt(central)    <-  ka * depot - kel * central
    d/dt(central_m1) <-  fm_m1 * kel * central - kel_m1 * central_m1
    d/dt(central_m3) <-  fm_m3 * kel * central - kel_m3 * central_m3

    # 5. Observations: dose in ug and volume in L yield ug/L = ng/mL
    Cc    <- central / vc
    Cc_m1 <- central_m1 / vc_m1
    Cc_m3 <- central_m3 / vc_m3

    Cc    ~ prop(propSd)
    Cc_m1 ~ prop(propSd_m1)
    Cc_m3 ~ prop(propSd_m3)
  })
}
