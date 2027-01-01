FDA_2012_rotigotine_pk <- function() {
  description <- paste(
    "One-compartment population PK model for transdermal rotigotine in adults",
    "with idiopathic restless legs syndrome (pivotal trials SP790 and SP792),",
    "fitted by the sponsor (Schwarz Biosciences / UCB; NONMEM VI run004, FOCE)",
    "and summarised in the FDA Pharmacometrics Review of the Neupro RLS",
    "supplement (NDA 021829 S-001/S-002). Zero-order input over the 24-h patch",
    "application into the central compartment, first-order elimination. CL/F",
    "and V/F are proportional to body weight (WT/78). Exponential",
    "between-subject variability on CL/F, linear-proportional V = TVV * (1 +",
    "eta) on V/F (floored at 1% of TVV so that negative draws cannot produce",
    "a non-positive volume), and a proportional residual error. CL/F and V/F",
    "are apparent values relative to the TOTAL drug content of the patch",
    "(1.125-6.75 mg/day), not the delivered dose."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Neupro (rotigotine transdermal system) NDA 021829,",
    "supplements S-001 and S-002 (submissions 035 and 036; restless legs",
    "syndrome), Clinical Pharmacology and Biopharmaceutics Review, Office of",
    "Clinical Pharmacology Pharmacometrics Review (review pp. 99-109),",
    "Table 5 (base / final population PK model) and the sponsor's run004",
    "NONMEM control file; approval date 2012-04-02.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2012/021829Orig1s001s002.pdf"
  )
  vignette <- "FDA_2012_rotigotine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear scaling of CL/F and V/F, TVCL = THETA(1) * WT / 78 and",
        "TVV = THETA(2) * WT / 78 (Table 5; run004 $PK). The exponent of",
        "1 is part of the printed structure, not an estimate. 78 kg is the",
        "sponsor's reference weight."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "rotigotine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 154L,
    n_studies = 2L,
    n_observations = 364L,
    disease_state = "Adults with moderate to severe idiopathic (primary) restless legs syndrome",
    dose_range = paste(
      "Rotigotine transdermal patch applied once daily: 0.5, 1, 2 or 3 mg/24 h",
      "delivered (1.125, 2.25, 4.5 or 6.75 mg/day total patch content);",
      "0.5 mg/24 h in SP792 only"
    ),
    regions = "Europe (SP790) and United States (SP792)",
    notes = paste(
      "Trough plasma concentrations taken before removal of the old patch",
      "during the 6-month maintenance phase of SP790 (68 subjects, 168",
      "observations) and SP792 (86 subjects, 196 observations) (Table 3).",
      "Records with no concentration, below the LOQ, or without a constant",
      "dose for the 7 days before the sampling visit were excluded. Age,",
      "sex, body weight, height, BMI, creatinine clearance, AST, ALT, GGT,",
      "ALK and total bilirubin were tested and none was retained beyond the",
      "body-weight scaling. The review prints no baseline demographics for",
      "the PK subset."
    )
  )

  ini({
    lcl <- log(502)
    label("Apparent clearance CL/F for a 78-kg subject, relative to total patch content (L/h)") # Table 5 'CL/F (L/h)' = 502 (RSE 4.5%); run004 TVCL = THETA(1)*WT/78
    lvc <- log(1.21e5)
    label("Apparent volume of distribution V/F for a 78-kg subject, relative to total patch content (L)") # Table 5 'V/F (L)' = 1.21E+05 (RSE 18.5%); run004 TVV = THETA(2)*WT/78

    etalcl ~ 0.196249 # Table 5 'CL/F IIV (%)' = 44.3 (RSE 14.6%), CL = TVCL x exp(eta1); omega^2 = 0.443^2
    etalvc ~ 0.567009 # Table 5 'V/F IIV (%)' = 75.3 (RSE 35.3%), V = TVV x (1 + eta2); omega^2 = 0.753^2

    propSd <- 0.421
    label("Proportional residual error (fraction)") # Table 5 'Residual Error, Proportional' = 42.10% (RSE 10.8%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 78)
    # run004 encodes V = TVV * (1 + ETA(2)), a linear-proportional random
    # effect. With omega = 0.753, 1 + eta <= 0 for about 9.2% of draws, so
    # the factor is floored at 0.01 to keep the volume positive; the typical
    # value and every draw with 1 + eta > 0.01 are unchanged.
    vc <- exp(lvc) * (WT / 78) * max(1 + etalvc, 0.01)

    kel <- cl / vc

    # Zero-order input: each patch is a 24-h infusion of its total drug
    # content into central (dataset RATE / TOFF columns, Table 9).
    d / dt(central) <- -kel * central

    # Dose in mg and V/F in L give mg/L; x 1000 converts to ng/mL (the DV
    # unit, Table 9).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
