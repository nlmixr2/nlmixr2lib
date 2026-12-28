FDA_2013_ustekinumab <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous",
    "absorption for ustekinumab (STELARA) in adult patients with active",
    "psoriatic arthritis (PsA), fitted by the sponsor (Janssen Research &",
    "Development) to pooled Phase 3 studies CNTO1275PSA3001 (PSUMMIT 1) and",
    "CNTO1275PSA3002 (PSUMMIT 2) and reviewed in the FDA Clinical Pharmacology",
    "and Pharmacometrics Review for BLA 125261 SUPPL-103 (approved 2013-09-20).",
    "Parameters represent a typical 90 kg, anti-drug-antibody-negative PsA",
    "subject with log-normal between-subject variability on CL/F (32.1% CV).",
    "Body weight and anti-ustekinumab antibody status were confirmed as",
    "meaningful covariates on CL/F in the sponsor's full model (Review Figure",
    "1.1.1), but neither their functional forms nor their numeric parameter",
    "estimates are printed in the FDA review and they are therefore omitted",
    "here. Between-subject variability on V/F and ka and residual unexplained",
    "variability are also unreported in the review; proportional residual SD is",
    "carried as fixed(0). The sponsor's population exposure-response (ACR)",
    "model prints no equations or parameter estimates in the review, and the",
    "FDA reviewer developed no original models (Section 4.3.3).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology and Pharmacometrics Review for Stelara",
    "(ustekinumab), BLA 125261 SUPPL-103 (active psoriatic arthritis),",
    "approved September 20, 2013 (review signed August 13, 2013; Reference ID",
    "3357035; Clinical Pharmacology Review PDF pp. 286-324, Pharmacometrics",
    "Review Section 3, PDF pp. 316-317).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2013/125261Orig1s103.pdf",
    sep = " "
  )
  vignette <- "FDA_2013_ustekinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Confirmed as a meaningful covariate on ustekinumab CL/F (and noted for",
        "V/F in Clinical Review Section 4.4.3, PDF p. 112) in the sponsor's",
        "full PopPK model; higher body weight is associated with higher CL/F",
        "(Pharmacometrics Review Section 3, item 3, PDF p. 317; Forest Plot",
        "Figure 1.1.1, PDF p. 307). Reference weight is 90 kg, but neither the",
        "functional form nor the numeric exponent/slope is printed in the FDA",
        "review, so WT is not active in model().",
        sep = " "
      ),
      source_name = "body weight"
    ),
    ADA_POS = list(
      description = "Anti-ustekinumab antibody (immune response) positive status",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Confirmed as a meaningful covariate on ustekinumab CL/F in the",
        "sponsor's full PopPK model; presence of anti-ustekinumab antibodies",
        "(IR positive; ~6% incidence through Week 24) is associated with higher",
        "CL/F (Pharmacometrics Review Section 3, item 3, PDF p. 317; Forest",
        "Plot Figure 1.1.1, PDF p. 307). No numeric multiplier is printed in",
        "the FDA review, so ADA_POS is not active in model().",
        sep = " "
      ),
      source_name = "IR positive"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus comorbidity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Clinical Review Section 4.4.3, PDF p. 112) and confirmed not to have a clinically relevant impact on CL/F."
    ),
    SCORE_DAS28CRP = list(
      description = "28-joint Disease Activity Score based on C-reactive protein (DAS28-CRP)",
      units = "(score)",
      type = "continuous",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    CONMED_NSAID = list(
      description = "Concomitant nonsteroidal anti-inflammatory drug (NSAID) use",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    CONMED_STEROID = list(
      description = "Concomitant oral corticosteroid use",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; Section 3, item 4, PDF p. 317) and confirmed not to influence ustekinumab PK."
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate (MTX) use",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; OCP Review Section 2.4.1, PDF p. 301) and confirmed not to influence ustekinumab PK."
    ),
    PRIOR_TNF = list(
      description = "Prior anti-TNF biologic exposure",
      units = "(binary)",
      type = "binary",
      notes = "Screened in sponsor PopPK covariate analysis (Figure 1.1.1, PDF p. 307; OCP Review Section 2.4.1, PDF p. 301) and confirmed not to influence ustekinumab PK (PASI score and disease duration were also screened and excluded; Section 3, item 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 616L,
    n_studies = 2L,
    age_mean = "47.4 years (arm means 46.8-48.2, SDs 11.2-12.6)",
    weight_mean = "89.0 kg (arm means 87.5-91.2, SDs 20.6-22.6; standard reference weight 90 kg; 25.0% >100 kg in Study 3001 and 28.9% >100 kg in Study 3002)",
    sex_female_pct = 48.4,
    race_ethnicity = c(White = 97.1, Black = 0.5, Asian = 1.3, Other = 1.0),
    disease_state = "Active psoriatic arthritis (>=6 months) with inadequate response or intolerance to DMARDs and/or NSAIDs (anti-TNF naive in PSUMMIT 1; 50-60% prior anti-TNF in PSUMMIT 2)",
    dose_range = "45 mg or 90 mg SC at Weeks 0 and 4, followed by q12w",
    immunogenicity = "Anti-ustekinumab antibody incidence through Week 24: ~6% (40/676 subjects; 6.1% at 45 mg, 6.5% at 90 mg)",
    notes = paste(
      "Two Phase 3 trials: CNTO1275PSA3001 (PSUMMIT 1, n = 615 randomized) and",
      "CNTO1275PSA3002 (PSUMMIT 2, n = 312 randomized; total 927 randomized,",
      "of whom 616 received active ustekinumab through Week 16, 705 through",
      "Week 24 including placebo early escape, and 885 through end of reporting",
      "period; 608 had Week-24 AUC estimates in Figure 1.1.2b). Demographics from",
      "Clinical Review Table 17 (PDF p. 137) and Statistical Review Tables 2-3",
      "(PDF pp. 256-257). PopPK parameter estimates in Pharmacometrics Review",
      "Section 3 (PDF p. 317) are for a typical 90 kg PsA subject.",
      sep = " "
    )
  )

  ini({
    lka <- log(4.22); label("First-order subcutaneous absorption rate constant (1/day)")  # Pharmacometrics Review Section 3, item 2, PDF p. 317 (OCP p. 35): ka = 4.22 1/day
    lvc <- log(9.44); label("Apparent volume of distribution for a 90 kg subject (L)")  # Pharmacometrics Review Section 3, item 2, PDF p. 317 (OCP p. 35): V/F = 9.44 L
    lcl <- log(0.323); label("Apparent clearance for a 90 kg subject (L/day)")  # Pharmacometrics Review Section 3, item 2, PDF p. 317 (OCP p. 35): CL/F = 0.323 L/day

    etalcl ~ log(1 + 0.321^2)  # Pharmacometrics Review Section 3, item 2, PDF p. 317 (OCP p. 35): BSV for CL/F = 32.1%

    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)")  # Residual error structure and magnitude not reported in BLA 125261 SUPPL-103 review
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl + etalcl)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
