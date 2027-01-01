FDA_2019_lamotrigine_reviewer <- function() {
  description <- "One-compartment population PK model with first-order absorption and linear elimination for oral lamotrigine (Lamictal chewable dispersible tablets) in infants aged 2.4-25.8 months with partial seizures on concomitant antiepileptic drugs (FDA pharmacometrics reviewer's own final model, refitted to the sponsor's LAM20006 + LAM20007 dataset on log-transformed concentrations; FDA Clinical Pharmacology / Pharmacometrics Review of the NDA 020241 S-032 / NDA 020764 S-025 pediatric exclusivity supplement, Table 10). Apparent clearance CL/F carries an additive-categorical concomitant-AED term (valproate lowers CL/F by 70%, enzyme-inducing AEDs raise it by 80%) multiplied by a power of body weight normalised to the 9.5 kg median (exponent 1.3). V/F and Ka have no covariates; IIV on CL/F and V/F; residual error additive on the log scale."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Lamictal (lamotrigine) NDA 020241 (S-032) and NDA 020764 (S-025),",
    "pediatric exclusivity supplement (GlaxoSmithKline): Clinical Pharmacology",
    "Review (OCP reviewer S. U. Yasuda) with Pharmacometrics Review",
    "(R. Madabushi), section 4.2.6 Population PK Analysis, Reviewer's Analysis,",
    "Table 10 'Between patient variability in oral clearance of lamotrigine is",
    "explained by VPA, INDUCERS and bodyweight (Final model)' (review p. 116).",
    "Review of submissions dated 2006-11-29 to 2007-04-17; posted in Drugs@FDA",
    "under NDA 020241 (listed as SUPPL-60, 2019-09-25).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020241s032_020764s025_lamotrigine_Lamictal_ClinPharmRev.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_lamotrigine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "lamotrigine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lamotrigine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F normalised to the 9.5 kg median: (WT / 9.5)^cov_wt_cl with cov_wt_cl = 1.3 (review p. 107 continuous-covariate form; Table 10, p. 116).",
      source_name = "WT"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate (valproic acid or divalproex sodium) therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproate; the 'neutral' AED group when CONMED_EIAED is also 0)",
      notes = "Reviewer covariate VPA (Table 10, 'Effect of VPA' = -0.70). Additive term inside the AED bracket of CL/F: (1 + cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED). The analysis groups subjects into exactly one of inducer, VPA or neutral (Table 11), so the two indicators are not both 1.",
      source_name = "VPA"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no enzyme-inducing AED)",
      notes = "Reviewer covariate IND (review p. 107: 'IND = 0 for non-inducing concomitant AED and 1 for inducing concomitant'); the inducers named are phenytoin, carbamazepine and phenobarbital (p. 119 conclusions), and the review's summary adds primidone (p. 11).",
      source_name = "IND"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Post-natal age",
      units = "months",
      type = "continuous",
      notes = "Screened graphically (Figures 7, 9 and 11); body weight was retained instead because the two are highly correlated and weight accounted for the age-related trend in CL/F (review pp. 112-115)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 143L,
    n_studies = 2L,
    n_observations = 591L,
    age_range = "2.4-25.8 months post-natal age (median 13.7 months at week 2)",
    weight_range = "3.0-16.8 kg (median 9.5 kg)",
    sex_female_pct = round(63 / 143 * 100, 1),
    race_ethnicity = "121 Caucasian, 7 Black, 0 Asian, 10 American Hispanic, 5 Other (sponsor's Table 2 combined column as printed)",
    disease_state = "Infants with partial-onset seizures receiving lamotrigine as add-on therapy to 1-2 other antiepileptic drugs",
    dose_range = "Oral lamotrigine chewable dispersible tablets titrated by AED group: with VPA or non-inducing AEDs 0.15 mg/kg/day (weeks 1-2), 0.3 mg/kg/day (weeks 3-4), up to 5.1 mg/kg/day or 200 mg/day; with enzyme-inducing AEDs 0.6, 1.2, up to 15.6 mg/kg/day or 400 mg/day; t.i.d. dosing at maintenance",
    regions = "International, multi-centre",
    notes = "The reviewer refitted the sponsor's population PK dataset (POPPK.xpt, submission of 2006-11-29) from studies LAM20006 and LAM20007, sparse and semi-intensive profiles over up to 6 months; the review does not restate the subject count, so n_subjects and n_observations are the sponsor's counts for the same dataset (review p. 96). NONMEM 5.1 (Wings for NONMEM), ADVAN2 TRANS2, FOCE, concentrations log-transformed."
  )

  ini({
    lka <- log(2.1)
    label("First-order absorption rate constant Ka (1/h)") # Table 10 (p. 116): Ka = 2.1 1/hr (RSE 39%); IIV not estimated
    lcl <- log(0.58)
    label("Apparent clearance CL/F, neutral-AED infant at 9.5 kg (L/h)") # Table 10 (p. 116): CL/F = 0.58 L/hr (RSE 8%)
    lvc <- log(35.9)
    label("Apparent volume of distribution V/F (L)") # Table 10 (p. 116): V/F = 35.9 L (RSE 19%)

    cov_wt_cl <- 1.3
    label("Power exponent of body weight on CL/F (unitless)") # Table 10 (p. 116): Effect of Body weight = 1.3 (RSE 15%); form (WT/9.5)^theta from p. 107
    cov_conmed_vpa_cl <- -0.70
    label("Fractional change in CL/F with concomitant valproate (unitless)") # Table 10 (p. 116): Effect of VPA = -0.70 (RSE 6%)
    cov_conmed_eiaed_cl <- 0.8
    label("Fractional change in CL/F with enzyme-inducing AEDs (unitless)") # Table 10 (p. 116): Effect of IND = 0.8 (RSE 22%)

    # Log-normal IIV (p. 107); omega^2 = log(CV^2 + 1).
    etalcl ~ 0.18440 # Table 10 (p. 116): CL/F BSV 45 %CV (RSE 21%); log(0.45^2 + 1)
    etalvc ~ 0.42717 # Table 10 (p. 116): V/F BSV 73 %CV (RSE 25%); log(0.73^2 + 1)

    expSd <- 0.32153
    label("Residual error SD on the log scale (unitless)") # Table 10 (p. 116): Residual Error 33 %CV (RSE 14%) on log-transformed concentrations (pp. 107-108); sqrt(log(0.33^2 + 1))
  })
  model({
    ka <- exp(lka)
    # Concomitant-AED bracket: 'Effect of VPA' -0.70 lowers and 'Effect of IND'
    # 0.8 raises CL/F (review conclusions p. 119: CL/F -70% with VPA, +80% with
    # inducers; reproduced by Table 11 and the p. 11 mL/min/kg ranges).
    aed_cl <- 1 + cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED
    cl <- exp(lcl + etalcl) * aed_cl * (WT / 9.5)^cov_wt_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
