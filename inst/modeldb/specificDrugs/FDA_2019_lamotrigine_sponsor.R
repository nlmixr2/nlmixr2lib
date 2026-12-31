FDA_2019_lamotrigine_sponsor <- function() {
  description <- "One-compartment population PK model with first-order absorption and linear elimination for oral lamotrigine (Lamictal chewable dispersible tablets) in infants aged 2.4-25.8 months with partial seizures on concomitant antiepileptic drugs (GlaxoSmithKline sponsor's final refined model, OBIWAN Model 406, fitted to the revised LAM20006 + LAM20007 dataset; FDA Clinical Pharmacology / Pharmacometrics Review of the NDA 020241 S-032 / NDA 020764 S-025 pediatric exclusivity supplement, Table 8). Apparent clearance CL/F carries an additive-categorical concomitant-AED term (valproate lowers CL/F by 70.8%, enzyme-inducing AEDs raise it by 64%) multiplied by a linear body-weight term centred at the 9.5 kg median (+12.9% per kg). V/F and Ka have no covariates; IIV on CL/F and V/F; combined proportional plus additive residual error."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Lamictal (lamotrigine) NDA 020241 (S-032) and NDA 020764 (S-025),",
    "pediatric exclusivity supplement (GlaxoSmithKline): Clinical Pharmacology",
    "Review (OCP reviewer S. U. Yasuda) with Pharmacometrics Review",
    "(R. Madabushi), section 4.2.6 Population PK Analysis, Sponsor's Analysis,",
    "Table 8 'Summary Table of Final/Refined Model Parameters using Revised Data",
    "Set' (review p. 103). Review of submissions dated 2006-11-29 to 2007-04-17;",
    "posted in Drugs@FDA under NDA 020241 (listed as SUPPL-60, 2019-09-25).",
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
      notes = "Linear effect on CL/F centred at the 9.5 kg population median: (1 + cov_wt_cl * (WT - 9.5)), cov_wt_cl = 0.129 per kg (review p. 100 full-model equation with the post-natal-age and sex terms removed; Table 8). The linear term reaches zero at 1.75 kg, below the 3.0-16.8 kg range of the analysis population (Table 2); do not extrapolate outside that range.",
      source_name = "WT"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate (valproic acid or divalproex sodium) therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproate; the 'neutral' AED group when CONMED_EIAED is also 0)",
      notes = "Sponsor covariate INH ('Inhibitors' = valproic acid or divalproex sodium; review pp. 94-95 'Covariate Analyses'). Additive term inside the AED bracket of CL/F: (1 + cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED). The sponsor classified each subject into exactly one AED group (inducers, inhibitors, neutrals; Table 3), so CONMED_VPA and CONMED_EIAED are not both 1 in the analysis data.",
      source_name = "INH"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no enzyme-inducing AED)",
      notes = "Sponsor covariate IND ('Enzyme inducers: typically carbamazepine (CBZ), phenytoin (PHT), phenobarbital (PB)'; review p. 94). Additive term inside the AED bracket of CL/F (see CONMED_VPA). The review's summary of the population PK analysis also counts primidone as an inducer (review p. 11).",
      source_name = "IND"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Post-natal age",
      units = "months",
      type = "continuous",
      notes = "Retained in the sponsor's covariate model (Tables 6 and 7: +2.6-2.7% CL/F per month from 13.6 months) but removed from the final refined model because it did not reduce the CL/F IIV once weight was included (review p. 103)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Entered in full model Base Model 5 (17% lower CL/F in females) but removed at backward elimination (objective-function increase 4.32 < 10.84; Table 5, review p. 101)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 143L,
    n_studies = 2L,
    n_observations = 591L,
    age_range = "2.4-25.8 months post-natal age at week 2 (median 13.7 months)",
    weight_range = "3.0-16.8 kg (median 9.5 kg)",
    sex_female_pct = round(63 / 143 * 100, 1),
    race_ethnicity = "121 Caucasian, 7 Black, 0 Asian, 10 American Hispanic, 5 Other (Table 2 combined column as printed)",
    disease_state = "Infants with partial-onset seizures receiving lamotrigine as add-on therapy to 1-2 other antiepileptic drugs",
    dose_range = "Oral lamotrigine chewable dispersible tablets titrated by AED group: with VPA or non-inducing AEDs 0.15 mg/kg/day (weeks 1-2), 0.3 mg/kg/day (weeks 3-4), up to 5.1 mg/kg/day or 200 mg/day; with enzyme-inducing AEDs 0.6, 1.2, up to 15.6 mg/kg/day or 400 mg/day; t.i.d. dosing at maintenance",
    regions = "International, multi-centre",
    co_medication = "AED group (Table 3, original dataset): enzyme inducers 77, valproate 24, neutral 44 as printed; the revised dataset reclassified one neutral subject to valproate",
    notes = "Studies LAM20006 (open-label then randomized double-blind placebo-controlled add-on efficacy study) and LAM20007 (open-label long-term safety study). Sparse samples at week 2 and end of optimisation, plus intensive pre-dose and 1, 2, 3, 4, 6 and 8 h samples at week 5/6 in consenting subjects. NONMEM 5.1, ADVAN2 TRANS2, FOCE with interaction. Demographics from review Table 2 (p. 97)."
  )

  ini({
    lka <- log(2.25)
    label("First-order absorption rate constant Ka (1/h)") # Table 8 (p. 103): KA = 2.25 (95% CI 0.1-4.41), RSE 48.9%
    lcl <- log(0.614)
    label("Apparent clearance CL/F, neutral-AED infant at 9.5 kg (L/h)") # Table 8 (p. 103): CL/F = 0.614 L/h (0.52-0.71), RSE 7.62%
    lvc <- log(32.9)
    label("Apparent volume of distribution V/F (L)") # Table 8 (p. 103): V/F = 32.9 L (22.3-43.5), RSE 16.4%

    cov_wt_cl <- 0.129
    label("Linear body-weight effect on CL/F per kg from 9.5 kg (1/kg)") # Table 8 (p. 103): Effect of Weight = 0.129 (0.11-0.15), RSE 6.53%; form (1 + (WT - 9.5) * theta) from the p. 100 full-model equation
    cov_conmed_vpa_cl <- -0.708
    label("Fractional change in CL/F with concomitant valproate (unitless)") # Table 8 (p. 103): Effect of Inhibitors = -0.708 (-0.78 to -0.64), RSE 5.23%
    cov_conmed_eiaed_cl <- 0.64
    label("Fractional change in CL/F with enzyme-inducing AEDs (unitless)") # Table 8 (p. 103): Effect of Inducers = 0.64 (0.36-0.93), RSE 22.4%

    # IIV is log-normal (p. 98). omega^2 = log(CV^2 + 1); this reading of the
    # printed CV% reproduces the covariate-model CL/F CV (Table 6, 49.4%) from the
    # base-model CV (Table 4, 74.8%) and the variance reductions listed in Table 5.
    etalcl ~ 0.19727 # Table 8 (p. 103): CL/F IIV CV% = 46.7 (RSE 22.6%); log(0.467^2 + 1)
    etalvc ~ 0.34512 # Table 8 (p. 103): V/F IIV CV% = 64.2 (RSE 30.5%); log(0.642^2 + 1)

    propSd <- 0.307
    label("Proportional residual error (fraction)") # Table 8 footnote (p. 103): Proportional Error CV% = 30.7 (RSE 15.1%)
    addSd <- 0.014
    label("Additive residual error (ug/mL)") # Table 8 footnote (p. 103): Additive SD = 0.014 ug/mL (LOQ = 0.004 ug/mL)
  })
  model({
    ka <- exp(lka)
    # Concomitant-AED bracket and linear weight term (review p. 100 full-model
    # form CL/F = theta1 * (1 + INH * theta4 + IND * theta6) * (1 + (WT - 9.5) * theta5 + ...),
    # reduced to the Table 8 refined model).
    aed_cl <- 1 + cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED
    wt_cl <- 1 + cov_wt_cl * (WT - 9.5)
    cl <- exp(lcl + etalcl) * aed_cl * wt_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
