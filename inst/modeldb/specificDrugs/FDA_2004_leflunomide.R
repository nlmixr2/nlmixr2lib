FDA_2004_leflunomide <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "the active metabolite of leflunomide (M1, A77 1726, teriflunomide)",
    "after oral leflunomide in pediatric patients aged 3-17 years with",
    "polyarticular-course juvenile rheumatoid arthritis (JRA), pooled from",
    "Studies 1037 and 3503 (n = 73). Body weight enters CL/F and V/F as",
    "power functions normalised to 40 kg; exponential IIV on CL/F, V/F and",
    "ka (diagonal); proportional residual error. Fitted by the sponsor",
    "(Aventis) in NONMEM V FOCE-I and reproduced in the FDA Pediatric",
    "Clinical Pharmacology Review of NDA 20-905 SE5-012 (2004)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology and",
    "Biopharmaceutics (DPE-III). Clinical Pharmacology and Biopharmaceutics",
    "Review (Pediatric): NDA 20-905 SE5-012 (Arava / leflunomide tablets,",
    "polyarticular-course juvenile rheumatoid arthritis), submission date",
    "2003-09-04; reviewer Abimbola Adebowale, pharmacometrics reviewer Jenny",
    "J. Zheng; signed 2004-03-04/05. Original NDA 020905 approval",
    "1998-09-10. Sponsor population PK report Table 1 reproduced in the",
    "Pharmacometrics Review appendix (PDF p. 17). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/293_leflunomide_Arava-ClinPharmRev-20905s012.pdf.",
    "The same analysis appears to be published as: Population",
    "pharmacokinetics of the active metabolite of leflunomide in pediatric",
    "subjects with polyarticular course juvenile rheumatoid arthritis. J",
    "Pharmacokinet Pharmacodyn. 2005. doi:10.1007/s10928-005-0049-8."
  )
  vignette <- "FDA_2004_leflunomide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "leflunomide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "leflunomide active metabolite M1 (teriflunomide)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F (exponent 0.43) and V/F (exponent 0.769),",
        "normalised to 40 kg (Table 1, PDF p. 17: 'WT is the actual body",
        "weight in kg'). Observed range 13-75 kg, median 37.4 kg (Table 2).",
        "Sole covariate retained in the final model (Model 11)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened by box-and-whisker plots (females had slightly lower CL/F",
        "and V/F) but not retained in the final model (PDF p. 17)."
      ),
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a demographic covariate; not retained (PDF p. 15, 17).",
      source_name = "AGE"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Correlated with V/F in the scatter-plot matrix but not retained;",
        "weight was the sole covariate in the final model (PDF p. 17)."
      ),
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_studies = 2L,
    studies = paste(
      "Study 1037 (open-label Phase IB, 27 subjects, 493 M1 observations;",
      "BSA-based dosing) and Study 3503 (randomised double-blind vs",
      "methotrexate, 16 weeks, 46 subjects, 181 M1 observations;",
      "weight-band dosing)."
    ),
    age_range = "3.1-17.4 years (median 12.0)",
    weight_range = "13-75 kg (median 37.4)",
    bsa_range = "0.56-1.83 m^2",
    sex_female_pct = 78.1,
    race_ethnicity = "not reported in the review",
    disease_state = "Polyarticular-course juvenile rheumatoid arthritis",
    dose_range = paste(
      "Study 1037: 3-day loading dose scaled from 100 mg/day per 1.73 m^2",
      "BSA, maintenance scaled from 10 mg/day per 1.73 m^2 (escalation to",
      "20 mg/day per 1.73 m^2 allowed). Study 3503: <20 kg 100 mg x1 then",
      "10 mg QOD; 20-40 kg 100 mg x2 then 10 mg QD; >40 kg 100 mg x3 then",
      "20 mg QD (PDF p. 15)."
    ),
    regions = "not reported in the review",
    notes = paste(
      "10 subjects < 20 kg, 30 subjects 20-40 kg, 33 subjects > 40 kg; 674",
      "M1 observations in total (PDF p. 6). M1 assayed by HPLC-UV (PDF p. 16),",
      "LLOQ 0.1 ug/mL."
    )
  )

  ini({
    lcl <- log(0.02); label("Apparent clearance CL/F of M1 at 40 kg (L/h)") # Table 1 (PDF p. 17): theta1 = 0.02 (SE 0.00127)
    lvc <- log(5.8); label("Apparent volume V/F of M1 at 40 kg (L)") # Table 1 (PDF p. 17): theta2 = 5.8 (SE 0.23)
    lka <- log(1.13); label("First-order absorption rate constant ka (1/h)") # Table 1 (PDF p. 17): theta3 = 1.13 (SE 0.455)
    e_wt_cl <- 0.43; label("Power exponent of WT/40 on CL/F (unitless)") # Table 1 (PDF p. 17): theta4 = 0.43 (SE 0.192)
    e_wt_vc <- 0.769; label("Power exponent of WT/40 on V/F (unitless)") # Table 1 (PDF p. 17): theta5 = 0.769 (SE 0.0989)

    # Table 1 footnote b: IIV 'expressed as percent coefficient of variation
    # (%CV)'; no CV formula is printed, so the log-normal conversion is used.
    etalcl ~ log(1 + 0.504^2) # Table 1 (PDF p. 17): IIV CL/F 50.4% (SE 22.0)
    etalvc ~ log(1 + 0.186^2) # Table 1 (PDF p. 17): IIV V/F 18.6% (SE 10.0)
    etalka ~ log(1 + 1.715^2) # Table 1 (PDF p. 17): IIV ka 171.5% (SE 101.5)

    propSd <- 0.182; label("Proportional residual error (fraction)") # Table 1 (PDF p. 17): residual variability 18.2% CV (SE 6.3); proportional model selected (PDF p. 17)
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 40)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 40)^e_wt_vc
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; leflunomide dose is treated as M1 input (bioavailability
    # and conversion are absorbed into the apparent CL/F and V/F)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
