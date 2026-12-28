Konishi_2026_ustekinumab_dmb3115 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous",
    "absorption and first-order elimination for DMB-3115, a biosimilar of",
    "ustekinumab, in healthy adults (European DMB-3115-1 and Japanese",
    "DMB-3115-3 single-dose studies) and adults with moderate-to-severe",
    "chronic plaque psoriasis (DMB-3115-2 phase 3 study) (Konishi 2026).",
    "Apparent clearance CL/F scales with body weight as a power function",
    "(reference 79 kg) and is 13% higher in anti-drug-antibody-positive",
    "participants. Log-normal IIV on ka, V/F and CL/F; combined additive and",
    "proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Konishi H, Shindo T, Ishiwata K, Morita J. Association Between Efficacy",
    "and Pharmacokinetics of DMB-3115 and its Originator Ustekinumab in",
    "Patients with Chronic Plaque Psoriasis: An Exposure-Response Analysis.",
    "Adv Ther. 2026;43(11):5523-5534. doi:10.1007/s12325-026-03756-4.",
    "Final parameter estimates are in Table 3; the CL/F covariate equation is",
    "in the Results (Population PK Analysis).",
    sep = " "
  )
  vignette <- "Konishi_2026_ustekinumab"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight. Power effect on CL/F normalised to 79 kg, the median of the pooled population PK cohort (Table 2: median 79.0 kg, range 48.0-139.0 kg).",
      source_name = "bodyweight"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody status (1 = ADA-positive, 0 = ADA-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = "Subject-level ADA status as tabulated in Table 2 ('ADA (yes/no)': 136/331 overall; 28/70, 96/199 and 12/62 in DMB-3115-1, -2 and -3). The paper does not state whether the flag is time-varying; it is used here as a per-subject indicator, as in the paper's Japanese simulation, which resampled 'with/without positive ADA' per participant. Multiplies CL/F by 1.13.",
      source_name = "ADA"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "DMB-3115 (ustekinumab biosimilar)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "DMB-3115 (ustekinumab biosimilar)", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 467L,
    n_studies = 3L,
    age_range = "18-73 years",
    age_median = "41 years",
    weight_range = "48.0-139.0 kg",
    weight_median = "79.0 kg",
    sex_female_pct = 29.1,
    race_ethnicity = c(Asian = 16.9, `Non-Asian` = 83.1),
    disease_state = "Healthy adults (DMB-3115-1, n = 98, Europe; DMB-3115-3, n = 74, healthy Japanese males) and adults with moderate-to-severe chronic plaque psoriasis (DMB-3115-2, n = 295).",
    dose_range = "Single 45 mg SC (DMB-3115-1 and -3); 45 mg SC (body weight <= 100 kg) or 90 mg SC (> 100 kg) at Weeks 0, 4 and 16 and then every 12 weeks to Week 40 (DMB-3115-2).",
    regions = "Europe (DMB-3115-1), Japan (DMB-3115-3), multinational phase 3 (DMB-3115-2; participants mainly white)",
    notes = "Participants who received DMB-3115 at least once and had evaluable PK data (Table 2). ADA-positive 136 of 467 (29.1%). Pre-dose and below-limit-of-quantification concentrations were excluded. Fitted in NONMEM 7.6.0."
  )

  ini({
    lka <- log(0.0218); label("First-order SC absorption rate constant ka (1/h)") # Table 3: KA = 0.0218 /h (RSE 3.1%)
    lvc <- log(15.6); label("Apparent volume of distribution V/F (L)") # Table 3: V/F = 15.6 L (RSE 2.3%)
    lcl <- log(0.0211); label("Apparent clearance CL/F for a 79-kg ADA-negative participant (L/h)") # Table 3: CL/F = 0.0211 L/h (RSE 2.1%)

    cov_wt_cl <- 0.399; label("Power exponent of body weight on CL/F, reference 79 kg (unitless)") # Table 3: Weight on CL/F = 0.399 (RSE 11.5%); Results equation (bodyweight/79)^0.399
    cov_ada_cl <- 1.13; label("Multiplicative factor on CL/F for ADA-positive participants (unitless)") # Table 3: ADA on CL/F = 1.13 (RSE 2.0%); Results equation x 1.13 (ADA-positive)

    # IIV: Table 3 prints CV%; omega^2 = log(CV^2 + 1) for exponential IIV.
    etalka ~ 0.3163 # Table 3: IIV KA 61.0 CV% -> log(0.610^2 + 1)
    etalvc ~ 0.1897 # Table 3: IIV V/F 45.7 CV% -> log(0.457^2 + 1)
    etalcl ~ 0.1423 # Table 3: IIV CL/F 39.1 CV% -> log(0.391^2 + 1)

    # Residual error: Table 3 prints RUVadd 231 and RUVprop 0.0283, read
    # as NONMEM SIGMA variances (see vignette Assumptions and deviations).
    addSd <- 15.2; label("Additive residual error SD (ng/mL)") # Table 3: RUVadd = 231 (RSE 11.1%), variance -> sqrt(231) = 15.2 ng/mL
    propSd <- 0.168; label("Proportional residual error SD (fraction)") # Table 3: RUVprop = 0.0283 (RSE 1.0%), variance -> sqrt(0.0283) = 0.168
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * (WT / 79)^cov_wt_cl * cov_ada_cl^ADA_POS

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # dose in mg, volume in L: mg/L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
