FDA_2005_levetiracetam <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral levetiracetam (Keppra tablets and",
    "oral solution, given twice daily as adjunctive therapy) in 228",
    "children and adolescents with epilepsy aged 1 month to 18 years,",
    "pooled from five UCB studies (N151, N159, N01010, N01052, N157).",
    "Sponsor (UCB) retrospective analysis N01139, as summarised in the FDA",
    "pediatric Clinical Pharmacology and Biopharmaceutics Review of NDA",
    "21-035 SE5-040. Apparent clearance scales with body weight (power",
    "0.640, reference 30 kg), dose per administration (power 0.0443,",
    "reference 500 mg) and creatinine clearance (power 0.111, reference",
    "100 mL/min) and is 22% higher with a concomitant enzyme-inducing",
    "antiepileptic drug; apparent volume scales with body weight (power",
    "0.901); the absorption rate constant scales with age (power 0.270,",
    "reference 10 years). Exponential IIV on KA, CL/F and V/F, inter-",
    "occasion variability on KA, and residual error additive on the log",
    "scale (fitted to log-transformed concentrations)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation",
    "and Research (CDER), Office of Clinical Pharmacology and",
    "Biopharmaceutics. NDA 21-035 SE5-040 / NDA 21-505 SE5-007",
    "(levetiracetam, Keppra tablets and oral solution; UCB Pharma),",
    "Clinical Pharmacology and Biopharmaceutics Review (pediatric",
    "written-request response; reviewers Kofi A. Kumi and Leslie Kenna,",
    "signed 2005-06-01; supplement approved 2005-06-21), sponsor",
    "population PK report N01139, final model Table 7:6 (PDF p. 75) and",
    "simulations Table 7:12 (PDF p. 76). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021035s040,",
    "021505s007_levetiracetam_Keppra-ClinPharmRev.pdf.",
    "The same analysis (228 children, five trials, the same covariate",
    "set) is published as: Toublanc N, Sargentini-Maier ML, Lacroix B,",
    "Jacqmin P, Stockis A. Retrospective population pharmacokinetic",
    "analysis of levetiracetam in children and adolescents with epilepsy:",
    "dosing recommendations. Clin Pharmacokinet. 2008;47(5):333-341.",
    "doi:10.2165/00003088-200847050-00004."
  )
  vignette <- "FDA_2005_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "levetiracetam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL/F (exponent 0.640) and V/F (exponent 0.901), both normalised to 30 kg (FDA review Table 7:6). Observed range 6-101 kg; mean 35.2 +/- 17.3 kg.",
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on KA, KA = 1.46 * (AGE/10)^0.270 (FDA review Table 7:6). Observed range 1 month to 18 years; mean 9.56 +/- 3.67 years. Must be strictly positive.",
      source_name = "AGE"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug (carbamazepine, phenytoin, phenobarbital or primidone), alone or combined with other AEDs",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no inducer: AED category neutral or inhibitor only)",
      notes = "The sponsor grouped concomitant AEDs into four categories (AEDC): 1 neutral, 2 inducer (alone or with neutral AEDs), 3 inhibitor (alone or with neutral AEDs), 4 inducer plus inhibitor. Table 7:6 applies the factor 1.22 when AEDC = 2 or 4, so CONMED_EIAED = 1 for AEDC 2 or 4 and 0 for AEDC 1 or 3.",
      source_name = "AEDC"
    ),
    DOSE_LEV_MG = list(
      description = "Levetiracetam amount of the current administration (mg per intake)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (DOSE/500)^0.0443 (FDA review Table 7:6). The review does not define the unit of DOSE; the reference 500 mg matches the adult starting dose per intake (500 mg b.i.d.) and the review's simulation table lists the dose 'per intake', so the column is read as the amount of one administration (see the vignette). Keep it equal to the 'amt' of the dosing records. The review attributes the dose effect to confounding with body weight.",
      source_name = "DOSE"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (CLCR/100)^0.111 (FDA review Table 7:6). The review does not state the estimating equation or whether CLCR is normalised to body surface area. The review's own typical-value simulations (Table 7:12) imply CLCR values that rise with body weight (about 37 mL/min at 12.5 kg to about 150 mL/min at 100 kg), which fits an absolute (not BSA-normalised) clearance in mL/min, so supply the absolute value. The review attributes the CLCR effect to confounding with body weight.",
      source_name = "CLCR"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on KA",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = "Consumed by the ini() nesting syntax 'etaiov_lka ~ ... | OCC', not by a model() expression. The review states that the IOV on KA was added because most children were sampled on more than one occasion (study visit); it does not define the occasion boundaries further. rxode2 draws the occasion effect per subject and occasion only when at least one subject has two or more OCC levels.",
      source_name = "occasion (visit)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 228L,
    n_studies = 5L,
    studies = "UCB studies N151 (exploratory PK, 6-12 y), N159 (pivotal efficacy and safety, 4-16 y), N01010 (multiple-dose PK, 4-12 y), N01052 (single-dose PK, 1 month-4 y) and N157 (long-term follow-up, 1 month-16 y).",
    age_range = "1 month to 18 years",
    age_mean_sd = "9.56 +/- 3.67 years",
    weight_range = "6-101 kg",
    weight_mean_sd = "35.2 +/- 17.3 kg",
    bsa_mean_sd = "1.12 +/- 0.36 m^2",
    disease_state = "Children and adolescents with epilepsy, mostly partial-onset seizures, on levetiracetam as adjunctive therapy to other antiepileptic drugs.",
    dose_range = "10-60 mg/kg/day in two divided doses as tablets or 100 mg/mL oral solution (single 20 mg/kg dose in N01052).",
    regions = "Not stated in the review.",
    co_medication = "Concomitant AEDs (carbamazepine, topiramate, lamotrigine, valproate, phenytoin, oxcarbazepine, felbamate, gabapentin, phenobarbital), grouped as neutral, inducer, inhibitor or inducer plus inhibitor.",
    notes = "Sponsor retrospective NONMEM analysis (study report N01139) of sparse trough and full-profile concentrations, fitted to log-transformed concentrations with the first-order method. Sex and race distributions are not given in the review."
  )

  ini({
    # Final model, FDA review Table 7:6 (PDF p. 75); text equations on PDF p. 63
    lka <- log(1.46); label("Absorption rate constant at age 10 years (1/h)") # Table 7:6 theta_KA = 1.46 [1.04-1.88]
    lcl <- log(2.17); label("Apparent clearance CL/F at 30 kg, 500 mg, CLCR 100 mL/min, no inducer (L/h)") # Table 7:6 theta_CL = 2.17 [2.09-2.25]
    lvc <- log(21.5); label("Apparent volume V/F at 30 kg (L)") # Table 7:6 theta_V = 21.5 [20.1-22.9]; the text equation on PDF p. 63 misprints it as 2.15

    cov_age_ka <- 0.270; label("Power exponent of age on KA (unitless)") # Table 7:6 theta_KA,AGE = 0.270 [0.0583-0.482]
    cov_wt_cl <- 0.640; label("Power exponent of body weight on CL/F (unitless)") # Table 7:6 theta_CL,BW = 0.640 [0.542-0.738]
    cov_eiaed_cl <- 1.22; label("Multiplicative factor on CL/F with a concomitant enzyme-inducing AED (unitless)") # Table 7:6 theta_CL,AEDC = 1.22 [1.16-1.28]
    cov_dose_cl <- 0.0443; label("Power exponent of dose per administration on CL/F (unitless)") # Table 7:6 theta_CL,DOSE = 0.0443 [0.0112-0.0774]
    cov_crcl_cl <- 0.111; label("Power exponent of creatinine clearance on CL/F (unitless)") # Table 7:6 theta_CL,CLCR = 0.111 [0.0236-0.198]
    cov_wt_vc <- 0.901; label("Power exponent of body weight on V/F (unitless)") # Table 7:6 theta_V,BW = 0.901 [0.774-1.03]

    # IIV and IOV: Table 7:6 footnote (b), %CV = sqrt(variance) x 100, so variance = (CV/100)^2
    etalka ~ 1.0 # Table 7:6 IIV in KA 100% -> 1.00^2
    etalcl ~ 0.0361 # Table 7:6 IIV in CL/F 19.0% -> 0.190^2
    etalvc ~ 0.036481 # Table 7:6 IIV in V/F 19.1% -> 0.191^2
    etaiov_lka ~ 1.2544 | OCC # Table 7:6 IOV in KA 112% -> 1.12^2

    # Residual: proportional error coded as additive on log-transformed concentrations
    expSd <- 0.305; label("Residual SD on the log scale (unitless)") # Table 7:6 residual variability 30.5% (sqrt of sigma^2)
  })

  model({
    ka <- exp(lka + etalka + etaiov_lka) * (AGE / 10)^cov_age_ka
    cl <- exp(lcl + etalcl) * (WT / 30)^cov_wt_cl * cov_eiaed_cl^CONMED_EIAED *
      (DOSE_LEV_MG / 500)^cov_dose_cl * (CRCL / 100)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 30)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
