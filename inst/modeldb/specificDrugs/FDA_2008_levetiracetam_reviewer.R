FDA_2008_levetiracetam_reviewer <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral levetiracetam in children with epilepsy",
    "aged 2 months to 17 years, refitted by the FDA pharmacometrics reviewer to",
    "the sponsor's pooled pediatric dataset (1182 concentrations, 197 patients,",
    "six studies) in the Office of Clinical Pharmacology pediatric review of",
    "NDA 21-035 (2008). Same structure and variability model as the sponsor's",
    "N01288 model, but the renal-maturation factor is replaced by a hyperbolic",
    "age function AGE / (0.295 + AGE) (age in years) on CL/F: CL/F = 1.89 x",
    "(WT/25)^(0.75 x 0.873) x 1.21^AEDC x AGE / (0.295 + AGE) and",
    "V/F = 17.8 x (WT/25)^0.678 x (AGE/8)^0.199. The reviewer used this model",
    "for the dosing simulations behind the two-step pediatric dose for patients",
    "aged 1 month to 4 years. Log-normal IIV on ka, CL/F and V/F and a",
    "proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(pediatric; Best Pharmaceuticals for Children Act) for KEPPRA",
    "(levetiracetam) tablets and oral solution, NDA 21-035 SUPPL-73",
    "(SE5 pediatric supplement submitted in response to a Pediatric Written",
    "Request; submission date 2008-03-18). Reviewers Hao Zhu and Ju-Ping Lai;",
    "review signed 2008-09-05 to 2008-09-08; Drugs@FDA action date",
    "2011-12-16. Section 3.3.3.2 (FDA reviewer's population PK analysis),",
    "Tables 15-17 and Equations 3-5, PDF pp. 30-35.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021035s073_Levetiracetam_Clinpharm_BPCA.pdf"
  )
  vignette <- "FDA_2008_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot")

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
      notes = "Reference weight 25 kg on CL/F and V/F (Equations 3-4, PDF p. 32). CL/F exponent is 0.75 times the estimated multiplier cov_wt_cl.",
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F as AGE / (age50_cl + AGE) and V/F as (AGE / 8)^cov_age_vc. Age is in years: Figure 11A plots AGE / (AGE + 0.295) rising from about 0.2 at 1 month to above 0.9 after 3 years, and the review states the age effect on clearance diminishes after 3-4 years (PDF p. 31).",
      source_name = "AGE"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug indicator; 1 = receiving an inducing comedication, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "The reviewer refitted the sponsor's dataset, whose indicator AEDC the sponsor defines as at least one inducing AED (PDF p. 47). The reviewer's own wording (PDF p. 32) is 'if it is an inducer or a neutral drug, the equation is multiplied by 1.21; otherwise the equation is multiplied by 1', and PDF p. 20 adds that the sponsor did not name the drugs classed as inducers or neutral.",
      source_name = "AEDC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 197,
    n_studies = 6,
    n_observations = 1182,
    age_range = "2 months to 17 years (0.19-16.95 years; median 7.77)",
    weight_range = "5.5-93.2 kg (median 25.2)",
    sex_female_pct = 43.1,
    race_ethnicity = c(Caucasian = 56, Black = 14, Asian = 11, Other = 19),
    disease_state = "Children with epilepsy (partial onset seizures) receiving levetiracetam as adjunctive therapy with one or two other antiepileptic drugs.",
    dose_range = "10-60 mg/kg/day orally in divided doses; a single 20 mg/kg dose in study N01052.",
    regions = "Multinational (UCB pediatric program).",
    studies = "N151, N01009, N01148, N01010, N01052, N01103 (sponsor dataset nonmem.xpt; review Section 3.3.3.2.1).",
    notes = "Same dataset as the sponsor's N01288 analysis (FDA_2008_levetiracetam_n01288). Demographics from review Section 5.1.1 (PDF p. 45) and Figure 10."
  )

  ini({
    lka <- log(4.67); label("Absorption rate constant (1/h)") # Table 17: Ka = 4.67
    lcl <- log(1.89); label("Apparent clearance CL/F scale for a 25 kg child without inducing AED, before the age factor (L/h)") # Table 17: theta1 = 1.89; Equation 3 coefficient 1.89
    cov_wt_cl <- 0.873; label("Multiplier of the fixed 0.75 allometric exponent of body weight on CL/F (unitless)") # Equation 3: exponent 0.75 x 0.873 (Table 17 theta2 = 0.87; Equation 5 exponent 0.655 = 0.75 x 0.873)
    lage50_cl <- log(0.295); label("Age at half of the hyperbolic age factor on CL/F (year)") # Table 17: theta3 = 0.295; Equation 3 AGE / (0.295 + AGE)
    cov_eiaed_cl <- 1.21; label("Multiplicative factor on CL/F with a concomitant inducing AED (unitless)") # Table 17: theta4 = 1.21; Equation 3 1.21^(AEDC)
    lvc <- log(17.8); label("Apparent volume V/F for a 25 kg, 8-year-old child (L)") # Table 17: theta5 = 17.8; Equation 4
    cov_wt_vc <- 0.678; label("Power exponent of body weight on V/F (unitless)") # Table 17: theta6 = 0.678; Equation 4
    cov_age_vc <- 0.199; label("Power exponent of age on V/F (unitless)") # Table 17: theta7 = 0.199; Equation 4

    # Percent CVs read as sqrt(omega^2) x 100, the convention the same review
    # states for the sponsor's tables (Table 23 footnote b).
    etalka ~ 0.1369 # Table 17: IIV on Ka 37.0% -> 0.370^2
    etalcl ~ 0.054289 # Table 17: IIV on CL 23.3% -> 0.233^2
    etalvc ~ 0.013689 # Table 17: IIV on V 11.7% -> 0.117^2

    propSd <- 0.309; label("Proportional residual error (fraction)") # Table 17: Residual 30.9%
  })

  model({
    ka <- exp(lka + etalka)

    cl <- exp(lcl + etalcl) *
      (WT / 25)^(0.75 * cov_wt_cl) *
      cov_eiaed_cl^CONMED_EIAED *
      AGE / (exp(lage50_cl) + AGE)
    vc <- exp(lvc + etalvc) * (WT / 25)^cov_wt_vc * (AGE / 8)^cov_age_vc

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in L give mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
