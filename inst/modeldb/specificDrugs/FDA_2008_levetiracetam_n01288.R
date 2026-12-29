FDA_2008_levetiracetam_n01288 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral levetiracetam (KEPPRA tablet and oral",
    "solution) in children with epilepsy aged 1 month to 17 years, fitted by",
    "the sponsor (UCB, Study Report N01288) to 1182 plasma concentrations from",
    "197 patients pooled across six clinical studies, as summarised in the FDA",
    "Office of Clinical Pharmacology pediatric review of NDA 21-035 (2008).",
    "CL/F scales with body weight (power 0.75 x 0.904, reference 25 kg), with a",
    "sigmoid renal-maturation factor of postmenstrual age in months (AGE x 12 +",
    "9; TM50 12.3 months, Hill exponent fixed at 2.5) and a 1.19-fold increase",
    "with a concomitant enzyme-inducing antiepileptic drug. V/F scales with",
    "body weight (power 0.684) and age (power 0.198, reference 8 years).",
    "Log-normal IIV on ka, CL/F and V/F and a proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(pediatric; Best Pharmaceuticals for Children Act) for KEPPRA",
    "(levetiracetam) tablets and oral solution, NDA 21-035 SUPPL-73",
    "(SE5 pediatric supplement submitted in response to a Pediatric Written",
    "Request; submission date 2008-03-18). Reviewers Hao Zhu and Ju-Ping Lai;",
    "review signed 2008-09-05 to 2008-09-08; Drugs@FDA action date",
    "2011-12-16. Section 5.1.1 (summary of sponsor Study Report N01288),",
    "Tables 22-23, PDF pp. 44-50.",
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
      notes = "Reference weight 25 kg (close to the 25.2 kg cohort median) on both CL/F and V/F. CL/F exponent is 0.75 times the estimated multiplier cov_wt_cl (Section 5.1.1 CL/F equation, PDF p. 47).",
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F through the renal-maturation factor of AGE * 12 + 9 (postmenstrual age in months, assuming a 9-month gestation) and V/F as (AGE / 8)^cov_age_vc. Cohort median 7.77 years (range 0.19-16.95).",
      source_name = "AGE"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug indicator; 1 = receiving at least one inducing AED, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Sponsor definition (PDF p. 47): 'equal to 1 for subject not taking inducing AEDs and to 1.19 for subject receiving at least one inducing AED'. The FDA reviewer notes (PDF p. 20) that the sponsor did not name the drugs classed as inducers, and elsewhere describes the indicator as co-administration of 'an inducer or a neutral drug'.",
      source_name = "AEDC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 197,
    n_studies = 6,
    n_observations = 1182,
    age_range = "0.19-16.95 years (median 7.77)",
    weight_range = "5.5-93.2 kg (median 25.2)",
    sex_female_pct = 43.1,
    race_ethnicity = c(Caucasian = 56, Black = 14, Asian = 11, Other = 19),
    disease_state = "Children with epilepsy (partial onset seizures) receiving levetiracetam as adjunctive therapy with one or two other antiepileptic drugs.",
    dose_range = "10-60 mg/kg/day orally in divided doses; a single 20 mg/kg dose in study N01052.",
    regions = "Multinational (UCB pediatric program).",
    studies = "N151 (N0151), N01010, N01052, N01103, N01009, N01148 (review Tables 20-21).",
    notes = "Median body surface area 0.94 m^2 (0.3-2.1); creatinine clearance 75.0 mL/min (13.8-181). 112 males and 85 females. Tablets in older children; oral solution almost only in the youngest. Values from review Section 5.1.1, PDF p. 45."
  )

  ini({
    lka <- log(4.24); label("Absorption rate constant (1/h)") # Table 23: Theta_ka = 4.24 1/h [2.93-5.55], RSE 15.8%
    lcl <- log(1.86); label("Apparent clearance CL/F for a mature 25 kg child without inducing AED (L/h)") # Table 23: Theta_CL = 1.86 L/h [1.76-1.96], RSE 2.84%
    cov_wt_cl <- 0.904; label("Multiplier of the fixed 0.75 allometric exponent of body weight on CL/F (unitless)") # Table 23: Theta_BW,CL = 0.904 [0.795-1.01], RSE 6.13%
    cov_eiaed_cl <- 1.19; label("Multiplicative factor on CL/F with a concomitant inducing AED (unitless)") # Table 23: Theta_AEDC,CL = 1.19 [1.09-1.29], RSE 4.42%
    ltmat50 <- log(12.3); label("Postmenstrual age at 50% renal maturation of CL/F (month)") # Table 23: Theta_MF,CL = 12.3 [9.67-14.9], RSE 10.9%
    hill_mat <- fixed(2.5); label("Hill exponent of the renal-maturation factor (unitless)") # Section 5.1.1 CL/F equation (PDF p. 47): exponent 2.5 printed as a constant
    lvc <- log(17.8); label("Apparent volume V/F for a 25 kg, 8-year-old child (L)") # Table 23: Theta_V = 17.8 L [16.5-19.1], RSE 3.58%
    cov_wt_vc <- 0.684; label("Power exponent of body weight on V/F (unitless)") # Table 23: Theta_BW,V = 0.684 [0.482-0.886], RSE 15.1%
    cov_age_vc <- 0.198; label("Power exponent of age on V/F (unitless)") # Table 23: Theta_AGE,V = 0.198 [0.0851-0.311], RSE 29.1%

    # Table 23 footnote (b): '%CV ... is an approximation taken as the square
    # root of the variance x 100', so omega^2 = (CV/100)^2.
    etalka ~ 0.413449 # Table 23: inter-subject variability in ka 64.3 %CV -> 0.643^2
    etalcl ~ 0.038025 # Table 23: inter-subject variability in CL/F 19.5 %CV -> 0.195^2
    etalvc ~ 0.015625 # Table 23: inter-subject variability in V/F 12.5 %CV -> 0.125^2

    propSd <- 0.307; label("Proportional residual error (fraction)") # Table 23: residual variability 30.7 %CV (square root of sigma^2)
  })

  model({
    ka <- exp(lka + etalka)

    # Renal maturation on postmenstrual age in months (age in years x 12 plus
    # a 9-month gestation), sigmoid with TM50 = tmat50 and Hill = hill_mat.
    pma_month <- AGE * 12 + 9
    mat_cl <- pma_month^hill_mat / (exp(ltmat50)^hill_mat + pma_month^hill_mat)

    cl <- exp(lcl + etalcl) *
      (WT / 25)^(0.75 * cov_wt_cl) *
      cov_eiaed_cl^CONMED_EIAED *
      mat_cl
    vc <- exp(lvc + etalvc) * (WT / 25)^cov_wt_vc * (AGE / 8)^cov_age_vc

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in L give mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
