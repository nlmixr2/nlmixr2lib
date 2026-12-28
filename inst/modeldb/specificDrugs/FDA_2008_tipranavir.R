FDA_2008_tipranavir <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral tipranavir co-administered with low-dose",
    "ritonavir (TPV/r) in HIV-1-infected children aged 2-18 years and adults,",
    "fitted by the FDA pharmacometrics reviewer in NONMEM to 52 children from",
    "Trial 1182.14 pooled with 141 adults from Study 52, and printed in the FDA",
    "Clinical Pharmacology Review (Pediatric, BPCA) of NDA 21-814 SE1-005 /",
    "21-822 / 22-292 (2008). Apparent clearance CL/F and apparent volume V/F",
    "scale with body weight by power functions (reference 70 kg).",
    "Interindividual variability is on CL/F and V/F (none on ka); residual",
    "error is proportional. The printed V (theta3) = 1.30 is encoded as 13.0 L",
    "(see the vignette).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Pediatric, BPCA) for APTIVUS",
    "(tipranavir) capsule and oral solution, NDA 21-814 SE1-005, NDA 21-822 and",
    "NDA 22-292 (application NDA 021814, submission ORIG-1; original accelerated",
    "approval June 22, 2005), sponsor Boehringer Ingelheim, submission date",
    "December 20, 2007, PDUFA date June 21, 2008. Pharmacometric consult",
    "(reviewer Joo Yeon Lee), Appendix 2 'Reviewer's population PK model',",
    "pp. 58-59, Table 13.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021814_Tipranavir_Clinpharm_BPCA.pdf .",
    sep = " "
  )
  vignette <- "FDA_2008_tipranavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "tipranavir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tipranavir",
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
      notes = paste(
        "Power effects on CL/F, (WT/70)^0.83, and on V/F, (WT/70)^0.88",
        "(Review p. 59, Table 13 rows '(WTkg/70)^theta4' and '(WTkg/70)^theta5').",
        "The review states the reference weight of 70 kg (p. 58). Pooled",
        "weights are not tabulated; Trial 1182.14 enrolled children of about",
        "10-90 kg (Review Table 9 bands <=20, 20-40 and >40 kg)."
      ),
      source_name = "WTkg"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 193L,
    n_studies = 2L,
    age_range = "2-18 years (children) pooled with adults",
    weight_range = "not tabulated; children span the <=20, 20-40 and >40 kg bands (Review Table 9)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(
      `children: White` = 71.2,
      `children: Black` = 25.0,
      `children: Asian` = 3.8
    ),
    disease_state = paste(
      "HIV-1 infection, treatment-experienced children (Trial 1182.14) and",
      "adults (Study 52)."
    ),
    dose_range = paste(
      "Children: tipranavir oral solution 290 or 375 mg/m^2 twice daily with",
      "ritonavir 115 or 150 mg/m^2 (maximum 500/200 mg). Adults: TPV/r 500/200",
      "or 750/200 mg twice daily."
    ),
    regions = "not reported",
    notes = paste(
      "52 children from Trial 1182.14 sampled during the first 28 days of",
      "TPV/r oral solution (26 per dose group; 25 female, 48.1%; Review p. 14,",
      "interim-analysis demographics) and 141 adults from Study 52 (Review",
      "p. 58). Adult demographics are not printed in the review; the race",
      "percentages above are the 52 children only."
    )
  )

  ini({
    lka <- log(0.76)
    label("Absorption rate constant (1/h)") # Table 13 'Ka (theta1)' = 0.76 (SE 12.0%)
    lcl <- log(1.25)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Table 13 'CL (theta2)' = 1.25 (SE 4.7%)
    lvc <- log(13.0)
    label("Apparent volume V/F at 70 kg (L)") # Table 13 'V (theta3)' printed 1.30 (SE 10.5%); encoded x10 = 13.0 L, see vignette Assumptions
    cov_wt_cl <- 0.83
    label("Power exponent of WT/70 on CL/F (unitless)") # Table 13 '(WTkg/70)^theta4' = 0.83 (SE 6.1%)
    cov_wt_vc <- 0.88
    label("Power exponent of WT/70 on V/F (unitless)") # Table 13 '(WTkg/70)^theta5' = 0.88 (SE 10.4%)

    # Table 13 'Omega_ka' = 0 (fixed): no random effect on ka.
    etalcl ~ 0.35 # Table 13 'Omega_CL' = 0.35 (SE 15.3%), read as the NONMEM OMEGA variance
    etalvc ~ 0.27 # Table 13 'Omega_V' = 0.27 (SE 75.9%), read as the NONMEM OMEGA variance

    propSd <- 0.6245
    label("Proportional residual SD (fraction)") # Table 13 'Residual variability' = 0.39 (SE 10.1%), read as SIGMA variance; sqrt(0.39) = 0.6245
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
