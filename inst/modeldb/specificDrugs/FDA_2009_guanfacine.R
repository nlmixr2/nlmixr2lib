FDA_2009_guanfacine <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and lag",
    "time for guanfacine extended-release (SPD503) in pediatric patients",
    "(6-17 years) with ADHD (FDA 2009 NDA 022037 sponsor model)"
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology Review (Pediatric Clinical",
    "Pharmacology Review, PREA), NDA 022037 (NDA 22-037) ORIG-1 (N000),",
    "guanfacine hydrochloride extended-release tablets (SPD503; Intuniv),",
    "review dated 2007-06-04, NDA decision date 2009-09-02.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22037_guanfacine_cliinpharm_PREA.pdf.",
    "Same sponsor pediatric population PK model subsequently published in",
    "Knebel et al. (2015), Population Pharmacokinetic Modeling of Guanfacine",
    "in Pediatric Patients, doi:10.1007/s40262-015-0245-7.",
    sep = " "
  )
  vignette <- "FDA_2009_guanfacine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "guanfacine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "guanfacine",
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
        "Allometric scaling with reference weight 50 kg: fixed exponent 0.75",
        "on CL/F and fixed exponent 1 on V/F (FDA NDA 022037 Clinical",
        "Pharmacology Review, p. 24)."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; reference for typical CL/F = 33.1 L/h)",
      notes = paste(
        "Multiplicative power-of-indicator effect theta5^SEX on CL/F with",
        "theta5 = 0.960 (8% SE; bootstrap 95% CI 0.824-1.10). Reference",
        "covariates on p. 24 state male = 0, so source SEX maps directly to",
        "canonical SEXF (1 = female, 0 = male) without inversion."
      ),
      source_name = "SEX"
    ),
    RACE_WHITE = list(
      description = "White (Caucasian) race indicator (1 = Caucasian/White, 0 = non-Caucasian)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (Caucasian/White; reference for typical CL/F = 33.1 L/h)",
      notes = paste(
        "Multiplicative power-of-indicator effect theta6^RACE on CL/F with",
        "theta6 = 1.05 (8% SE; bootstrap 95% CI 0.878-1.23). Reference",
        "covariates on p. 24 state Caucasian = 0, so source RACE = 1 - RACE_WHITE",
        "inverts canonical RACE_WHITE (1 = White, 0 = non-White). Applied as",
        "cov_race_white_cl^(1 - RACE_WHITE) in model() so Caucasian subjects take",
        "factor 1 and non-Caucasian subjects take factor 1.05, preserving both",
        "typical CL/F = 33.1 L/h and theta6 = 1.05 verbatim."
      ),
      source_name = "RACE (values inverted: RACE = 1 - RACE_WHITE)"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling on CL/F normalized to reference age 12 years:",
        "(AGE / 12)^theta7 with theta7 = 0.0358 (347% SE; bootstrap 95% CI",
        "-0.240 to 0.329; FDA NDA 022037 Clinical Pharmacology Review, p. 24)."
      ),
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 159L,
    n_studies = 3L,
    age_range = "6-17 years (Study 107: 7-16 years, mean 11.8; Study 203: 6-12 years, median 11; Study 206: 6-17 years)",
    weight_range = "Study 107: 25.2-73.5 kg (55.5-162 lb, mean 45.9 kg); Study 203: 24.9-58.5 kg (55-129 lb, mean 39.9 kg); Study 206 demographics not tabulated in review",
    sex_female_pct = 27.1,
    race_ethnicity = "Study 107 (n=28): 75.0% White, 17.9% Black or African-American, 7.1% Other (Table 6). Study 203 (n=20): 65.0% Caucasian, 30.0% Black, 5.0% Other (Table 46). Study 206 race breakdown not tabulated in review.",
    disease_state = "Children and adolescents (ages 6-17 years) with attention-deficit/hyperactivity disorder (ADHD)",
    dose_range = "1 to 4 mg/day oral extended-release guanfacine (SPD503) single and multiple once-daily doses",
    regions = "United States (multi-center Phase I and Phase II pediatric trials)",
    studies = "Pooled pediatric PK data from three Shire clinical trials: SPD503-107 (Phase I, n=28, 2 mg single dose and 2-4 mg QD), SPD503-203 (Phase II, n=20, 1 mg single dose and 1-4 mg QD), and SPD503-206 (Phase II, 182 enrolled, 111 active PK profiles in Figure 31 / 109 in Table 51 NCA at 1-3 mg QD).",
    notes = paste(
      "The FDA Clinical Pharmacology Review (pp. 23-24) states that the",
      "sponsor's population PK model pooled Studies SPD503-107, SPD503-203,",
      "and SPD503-206, but does not print the exact final population-PK",
      "subject or observation count. n_subjects = 159 is the sum of subjects",
      "with PK profiles reported across the three contributing studies",
      "(28 in Study 107 Table 6 + 20 in Study 203 Table 46 + 111 active-arm",
      "PK subjects in Study 206 Figure 31; Table 51 NCA summarizes 109).",
      "sex_female_pct = 27.1% reflects the combined Study 107 + Study 203",
      "demographic tables (13/48 female), as Study 206 baseline demographics",
      "are not tabulated in the review."
    )
  )

  ini({
    # Structural PK parameters for the reference pediatric patient
    # (Caucasian, male, 12 years, 50 kg); FDA NDA 022037 Clinical
    # Pharmacology Review, p. 24 parameter table and prose below table.
    lcl <- log(33.1)
    label("Apparent clearance CL/F at 50 kg, 12 years, male, Caucasian reference (L/h)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: 'CL/F (L/hr) = theta1' = 33.1 (5% SE), bootstrap 95% CI (30.2, 36.4)

    lvc <- log(804)
    label("Apparent central volume of distribution V/F at 50 kg reference (L)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: 'V/F (L/kg) [sic] = theta2' = 804 (6% SE), bootstrap 95% CI (703, 900); prose on pp. 14, 24, and 28 confirms unit is L ('V2/F, 804 (703, 900) L')

    lka <- log(0.552)
    label("First-order absorption rate constant Ka (1/h)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: 'Ka (hr^-1) = theta3' = 0.552 (10% SE), bootstrap 95% CI (0.437, 0.670)

    ltlag <- log(0.651)
    label("Absorption lag time ALAG (h)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: 'Lag Time (hr) = theta4' = 0.651 (3% SE), bootstrap 95% CI (0.608, 0.697)

    # Allometric weight scaling exponents (held constant; printed as NA for %SE and CI)
    cov_wt_cl <- fixed(0.75)
    label("Allometric weight exponent on CL/F (unitless)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: '*(WT/50)^0.75', Estimate NA, Bootstrap 95% CI NA

    cov_wt_vc <- fixed(1)
    label("Allometric weight exponent on V/F (unitless)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: '*(WT/50)^1', Estimate NA, Bootstrap 95% CI NA

    # Estimated covariate effects on CL/F (full covariate model)
    cov_sexf_cl <- 0.960
    label("Multiplicative ratio on CL/F for female vs male reference (unitless)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: '*theta5^SEX' = 0.960 (8% SE), bootstrap 95% CI (0.824, 1.10)

    cov_race_white_cl <- 1.05
    label("Multiplicative ratio on CL/F for non-Caucasian vs Caucasian reference (unitless)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: '*theta6^RACE' = 1.05 (8% SE), bootstrap 95% CI (0.878, 1.23); applied as cov_race_white_cl^(1 - RACE_WHITE)

    cov_age_cl <- 0.0358
    label("Power exponent of age normalized to 12 years on CL/F (unitless)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: '*(AGE/12)^theta7' = 0.0358 (347% SE), bootstrap 95% CI (-0.240, 0.329)

    # Interindividual variability: full 3x3 covariance block on CL/F, V/F, and Ka.
    # Table prints CV% = sqrt(omega^2) * 100 (42.4%, 55.5%, 89.1%) and correlations
    # r(CL/F, V/F) = -0.003, r(CL/F, Ka) = -0.125, r(V/F, Ka) = 0.890 (row label
    # prints 'Omega 2.4 COVV/F-Ka', a typographical slip for Omega 2.3).
    etalcl + etalvc + etalka ~ c(
      0.180,
      -0.000722, 0.308,
      -0.0473,   0.440, 0.793
    ) # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: Omega_1.1=0.180 (14% SE), Omega_1.2=-0.000722 (3470% SE), Omega_2.2=0.308 (17% SE), Omega_1.3=-0.0473 (87% SE), Omega_2.3[printed 2.4]=0.440 (16% SE), Omega_3.3=0.793 (15% SE)

    # Combined proportional and additive residual error
    propSd <- sqrt(0.0464)
    label("Proportional residual error SD (fraction)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: sigma^2_pro = 0.0464 (10% SE), CV% = 21.5, bootstrap 95% CI (0.0377, 0.0552)

    addSd <- sqrt(0.0205)
    label("Additive residual error SD (ng/mL)")
    # FDA NDA 022037 Clinical Pharmacology Review, p. 24 table: sigma^2_add = 0.0205 (24% SE), SD = 0.143 ng/mL, bootstrap 95% CI (0.0125, 0.0340)
  })

  model({
    # 1. Covariate multipliers on CL/F and V/F (reference: 50 kg, 12 years, male, Caucasian)
    race_cl <- cov_race_white_cl^(1 - RACE_WHITE)
    sex_cl <- cov_sexf_cl^SEXF
    age_cl <- (AGE / 12)^cov_age_cl

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * (WT / 50)^cov_wt_cl * sex_cl * race_cl * age_cl
    vc <- exp(lvc + etalvc) * (WT / 50)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment ODE system with first-order absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation (mg / L = ug/mL; multiply by 1000 for ng/mL) and residual error
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
