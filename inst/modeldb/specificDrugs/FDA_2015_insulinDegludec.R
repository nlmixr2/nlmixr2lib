FDA_2015_insulinDegludec <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption through a",
    "single transit compartment for subcutaneous insulin degludec (IDeg, from",
    "Ryzodeg 70/30 or standalone IDeg) in pediatric and adult patients with",
    "type 1 diabetes mellitus (FDA 2015; NDA 203313/S-02 pediatric clinical",
    "pharmacology review)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Clinical Pharmacology Review for",
    "Ryzodeg 70/30 (insulin degludec/insulin aspart), NDA 203313/S-02 (Serial",
    "0069, pediatric efficacy supplement; original NDA/BLA 203313 approved",
    "2015-09-25; pediatric supplement submitted 2016-02-16, review signed",
    "2016-11-13, Reference ID 4012824). Sponsor population PK model (Novo",
    "Nordisk Inc., Module 5.3.3.5, Modelling Report for Ryzodeg, p. 49)",
    "independently verified by FDA reviewers (R. Singh, N. Mehrotra, M.",
    "Khurana).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/44_203313%20insulin%20degludec-insulin%20aspart%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2015_insulinDegludec"
  units <- list(time = "h", dosing = "U", concentration = "pmol/L")

  compartmentData <- list(
    depot = list(
      analyte = "insulin degludec",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "insulin degludec",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "insulin degludec",
      units = "U",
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
      notes = paste(
        "Allometric scaling on CL/F and V/F normalized to 75 kg (verified to",
        "<0.3% against steady-state AUC and Cmax curves in Figures 1, 3, and 8;",
        "see vignette Assumptions and deviations)."
      ),
      source_name = "Body Weight"
    ),
    RACE_ASIAN = list(
      description = "Asian Non-Indian race indicator (1 = Asian Non-Indian, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White when RACE_OTHER is also 0)",
      notes = paste(
        "Exponential effect exp(cov_race_asian_cl * RACE_ASIAN) on CL/F",
        "(exp(0.424) = 1.53, 53% higher CL/F than White; Section 2.3.1 p. 9).",
        "All 22 Asian Non-Indian subjects were enrolled in Japan in Trial 3561",
        "(Table 4 p. 17). Paired with RACE_OTHER so both = 0 selects White."
      ),
      source_name = "Asian Non-Indian"
    ),
    RACE_OTHER = list(
      description = "Other non-White, non-Asian-Non-Indian race indicator (1 = Other, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White when RACE_ASIAN is also 0)",
      notes = paste(
        "Exponential effect exp(cov_race_other_cl * RACE_OTHER) on CL/F. Pools",
        "Black or African American (N = 5), Native Hawaiian or other Pacific",
        "Islander (N = 1), Other (N = 10), and Missing (N = 2) per Appendix 4.1",
        "p. 15 and Table 4 p. 17. Paired with RACE_ASIAN so both = 0 selects White."
      ),
      source_name = "Other"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age (screened as categorical age groups: 1-5, 6-11, 12-17, 18-65 years)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL/F in forward inclusion; not significant once body weight was included (Appendix 4.1, pp. 15-16)."
    ),
    BMIZ = list(
      description = "Body mass index z-score (screened as categorical: <-1, -1 to +1, >+1)",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL/F in forward inclusion; not significant and not retained (Appendix 4.1, pp. 15-16)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL/F as gender in forward inclusion; not significant and not retained (Appendix 4.1, pp. 15-16)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 243L,
    n_studies = 3L,
    age_range = "1.5-57.0 years",
    age_mean = "12.1 years (SD 7.0)",
    weight_range = "11.2-102.0 kg",
    weight_mean = "45.1 kg (SD 21.1)",
    bmi_range = "12.9-34.5 kg/m^2 (mean 19.7, SD 3.8)",
    bmi_zscore_range = "-2.97 to 3.51 (mean 0.59, SD 1.01)",
    sex_female_pct = 44.4,
    race_ethnicity = c(
      White = 84,
      Asian_Non_Indian = 9,
      Other = 4,
      Black_or_African_American = 2,
      Missing = 1,
      Native_Hawaiian_or_Pacific_Islander = 0.4
    ),
    disease_state = "Type 1 diabetes mellitus (children, adolescents, and adults)",
    dose_range = "0.35 U/kg single-dose IDeg (from 0.5 U/kg IDegAsp, Trial 1982), 0.4 U/kg single-dose IDeg (Trial 1995), and once-daily titrated IDeg over 26 weeks (Trial 3561)",
    regions = "Germany (33%), USA (23%), Russia (9%), Japan (9%), Bulgaria (6%), Netherlands (5%), Finland (4%), Great Britain (3%), Italy (3%), Macedonia (3%), South Africa (2%), France (1%)",
    notes = paste(
      "Demographics from Tables 3 and 4 (pp. 16-17, sourced from NDA 203313",
      "Module 5.3.3.5, pp. 22-23): Trial 3561 (N = 169), Trial 1995 (N = 36),",
      "Trial 1982 (N = 38), total N = 243 (note: Section 1.3 prose p. 4 cites",
      "174 + 75 prior to dataset summary). Sponsor-fitted popPK model",
      "independently verified by FDA reviewers in NONMEM 7.3 (Section 4.2)."
    )
  )

  ini({
    # Structural PK parameters (Table 5, p. 19; NDA 203313 Module 5.3.3.5 p. 49)
    lka <- log(0.0450); label("Absorption rate constant (1/h)") # Table 5 (p. 19): KA = 0.0450 1/h (8.20% RSE, 95% CI [0.0378; 0.0522])
    lktr <- log(0.818); label("Transit rate constant (1/h)") # Table 5 (p. 19): KT = 0.818 1/h (12.0% RSE, 95% CI [0.626; 1.01]); Table 2 lists 0.819
    lcl <- log(1.68); label("Apparent clearance for a 75 kg White subject (L/h)") # Table 5 (p. 19): CL/F = 1.68 L/h (4.73% RSE, 95% CI [1.52; 1.84])
    lvc <- log(10.6); label("Apparent volume of distribution for a 75 kg subject (L)") # Table 5 (p. 19): V/F = 10.6 L (13.4% RSE, 95% CI [7.79; 13.4])

    # Allometric body-weight exponents (Table 5, p. 19)
    cov_wt_cl <- 0.982; label("Allometric exponent of body weight on apparent clearance (unitless)") # Table 5 (p. 19): theta_wt,CL = 0.982 (7.38% RSE, 95% CI [0.840; 1.12])
    cov_wt_vc <- 1.13; label("Allometric exponent of body weight on apparent volume (unitless)") # Table 5 (p. 19): theta_wt,V = 1.13 (19.3% RSE, 95% CI [0.705; 1.56])

    # Exponential race effects on CL/F relative to White (Table 5, p. 19; Section 2.3.1 p. 9)
    cov_race_asian_cl <- 0.424; label("Exponential race coefficient for Asian Non-Indian on apparent clearance (unitless)") # Table 5 (p. 19): theta_Asian Non-Indian = 0.424 (18.5% RSE, 95% CI [0.270; 0.578])
    cov_race_other_cl <- -0.133; label("Exponential race coefficient for Other race on apparent clearance (unitless)") # Table 5 (p. 19): theta_Other = -0.133 (153% RSE, 95% CI [-0.532; 0.266])

    # Inter-individual variability: omega^2 = log(CV^2 + 1) (Table 5, p. 19)
    etalcl ~ 0.23444 # Table 5 (p. 19): IIV - CL/F = 51.4% CV (2.45% shrinkage); log(0.514^2 + 1) = 0.23444
    etalvc ~ 0.18665 # Table 5 (p. 19): IIV - V/F = 45.3% CV (46.2% shrinkage); log(0.453^2 + 1) = 0.18665

    # Combined proportional + additive residual error (Table 5, p. 19)
    propSd <- 0.189; label("Proportional residual error (fraction)") # Table 5 (p. 19): Sigma1 = 18.9% CV (11.2% shrinkage)
    addSd <- 107; label("Additive residual error (pmol/L)") # Table 5 (p. 19): Sigma2 = 107 pmol/L SD (10.8% shrinkage)
  })

  model({
    # 1. Derived covariate terms (reference: 75 kg White subject)
    race_cl <- exp(cov_race_asian_cl * RACE_ASIAN + cov_race_other_cl * RACE_OTHER)

    # 2. Individual PK parameters
    ka <- exp(lka)
    ktr <- exp(lktr)
    cl <- exp(lcl + etalcl) * (WT / 75)^cov_wt_cl * race_cl
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system: one-compartment with first-order absorption through a single transit compartment
    # (Appendix 4.1, p. 15; serial linear chain depot -> transit1 -> central is commutative in ktr and ka)
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    # 5. Observation and combined residual error
    # Unit conversion: 1 U insulin degludec = 6 nmol = 6000 pmol (100 U/mL = 600 nmol/mL)
    u_to_pmol <- 6000
    Cc <- u_to_pmol * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
