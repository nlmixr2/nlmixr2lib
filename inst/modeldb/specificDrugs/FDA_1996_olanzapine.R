FDA_1996_olanzapine <- function() {
  description <- paste(
    "One-compartment population PK model for oral olanzapine with first-order",
    "absorption and a two-subpopulation clearance mixture model in adults with",
    "schizophrenia, schizophreniform disorder, or schizoaffective disorder",
    "(FDA NDA 020592 ORIG-1, 1996; sponsor Eli Lilly Study F1D-MC-HGAJ final",
    "model). Apparent clearance splits into a low-clearance subpopulation",
    "(Population 1, 26.9% of patients, CL/F = 13.50 L/h) and a high-clearance",
    "subpopulation (Population 2, 73.1% of patients) in which smoking and sex",
    "modify CL/F (12.01-28.40 L/h). Smoking and sex also modify apparent volume",
    "of distribution across the entire population (788.80-1360.0 L), and ka is",
    "fixed at 0.543 1/h from Study HGAD."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology and Biopharmaceutics Review, NDA 020592 (NDA 20-592)",
    "ORIG-1, Zyprex/Zyprexa (olanzapine), Eli Lilly and Company; reviewer",
    "Robert Z. Harris, Ph.D., review dated 1996-04-29 (Biopharm Day 1996-04-03),",
    "approval date 1996-09-30. Appendix Part VI (Special Populations), Population",
    "Analysis, pp. A-61 to A-64 (PDF pp. 381-384; sponsor Biopharmaceutics",
    "Integrated Summary Psychosis, Eli Lilly and Company, 1995), Table",
    "'Population Parameter Estimates For The Final Model Using Influence Of",
    "Gender And Smoking On Mixture Model For Clearance (Study HGAJ)' and",
    "Figure 27.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/96/020592_Original_Approval_Pkg%20.pdf.",
    sep = " "
  )
  vignette <- "FDA_1996_olanzapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "olanzapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olanzapine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    MIX_FAST_ELIM = list(
      description = paste(
        "Per-subject binary latent mixture-model class indicator for the",
        "olanzapine CL/F mixture in Study HGAJ. 1 = Population 2 (high-clearance",
        "subpopulation, estimated fraction P = 0.731, RSE 6.43%); 0 = Population 1",
        "(low-clearance subpopulation, 1 - P = 0.269, typical CL/F = 13.50 L/h)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Population 1 low-clearance subpopulation, 26.9% of patients)",
      notes = paste(
        "Not a measured clinical covariate; represents the NONMEM $MIXTURE",
        "latent-class assignment from Appendix p. A-63 (footnote d: P = 0.731,",
        "fraction of patients in Population 2; p. A-62 states 27% [245 patients]",
        "belonged to the low-clearance group and 73% to the high-clearance group).",
        "Smoking and sex effects on CL/F apply only when MIX_FAST_ELIM = 1;",
        "smoking and sex effects on Vc/F apply across both subpopulations.",
        "For population simulation, draw MIX_FAST_ELIM ~ Bernoulli(0.731) per",
        "subject (time-fixed)."
      ),
      source_name = "Population 1 / Population 2 (NONMEM mixture model; P = 0.731 for Population 2)"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Baseline time-fixed indicator. Enters Population 2 CL/F (Cl2/FF*) and",
        "all-population Vc/F (Vss/FF*) together with SMOKE via four cell-specific",
        "estimates (Appendix p. A-63). In Population 2, female CL/F is 33.3%",
        "lower than male CL/F among nonsmokers (12.01 vs 18.01 L/h) and 18.8%",
        "lower among smokers (23.06 vs 28.40 L/h); Vc/F is 14.1% lower in female",
        "nonsmokers (788.80 vs 918.0 L) and 29.3% lower in female smokers",
        "(961.52 vs 1360.0 L)."
      ),
      source_name = "Gender (Male / Female)"
    ),
    SMOKE = list(
      description = "Current smoking status indicator (1 = smoker, 0 = nonsmoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (nonsmoker)",
      notes = paste(
        "Baseline time-fixed indicator. Study HGAJ was the only Phase 2/3 trial",
        "in the NDA where smoking status was collected and modeled (Appendix",
        "p. A-62). Enters Population 2 CL/F (Cl2/FF*) and all-population Vc/F",
        "(Vss/FF*) with sex-specific smoking ratios so all four tabulated cell",
        "estimates are reproduced verbatim: smoking raises Population 2 CL/F by",
        "57.7% in males (28.40 vs 18.01 L/h) and 92.0% in females (23.06 vs",
        "12.01 L/h), and raises Vc/F by 48.1% in males (1360.0 vs 918.0 L) and",
        "21.9% in females (961.52 vs 788.80 L)."
      ),
      source_name = "Smoking (Smoker / Nonsmoker)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = paste(
        "Evaluated in the Reference Pharmacokinetic Database (Tables 12-13,",
        "p. A-60) and mentioned in the Population Analysis summary (p. A-61:",
        "'Age was also an important covariate but was less influential on the",
        "model than either smoking or gender'), but not retained in the final",
        "Study HGAJ mixture model (p. A-63). Study HGAJ olanzapine arm mean age",
        "38.7 years, range 18.2-86.0 years (Medical Review Table 7.2.4.2)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 911L,
    n_studies = 1L,
    age_range = "18.2-86.0 years (mean 38.7 years in HGAJ olanzapine arm, N = 1336; Medical Review Table 7.2.4.2)",
    sex_female_pct = 35.0,
    race_ethnicity = c(Caucasian = 80.7, `Non-Caucasian` = 19.3),
    disease_state = paste(
      "Adults with DSM-III-R schizophrenia (83.1%), schizoaffective disorder",
      "(15.0%), or schizophreniform disorder (1.9%) enrolled in multicenter",
      "Phase 3 trial F1D-MC-HGAJ (Medical Review Section 7.2.4)."
    ),
    dose_range = "Oral olanzapine 5, 10, 15, or 20 mg once daily (flexible dose range starting at 5 mg/day; Study HGAJ).",
    regions = "United States and Europe (186 clinical centers; Medical Review Section 7.2.4).",
    mixture_probabilities = c(low_cl = 0.269, high_cl = 0.731),
    notes = paste(
      "Model fitted by the sponsor (Eli Lilly and Company, 1995) using NONMEM",
      "and excerpted in FDA NDA 020592 Clinical Pharmacology and Biopharmaceutics",
      "Review Appendix Part VI, pp. A-61 to A-64. Exact total N in the HGAJ",
      "popPK dataset is not printed verbatim because the sponsor's patient",
      "description page was truncated at p. A-64; p. A-62 states that 27% of",
      "the HGAJ PK population (245 patients) belonged to Population 1 (estimated",
      "1 - P = 0.269), implying ~911 PK-evaluable patients out of 1,336",
      "olanzapine-randomized patients in Study HGAJ (Medical Review Table",
      "7.2.4.2). The absorption rate constant ka = 0.543 1/h was fixed from",
      "Study F1D-MC-HGAD (188 patients: 162 men, 26 women; p. A-63 footnote a",
      "and p. A-64). Table B (p. A-62) also summarizes gender-only mixture",
      "models for HGAD, E003, and a Combined 4-study pool (HGAD, E003, HGAP,",
      "HGAJ; 1,711 patients), but prints neither inter-individual variability",
      "(Omega) nor residual error (Sigma) for those analyses, so only the",
      "complete Study HGAJ final model is packaged here."
    )
  )

  ini({
    # Absorption rate constant fixed from Study HGAD final model (p. A-63 footnote a).
    lka <- fixed(log(0.543))
    label("First-order oral absorption rate constant, from Study HGAD (1/h)") # Appendix p. A-63 table: ka = 0.543 1/h, footnote a 'Value fixed from the final model in study HGAD'

    # Population 1 (low-clearance subpopulation, MIX_FAST_ELIM = 0, fraction 1 - P = 0.269).
    # Smoking and gender were important on CL only in Population 2 (p. A-62).
    lcl_mix1 <- log(13.50)
    label("Apparent oral clearance CL/F in Population 1 low-clearance subpopulation (L/h)") # Appendix p. A-63 table: Population 1 Cl1/FF* = 13.50 L/h (Precision 5.53% CV)

    # Population 2 (high-clearance subpopulation, MIX_FAST_ELIM = 1, fraction P = 0.731,
    # Precision 6.43% CV). Parameterised around the canonical male nonsmoker reference
    # (SEXF = 0, SMOKE = 0; 18.01 L/h) with exact log-ratios reproducing all four
    # reported smoking-by-sex cells including their interaction.
    lcl_mix2 <- log(18.01)
    label("Apparent oral clearance CL/F in Population 2 male nonsmokers (L/h)") # Appendix p. A-63 table: Population 2 Cl2/FF* Male Nonsmoker = 18.01 L/h (Precision 4.84% CV)
    cov_sexf_cl <- log(12.01 / 18.01)
    label("Log ratio of Population 2 CL/F in female vs male nonsmokers (unitless)") # Appendix p. A-63 table: Population 2 Cl2/FF* Female Nonsmoker = 12.01 L/h (Precision 7.02% CV) vs Male Nonsmoker 18.01 L/h
    cov_smoke_cl_male <- log(28.40 / 18.01)
    label("Log ratio of Population 2 CL/F in male smokers vs male nonsmokers (unitless)") # Appendix p. A-63 table: Population 2 Cl2/FF* Male Smoker = 28.40 L/h (Precision 2.91% CV) vs Male Nonsmoker 18.01 L/h
    cov_smoke_cl_female <- log(23.06 / 12.01)
    label("Log ratio of Population 2 CL/F in female smokers vs female nonsmokers (unitless)") # Appendix p. A-63 table: Population 2 Cl2/FF* Female Smoker = 23.06 L/h (Precision 3.82% CV) vs Female Nonsmoker 12.01 L/h

    # Apparent volume of distribution Vss/FF* across the entire population (both mixture
    # subpopulations, p. A-62). Parameterised around the canonical male nonsmoker
    # reference (SEXF = 0, SMOKE = 0; 918.0 L) with exact log-ratios reproducing all
    # four reported smoking-by-sex cells.
    lvc <- log(918.0)
    label("Apparent central volume of distribution Vc/F in male nonsmokers (L)") # Appendix p. A-63 table: Vss/FF* Male Nonsmoker = 918.0 L (Precision 13.19% CV)
    cov_sexf_vc <- log(788.80 / 918.0)
    label("Log ratio of Vc/F in female vs male nonsmokers (unitless)") # Appendix p. A-63 table: Vss/FF* Female Nonsmoker = 788.80 L (Precision 12.12% CV) vs Male Nonsmoker 918.0 L
    cov_smoke_vc_male <- log(1360.0 / 918.0)
    label("Log ratio of Vc/F in male smokers vs male nonsmokers (unitless)") # Appendix p. A-63 table: Vss/FF* Male Smoker = 1360.0 L (Precision 8.46% CV) vs Male Nonsmoker 918.0 L
    cov_smoke_vc_female <- log(961.52 / 788.80)
    label("Log ratio of Vc/F in female smokers vs female nonsmokers (unitless)") # Appendix p. A-63 table: Vss/FF* Female Smoker = 961.52 L (Precision 17.11% CV) vs Female Nonsmoker 788.80 L

    # Inter-individual variability. Page A-61 states a constant coefficient of variation
    # (CCV) model was used; Figure 27 (p. A-64) plots the mixture clearance components as
    # log-normal curves on Ln(Clearance). Log-normal variances omega^2 = log(1 + CV^2)
    # reproduce the tabulated %CV exactly on the linear scale and ensure strictly positive
    # clearances and volumes (critical for Vss/FF* where CV = 97.62%). No IIV on ka.
    etalcl_mix1 ~ log(1 + 0.3536^2) # Appendix p. A-63 table: Population 1 CL Omega = 35.36% CV (Precision 16.16% CV), footnote b; variance = 0.1178
    etalcl_mix2 ~ log(1 + 0.2592^2) # Appendix p. A-63 table: Population 2 CL Omega = 25.92% CV (Precision 11.56% CV), footnote c; variance = 0.0650
    etalvc      ~ log(1 + 0.9762^2) # Appendix p. A-63 table: Vss/FF* Omega = 97.62% CV (Precision 31.58% CV); variance = 0.6694

    # Residual variability: constant coefficient of variation (proportional) model (p. A-61).
    propSd <- 0.1766
    label("Proportional residual error SD (fraction)") # Appendix p. A-63 table: Intraindividual Variability Sigma = 17.66% CV (Precision 6.22% CV)
  })

  model({
    # 1. Subpopulation and smoking-by-sex covariate terms
    mix_fast <- MIX_FAST_ELIM
    mix_slow <- 1 - mix_fast
    smoke_cl <- SMOKE * ((1 - SEXF) * cov_smoke_cl_male + SEXF * cov_smoke_cl_female)
    smoke_vc <- SMOKE * ((1 - SEXF) * cov_smoke_vc_male + SEXF * cov_smoke_vc_female)

    # 2. Individual PK parameters
    ka <- exp(lka)
    cl_mix1 <- exp(lcl_mix1 + etalcl_mix1)
    cl_mix2 <- exp(lcl_mix2 + cov_sexf_cl * SEXF + smoke_cl + etalcl_mix2)
    cl <- mix_slow * cl_mix1 + mix_fast * cl_mix2
    vc <- exp(lvc + cov_sexf_vc * SEXF + smoke_vc + etalvc)

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system -- one-compartment with first-order oral absorption (p. A-61)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Observation and residual error. Doses in mg and vc in L give mg/L;
    #    multiplying by 1000 converts to ng/mL (ClinPharm review units).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
