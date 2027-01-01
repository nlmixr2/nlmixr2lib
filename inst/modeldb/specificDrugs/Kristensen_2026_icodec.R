Kristensen_2026_icodec <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "elimination for once-weekly subcutaneous insulin icodec in adults with",
    "type 1 or type 2 diabetes, pooled from one phase II and four phase III",
    "(ONWARDS 2, 3, 4 and 6) trials (Kristensen 2026, full covariate model).",
    "Apparent clearance carries age-band, sex, diabetes-type, race (Asian",
    "split by country of residence), ethnicity, body-weight power, serum",
    "albumin power and anti-insulin icodec antibody peak-titre quartile",
    "effects; apparent volume carries a body-weight power. ka fixed at",
    "0.175 1/h."
  )
  reference <- paste(
    "Kristensen NR, Haridas MP, Philis-Tsimikas A, Ribel-Madsen R, Mathieu C.",
    "The Effect of Intrinsic Factors on the Pharmacokinetics of Once-Weekly",
    "Insulin Icodec in Type 1 and Type 2 Diabetes: A Population",
    "Pharmacokinetic Analysis of Phase II and Phase III Trials.",
    "Clin Pharmacokinet. 2026;65(12):1891-1903. doi:10.1007/s40262-026-01710-9",
    "(Electronic Supplementary Material Table S3, full model).",
    "Unit conversion 1 U icodec = 6 nmol from the 700 U/mL formulation and its",
    "4,200 nmol/mL strength (Philis-Tsimikas A et al. Drugs. 2025;85:1253-1268.",
    "doi:10.1007/s40265-025-02201-0; Eto T et al. J Diabetes Investig.",
    "2025;16:476-484. doi:10.1111/jdi.14384), as in Lin_2026_icodec_onwards1."
  )
  vignette <- "Kristensen_2026_icodec"
  units <- list(time = "h", dosing = "U", concentration = "pmol/L")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value (not time-varying). Power model on CL/F and V/F",
        "normalised by the analysis-population median, 83.1 kg; the median is",
        "not printed and was back-solved from the two Discussion Cmax values",
        "(see the vignette)."
      ),
      source_name = "BW"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Paper reports g/dL (4.5 +/- 0.3 g/dL, Table 4); canonical column is",
        "g/L and is converted to g/dL in model(). Power model on CL/F",
        "normalised by the analysis-population median, taken as 4.5 g/dL",
        "(the median is not printed; the mean is 4.5 g/dL)."
      ),
      source_name = "ALB"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only through the paper's age bands: 18-64 y (reference),",
        "65-74 y and >= 75 y, derived inside model()."
      ),
      source_name = "Age group"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference",
      notes = "The paper's male indicator is 1 - SEXF; the male/female CL/F ratio is 1.00.",
      source_name = "Sex"
    ),
    DIS_DIAB_TYPE2 = list(
      description = "Type 2 diabetes indicator (1 = T2D, 0 = T1D)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (T2D) is the paper's reference",
      notes = paste(
        "Every participant had diabetes (DIS_DIAB = 1), so the paper's T1D",
        "indicator is 1 - DIS_DIAB_TYPE2. All T1D participants came from",
        "ONWARDS 6."
      ),
      source_name = "Diabetes type"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; the paper's reference race group is White",
      notes = paste(
        "Asian participants were split by country of residence: Japan",
        "(REGION_JAPAN = 1), mainland China or Taiwan (REGION_CHINA = 1) and",
        "other countries (neither). American Indian or Alaska Native, Native",
        "Hawaiian or Other Pacific Islander, Other and not-reported race were",
        "pooled with White."
      ),
      source_name = "Race"
    ),
    REGION_JAPAN = list(
      description = "Resident in Japan (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "All participants living in Japan were Asian; the Japan effect applies to RACE_ASIAN * REGION_JAPAN.",
      source_name = "Asian (Japan)"
    ),
    REGION_CHINA = list(
      description = "Resident in mainland China or Taiwan (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = paste(
        "The paper's China group pools mainland China and Taiwan (all ONWARDS",
        "3); set REGION_CHINA = 1 for both. All were Asian; the effect applies",
        "to RACE_ASIAN * REGION_CHINA."
      ),
      source_name = "Asian (China)"
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; the paper's reference race group is White",
      notes = NULL,
      source_name = "Black or African American"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not Hispanic or Latino)",
      notes = "Reported as ethnicity, separately from race; not-reported ethnicity was pooled with not Hispanic or Latino.",
      source_name = "Ethnicity"
    ),
    ADA_PEAK_TITER_QUARTILE_1 = list(
      description = paste(
        "Anti-insulin icodec antibody peak-titre band 1 (1 = antibody-positive",
        "with peak titre in the first quartile of the antibody-positive",
        "peak-titre distribution, as banded by the authors; 0 = otherwise).",
        "The authors' band cut-points are unpublished, so it cannot be derived",
        "from ADA_TITER"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = paste(
        "0; all four ADA_PEAK_TITER_QUARTILE_* indicators 0 = antibody-negative,",
        "the paper's reference"
      ),
      notes = paste(
        "The quartile band is the authors' own: quartiles of each",
        "participant's peak titre over the trial among the antibody-positive",
        "participants of this analysis, of unequal size because many peak",
        "titres tied (Table 4 footnote d; 348 (28.0%) of 1244 in band 1). The",
        "cut-point titres are not printed; supply the band as data. At most one",
        "of the four indicators is 1."
      ),
      source_name = "Ab pos (1st quartile)"
    ),
    ADA_PEAK_TITER_QUARTILE_2 = list(
      description = paste(
        "Anti-insulin icodec antibody peak-titre band 2 (1 = antibody-positive",
        "with peak titre in the second quartile of the antibody-positive",
        "peak-titre distribution, as banded by the authors; 0 = otherwise).",
        "The authors' band cut-points are unpublished, so it cannot be derived",
        "from ADA_TITER"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = paste(
        "0; all four ADA_PEAK_TITER_QUARTILE_* indicators 0 = antibody-negative,",
        "the paper's reference"
      ),
      notes = paste(
        "The quartile band is the authors' own: quartiles of each",
        "participant's peak titre over the trial among the antibody-positive",
        "participants of this analysis, of unequal size because many peak",
        "titres tied (Table 4 footnote d; 237 (19.0%) of 1244 in band 2). The",
        "cut-point titres are not printed; supply the band as data. At most one",
        "of the four indicators is 1."
      ),
      source_name = "Ab pos (2nd quartile)"
    ),
    ADA_PEAK_TITER_QUARTILE_3 = list(
      description = paste(
        "Anti-insulin icodec antibody peak-titre band 3 (1 = antibody-positive",
        "with peak titre in the third quartile of the antibody-positive",
        "peak-titre distribution, as banded by the authors; 0 = otherwise).",
        "The authors' band cut-points are unpublished, so it cannot be derived",
        "from ADA_TITER"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = paste(
        "0; all four ADA_PEAK_TITER_QUARTILE_* indicators 0 = antibody-negative,",
        "the paper's reference"
      ),
      notes = paste(
        "The quartile band is the authors' own: quartiles of each",
        "participant's peak titre over the trial among the antibody-positive",
        "participants of this analysis, of unequal size because many peak",
        "titres tied (Table 4 footnote d; 192 (15.4%) of 1244 in band 3). The",
        "cut-point titres are not printed; supply the band as data. At most one",
        "of the four indicators is 1."
      ),
      source_name = "Ab pos (3rd quartile)"
    ),
    ADA_PEAK_TITER_QUARTILE_4 = list(
      description = paste(
        "Anti-insulin icodec antibody peak-titre band 4 (1 = antibody-positive",
        "with peak titre in the fourth quartile of the antibody-positive",
        "peak-titre distribution, as banded by the authors; 0 = otherwise).",
        "The authors' band cut-points are unpublished, so it cannot be derived",
        "from ADA_TITER"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = paste(
        "0; all four ADA_PEAK_TITER_QUARTILE_* indicators 0 = antibody-negative,",
        "the paper's reference"
      ),
      notes = paste(
        "The quartile band is the authors' own: quartiles of each",
        "participant's peak titre over the trial among the antibody-positive",
        "participants of this analysis, of unequal size because many peak",
        "titres tied (Table 4 footnote d; 165 (13.3%) of 1244 in band 4). The",
        "cut-point titres are not printed; supply the band as data. At most one",
        "of the four indicators is 1."
      ),
      source_name = "Ab pos (4th quartile)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "insulin icodec", units = "U", specimen = "administration site", verified = TRUE),
    central = list(analyte = "insulin icodec", units = "U", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1244L,
    n_studies = 5L,
    n_observations = 6939L,
    trials = c(
      "Phase II (NCT03751657)",
      "ONWARDS 2 (NCT04770532)",
      "ONWARDS 3 (NCT04795531)",
      "ONWARDS 4 (NCT04880850)",
      "ONWARDS 6 (NCT04848480)"
    ),
    age_mean = "56.1 years (SD 12.9)",
    age_bands = c(`18-64` = 71.0, `65-74` = 25.6, `>=75` = 3.4),
    weight_mean = "84.1 kg (SD 18.6)",
    weight_median = "83.1 kg (back-solved; not printed)",
    weight_p5_p95 = "55.8-116.2 kg",
    sex_female_pct = 41.8,
    race_ethnicity = c(
      White = 68.4,
      Asian_Japan = 10.2,
      Asian_China = 5.6,
      Asian_other = 9.4,
      Black = 3.9,
      Other_or_not_reported = 2.5,
      HispanicLatino = 13.0
    ),
    disease_state = "Type 2 diabetes (76.9%; insulin-naive or insulin-treated) or type 1 diabetes (23.1%)",
    albumin_mean = "4.5 g/dL (SD 0.3); range 3.2-5.4 g/dL",
    antibody_status = c(negative = 24.3, Q1 = 28.0, Q2 = 19.0, Q3 = 15.4, Q4 = 13.3),
    dose_range = paste(
      "Insulin icodec subcutaneously once weekly for 26 weeks, titrated",
      "to target; median end-of-treatment dose 230 U/week."
    ),
    regions = "Multinational (Europe, North and South America, Asia, Africa)",
    notes = "Table 4 (pooled) and ESM Table S1 (by trial). Up to seven sparse serum samples per participant."
  )

  ini({
    lka <- fixed(log(0.175)); label("Absorption rate constant ka (1/h)") # ESM Table S3: ka = 0.175 h-1 Fixed (from frequent-sampling study, Methods)
    lcl <- log(0.0450); label("Apparent clearance CL/F for the reference individual (L/h)") # ESM Table S3: CL/F = 0.0450 L/h
    lvc <- log(9.79); label("Apparent volume of distribution V/F for the reference individual (L)") # ESM Table S3: V/F = 9.79 L

    cov_age_65_74_cl <- 0.956; label("CL/F ratio, age 65-74 y vs 18-64 y (unitless)") # ESM Table S3: 65-74 years/18-64 years = 0.956
    cov_age_ge75_cl <- 0.905; label("CL/F ratio, age >= 75 y vs 18-64 y (unitless)") # ESM Table S3: >=75 years/18-64 years = 0.905
    cov_sexm_cl <- 1.00; label("CL/F ratio, male vs female (unitless)") # ESM Table S3: Male/Female = 1.00
    cov_t1d_cl <- 0.862; label("CL/F ratio, T1D vs T2D (unitless)") # ESM Table S3: T1D/T2D = 0.862
    cov_region_japan_cl <- 0.985; label("CL/F ratio, Asian living in Japan vs White (unitless)") # ESM Table S3: Asian (Japan)/White = 0.985
    cov_region_china_cl <- 1.01; label("CL/F ratio, Asian living in mainland China or Taiwan vs White (unitless)") # ESM Table S3: Asian (China)/White = 1.01
    cov_race_asian_cl <- 0.937; label("CL/F ratio, Asian living in other countries vs White (unitless)") # ESM Table S3: Asian (other countries)/White = 0.937
    cov_race_black_cl <- 0.922; label("CL/F ratio, Black or African American vs White (unitless)") # ESM Table S3: Black or African American/White = 0.922
    cov_race_hispanic_cl <- 1.02; label("CL/F ratio, Hispanic or Latino vs not (unitless)") # ESM Table S3: Hispanic or Latino/Not Hispanic or Latino = 1.02
    cov_wt_cl <- 0.732; label("Body-weight power exponent on CL/F (unitless)") # ESM Table S3: Body weight exponent on CL/F = 0.732
    cov_wt_vc <- 0.703; label("Body-weight power exponent on V/F (unitless)") # ESM Table S3: Body weight exponent on V/F = 0.703
    cov_alb_cl <- 0.25; label("Serum-albumin power exponent on CL/F (unitless)") # ESM Table S3: Serum albumin exponent on CL/F = 0.25
    cov_ada_peak_titer_quartile_1_cl <- 1.01; label("CL/F ratio, antibody-positive peak-titre quartile 1 vs antibody-negative (unitless)") # ESM Table S3: Ab pos (1st quartile)/Ab neg = 1.01
    cov_ada_peak_titer_quartile_2_cl <- 0.999; label("CL/F ratio, antibody-positive peak-titre quartile 2 vs antibody-negative (unitless)") # ESM Table S3: Ab pos (2nd quartile)/Ab neg = 0.999
    cov_ada_peak_titer_quartile_3_cl <- 0.943; label("CL/F ratio, antibody-positive peak-titre quartile 3 vs antibody-negative (unitless)") # ESM Table S3: Ab pos (3rd quartile)/Ab neg = 0.943
    cov_ada_peak_titer_quartile_4_cl <- 0.828; label("CL/F ratio, antibody-positive peak-titre quartile 4 vs antibody-negative (unitless)") # ESM Table S3: Ab pos (4th quartile)/Ab neg = 0.828

    # IIV: CV% converted with omega^2 = log(CV^2 + 1). The CL/F-V/F covariance
    # was estimated (Methods) but not printed, so the etas are left uncorrelated.
    etalcl ~ 0.03732 # ESM Table S3: IIV CL/F = 19.5 CV%; log(1 + 0.195^2)
    etalvc ~ 0.06300 # ESM Table S3: IIV V/F = 25.5 CV%; log(1 + 0.255^2)

    propSd <- 0.277; label("Proportional residual error (fraction)") # ESM Table S3: Proportional error = 27.7 CV%
  })
  model({
    # 1 U insulin icodec = 6 nmol = 6000 pmol (700 U/mL = 4,200 nmol/mL); see reference.
    pmol_per_u <- 6000

    # Reference individual: White, not Hispanic, antibody-negative female with
    # T2D aged 18-64 y at the median body weight and serum albumin.
    wt_ref <- 83.1
    alb_ref_gdl <- 4.5
    alb_gdl <- ALB / 10

    age_65_74 <- (AGE >= 65) * (AGE < 75)
    age_ge75 <- AGE >= 75
    race_japan <- RACE_ASIAN * REGION_JAPAN
    race_china <- RACE_ASIAN * REGION_CHINA * (1 - REGION_JAPAN)
    race_asian_oth <- RACE_ASIAN * (1 - REGION_JAPAN) * (1 - REGION_CHINA)

    mult_cl <- cov_age_65_74_cl^age_65_74 * cov_age_ge75_cl^age_ge75 *
      cov_sexm_cl^(1 - SEXF) * cov_t1d_cl^(1 - DIS_DIAB_TYPE2) *
      cov_region_japan_cl^race_japan * cov_region_china_cl^race_china *
      cov_race_asian_cl^race_asian_oth * cov_race_black_cl^RACE_BLACK *
      cov_race_hispanic_cl^RACE_HISPANIC *
      (WT / wt_ref)^cov_wt_cl * (alb_gdl / alb_ref_gdl)^cov_alb_cl *
      cov_ada_peak_titer_quartile_1_cl^ADA_PEAK_TITER_QUARTILE_1 * cov_ada_peak_titer_quartile_2_cl^ADA_PEAK_TITER_QUARTILE_2 *
      cov_ada_peak_titer_quartile_3_cl^ADA_PEAK_TITER_QUARTILE_3 * cov_ada_peak_titer_quartile_4_cl^ADA_PEAK_TITER_QUARTILE_4

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * mult_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- pmol_per_u * central / vc
    Cc ~ prop(propSd)
  })
}
