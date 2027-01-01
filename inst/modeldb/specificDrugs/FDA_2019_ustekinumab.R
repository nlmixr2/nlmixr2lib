FDA_2019_ustekinumab <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order SC absorption and",
    "linear elimination for ustekinumab in adults with moderately to severely",
    "active ulcerative colitis (UNIFI, study CNTO1275UCO3001; N = 823), fitted",
    "by the Applicant (Janssen Biotech, Inc.) and reported in the FDA",
    "Multidisciplinary Review for BLA 761044 Supplement 3 (2019-10-18). Power",
    "body-weight effects on CL, Q, Vc and Vp (reference 71.2 kg), power",
    "baseline-albumin effect on CL (reference 4.1 g/dL), male-sex and",
    "time-varying anti-drug-antibody factors on CL, logit-normal SC",
    "bioavailability, a CL-Vc-Vp IIV block and a Ka-F IIV block, and combined",
    "additive plus proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019. Section",
    "15.3.1.1.1 (Population PK), Table 31 (p. 140), citing the Applicant's",
    "Population PK Report, Table 5.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2021/761044Orig1s003.pdf",
    "The same Applicant analysis is published as Xu Y, Hu C, Chen Y, Miao X,",
    "Adedokun OJ, Xu Z, Sharma A, Zhou H. Population Pharmacokinetics and",
    "Exposure-Response Modeling Analyses of Ustekinumab in Adults With",
    "Moderately to Severely Active Ulcerative Colitis. J Clin Pharmacol.",
    "2020;60(7):889-902. doi:10.1002/jcph.1582.",
    sep = " "
  )
  vignette <- "FDA_2019_ustekinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "ustekinumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ustekinumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ustekinumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL, Q, Vc and Vp, each normalised to 71.2 kg (the analysis-population median, Table 29).",
      source_name = "BWT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The source reports albumin in g/dL and normalises it to 4.1 g/dL (the",
        "analysis-population median, Table 29). The model converts the canonical",
        "g/L column to g/dL internally (ALB / 10) so the printed exponent applies",
        "unchanged."
      ),
      source_name = "BALB"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "The source codes SEX as 0 = female, 1 = male and multiplies CL by",
        "1.08^SEX. The canonical column is SEXF = 1 - SEX, so the model applies",
        "1.08^(1 - SEXF): men have 8% higher CL than women."
      ),
      source_name = "SEX"
    ),
    ADA_POS = list(
      description = "Antibodies to ustekinumab (immune response) status over time",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = paste(
        "Time-varying in the source ('immune response status over time',",
        "1 = positive, 0 = negative; Table 31 footnote a). 5.5% of the analysis",
        "population (45/823) was ever positive (Table 30)."
      ),
      source_name = "IRPD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 823L,
    n_studies = 1L,
    age_range = "18-84 years",
    age_median = "41 years",
    weight_range = "36.5-177.2 kg",
    weight_median = "71.2 kg",
    sex_female_pct = 39.4,
    race_ethnicity = c(Caucasian = 75.3, Black = 1.0, Asian = 15.4, Other = 8.3),
    disease_state = paste(
      "Moderately to severely active ulcerative colitis with inadequate response",
      "to or intolerance of conventional or biologic therapy"
    ),
    dose_range = paste(
      "Single IV induction dose at Week 0 of 130 mg or a weight-tiered ~6 mg/kg",
      "(260 mg <= 55 kg, 390 mg > 55 to <= 85 kg, 520 mg > 85 kg); responders",
      "then 90 mg SC every 8 or 12 weeks through maintenance Week 44; induction",
      "non-responders received 90 mg SC at induction Week 8."
    ),
    regions = "Global (Eastern Europe 37.9%, Asia 14.2%, rest of world 47.9%)",
    albumin = "Baseline serum albumin median 4.1 g/dL (range 2.3-5.5)",
    immunogenicity = "5.5% antibody-to-ustekinumab positive (45/823)",
    notes = paste(
      "Baseline demographics from the FDA review Tables 29 (continuous) and 30",
      "(categorical), citing the Applicant's Population PK Report Tables 2 and 3.",
      "The analysis set is the 823 patients of UNIFI (CNTO1275UCO3001) who",
      "received at least one dose of ustekinumab and had at least one measurable",
      "serum concentration through maintenance Week 44 (Table 28)."
    )
  )

  ini({
    # FDA review Table 31 (p. 140), Applicant's final popPK model. Footnotes c-f:
    #   CL = 0.186 * (BWT/71.2)^0.641 * (BALB/4.1)^-1.64 * 1.08^SEX * 1.14^IRPD
    #   Q  = 0.157 * (BWT/71.2)^0.631
    #   V2 = 3.01  * (BWT/71.2)^0.592
    #   V3 = 1.43  * (BWT/71.2)^0.667
    lcl <- log(0.186); label("Clearance for a 71.2 kg woman with albumin 4.1 g/dL, ADA-negative (L/day)") # Table 31 'CL (L/day)' = 0.186 (RSE 1.68%)
    lq <- log(0.157); label("Intercompartmental clearance at 71.2 kg (L/day)") # Table 31 'Q (L/day)' = 0.157 (RSE 10.2%)
    lvc <- log(3.01); label("Central volume of distribution V2 at 71.2 kg (L)") # Table 31 'V2 (L)' = 3.01 (RSE 0.815%)
    lvp <- log(1.43); label("Peripheral volume of distribution V3 at 71.2 kg (L)") # Table 31 'V3 (L)' = 1.43 (RSE 3.39%)
    lka <- log(0.142); label("First-order SC absorption rate constant (1/day)") # Table 31 'Ka (1/day)' = 0.142 (RSE 3.88%)
    logitfdepot <- log(0.872 / (1 - 0.872)); label("Logit of SC bioavailability F1 (unitless)") # Table 31 'F1' = 0.872 (RSE 1.46%)

    cov_wt_cl <- 0.641; label("Power exponent of body weight on CL (unitless)") # Table 31 'BWT on CL' = 0.641 (RSE 7.52%)
    cov_alb_cl <- -1.64; label("Power exponent of baseline albumin on CL (unitless)") # Table 31 'BALB on CL' = -1.64 (RSE 7.78%)
    cov_male_cl <- 1.08; label("Multiplicative factor on CL for men, applied as factor^(1 - SEXF) (unitless)") # Table 31 'SEX on CL' = 1.08 (RSE 2.12%)
    cov_ada_pos_cl <- 1.14; label("Multiplicative factor on CL when antibody-to-ustekinumab positive (unitless)") # Table 31 'IRPD on CL' = 1.14 (RSE 3.31%)
    cov_wt_q <- 0.631; label("Power exponent of body weight on Q (unitless)") # Table 31 'BWT on Q' = 0.631 (RSE 41.2%)
    cov_wt_vc <- 0.592; label("Power exponent of body weight on Vc (unitless)") # Table 31 'BWT on V2' = 0.592 (RSE 4.74%)
    cov_wt_vp <- 0.667; label("Power exponent of body weight on Vp (unitless)") # Table 31 'BWT on V3' = 0.667 (RSE 16.4%)

    # IIV: Table 31 footnote a, 'IIV ... calculated as (variance)^1/2*100%', so each
    # variance is (CV/100)^2; the covariances are printed directly.
    # CL-V2-V3 block, lower triangle in the order etalcl, etalvc, etalvp:
    #   var CL = 0.275^2 = 0.075625; cov(V2,CL) = 0.0112; var V2 = 0.0545^2 = 0.00297025
    #   cov(V3,CL) = -0.0186; cov(V3,V2) = 0.0114; var V3 = 0.412^2 = 0.169744
    etalcl + etalvc + etalvp ~ c(
      0.075625,
      0.0112, 0.00297025,
      -0.0186, 0.0114, 0.169744
    ) # Table 31: IIV CL 27.5%, Covar (V2, CL) 0.0112, IIV V2 5.45%, Covar (V3, CL) -0.0186, Covar (V3, V2) 0.0114, IIV V3 41.2%
    # Ka-F1 block: var Ka = 0.522^2 = 0.272484; cov(F1,Ka) = -0.419; var F1 = 1.30^2 = 1.69
    etalka + etalogitfdepot ~ c(
      0.272484,
      -0.419, 1.69
    ) # Table 31: IIV Ka 52.2%, Covar (F1, Ka) -0.419, IIV F1 130%

    propSd <- 0.192; label("Proportional residual error (fraction)") # Table 31 'Proportional residual error (CV%)' = 19.2% (RSE 2.62%)
    addSd <- 0.0925; label("Additive residual error (ug/mL)") # Table 31 'Additive residual error (ug/mL)' = 0.0925 (RSE 21.3%)
  })
  model({
    # Albumin is carried in g/L (canonical); the source equation uses g/dL.
    alb_gdl <- ALB / 10

    cl <- exp(lcl + etalcl) * (WT / 71.2)^cov_wt_cl * (alb_gdl / 4.1)^cov_alb_cl *
      cov_male_cl^(1 - SEXF) * cov_ada_pos_cl^ADA_POS
    q <- exp(lq) * (WT / 71.2)^cov_wt_q
    vc <- exp(lvc + etalvc) * (WT / 71.2)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 71.2)^cov_wt_vp
    ka <- exp(lka + etalka)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Dose in mg and volume in L give mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
