vanGroen_2021_midazolam <- function() {
  description <- paste(
    "One-compartment population PK model fitted jointly to an oral",
    "[14C]midazolam microtracer (58 Bq/kg, given via the enteral feeding tube)",
    "and the concurrent therapeutic intravenous midazolam (bolus and continuous",
    "infusion) in 43 stable, critically ill children aged 0.3-276 weeks",
    "postnatal (2.8-18 kg) (van Groen 2021). The labelled and unlabelled",
    "midazolam share clearance and volume; body weight scales both by power",
    "functions referenced to 5 kg. First-order absorption with ka fixed at",
    "4.16 1/h; oral bioavailability is estimated on the logit scale with",
    "logit-normal IIV (typical F 0.66). Log-normal IIV on clearance and",
    "volume. Separate additive-on-log-scale residual errors for the",
    "[14C]midazolam (Bq/L) and unlabelled midazolam (ug/L) observations."
  )
  reference <- paste(
    "van Groen BD, Krekels EHJ, Mooij MG, van Duijn E, Vaes WHJ, Windhorst AD,",
    "van Rosmalen J, Hartman SJF, Hendrikse NH, Koch BCP, Allegaert K,",
    "Tibboel D, Knibbe CAJ, de Wildt SN (2021).",
    "The Oral Bioavailability and Metabolism of Midazolam in Stable Critically",
    "Ill Children: A Pharmacokinetic Microtracing Study.",
    "Clin Pharmacol Ther 109(1):140-149.",
    "doi:10.1002/cpt.1890."
  )
  vignette <- "vanGroen_2021_midazolam"
  units <- list(
    time = "h",
    dosing = "mg (unlabelled intravenous midazolam); Bq (oral [14C]midazolam microtracer)",
    concentration = "ug/L (Cc, unlabelled midazolam); Bq/L (Cc_c14, [14C]midazolam)"
  )

  compartmentData <- list(
    central = list(
      analyte = "unlabelled midazolam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_c14 = list(
      analyte = "[14C]midazolam",
      units = "Bq",
      specimen = "administration site",
      verified = TRUE
    ),
    central_c14 = list(
      analyte = "[14C]midazolam",
      units = "Bq",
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
        "Power covariate on clearance and volume, CL = CL5kg * (WT/5)^k1 and",
        "V = V5kg * (WT/5)^k2 (Table 2). The 5 kg reference is the cohort",
        "median weight as stated in the Table 2 footnote (Table 1 median 4.7,",
        "range 2.8-18.0 kg). Time-fixed per subject."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened (Methods S1, Covariate analysis); not significant once body",
        "weight was included (Results, Oral bioavailability). Cohort median",
        "9.8 (0.3-276.4) weeks."
      )
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 48.9 (38.9-316.4) weeks."
    ),
    CREAT = list(
      description = "Plasma creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 29 (11-63) umol/L."
    ),
    BUN = list(
      description = "Urea",
      units = "not reported",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 18 (6-138) U/L."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 42 (16-155) U/L."
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained."
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 43 (2-298) mg/L."
    ),
    WBC = list(
      description = "Leukocyte count",
      units = "not reported",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = male",
      notes = "Gender screened as a categorical covariate (Methods S1); not retained. 17 of 46 enrolled children were female."
    ),
    SCORE_PRISM = list(
      description = "Pediatric Risk of Mortality (PRISM) score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median 16 (3-32)."
    ),
    SCORE_PIM = list(
      description = "Pediatric Index of Mortality (PIM) score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods S1); not retained. Cohort median -2.5 (-4.8 to -0.4)."
    ),
    SCORE_PELOD = list(
      description = "Pediatric Logistic Organ Dysfunction (PELOD) score",
      units = "(score)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened as a categorical covariate (Methods S1); not retained. Cohort median 11 (0-21)."
    ),
    ORG_FAIL_COUNT = list(
      description = "Organ failure as determined by the PELOD score",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened as a categorical covariate (Methods S1); not retained. Cohort median 1 (0-2) failing organs on the study day."
    )
  )

  # The two routes van Groen 2021 administered: the oral [14C]midazolam
  # microtracer into `depot_c14` (Bq), and the therapeutic unlabelled IV
  # midazolam boluses and infusions into `central` (mg).
  dosing <- c("depot_c14", "central")

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_studies = 1L,
    age_range = paste(
      "Postnatal age 0.3-276.4 weeks (median 9.8; three-quarters 0-6 months);",
      "postmenstrual age 38.9-316.4 weeks (median 48.9); gestational age at",
      "birth 29.4-43.0 weeks (median 39.0). Ranges are for the 46 enrolled",
      "children (Table 1)."
    ),
    weight_range = "2.8-18.0 kg (median 4.7 kg; Table 1, 46 enrolled).",
    sex_female_pct = 100 * 17 / 46,
    race_ethnicity = "41 of 46 white, 5 other (Table 1).",
    disease_state = paste(
      "Stable, critically ill children on the paediatric intensive care unit",
      "receiving continuous intravenous midazolam for sedation, with an",
      "arterial or central venous line; mostly respiratory failure",
      "(pneumonia/bronchiolitis) and post-cardiac-surgery admissions.",
      "Circulatory, kidney and liver failure, ECMO, gastrointestinal",
      "disorders and interacting comedication were exclusions."
    ),
    dose_range = paste(
      "Single oral [14C]midazolam microtracer 58 (40-67) Bq/kg = 20.3",
      "(14.1-23.6) ng/kg via the enteral feeding tube, during therapeutic IV",
      "midazolam: bolus 0.05-0.2 mg/kg and continuous infusion",
      "0.05-0.3 mg/kg/h per the clinical sedation protocol."
    ),
    regions = "Erasmus MC-Sophia Children's Hospital, Rotterdam, and Radboudumc-Amalia Children's Hospital, Nijmegen, the Netherlands.",
    notes = paste(
      "46 enrolled; 3 excluded (one with no detectable [14C]midazolam after",
      "gastric emptying for extubation, two on CYP3A-inducing comedication).",
      "326 [14C]midazolam (UPLC-AMS, LLOQ 0.31 Bq/L; 30 values < LLOQ",
      "discarded) and 245 unlabelled midazolam (LC-MS/MS, LLOQ 2 ug/L)",
      "concentrations. NONMEM 7.4 on log-transformed data; 500-replicate",
      "bootstrap; NPDE."
    )
  )

  ini({
    # Table 2 'Parameter estimates of a one-compartmental model', Model
    # parameters estimates (RSE%) column.
    logitfdepot <- log(0.66 / (1 - 0.66))
    label("Logit of the typical oral bioavailability of [14C]midazolam; logit fraction (unitless)") # Table 2 TVF = 0.66 (RSE 8%); logit(0.66) = 0.663
    lka <- fixed(log(4.16))
    label("Absorption rate constant (1/h)") # Table 2 ka = 4.16 1/h FIXED (Methods, Population pharmacokinetics)
    lcl <- log(0.98)
    label("Clearance for a 5 kg child (L/h)") # Table 2 CL5kg = 0.98 L/h (RSE 13%)
    cov_wt_cl <- 0.92
    label("Power exponent of (WT/5) on clearance (unitless)") # Table 2 k1 = 0.92 (RSE 31%)
    lvc <- log(8.70)
    label("Volume of distribution for a 5 kg child (L)") # Table 2 V5kg = 8.70 L (RSE 11%)
    cov_wt_vc <- 1.16
    label("Power exponent of (WT/5) on volume of distribution (unitless)") # Table 2 k2 = 1.16 (RSE 21%)

    etalcl ~ 0.65 # Table 2 'omega2 CL' = 0.65 (RSE 19%), variance on the log scale
    etalvc ~ 0.40 # Table 2 'omega2 V' = 0.40 (RSE 24%), variance on the log scale
    etalogitfdepot ~ 0.86 # Table 2 'omega2 TVF' = 0.86 (RSE 49%), variance on the logit scale

    # Table 2 residual rows read as NONMEM $SIGMA variances of an additive
    # error on log-transformed data (see the vignette): SD = sqrt(variance).
    expSd_c14 <- sqrt(0.08)
    label("Log-scale residual SD, oral [14C]midazolam; log Bq/L (unitless)") # Table 2 'Additive error oral [14C]midazolam data' = 0.08 (RSE 29%), variance -> SD 0.283
    expSd <- sqrt(0.47)
    label("Log-scale residual SD, unlabelled IV midazolam; log ug/L (unitless)") # Table 2 'Additive error intravenous midazolam data' = 0.47 (RSE 30%), variance -> SD 0.686
  })
  model({
    # Table 2 covariate equations; the [14C]-labelled and unlabelled
    # midazolam share the disposition parameters.
    cl <- exp(lcl + etalcl) * (WT / 5)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 5)^cov_wt_vc
    ka <- exp(lka)
    kel <- cl / vc

    # Table 2: Fi = exp(logit(TVF)) / (1 + exp(logit(TVF))), with the IIV added
    # on the logit scale (Methods S1, Model selection).
    fdepot <- expit(logitfdepot + etalogitfdepot)

    # Unlabelled therapeutic midazolam: IV bolus and infusion doses (mg).
    d/dt(central) <- -kel * central

    # Oral [14C]midazolam microtracer via the enteral feeding tube (Bq).
    d/dt(depot_c14) <- -ka * depot_c14
    d/dt(central_c14) <- ka * depot_c14 - kel * central_c14
    f(depot_c14) <- fdepot

    # mg/L -> ug/L for the unlabelled analyte; the tracer stays in Bq/L.
    Cc <- 1000 * central / vc
    Cc_c14 <- central_c14 / vc

    Cc ~ lnorm(expSd)
    Cc_c14 ~ lnorm(expSd_c14)
  })
}
