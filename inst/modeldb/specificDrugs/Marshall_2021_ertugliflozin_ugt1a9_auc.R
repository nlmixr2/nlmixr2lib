Marshall_2021_ertugliflozin_ugt1a9_auc <- function() {
  description <- paste(
    "UGT1A9 genotype model for ertugliflozin AUC (Marshall 2021, full",
    "model): a linear regression, without ODEs, of the noncompartmental AUC",
    "on the oral tablet dose under fasted conditions, AUC = intercept +",
    "slope x DOSE, from 20 phase 1 studies (417 subjects, one record each,",
    "2.5-100 mg). Multiplicative effects on the slope for heterozygous",
    "carriers of UGT1A9-2152 (rs17868320) and UGT1A9*3 (rs72551330) and for",
    "homozygous and heterozygous carriers of UGT1A9*1b (rs3832043), relative",
    "to subjects wild type at all three loci. Exponential between-subject",
    "variability on the slope (variance not reported, held at zero) and",
    "proportional residual error."
  )
  reference <- paste(
    "Marshall JC, Liang Y, Sahasrabudhe V, Tensfeldt T, Fediuk DJ, Zhou S,",
    "Krishna R, Dawra VK, Wood LS, Sweeney K (2021). Meta-Analysis of",
    "Noncompartmental Pharmacokinetic Parameters of Ertugliflozin to",
    "Evaluate Dose Proportionality and UGT1A9 Polymorphism Effect on",
    "Exposure. Journal of Clinical Pharmacology 61(9):1220-1231.",
    "doi:10.1002/jcph.1866."
  )
  vignette <- "Marshall_2021_ertugliflozin"
  units <- list(
    time = "n/a (static dose-exposure regression; no time dimension)",
    dosing = "mg (carried in the DOSE covariate; no dose events)",
    concentration = "n/a (output AUC in ng*h/mL)",
    AUC = "ng*h/mL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Oral ertugliflozin tablet dose (fasted)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent variable of the regression. All records are fasted",
        "tablet administration (Methods, Model Development for the UGT1A9",
        "Genotype Analysis). Data set range 2.5-100 mg (Table 3)."
      ),
      source_name = "DOSE"
    ),
    SNP_UGT1A9_RS17868320_HET = list(
      description = "1 = heterozygous (C/T) for UGT1A9-2152 C>T (rs17868320), 0 = wild type (C/C)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (C/C)",
      notes = paste(
        "RS20 in the source, coded 0 = wild type and 1 = heterozygous; no",
        "homozygous variant carriers were in the data set (Methods)."
      ),
      source_name = "RS20"
    ),
    SNP_UGT1A9_RS72551330_HET = list(
      description = "1 = heterozygous (T/C) for UGT1A9*3 98T>C (rs72551330), 0 = wild type (T/T)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (T/T)",
      notes = paste(
        "RS30 in the source, coded 0 = wild type and 1 = heterozygous; no",
        "homozygous variant carriers were in the data set (Methods)."
      ),
      source_name = "RS30"
    ),
    SNP_UGT1A9_RS3832043_HOM = list(
      description = "1 = homozygous (10/10) for UGT1A9*1b -118(dT)9>10 (rs3832043), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (9/9 wild type, or 9/10 when SNP_UGT1A9_RS3832043_HET = 1)",
      notes = paste(
        "Derived from the three-level source column RS43 (0 = wild type 9/9,",
        "1 = homozygous 10/10, 2 = heterozygous 9/10; Methods):",
        "SNP_UGT1A9_RS3832043_HOM = (RS43 == 1)."
      ),
      source_name = "RS43"
    ),
    SNP_UGT1A9_RS3832043_HET = list(
      description = "1 = heterozygous (9/10) for UGT1A9*1b -118(dT)9>10 (rs3832043), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (9/9 wild type, or 10/10 when SNP_UGT1A9_RS3832043_HOM = 1)",
      notes = paste(
        "Derived from the three-level source column RS43:",
        "SNP_UGT1A9_RS3832043_HET = (RS43 == 2). At most one of the two RS43",
        "indicators is 1."
      ),
      source_name = "RS43"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 417L,
    n_studies = 20L,
    n_observations = 417L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy subjects (one renal-impairment study contributed its normal-renal-function",
      "subjects with type 2 diabetes, Table S1)"
    ),
    dose_range = "2.5-100 mg oral ertugliflozin tablet, fasted",
    regions = "United States, Belgium, United Kingdom (Table S1)",
    genotype = paste(
      "100 wild type at all three loci; 33 UGT1A9-2152 heterozygous, 74 UGT1A9*3",
      "heterozygous, 73 UGT1A9*1b homozygous and 191 UGT1A9*1b heterozygous carriers,",
      "alone or in combination (Table 3)."
    ),
    notes = paste(
      "One noncompartmental AUC (AUCinf or AUCtau) per subject from fasted tablet arms",
      "of 20 phase 1 studies with UGT1A9 genotyping, including the reference",
      "(coadministration) arms of fixed-dose-combination bioequivalence studies (Methods;",
      "Table S1). Doses 2.5 (n = 32), 5 (58), 7.5 (97), 15 (190) and 100 mg (40)",
      "(Table 3). Demographics of the pooled data set are not reported."
    )
  )

  ini({
    lslope <- log(97.1); label("Typical AUC increase per mg of dose, UGT1A9 wild type (ng*h/mL/mg)") # Table 4, full model: Slope = 97.1 (RSE 3.25%)
    e0 <- -50.1; label("Intercept: typical AUC at a dose of zero (ng*h/mL)") # Table 4, full model: Intercept = -50.1 (RSE 22.8%)
    cov_snp_ugt1a9_rs17868320_het_slope <- 0.988; label("Fold change in slope, UGT1A9-2152 heterozygous (unitless)") # Table 4, full model: UGT1A9-2152_het = 0.988 (RSE 3.72%)
    cov_snp_ugt1a9_rs72551330_het_slope <- 1.10; label("Fold change in slope, UGT1A9*3 heterozygous (unitless)") # Table 4, full model: UGT1A9*3_het = 1.10 (RSE 3.35%)
    cov_snp_ugt1a9_rs3832043_hom_slope <- 0.945; label("Fold change in slope, UGT1A9*1b homozygous (unitless)") # Table 4, full model: UGT1A9*1b_hom = 0.945 (RSE 3.53%)
    cov_snp_ugt1a9_rs3832043_het_slope <- 0.938; label("Fold change in slope, UGT1A9*1b heterozygous (unitless)") # Table 4, full model: UGT1A9*1b_het = 0.938 (RSE 2.89%)

    etalslope ~ fixed(0) # Methods: random-effects structure of the dose-proportionality analysis reused; omega^2 not reported, held at zero

    propSd <- 0.238; label("Proportional residual error on AUC (fraction)") # Table 4 footnote: residual error 0.238 for the full model (square root sigma); printed unit 'ng*h/mL' read as a misprint, see vignette
  })
  model({
    slope <- exp(lslope + etalslope) *
      cov_snp_ugt1a9_rs17868320_het_slope^SNP_UGT1A9_RS17868320_HET *
      cov_snp_ugt1a9_rs72551330_het_slope^SNP_UGT1A9_RS72551330_HET *
      cov_snp_ugt1a9_rs3832043_hom_slope^SNP_UGT1A9_RS3832043_HOM *
      cov_snp_ugt1a9_rs3832043_het_slope^SNP_UGT1A9_RS3832043_HET

    AUC <- e0 + slope * DOSE
    AUC ~ prop(propSd)
  })
}
