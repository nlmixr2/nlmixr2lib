Burton_2025_aducanumab <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order elimination for",
    "intravenous aducanumab in early Alzheimer's disease (PK layer unchanged",
    "from Kandadi Muralidharan 2022), sequentially linked to an",
    "indirect-response model in which serum aducanumab stimulates (Emax) the",
    "first-order loss of amyloid PET SUVR, re-estimated on the pooled",
    "PRIME/ENGAGE/EMERGE amyloid PET data harmonised across three tracers"
  )
  reference <- paste(
    "Burton J, Brothers HM, Hutchison RM, Murphy J, Sun T, Dent G, Curiale G,",
    "Kowalski K. Lower baseline amyloid beta burden is associated with greater",
    "percent of amyloid beta positron emission tomography reduction and better",
    "clinical outcomes in the aducanumab Phase 3 trials ENGAGE and EMERGE in",
    "early Alzheimer's disease. J Prev Alzheimers Dis. 2025;12(7):100202.",
    "doi:10.1016/j.tjpad.2025.100202"
  )
  vignette <- "Burton_2025_aducanumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Amyloid PET SUVR turnover state of the PK-PD layer; a paper-specific PD
  # readout with no registered compartment canonical.
  paper_specific_compartments <- c("suvr")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed). Power effects on CL, V1 and V2 normalised to",
        "70.9 kg and on Kout normalised to 72 kg. Burton 2025 re-estimates the",
        "Kandadi Muralidharan 2022 model without restating its reference",
        "values; these are the primary's control-stream values (Models S1 and",
        "S2 of that paper)."
      ),
      source_name = "WTBL"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed). Power effects normalised to 71 years on V2,",
        "on baseline SUVR (BSLAGE1) and on Emax (EMAXAGE1); reference value",
        "inherited from the Kandadi Muralidharan 2022 control streams."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 = female (the PK reference patient is female)",
      notes = paste(
        "PK layer only. The source column SEXN is 1 = male, 0 = female;",
        "SEXF = 1 - SEXN. Male effects enter as (1 + cov_male_<param> * (1 - SEXF))."
      ),
      source_name = "SEXN"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = White or Other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = White + Other",
      notes = "PK layer only (Kandadi Muralidharan 2022 Model S1 RACEN).",
      source_name = "RACEN"
    ),
    SCORE_MMSE = list(
      description = "Baseline Mini-Mental State Examination score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed). Power effects normalised to 26 on V2 and on",
        "baseline SUVR (BSLMMSEBL1). Units: SCORE_MMSE units, 0-30 score."
      ),
      source_name = "MMSEBL"
    ),
    APOE4_HET = list(
      description = "APOE-epsilon4 heterozygote indicator (1 = one epsilon4 allele)",
      units = "(binary)",
      type = "binary",
      reference_category = paste(
        "Model reference genotype is the HETEROZYGOTE: APOE4_HET = 1,",
        "APOE4_HOM = 0 gives a baseline SUVR multiplier of 1."
      ),
      notes = paste(
        "Derived from the three-level APOENCAT column (0 = non-carrier,",
        "1 = one copy, 2 = two copies): APOE4_HET = as.integer(APOENCAT == 1).",
        "A non-carrier has APOE4_HET = APOE4_HOM = 0 and receives the",
        "cov_apoe4non_rbase multiplier. Supplemental Table 1 labels BSLAPOENCAT1",
        "'ApoE e4 heterozygotes effect on BASE', but its 'Original value'",
        "(-0.040) is the non-carrier-versus-heterozygote theta of the primary",
        "(Kandadi Muralidharan 2022 Table 2 / Model S2 THETA(8)), so the row is",
        "the non-carrier effect."
      ),
      source_name = "APOENCAT"
    ),
    APOE4_HOM = list(
      description = "APOE-epsilon4 homozygote indicator (1 = two epsilon4 alleles)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = not homozygous (see APOE4_HET for the heterozygote model reference)",
      notes = "Derived from APOENCAT: APOE4_HOM = as.integer(APOENCAT == 2).",
      source_name = "APOENCAT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "aducanumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "aducanumab", units = "mg", specimen = "tissue", verified = TRUE),
    suvr = list(
      analyte = paste(
        "amyloid-beta plaque (composite cortical amyloid PET SUVR,",
        "whole-cerebellum reference; florbetapir, florbetaben and",
        "flutemetamol records harmonised via the centiloid scale)"
      ),
      units = "(ratio)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3007,
    n_studies = 3,
    age_mean = "70.5 years (treated) and 70.3 years (placebo)",
    sex_female_pct = 52,
    disease_state = paste(
      "Early Alzheimer's disease (about 80% mild cognitive impairment due to",
      "AD, 20% mild AD) in the phase III ENGAGE (221AD301) and EMERGE",
      "(221AD302) trials, plus prodromal or mild AD in PRIME (221AD103)"
    ),
    dose_range = paste(
      "IV infusion every 4 weeks: fixed 1, 3, 6 or 10 mg/kg (PRIME) and",
      "titration to maintenance 3, 6 or 10 mg/kg (ENGAGE/EMERGE), including",
      "long-term extensions; 970 placebo participants"
    ),
    regions = "Multinational (including a Japanese ENGAGE/EMERGE cohort)",
    apoe4_carrier_pct = 69,
    baseline_mmse = "mean 26.3 (ENGAGE/EMERGE)",
    baseline_centiloid = "mean 88.2 (treated) and 86.3 (placebo)",
    n_observations = paste(
      "6276 amyloid PET records (1756 participants baseline-only; the other",
      "1251 a mean of 3.6 scans over a mean 2.4 years)"
    ),
    notes = paste(
      "Updated model dataset of Table 1 (2037 treated, 970 placebo).",
      "Participants with a baseline centiloid < 0 (about 2.8%) were excluded.",
      "The PK layer was not re-estimated: it is the Kandadi Muralidharan 2022",
      "PopPK model (2961 patients, five studies)."
    )
  )

  ini({
    # --- PopPK model: not re-estimated (Methods, 'Updates to popPK-PD
    # model': "no additional model development was performed"). Values are
    # Kandadi Muralidharan 2022 Table 1, as shipped in
    # KandadiMuralidharan_2022_aducanumab. Reference patient: female, White
    # (non-Asian), 70.9 kg; V2 additionally referenced to age 71 years and
    # baseline MMSE 26.
    lcl <- log(0.0159); label("Clearance CL for the reference patient (L/h)") # Kandadi Muralidharan 2022 Table 1
    lvc <- log(3.59); label("Central volume of distribution V1 for the reference patient (L)") # Kandadi Muralidharan 2022 Table 1
    lvp <- log(6.04); label("Peripheral volume of distribution V2 for the reference patient (L)") # Kandadi Muralidharan 2022 Table 1
    lq <- log(0.0194); label("Intercompartmental clearance Q (L/h)") # Kandadi Muralidharan 2022 Table 1

    cov_wt_cl <- 0.561; label("Power exponent of (WT/70.9) on CL (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_wt_vc <- 0.506; label("Power exponent of (WT/70.9) on V1 (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_wt_vp <- 0.320; label("Power exponent of (WT/70.9) on V2 (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_age_vp <- 0.207; label("Power exponent of (AGE/71) on V2 (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_mmse_vp <- 0.182; label("Power exponent of (SCORE_MMSE/26) on V2 (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_race_asian_cl <- 0.125; label("Fractional change in CL for Asian vs White + Other (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_race_asian_vc <- -0.044; label("Fractional change in V1 for Asian vs White + Other (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_race_asian_vp <- -0.148; label("Fractional change in V2 for Asian vs White + Other (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_male_cl <- 0.134; label("Fractional change in CL for male vs female (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_male_vc <- 0.146; label("Fractional change in V1 for male vs female (unitless)") # Kandadi Muralidharan 2022 Table 1
    cov_male_vp <- 0.129; label("Fractional change in V2 for male vs female (unitless)") # Kandadi Muralidharan 2022 Table 1

    # Kandadi Muralidharan 2022 Table 1 %CV and correlations, converted with
    # omega^2 = log(1 + CV^2) (that table's footnote b).
    etalcl + etalvc + etalvp ~ c(
      0.045600,
      0.011882, 0.021668,
      -0.014670, 0.009740, 0.028490
    )
    # Kandadi Muralidharan 2022 Table 1 'Weighting on residual error' 34.9% CV
    etaruv ~ 0.114935

    propSd <- 0.148; label("Proportional residual error on serum aducanumab (fraction)") # Kandadi Muralidharan 2022 Table 1
    addSd <- 0.202; label("Additive residual error on serum aducanumab (mg/L)") # Kandadi Muralidharan 2022 Table 1

    # --- PopPK-PD (SUVR) model, re-estimated: Burton 2025 Supplemental
    # Table 1, 'Updated value' column. Covariate forms and reference values
    # are those of the primary (Kandadi Muralidharan 2022 Model S2), whose
    # final estimates are the table's 'Original value' column. Reference
    # patient: ApoE4 heterozygous, age 71 years, baseline MMSE 26, weight
    # 72 kg (Kout).
    lrbase <- log(1.396); label("Baseline SUVR for the reference patient (unitless)") # Suppl Table 1 BASE = 1.396 (footnote: transformed from centiloids to SUVR)
    lkout <- log(8.54e-05); label("First-order SUVR elimination rate constant Kout (1/h)") # Suppl Table 1 KOUT = 8.54E-05 1/h
    lemax <- log(0.703); label("Maximum fold change in SUVR elimination Emax (unitless)") # Suppl Table 1 EMAX = 0.703
    lec50 <- log(46.55); label("Serum aducanumab concentration giving half-maximal stimulation EC50 (mg/L)") # Suppl Table 1 EC50 = 46.550 ug/mL

    cov_wt_kout <- 0.404; label("Power exponent of (WT/72) on Kout (unitless)") # Suppl Table 1 KOUTWTBL1 = 0.404
    cov_age_rbase <- 0.035; label("Power exponent of (AGE/71) on baseline SUVR (unitless)") # Suppl Table 1 BSLAGE1 = 0.035
    cov_age_emax <- 1.805; label("Power exponent of (AGE/71) on Emax (unitless)") # Suppl Table 1 EMAXAGE1 = 1.805
    cov_mmse_rbase <- -0.186; label("Power exponent of (SCORE_MMSE/26) on baseline SUVR (unitless)") # Suppl Table 1 BSLMMSEBL1 = -0.186
    cov_apoe4non_rbase <- -0.031; label("Fractional change in baseline SUVR for ApoE4 non-carriers vs heterozygotes (unitless)") # Suppl Table 1 BSLAPOENCAT1 = -0.031 (row labelled 'heterozygotes'; its original value -0.040 is the primary's non-carrier theta)
    cov_apoe4hom_rbase <- -0.001; label("Fractional change in baseline SUVR for ApoE4 homozygotes vs heterozygotes (unitless)") # Suppl Table 1 BSLAPOENCAT2 = -0.001

    # Suppl Table 1 OMEGA(1)..OMEGA(4) with the banded covariances
    # OMEGA(2,1), OMEGA(3,2), OMEGA(4,3); eta order Kout, Emax, BASE, EC50 as
    # in the primary's $OMEGA BLOCK(4), whose remaining covariances are fixed
    # to 0.
    etalkout + etalemax + etalrbase + etalec50 ~ c(
      0.193,
      -0.096, 0.063,
      fixed(0), 0.011, 0.014,
      fixed(0), fixed(0), -0.039, 0.656
    )

    propSd_suvr <- 0.040; label("Proportional residual error on SUVR (fraction)") # Suppl Table 1 PROP ERROR = 0.040
  })

  model({
    # PK covariate multipliers (Kandadi Muralidharan 2022 Model S1)
    male <- 1 - SEXF
    cl_cov <- (WT / 70.9)^cov_wt_cl *
      (1 + cov_male_cl * male) *
      (1 + cov_race_asian_cl * RACE_ASIAN)
    vc_cov <- (WT / 70.9)^cov_wt_vc *
      (1 + cov_male_vc * male) *
      (1 + cov_race_asian_vc * RACE_ASIAN)
    vp_cov <- (WT / 70.9)^cov_wt_vp *
      (AGE / 71)^cov_age_vp *
      (SCORE_MMSE / 26)^cov_mmse_vp *
      (1 + cov_male_vp * male) *
      (1 + cov_race_asian_vp * RACE_ASIAN)

    cl <- exp(lcl + etalcl) * cl_cov
    vc <- exp(lvc + etalvc) * vc_cov
    vp <- exp(lvp + etalvp) * vp_cov
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # SUVR covariate multipliers (forms of Kandadi Muralidharan 2022 Model S2).
    # The ApoE4 heterozygote is the reference genotype.
    apoe4_non <- 1 - APOE4_HET - APOE4_HOM
    rbase_cov <- (AGE / 71)^cov_age_rbase *
      (SCORE_MMSE / 26)^cov_mmse_rbase *
      (1 + cov_apoe4non_rbase * apoe4_non + cov_apoe4hom_rbase * APOE4_HOM)
    rbase <- exp(lrbase + etalrbase) * rbase_cov
    kout <- exp(lkout + etalkout) * (WT / 72)^cov_wt_kout
    emax <- exp(lemax + etalemax) * (AGE / 71)^cov_age_emax
    ec50 <- exp(lec50 + etalec50)
    kin <- rbase * kout

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Indirect response with stimulated loss:
    # dSUVR/dt = Kin - Kout * (1 + Emax * C / (EC50 + C)) * SUVR
    d/dt(suvr) <- kin - kout * (1 + emax * Cc / (ec50 + Cc)) * suvr
    suvr(0) <- rbase

    # Combined residual SD scaled per subject by exp(etaruv) (Model S1 $ERROR)
    propSdCc <- propSd * exp(etaruv)
    addSdCc <- addSd * exp(etaruv)
    Cc ~ add(addSdCc) + prop(propSdCc) + combined2()
    suvr ~ prop(propSd_suvr)
  })
}
