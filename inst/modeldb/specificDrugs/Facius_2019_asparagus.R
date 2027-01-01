Facius_2019_asparagus <- function() {
  description <- "Kinetic-pharmacodynamic (K-PD) proportional-odds model of the self-reported urinary odour score (0 = no odour to 4+ = strong or above; five categories) after eating broiled asparagus spears, in healthy adult volunteers of the crowdsourced Takeda TREC Asparagus-001 study pooled with the ASCPT main and pilot crowdsourced studies (Facius 2019 final model). The number of spears eaten enters a latent one-compartment exposure model with first-order absorption (absorption half-life about 25 min) and first-order elimination. The elimination half-life is 3.9 h in the ASCPT studies and longer (7.2 h) in the TREC study, through a percentage increase applied to the log half-life. The latent exposure, scaled by a log-normally distributed slope whose log value is scaled by a power of age (reference 41 years), shifts four cumulative logits; one additive between-subject random effect on the lowest cumulative logit is shared by all thresholds."
  reference <- paste(
    "Facius A, Atkinson LA, Hanna K, Coombes MC, Lahu G, Wagner JA.",
    "What Can Be Learned From Crowdsourced Population Asparagus Urinary",
    "Odor Kinetics?",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(6):407-414.",
    "doi:10.1002/psp4.12401"
  )
  vignette <- "Facius_2019_asparagus"
  units <- list(
    time = "h",
    dosing = "asparagus spears (count of broiled spears eaten)",
    concentration = "spears (latent asparagus exposure, in dose units; no volume)",
    outcome = "urinary odour score (ordinal, 0-4 where 4 = strong or above; 5 categories)"
  )

  dosing <- "depot"

  covariateData <- list(
    AGE = list(
      description = "Subject age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as a power of AGE/41 that MULTIPLIES the log of the exposure-response slope, inside the exponential: slope = exp(lslope_asparagus * (AGE/41)^cov_age_lslope_asparagus + eta). Because the log slope is negative (-0.6233) and the exponent is negative (-1.932), the slope rises with age (0.32 at 30 years, 0.54 at 41 years, 0.74 at 60 years). This is the form in the authors' NONMEM control stream (Supplementary Material S4, `TVslope = TVslope * NAGE**THETA(7); slope = EXP(TVslope + ETA(1))`) and it reproduces the age ordering of Facius 2019 Figure 6c. The reference age 41 years is the ASCPT+ median (Table S3). In the source data a missing age was coded -99 and the control stream then sets AGE/41 to 1; the model keeps that rule (AGE <= 0 is treated as 41 years). Observed range 24-64 years (Table S3).",
      source_name = "AGE"
    ),
    STUDY_TREC = list(
      description = "Study indicator: 1 = Takeda TREC Asparagus-001 crowdsourced study (2017), 0 = ASCPT main or pilot crowdsourced study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ASCPT main or pilot study, 'ASCPT+')",
      notes = "Subject-level, time-fixed. Raises the LOG elimination half-life by 44.17%: ln(t1/2) = 1.37 * (1 + 44.17/100)^STUDY_TREC, giving t1/2 = 3.9 h (ASCPT+) and 7.2 h (TREC). The source data code STUDY = 3 for TREC (`IF(STUDY.EQ.3) TREC = 1` in Supplementary Material S4).",
      source_name = "STUDY (TREC = 1 if STUDY == 3)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Collected (Table S3) and carried in the analysis dataset (SEX) but not part of the final model.",
      source_name = "SEX"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "asparagus odour precursor (latent)",
      units = "spears",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "asparagus odour precursor (latent)",
      units = "spears",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 129L,
    n_studies = 3L,
    age_range = "24-64 years (median 43; TREC median 45, range 32-64; ASCPT+ median 41, range 24-64)",
    sex_female_pct = 36.4,
    race_ethnicity = c(
      Caucasian = 64.3,
      Asian = 28.7,
      Black = 4.7,
      `Native Hawaiian or Other Pacific Islander` = 0.8,
      `Unwilling to disclose` = 0.8,
      Missing = 0.8
    ),
    disease_state = "Healthy adult volunteers (attendees of a Takeda TREC functional meeting, and of an ASCPT annual meeting for the ASCPT main and pilot studies) who were able to smell water and perfume control samples at screening.",
    dose_range = "Single meal of 0, 3, 6 or 9 broiled asparagus spears (randomized 1:2:2:2 in TREC); actual intakes in ASCPT+ also included 5, 8, 8.5, 10 and 15 spears (Table S2).",
    regions = "United States.",
    n_observations = "625 odour-score records in the final NONMEM run, 134 individuals in the run (Supplementary Material S4 output).",
    notes = "Pooled from the TREC Asparagus-001 study (n = 42 with at least one valid observation), the ASCPT main study (n = 80) and the ASCPT pilot study (n = 7) (Facius 2019 Results; Tables S2 and S3, which total 129 participants). Odour scores were self-reported on a 0-6 scale and grades 4-6 were merged into 4 ('strong or above') for the analysis. Observation period up to 72 h after the meal."
  )

  paper_specific_compartments <- c("urine_odor_score")

  ini({
    # Final estimates: Facius 2019 Table 1, confirmed against the final NONMEM
    # output (Supplementary Material S4, 'FINAL PARAMETER ESTIMATE').

    # ----- Latent exposure model -----
    lka <- 0.5144
    label("Log first-order absorption rate constant of the latent asparagus exposure (1/h)") # Table 1 'ln(ka)' = 0.5144; ka = 1.673 1/h, absorption half-life ln(2)/ka = 25 min (Results)
    lkel <- log(log(2)) - 1.37
    label("Log first-order elimination rate constant of the latent exposure in the ASCPT studies (1/h)") # Table 1 'ln(t1/2)' = 1.3700 log h; kel = ln(2)/exp(1.37) = 0.1761 1/h (t1/2 = 3.9 h, Results)
    cov_study_trec_thalf <- 44.17
    label("Percent increase of the log elimination half-life ln(t1/2) in the TREC study (%)") # Table 1 'TREC on t1/2' = 44.1700; ln(t1/2) = 1.37 * 1.4417 = 1.975, t1/2 = 7.2 h (Results)

    # ----- Exposure-response slope on the cumulative logits -----
    lslope_asparagus <- -0.6233
    label("Log of the slope of the cumulative logits on the latent exposure (in spears) at age 41 years (1/count)") # Table 1 'slope' = -0.6233; the control stream exponentiates it (slope = EXP(TVslope + ETA(1))), so slope = 0.536 per spear
    cov_age_lslope_asparagus <- -1.932
    label("Power exponent of AGE/41 multiplying the log slope (unitless)") # Table 1 'Age on slope' = -1.9320

    # ----- Cumulative-logit thresholds -----
    # The paper models logit P(score >= j) = beta1 + ... + betaj + slope * A
    # (Eq. 3). The register convention is logit P(score <= m), so
    # logite0 = -beta1 and logitstep<m> = -beta(m+1).
    logite0 <- 0.6498
    label("Cumulative logit of P(score <= 0, no odour) at zero exposure (unitless)") # Table 1 'beta1' = -0.6498, sign-flipped
    logitstep1 <- 0.8881
    label("Increment from logit P(score <= 0) to logit P(score <= 1) (unitless)") # Table 1 'beta2' = -0.8881, sign-flipped
    logitstep2 <- 0.9981
    label("Increment from logit P(score <= 1) to logit P(score <= 2) (unitless)") # Table 1 'beta3' = -0.9981, sign-flipped
    logitstep3 <- 1.498
    label("Increment from logit P(score <= 2) to logit P(score <= 3) (unitless)") # Table 1 'beta4' = -1.4980, sign-flipped

    # ----- Between-subject variability (variances; independent) -----
    etalslope_asparagus ~ 0.3918 # Table 1 'BSV slope' = 0.3918 (OMEGA variance; output correlation-matrix diagonal SD 0.626)
    etalogite0 ~ 0.4378 # Table 1 'BSV beta1' = 0.4378 (OMEGA variance; output SD 0.662); additive on the logit scale
  })

  model({
    # Age ratio, reference 41 years; the control stream codes missing age as
    # AGE <= 0 and then uses a ratio of 1.
    age_ratio <- AGE / 41
    if (AGE <= 0) age_ratio <- 1

    ka <- exp(lka)
    # The TREC effect multiplies the LOG half-life (control stream:
    # TVThalf = THETA(1) * (1 + THETA(9)/100)**TREC; Thalf = EXP(TVThalf)).
    lthalf_ascpt <- log(log(2)) - lkel
    thalf <- exp(lthalf_ascpt * (1 + cov_study_trec_thalf / 100)^STUDY_TREC)
    kel <- log(2) / thalf

    # The age power multiplies the LOG slope, inside the exponential.
    slope_asparagus <- exp(lslope_asparagus * age_ratio^cov_age_lslope_asparagus + etalslope_asparagus)

    # Latent asparagus exposure A(t) (spears); dose = number of spears eaten.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # logit P(score <= m) = -logit P(score >= m + 1). The paper's eta is
    # additive on beta1; flipping its sign leaves its normal distribution
    # unchanged.
    lp <- logite0 + etalogite0 - slope_asparagus * central
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)

    # Per-grade probabilities; grade 4 is 'strong or above' (1 - pcum3).
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- 1 - pcum3
    # Expected (mean) odour score, the paper's predicted grade PR.
    urine_odor_score_mean <- 4 - pcum0 - pcum1 - pcum2 - pcum3

    # rxode2 ordinal endpoint: simulated category k is odour score k - 1.
    urine_odor_score ~ c(p0, p1, p2, p3)
  })
}
