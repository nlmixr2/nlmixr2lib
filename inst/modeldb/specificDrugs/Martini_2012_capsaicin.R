Martini_2012_capsaicin <- function() {
  description <- paste(
    "Pharmacodynamic mixture model of the weekly average numerical pain",
    "rating score (NPRS, 0-10) over 12 weeks after a single application of",
    "the capsaicin 8% patch in adults with painful diabetic peripheral",
    "neuropathy (Martini 2012). No PK: the drug effect follows a Bateman",
    "function of time since application with onset (konset) and offset",
    "(koffset) rate constants, NPRS(t) = NPRS0 * (1 - alpha * Effect), and",
    "a four-class mixture on konset, koffset and alpha separates worsening",
    "(class 1), non-responding (class 2), transient-response (class 3) and",
    "sustained-response (class 4) patients. Additive normal IIV on NPRS0,",
    "konset and alpha, log-normal IIV on koffset, additive residual error.",
    "Time in weeks."
  )
  reference <- paste(
    "Martini C, Yassen A, Olofsen E, Passier P, Stoker M, Dahan A.",
    "Pharmacodynamic analysis of the analgesic effect of capsaicin 8% patch",
    "(Qutenza) in diabetic neuropathic pain patients: detection of distinct",
    "response groups. J Pain Res. 2012;5:51-59. doi:10.2147/JPR.S30406."
  )
  vignette <- "Martini_2012_capsaicin"
  units <- list(
    time = "week",
    dosing = "(none; single capsaicin 8% patch application at time 0)",
    concentration = "(NPRS pain score, 0-10, unitless)"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 91L,
    n_studies = 1L,
    age_range = "mean 58.7 (SD 11.21) years; 69.2% < 65 years",
    weight_range = "mean 97.7 (SD 22.86) kg",
    height = "mean 172.5 (SD 9.81) cm",
    sex_female_pct = 42.9,
    race_ethnicity = c(
      White = 75.8,
      `African American` = 11.0,
      Hispanic = 9.9,
      Other = 3.3
    ),
    disease_state = paste(
      "Painful diabetic peripheral neuropathy (type 1 or 2 diabetes,",
      "neuropathic pain in both feet for at least 3 months) with baseline",
      "NPRS of 3 or greater."
    ),
    dose_range = paste(
      "One application of 1-4 capsaicin 8% (640 ug/cm^2) 20 x 14 cm",
      "patches for 60-90 minutes after 60 minutes of topical lidocaine 4%."
    ),
    regions = "United States (multicentre; NCT00082316)",
    notes = paste(
      "Randomised, open-label multicentre study (NCT00082316). Weekly",
      "averages of the daily 24-hour average NPRS over 12 weeks, no",
      "imputation of missing scores; 13 early terminations included",
      "(Table 1 and Results). Classified subgroup sizes 3 / 28 / 29 / 31",
      "for classes 1-4 (Results)."
    )
  )

  ini({
    # Table 2, 'Typical estimate +/- SE'. NPRS0 is 6.0 in every subgroup (a
    # single shared estimate).
    e0 <- 6.0
    label("Typical baseline weekly average NPRS pain score NPRS0 (unitless)") # Table 2 NPRS0 = 6.0 +/- 0.1-0.2 (subgroups 1-4)
    konset <- 0.76
    label("Drug-effect onset rate constant konset, subgroups 1, 3 and 4 (1/week)") # Table 2 konset = 0.76 +/- 0.12 (subgroups 1, 3, 4); subgroup 2 '0 +/- NE'
    lkoffset_transient <- log(0.09)
    label("Log drug-effect offset rate constant koffset, subgroup 3 (1/week)") # Table 2 koffset = 0.09 +/- 0.04 (subgroup 3); subgroups 1, 2, 4 '0 +/- NE'
    imax <- 0.79
    label("Magnitude of effect alpha, subgroups 3 and 4 (unitless)") # Table 2 alpha = 0.79 +/- 0.06 (subgroups 3, 4)
    imax_worsening <- -0.2
    label("Magnitude of effect alpha, subgroup 1 (worsening) (unitless)") # Table 2 alpha = -0.2 +/- 0.08 (subgroup 1)

    # Mixing probabilities. Table 2 does not print the $MIX P estimates; the
    # classified subgroup sizes stand in for them: 3, 28 and 29 of 91
    # patients in subgroups 1-3 (Results 'Description of the four
    # subgroups'), subgroup 4 (31 of 91) taking the remainder inside mix().
    p_cohort1 <- 3 / 91
    label("Probability of mixture subgroup 1, worsening (fraction)") # Results: subgroup 1 n = 3 of 91 (3.3%)
    p_cohort2 <- 28 / 91
    label("Probability of mixture subgroup 2, no response (fraction)") # Results: subgroup 2 n = 28 of 91 (30.8%)
    p_cohort3 <- 29 / 91
    label("Probability of mixture subgroup 3, transient response (fraction)") # Results: subgroup 3 n = 29 of 91 (31.9%)

    # Table 2 'Interindividual random effect parameters' are variances: the
    # printed %CV equals sqrt(omega^2) / theta for the additive etas
    # (sqrt(2.04) / 6.0 = 24%, sqrt(0.20) / 0.76 = 59%, sqrt(0.20) / 0.79 =
    # 57%) and sqrt(omega^2) for the log-normal koffset eta (sqrt(1.30) =
    # 114%). Methods Eq 3: alpha_j = theta_alpha + eta_j (additive); NPRS0
    # and konset likewise additive, koffset log-normal.
    etae0 ~ 2.04 # Table 2 NPRS0 omega^2 = 2.04 +/- 0.323 (24%); additive
    etakonset ~ 0.20 # Table 2 konset omega^2 = 0.20 +/- 0.08 (58%); additive
    etalkoffset_transient ~ 1.30 # Table 2 koffset omega^2 = 1.30 +/- 0.75 (114%); log-normal
    etaimax ~ 0.20 # Table 2 alpha omega^2 = 0.20 +/- 0.08 (subgroup 1: 232%; 2-4: 57%); additive

    # Table 2 'Additive residual error' 0.51 +/- 0.082, read as the variance
    # sigma^2 of Eq 4 like the omega column beside it.
    addSd <- sqrt(0.51)
    label("Additive residual SD of the weekly NPRS (unitless)") # Table 2 additive residual error sigma^2 = 0.51 +/- 0.082
  })

  model({
    # Individual baseline (additive normal IIV, Methods Eq 3 analogue).
    e0_i <- e0 + etae0

    # Four-class mixture on konset, koffset and alpha (Methods 'Mixture
    # model'; Table 2). Subgroup 2 has no drug effect: konset and alpha are
    # 0 with no random effect (Results 'Speed of onset': 'this subgroup has
    # no kinetics of action'). koffset is non-zero only in subgroup 3.
    konset_i <- mix(
      konset + etakonset, p_cohort1,
      0, p_cohort2,
      konset + etakonset, p_cohort3,
      konset + etakonset
    )
    koffset_i <- mix(0, 0, exp(lkoffset_transient + etalkoffset_transient), 0)
    imax_i <- mix(imax_worsening + etaimax, 0, imax + etaimax, imax + etaimax)

    # Eq 1, Bateman function of time since patch application. With
    # koffset = 0 it reduces to 1 - exp(-konset * t). Subgroup 2
    # (konset = 0) has no effect.
    bateman <- 0
    if (konset_i != 0) {
      bateman <- konset_i /
        (konset_i - koffset_i) *
        (exp(-koffset_i * t) - exp(-konset_i * t))
    }

    # Eq 2 and Eq 4 (additive residual).
    score <- e0_i * (1 - imax_i * bateman)
    score ~ add(addSd)
  })
}
