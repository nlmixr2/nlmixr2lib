Meyer_2023_nafld_fibrosis <- function() {
  description <- paste(
    "Continuous-time Markov chain (CTMC) disease-progression model of liver",
    "fibrosis stage (F0-F4, Kleiner / Brunt histological staging) in adults with",
    "biopsy-proven NAFLD or NASH, with a placebo-arm and a pioglitazone",
    "treatment effect (Meyer 2023). Neighbouring stages are linked by first-order",
    "forward (progression) and backward (regression) transition rates, each the",
    "reciprocal of a mean reaction time tau. Only a fraction fprog of subjects",
    "who start in F0 are progressors; the rest never leave F0. Subjects who",
    "start in F1-F4 are all progressors. The model is written as the Kolmogorov",
    "forward equations, so the ODE states are the expected probabilities of",
    "being in each stage (non-progressor F0 kept as a separate absorbing state),",
    "which are what the authors' stochastic next-reaction simulations average",
    "to. Natural-history rates were fitted to paired-biopsy data from seven",
    "observational studies (218 patients). In the Cusi 2016 placebo arm, the",
    "four forward rates are scaled by trial-specific fold changes alpha",
    "(STUDY_CUSI2016), and pioglitazone scales all eight rates by further fold",
    "changes beta (TRT_PIOGLITAZONE). Deterministic: no between-subject",
    "variability or residual error was estimated. Time in months."
  )
  reference <- paste(
    "Meyer LF, Musante CJ, Allen R. A continuous-time Markov chain model of",
    "fibrosis progression in NAFLD and NASH. Front Med (Lausanne).",
    "2023;10:1130890. doi:10.3389/fmed.2023.1130890. Model code:",
    "https://github.com/pfizer-opensource/CTMC-NAFLD-fibrosis"
  )
  vignette <- "Meyer_2023_nafld_fibrosis"

  # The ODE states are expected stage-occupancy probabilities of a Markov
  # chain, not drug amounts in a physiological compartment.
  paper_specific_compartments <- c(
    "fib_f0_np",
    "fib_f0",
    "fib_f1",
    "fib_f2",
    "fib_f3",
    "fib_f4"
  )

  # The progressor fraction splits only an F0 start between the progressor
  # and the absorbing non-progressor state; it is not a mix() cohort weight
  # (`p_cohort1`), since stage-F1-F4 starters are all progressors.
  paper_specific_parameters <- c("fprog")

  units <- list(
    time = "month",
    dosing = "no dosing (the baseline fibrosis stage sets the initial state; the pioglitazone effect is an arm indicator with no dose or exposure input)",
    concentration = "(unitless probability of each fibrosis stage; fib_score is the expected stage on the 0-4 scale)"
  )

  covariateData <- list(
    FIBROSIS_STAGE_BL = list(
      description = "Histological liver fibrosis stage at the baseline biopsy, as an integer 0-4 (F0 = no fibrosis, F1 = perisinusoidal or periportal, F2 = perisinusoidal and portal/periportal, F3 = bridging fibrosis, F4 = cirrhosis).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "n/a -- selects the initial state of the chain; each subject starts with probability 1 in this stage (split fprog / 1 - fprog between the progressor and non-progressor F0 states when the stage is 0).",
      notes = "Kleiner (NASH CRN) or Brunt staging, the inclusion criterion of the source studies (Meyer 2023 Methods 'Disease progression data fittings'). Time-fixed: only the value at time 0 is used. The authors' code (run_fibrosis_model_popgen.m) takes the starting stage of each simulated subject from the baseline biopsy count table.",
      source_name = "initial stage of fibrosis (F0-F4)"
    ),
    STUDY_CUSI2016 = list(
      description = "Cusi 2016 placebo-controlled pioglitazone trial indicator: 1 = the subject is in the Cusi 2016 trial (either arm), 0 = untreated natural history (observational paired-biopsy cohorts).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (natural history)",
      notes = "Switches on the trial-specific placebo fold changes alpha on the four forward (progression) rates, which the authors attribute to study-specific behaviour such as adherence to diet and exercise advice (Meyer 2023 Methods 'Pioglitazone intervention'; Table 3 'Placebo (alpha)' column). The backward rates are unchanged by alpha. The authors fitted their own alpha set to the Belfort 2006 and Aithal 2008 trials as well, but those values are not reported, so only the Cusi 2016 set is packaged.",
      source_name = "Cusi et al. placebo group"
    ),
    TRT_PIOGLITAZONE = list(
      description = "Pioglitazone randomised-arm indicator: 1 = oral pioglitazone (45 mg/day in Cusi 2016), 0 = no pioglitazone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no pioglitazone)",
      notes = "Switches on the pioglitazone fold changes beta on all eight transition rates, estimated on top of the Cusi 2016 placebo alphas (Meyer 2023 Table 3 'Pioglitazone (alpha beta)' column). The Cusi 2016 pioglitazone arm is STUDY_CUSI2016 = 1 with TRT_PIOGLITAZONE = 1. The authors used the same beta with each study's own alpha to predict the Belfort 2006 and Aithal 2008 pioglitazone arms; TRT_PIOGLITAZONE = 1 with STUDY_CUSI2016 = 0 applies beta to the natural-history rates (alpha = 1), a combination the paper never fitted.",
      source_name = "Pioglitazone group"
    )
  )

  compartmentData <- list(
    fib_f0_np = list(
      analyte = "probability of being a non-progressor in fibrosis stage F0 (absorbing)",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    fib_f0 = list(
      analyte = "probability of being a progressor in fibrosis stage F0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    fib_f1 = list(
      analyte = "probability of fibrosis stage F1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    fib_f2 = list(
      analyte = "probability of fibrosis stage F2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    fib_f3 = list(
      analyte = "probability of fibrosis stage F3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    fib_f4 = list(
      analyte = "probability of fibrosis stage F4 (cirrhosis)",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 319,
    n_studies = 8,
    age_range = "not reported; most source studies had a mean age of about 47 years",
    weight_range = "not reported; mean BMI above 25 kg/m^2 in most source studies",
    sex_female_pct = NA,
    disease_state = "Biopsy-proven non-alcoholic fatty liver disease (NAFLD) or non-alcoholic steatohepatitis (NASH) with paired liver biopsies, fibrosis staged by Kleiner or Brunt criteria; mixture of patients with and without diabetes.",
    dose_range = "Pioglitazone 45 mg/day orally for 18 months (Cusi 2016 pioglitazone arm); all other subjects untreated (diet and exercise advice).",
    regions = "not reported",
    notes = paste(
      "Natural-history rates: 218 patients from seven observational paired-biopsy",
      "studies (Harrison 2003, Ratziu 2000, Wong 2010, Hui 2005, Chan 2014,",
      "Evans 2002, Ekstedt 2006) with biopsy intervals of 6-156 months (Meyer 2023",
      "Methods 'Disease progression data fittings'). Placebo alphas and",
      "pioglitazone betas: Cusi 2016 trial, 51 placebo and 50 pioglitazone",
      "patients at baseline with an 18-month end-of-treatment biopsy (Meyer 2023",
      "Table 2). Exclusions in every study: excessive alcohol use in the last two",
      "years, hepatitis B or C, secondary causes of steatosis. No individual",
      "demographics are modelled."
    )
  )

  ini({
    # Natural-history transition rates, entered as Meyer 2023 Table 3 mean
    # reaction times tau = 1/p (months), 'Fitted parameters' column.
    lmtt_f0_f1 <- log(5.7); label("Mean time to progress F0 -> F1, natural history (month)") # Table 3 'F0 <-> F1' Forward = 5.7
    lmtt_f1_f0 <- log(10); label("Mean time to regress F1 -> F0, natural history (month)") # Table 3 'F0 <-> F1' Backward = 10
    lmtt_f1_f2 <- log(86); label("Mean time to progress F1 -> F2, natural history (month)") # Table 3 'F1 <-> F2' Forward = 86
    lmtt_f2_f1 <- log(51); label("Mean time to regress F2 -> F1, natural history (month)") # Table 3 'F1 <-> F2' Backward = 51
    lmtt_f2_f3 <- log(97); label("Mean time to progress F2 -> F3, natural history (month)") # Table 3 'F2 <-> F3' Forward = 97
    lmtt_f3_f2 <- log(208); label("Mean time to regress F3 -> F2, natural history (month)") # Table 3 'F2 <-> F3' Backward = 208
    lmtt_f3_f4 <- log(116); label("Mean time to progress F3 -> F4, natural history (month)") # Table 3 'F3 <-> F4' Forward = 116
    lmtt_f4_f3 <- log(526); label("Mean time to regress F4 -> F3, natural history (month)") # Table 3 'F3 <-> F4' Backward = 526
    fprog <- 0.64; label("Fraction of subjects starting in F0 who are progressors (fraction)") # Table 3 'Progressor fraction' = 0.64 (Estimated); Discussion '64%'

    # Cusi 2016 placebo arm: forward taus after the trial-specific fold
    # changes alpha (Table 3 'Placebo (alpha)' Forward column). The backward
    # taus in that column equal the natural-history ones (alpha acts on the
    # forward rates only, Methods 'Pioglitazone intervention').
    lmtt_f0_f1_cusi2016 <- log(9.3); label("Mean time to progress F0 -> F1, Cusi 2016 placebo arm (month)") # Table 3 'F0 <-> F1' Placebo Forward = 9.3
    lmtt_f1_f2_cusi2016 <- log(68); label("Mean time to progress F1 -> F2, Cusi 2016 placebo arm (month)") # Table 3 'F1 <-> F2' Placebo Forward = 68
    lmtt_f2_f3_cusi2016 <- log(52); label("Mean time to progress F2 -> F3, Cusi 2016 placebo arm (month)") # Table 3 'F2 <-> F3' Placebo Forward = 52
    lmtt_f3_f4_cusi2016 <- log(374); label("Mean time to progress F3 -> F4, Cusi 2016 placebo arm (month)") # Table 3 'F3 <-> F4' Placebo Forward = 374

    # Cusi 2016 pioglitazone arm: taus after alpha and the pioglitazone fold
    # changes beta (Table 3 'Pioglitazone (alpha beta)' columns).
    lmtt_f0_f1_pioglitazone <- log(139); label("Mean time to progress F0 -> F1, Cusi 2016 pioglitazone arm (month)") # Table 3 'F0 <-> F1' Pioglitazone Forward = 139
    lmtt_f1_f0_pioglitazone <- log(3.8); label("Mean time to regress F1 -> F0, Cusi 2016 pioglitazone arm (month)") # Table 3 'F0 <-> F1' Pioglitazone Backward = 3.8
    lmtt_f1_f2_pioglitazone <- log(1750); label("Mean time to progress F1 -> F2, Cusi 2016 pioglitazone arm (month)") # Table 3 'F1 <-> F2' Pioglitazone Forward = 1,750
    lmtt_f2_f1_pioglitazone <- log(7.6); label("Mean time to regress F2 -> F1, Cusi 2016 pioglitazone arm (month)") # Table 3 'F1 <-> F2' Pioglitazone Backward = 7.6
    lmtt_f2_f3_pioglitazone <- log(1570); label("Mean time to progress F2 -> F3, Cusi 2016 pioglitazone arm (month)") # Table 3 'F2 <-> F3' Pioglitazone Forward = 1,570
    lmtt_f3_f2_pioglitazone <- log(171); label("Mean time to regress F3 -> F2, Cusi 2016 pioglitazone arm (month)") # Table 3 'F2 <-> F3' Pioglitazone Backward = 171
    lmtt_f3_f4_pioglitazone <- log(374000); label("Mean time to progress F3 -> F4, Cusi 2016 pioglitazone arm (month)") # Table 3 'F3 <-> F4' Pioglitazone Forward = 374,000
    lmtt_f4_f3_pioglitazone <- log(2140); label("Mean time to regress F4 -> F3, Cusi 2016 pioglitazone arm (month)") # Table 3 'F3 <-> F4' Pioglitazone Backward = 2,140
  })

  model({
    # Natural-history transition rates p1-p8 (1/month), p = 1/tau.
    k_f0_f1 <- 1 / exp(lmtt_f0_f1)
    k_f1_f0 <- 1 / exp(lmtt_f1_f0)
    k_f1_f2 <- 1 / exp(lmtt_f1_f2)
    k_f2_f1 <- 1 / exp(lmtt_f2_f1)
    k_f2_f3 <- 1 / exp(lmtt_f2_f3)
    k_f3_f2 <- 1 / exp(lmtt_f3_f2)
    k_f3_f4 <- 1 / exp(lmtt_f3_f4)
    k_f4_f3 <- 1 / exp(lmtt_f4_f3)

    # Placebo fold changes alpha (forward rates only) and pioglitazone fold
    # changes beta (all rates), as rate multipliers: the Table 3 columns are
    # tau_fitted / alpha and tau_fitted / (alpha * beta).
    alpha_f0_f1 <- exp(lmtt_f0_f1 - lmtt_f0_f1_cusi2016)
    alpha_f1_f2 <- exp(lmtt_f1_f2 - lmtt_f1_f2_cusi2016)
    alpha_f2_f3 <- exp(lmtt_f2_f3 - lmtt_f2_f3_cusi2016)
    alpha_f3_f4 <- exp(lmtt_f3_f4 - lmtt_f3_f4_cusi2016)
    beta_f0_f1 <- exp(lmtt_f0_f1_cusi2016 - lmtt_f0_f1_pioglitazone)
    beta_f1_f0 <- exp(lmtt_f1_f0 - lmtt_f1_f0_pioglitazone)
    beta_f1_f2 <- exp(lmtt_f1_f2_cusi2016 - lmtt_f1_f2_pioglitazone)
    beta_f2_f1 <- exp(lmtt_f2_f1 - lmtt_f2_f1_pioglitazone)
    beta_f2_f3 <- exp(lmtt_f2_f3_cusi2016 - lmtt_f2_f3_pioglitazone)
    beta_f3_f2 <- exp(lmtt_f3_f2 - lmtt_f3_f2_pioglitazone)
    beta_f3_f4 <- exp(lmtt_f3_f4_cusi2016 - lmtt_f3_f4_pioglitazone)
    beta_f4_f3 <- exp(lmtt_f4_f3 - lmtt_f4_f3_pioglitazone)

    r_f0_f1 <- k_f0_f1 * alpha_f0_f1^STUDY_CUSI2016 * beta_f0_f1^TRT_PIOGLITAZONE
    r_f1_f0 <- k_f1_f0 * beta_f1_f0^TRT_PIOGLITAZONE
    r_f1_f2 <- k_f1_f2 * alpha_f1_f2^STUDY_CUSI2016 * beta_f1_f2^TRT_PIOGLITAZONE
    r_f2_f1 <- k_f2_f1 * beta_f2_f1^TRT_PIOGLITAZONE
    r_f2_f3 <- k_f2_f3 * alpha_f2_f3^STUDY_CUSI2016 * beta_f2_f3^TRT_PIOGLITAZONE
    r_f3_f2 <- k_f3_f2 * beta_f3_f2^TRT_PIOGLITAZONE
    r_f3_f4 <- k_f3_f4 * alpha_f3_f4^STUDY_CUSI2016 * beta_f3_f4^TRT_PIOGLITAZONE
    r_f4_f3 <- k_f4_f3 * beta_f4_f3^TRT_PIOGLITAZONE

    # Initial state: probability 1 in the baseline stage. A subject starting
    # in F0 is a progressor with probability fprog; a non-progressor never
    # leaves F0 (run_fibrosis_model.m sets its F0 -> F1 rate to 1e-20).
    fib_f0_np(0) <- (1 - fprog) * (FIBROSIS_STAGE_BL == 0)
    fib_f0(0) <- fprog * (FIBROSIS_STAGE_BL == 0)
    fib_f1(0) <- (FIBROSIS_STAGE_BL == 1)
    fib_f2(0) <- (FIBROSIS_STAGE_BL == 2)
    fib_f3(0) <- (FIBROSIS_STAGE_BL == 3)
    fib_f4(0) <- (FIBROSIS_STAGE_BL == 4)

    # Kolmogorov forward equations of the birth-death chain F0 <-> ... <-> F4.
    d/dt(fib_f0_np) <- 0
    d/dt(fib_f0) <- -r_f0_f1 * fib_f0 + r_f1_f0 * fib_f1
    d/dt(fib_f1) <- r_f0_f1 * fib_f0 - (r_f1_f0 + r_f1_f2) * fib_f1 + r_f2_f1 * fib_f2
    d/dt(fib_f2) <- r_f1_f2 * fib_f1 - (r_f2_f1 + r_f2_f3) * fib_f2 + r_f3_f2 * fib_f3
    d/dt(fib_f3) <- r_f2_f3 * fib_f2 - (r_f3_f2 + r_f3_f4) * fib_f3 + r_f4_f3 * fib_f4
    d/dt(fib_f4) <- r_f3_f4 * fib_f3 - r_f4_f3 * fib_f4

    # Stage probabilities and the expected fibrosis score (Figure 4's
    # 'average fibrosis score' for one subject).
    p_stage0 <- fib_f0_np + fib_f0
    p_stage1 <- fib_f1
    p_stage2 <- fib_f2
    p_stage3 <- fib_f3
    p_stage4 <- fib_f4
    fib_score <- p_stage1 + 2 * p_stage2 + 3 * p_stage3 + 4 * p_stage4
  })
}
