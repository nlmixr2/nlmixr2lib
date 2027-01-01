Leisegang_2024_satralizumab <- function() {
  description <- paste(
    "Three-state mixed hidden Markov model (mHMM) of anti-drug antibody (ADA)",
    "dynamics in adults and adolescents with neuromyelitis optica spectrum",
    "disorder (NMOSD) treated with subcutaneous satralizumab 120 mg (weeks 0,",
    "2, 4, then every 4 weeks) in the phase 3 studies SA-307 (NCT02073279) and",
    "SA-309 (NCT02028884) (Leisegang 2024, Table 2 and supplement File S1).",
    "Latent discrete-time Markov states: 1 = transient ADA negative, 2 =",
    "transient ADA positive, 3 = absorbing non-ADA developer. On the first",
    "record a subject enters state 1 with probability p_init_adaneg (BMI",
    "effect) and state 3 otherwise; on each later record the chain moves 1 ->",
    "2 with probability p_neg_pos, whose logit falls linearly with time since",
    "the first dose (half-life thalf_neg_pos, with BMI and exposure effects),",
    "and 2 -> 1 with the constant probability p_pos_neg (BMI and individual",
    "titer-rate feedback). Both transition probabilities are damped by an",
    "auto-correlation factor 1 - exp(-T_PREVOBS log(2) / thalf_autocorr).",
    "The emitted log2 ADA titer is Poisson with rate lam_adaneg (fixed 0.001)",
    "in states 1 and 3 and lam_adapos (IIV, exposure effect) in state 2,",
    "right-censored at 10. Exposure is the ADA-free individual average",
    "steady-state satralizumab concentration CAV, entering as the 28-day AUC",
    "CAV * 28 / 1000 (mg*day/mL) centred at 1.42. SIMULATION-ONLY: the latent",
    "state is drawn with rxunif() and carried record to record with lag(), and",
    "the titer is drawn with rxpois(), so the model simulates titer series and",
    "latent paths but cannot be used to re-estimate parameters (an nlmixr2",
    "likelihood would not marginalise the hidden state as the paper's",
    "forward recursion does). Every record is one ADA assessment."
  )

  reference <- paste(
    "Leisegang R, Silber Baumann HE, Lennon-Chrimes S, Ito H, Miya K,",
    "Genin J-C, Plan EL. Immunogenicity dynamics and covariate effects after",
    "satralizumab administration predicted with a hidden Markov model.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13(12):2171-2180.",
    "doi:10.1002/psp4.13230. PMID 39380259; PMCID PMC11646947.",
    sep = " "
  )

  vignette <- "Leisegang_2024_satralizumab"

  units <- list(
    time = "day (time since the first satralizumab dose; the chain advances once per record, and each record is one ADA assessment)",
    dosing = "none (the model consumes no dose events; satralizumab exposure enters as the CAV covariate)",
    concentration = "log2 ADA titer step (ada_titer is a count 0-10 on the log2 titer scale; state_ada is the latent Markov state 1-3)"
  )

  covariateData <- list(
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at 24.22 kg/m^2 (File S1: '(BMI - 24.22)' in G21BMI,",
        "G12HLBMI and DELTA1BMI). Linear on logit(p_init_adaneg) and",
        "logit(p_pos_neg); exponential on thalf_neg_pos. Constant within",
        "a subject."
      ),
      source_name = "BMI"
    ),
    CAV = list(
      description = "Individual average steady-state satralizumab serum concentration predicted in the absence of ADA",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "C_ave,ss from the empirical Bayes estimates of the ADA-free",
        "re-estimated popPK model (Run333, supplement Table S1). Constant",
        "within a subject. File S1 uses EXPO centred at 1.42; EXPO is the",
        "28-day steady-state AUC in mg*day/mL, EXPO = CAV * 28 / 1000,",
        "which the maintainers established by reproducing Figure 2 (CAV",
        "30, 50 and 80 ug/mL panels) and which puts the centre at",
        "CAV = 50.7 ug/mL, the cohort median of Figure 5."
      ),
      source_name = "EXPO (File S1); C_ave,ss / C_satralizumab (paper)"
    ),
    T_PREVOBS = list(
      description = "Time since the subject's previous ADA assessment",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "DIFF = TIME - PTIME in File S1. Drives the auto-correlation",
        "factor 1 - exp(-T_PREVOBS * log(2) / thalf_autocorr) on both",
        "transition probabilities for time > 0 (Table 2, 10.2 days). Its",
        "value on a subject's first record is not used. A very large value",
        "(e.g. 1e6) switches the factor off and reproduces the paper's",
        "simulations (Figures 2 and 5), in which the factor was commented",
        "out of File S1."
      ),
      source_name = "DIFF (File S1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 154L,
    n_studies = 2L,
    age_range = "12-74 years (SA-309 adolescents and adults; SA-307 adults 18-74); mean 40.7 (SA-309) and 43.9 (SA-307) years",
    weight_range = "Mean (SD) 62.9 (17) kg in SA-309 and 77.3 (23.7) kg in SA-307",
    bmi_range = "Mean (SD) 23.7 (5.56) kg/m^2 in SA-309 and 28 (8.18) kg/m^2 in SA-307; interquartile range 18.5-31.5 kg/m^2 (Figure 5)",
    sex_female_pct = 84.4,
    disease_state = "Neuromyelitis optica spectrum disorder (AQP4-IgG seropositive or seronegative)",
    dose_range = "Satralizumab 120 mg SC at weeks 0, 2, 4 and every 4 weeks thereafter; SA-309 add-on to azathioprine, mycophenolate mofetil or oral corticosteroids, SA-307 monotherapy",
    regions = "Multinational (not detailed in the source)",
    notes = paste(
      "ADA analysis data set: 3805 ADA titer records from 154 NMOSD",
      "patients in SA-309 (n = 74) and SA-307 (n = 80) (Table 1),",
      "followed for a median 1.83 and 2.96 years. Female 68/74 and 62/80",
      "(130/154 = 84.4%). CAV interquartile range 30-80 ug/mL (Figure 5).",
      "The popPK model used to derive CAV also used 72 healthy volunteers",
      "from the phase 1 study SA-001JP (226 subjects in total)."
    )
  )

  paper_specific_parameters <- c(
    "lmean_ada_titer_adaneg",
    "lmean_ada_titer_adapos",
    "logitprob_init_adaneg",
    "logitprob_adaneg_adapos",
    "logitprob_adapos_adaneg",
    "cov_mean_ada_titer_adapos_logitprob_adapos_adaneg"
  )

  ini({
    # General parameters (Table 2; File S1 THETA(1), THETA(2), THETA(7))
    lmean_ada_titer_adaneg <- fixed(log(0.001)); label("Log Poisson rate of the log2 ADA titer in the transient ADA-negative and non-ADA-developer states (unitless)") # Table 2 'ADA titers in transient ADA-negative and non-ADA developer' = 0.001 FIX
    lmean_ada_titer_adapos <- log(2.97); label("Log Poisson rate of the log2 ADA titer in the transient ADA-positive state at the reference exposure (unitless)") # Table 2 'ADA titers in transient ADA-positive state' = 2.97 (RSE 15%)
    lthalf_autocorr <- log(10.2); label("Log half-life of the auto-correlation damping of transitions between serial observations (day)") # Table 2 'Half-life on probability of not transitioning between serial observations (auto-correlation)' = 10.2 (RSE 59%)

    # Initial distribution (Table 2; File S1 THETA(3), THETA(9))
    logitprob_init_adaneg <- logit(0.652); label("Logit probability of starting in the transient ADA-negative state at BMI 24.22 kg/m^2 (unitless)") # Table 2 'Probability of starting in transient ADA negative' = 65.2% (RSE 9.9%)
    cov_bmi_logitprob_init_adaneg <- 0.119; label("Linear BMI effect on logit(p_init_adaneg) (m^2/kg)") # Table 2 'Linear effect of BMI on probability of starting in transient ADA negative' = 0.119 (RSE 40%)

    # From transient ADA negative (Table 2; File S1 THETA(4), THETA(6), THETA(10), THETA(11))
    logitprob_adaneg_adapos <- logit(0.216); label("Logit probability of switching from transient ADA negative to transient ADA positive at time 0 (unitless)") # Table 2 'Probability of switching from transient ADA negative to transient ADA positive at time = 0' = 21.6% (RSE 30%)
    lthalf_neg_pos <- log(270); label("Log half-life of the linear-in-time decline of logit(p_neg_pos) at BMI 24.22 kg/m^2 and EXPO 1.42 mg*day/mL (day)") # Table 2 'Half-life of probability of switching from transient ADA negative to transient ADA positive' = 270 days (RSE 20%)
    cov_bmi_thalf_neg_pos <- 0.127; label("Exponential BMI effect on thalf_neg_pos (m^2/kg)") # Table 2 'Power coefficient of BMI effect on half-life ...' = 0.127 (RSE 30%); exponential per File S1 G12HLBMI
    cov_cav_thalf_neg_pos <- -1.08; label("Exponential exposure effect on thalf_neg_pos, per mg*day/mL of 28-day AUC (mL/(mg*day))") # Table 2 'Power coefficient of satralizumab exposure effect on half-life ...' = -1.08 (RSE 27%); exponential per File S1 G12HLEXPO

    # From transient ADA positive (Table 2; File S1 THETA(5), THETA(8), THETA(13))
    logitprob_adapos_adaneg <- logit(0.155); label("Logit probability of switching from transient ADA positive to transient ADA negative at BMI 24.22 kg/m^2 and lam_adapos 2.97 (unitless)") # Table 2 'Probability of switching from transient ADA positive to transient ADA negative' = 15.5% (RSE 31%)
    cov_mean_ada_titer_adapos_logitprob_adapos_adaneg <- -0.466; label("Linear effect of the individual titer rate (lam_adapos - 2.97) on logit(p_pos_neg) (unitless)") # Table 2 'Linear effect of ADA titer on probability of switching from transient ADA positive to transient ADA negative' = -0.466 (RSE 17%)
    cov_bmi_logitprob_adapos_adaneg <- -0.0457; label("Linear BMI effect on logit(p_pos_neg) (m^2/kg)") # Table 2 'Linear effect of BMI on probability of switching from transient ADA positive to transient ADA negative' = -0.0457 (RSE 43%)

    # Exposure effect on the ADA-positive titer rate (File S1 THETA(12) LAM2EXPO;
    # omitted from Table 2). Back-solved by the maintainers from Figure 2
    # bottom-right (p_pos_neg = 19.2%, 15.2%, 9.1% at CAV 30, 50, 80 ug/mL)
    # with the other Table 2 estimates; File S1's $THETA block prints 0.453
    # from a different run. Author query pending for the final estimate.
    cov_cav_mean_ada_titer_adapos <- fixed(0.42); label("Exponential exposure effect on lam_adapos, per mg*day/mL of 28-day AUC (mL/(mg*day))") # back-solved from Figure 2 bottom-right; not printed in Table 2

    # IIV (Table 2: 2.97 (0.81), RSE of the variance 10%; File S1 ETA(2) on LAM2)
    etalmean_ada_titer_adapos ~ 0.81 # Table 2 between-subject variability of the transient ADA-positive titer rate = 0.81
  })

  model({
    # Exposure: 28-day steady-state AUC in mg*day/mL (File S1 EXPO, centred at 1.42)
    expo <- CAV * 28 / 1000

    # Emission rates (File S1 LAM1, LAM2; LAM2EXPO = exp(THETA(12) * (EXPO - 1.42)))
    mean_ada_titer_adaneg <- exp(lmean_ada_titer_adaneg)
    mean_ada_titer_adapos <- exp(lmean_ada_titer_adapos + cov_cav_mean_ada_titer_adapos * (expo - 1.42) + etalmean_ada_titer_adapos)

    # Initial distribution (File S1 DELTA1 with DELTA1BMI)
    prob_init_adaneg <- expit(logitprob_init_adaneg + cov_bmi_logitprob_init_adaneg * (BMI - 24.22))

    # Transient ADA negative -> positive: logit falls by log(2) / thalf per day
    # (File S1 G12 = TVG12 - log(2) / G12HL * TIME; G12HL with exponential
    # BMI and EXPO effects)
    thalf_neg_pos <- exp(lthalf_neg_pos + cov_bmi_thalf_neg_pos * (BMI - 24.22) + cov_cav_thalf_neg_pos * (expo - 1.42))
    p_neg_pos_raw <- expit(logitprob_adaneg_adapos - log(2) / thalf_neg_pos * time)

    # Transient ADA positive -> negative: constant in time, BMI effect and
    # feedback of the individual titer rate (File S1 G21 = TVG21 +
    # THETA(8) * (LAM2 - THETA(2)))
    p_pos_neg_raw <- expit(logitprob_adapos_adaneg + cov_bmi_logitprob_adapos_adaneg * (BMI - 24.22) + cov_mean_ada_titer_adapos_logitprob_adapos_adaneg * (mean_ada_titer_adapos - 2.97))

    # Auto-correlation between serial observations (Table 2 half-life; the
    # multiplier on GAMMA(1,2) and GAMMA(2,1) for TIME > 0 in File S1)
    f_autocorr <- 1 - exp(-T_PREVOBS * log(2) / exp(lthalf_autocorr))
    prob_adaneg_adapos <- p_neg_pos_raw * f_autocorr
    prob_adapos_adaneg <- p_pos_neg_raw * f_autocorr

    # Latent three-state chain (File S1 simulation block): on the first
    # record lag() is NA and the subject enters state 1 with probability
    # p_init_adaneg, otherwise the absorbing state 3; on later records one
    # transition is drawn per record.
    u_trans <- rxunif(0, 1)
    state_prev <- lag(state_ada)
    state_ada <- 3
    if (is.na(state_prev)) {
      if (u_trans <= prob_init_adaneg) state_ada <- 1
    } else {
      state_ada <- state_prev
      if (state_prev == 1) {
        if (u_trans <= prob_adaneg_adapos) state_ada <- 2
      }
      if (state_prev == 2) {
        if (u_trans <= prob_adapos_adaneg) state_ada <- 1
      }
    }

    # Observation model (File S1 PROBONEG / PROBOPOS): Poisson log2 titer,
    # right-censored at 10
    lam_ada <- mean_ada_titer_adaneg
    if (state_ada == 2) lam_ada <- mean_ada_titer_adapos
    ada_titer <- min(rxpois(lam_ada), 10)
  })
}
