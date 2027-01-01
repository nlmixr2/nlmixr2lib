Zhu_2019_ticagrelor_platelet <- function() {
  description <- paste(
    "Population pharmacodynamic sigmoid-Emax recovery model for ADP-induced",
    "platelet aggregation (PA, %) over time after a single 180 mg oral dose",
    "of ticagrelor in 47 healthy Chinese subjects (Zhu 2019). The model is a",
    "function of time, not of a concurrent ticagrelor or AR-C124910XX (M8)",
    "concentration: PA recovers from the maximum-inhibition floor at the time",
    "origin toward a plateau as the antiplatelet effect wanes, following",
    "PA = Emax + Rmax * t^gamma / (RT50^gamma + t^gamma). It was fitted in",
    "NONMEM 7.2 and used to impute the decentralized platelet-function",
    "sampling by Bayesian simulation. Exponential IIV on the floor (Emax) and",
    "the half-recovery time (RT50); the recovery amplitude (Rmax) and the",
    "sigmoidicity (gamma) carry no IIV; proportional residual error. The nine",
    "candidate SNPs and the clinical covariates were explored only by separate",
    "correlation analyses of the noncompartmental parameters and none entered",
    "this recovery model."
  )
  reference <- paste(
    "Zhu Q, Zhong W-P, Wang X-P, Mai L-P, He G-D, Chen J-Y, Tang L, Liu S-W,",
    "Lai W-H, Zhong S-L. Pharmacokinetic and Pharmacogenetic Factors",
    "Contributing to Platelet Function Recovery After Single Dose of",
    "Ticagrelor in Healthy Subjects. Front Pharmacol. 2019;10:209.",
    "doi:10.3389/fphar.2019.00209"
  )
  vignette <- "Zhu_2019_ticagrelor_platelet"
  units <- list(
    time = "h (time since the single 180 mg oral ticagrelor dose; the sigmoid recovery is a function of time, not of a concurrent drug concentration)",
    dosing = "not applicable (no dose events; the single 180 mg oral ticagrelor dose fixes the time origin but does not enter the model)",
    concentration = "percent / subject (platelet_aggregation is ADP-induced platelet aggregation by light-transmission aggregometry, 0-100%, NOT a drug concentration; the slash is only to satisfy checkModelConventions unit parsing)"
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_mean = "24.5 years (SD 2.3)",
    sex_female_pct = 47.1,
    race_ethnicity = c(Asian = 100),
    disease_state = "healthy volunteers",
    dose_range = "single 180 mg oral ticagrelor",
    regions = "China (Guangdong General Hospital)",
    notes = paste(
      "Zhu 2019 Results 'Clinical Characteristics' and 'Platelet Response to",
      "Ticagrelor Treatment'. 51 healthy Chinese volunteers were enrolled",
      "(52.9% male, mean BMI 20.7 kg/m^2); the platelet-recovery model was",
      "fitted to the 47 subjects whose platelet response was successfully",
      "tested, against 187 observed and 565 imputed PA values. ADP-induced PA",
      "was measured with 20 umol/L ADP on a Chrono-log aggregometer; the",
      "drug-free baseline ADP-induced PA was 68.2% (SD 6.35). Platelet",
      "function was sampled on a decentralized (sparse, time-staggered) design",
      "from 0.5 h to 24 days post-dose. Nine candidate SNPs (CYP2C19*2/*3,",
      "CYP3A5*3, UGT1A1*6/*28, UGT2B7*2/*3, SLCO1B1 388A>G and 521T>C) and the",
      "demographic / laboratory covariates were tested only by separate",
      "Spearman / ANOVA correlation analyses against the noncompartmental",
      "parameters and the recovery metrics (RT50, RECDAY); none was carried",
      "into this model, which is time-driven with no covariates.",
      "ClinicalTrials.gov NCT03092076."
    )
  )

  paper_specific_parameters <- c("lrec_max")

  ini({
    # Zhu 2019 Results 'Platelet Response to Ticagrelor Treatment': the sigmoid
    # maximum-effect model (Methods Eq. 1)
    #   PA = Emax + Rmax * t^gamma / (RT50^gamma + t^gamma)
    # fitted in NONMEM 7.2. Zhu 2019 INVERTS the usual sense of the symbols:
    # its Emax (6.81%) is the platelet-aggregation FLOOR at the time origin
    # (maximum inhibition), encoded as the registered floor-level canonical
    # lrmax_platelet_aggregation; its Rmax (58.7%) is the recovery INCREMENT,
    # encoded as lrec_max (not the drug-maximum-effect lemax, a different
    # quantity). RT50 is the canonical lrt50 and gamma the canonical hill. The
    # value in parentheses after each estimate is its RSE, not the IIV.
    # (Canonical-name ruling 2026-12-29.)
    lrmax_platelet_aggregation <- log(6.81)
    label("Platelet aggregation at maximum inhibition (time origin of recovery); the paper's Emax (%)") # Emax = 6.81% (RSE 14%)
    lrec_max <- log(58.7)
    label("Maximal recovery increment of platelet aggregation; the paper's Rmax (%)") # Rmax = 58.7% (RSE 4%)
    lrt50 <- log(54.8)
    label("Time to recover 50% of the maximum drug effect; the paper's RT50 (h)") # RT50 = 54.8 h (RSE 9%)
    hill <- 3.15
    label("Sigmoidicity exponent of the time recovery; the paper's gamma (unitless)") # gamma = 3.15 (RSE 11%)

    # IIV reported as %CV (Zhu 2019: 'interindividual variabilities of Emax,
    # RT50, and Rmax were 67%, 50.3%, and fixed 0'). Variance = log(1 + CV^2)
    # (log-normal); the recovery increment (rec_max) and gamma carry no IIV.
    etalrmax_platelet_aggregation ~ 0.3708046 # 'IIV of Emax' = 67% CV; log(1 + 0.67^2)
    etalrt50 ~ 0.2255479 # 'IIV of RT50' = 50.3% CV; log(1 + 0.503^2)

    propSd <- 0.225
    label("Proportional residual error (fraction)") # 'proportional residual error was 22.5%'
  })
  model({
    rmax_platelet_aggregation <- exp(lrmax_platelet_aggregation + etalrmax_platelet_aggregation)
    rec_max <- exp(lrec_max)
    rt50 <- exp(lrt50 + etalrt50)

    # Sigmoid-Emax recovery in time (Zhu 2019 Eq. 1). At t = 0 the fraction is
    # 0 so PA = rmax_platelet_aggregation (maximum-inhibition floor); as t grows
    # PA approaches rmax_platelet_aggregation + rec_max.
    platelet_aggregation <- rmax_platelet_aggregation +
      rec_max * time^hill / (rt50^hill + time^hill)
    platelet_aggregation ~ prop(propSd)
  })
}
