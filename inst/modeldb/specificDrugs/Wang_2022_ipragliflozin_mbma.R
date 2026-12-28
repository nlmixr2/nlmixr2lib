Wang_2022_ipragliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under ipragliflozin ",
    "(50-100 mg/day) in adults with type 2 diabetes mellitus, fitted in ",
    "NONMEM to study-arm summary data from 10 randomised controlled trials ",
    "(12 active and 10 control arms, 1,161 patients, treatment duration ",
    "2-24 weeks). The endpoint is described by a two-parameter hyperbolic ",
    "Emax-in-time model, Cc(t) = Emax * t / (ET50 + t), with Emax = -3.43% ",
    "and ET50 = 3.09 weeks (80% plateau at 12.36 weeks). No covariate ",
    "(including daily dose) was retained in the final model. Although Methods ",
    "specify inter-study variability and sample-size-weighted additive ",
    "residual error, numerical variance estimates were not reported in the ",
    "paper or supplement; this file therefore encodes the typical-value ",
    "trajectory only (no random effects, addSd fixed to 0). Simulation scope ",
    "is study-arm-mean placebo-subtracted body-weight change, NOT ",
    "individual-patient weight trajectories. Companion SGLT-2 inhibitor ",
    "models from the same paper: modellib('Wang_2022_canagliflozin_mbma'), ",
    "modellib('Wang_2022_empagliflozin_mbma'), ",
    "modellib('Wang_2022_ertugliflozin_mbma'), ",
    "modellib('Wang_2022_luseogliflozin_mbma') and ",
    "modellib('Wang_2022_tofogliflozin_mbma')."
  )

  reference <- paste(
    "Wang DD, Mao YZ, Yang Y, Wang TY, Zhu P, He SM, Chen X.",
    "Effects of Sodium-Glucose Cotransporter-2 Inhibitors on Weight in Type 2",
    "Diabetes Mellitus and Therapeutic Regimen Recommendation.",
    "J Diabetes Res. 2022;2022:4491900.",
    "doi:10.1155/2022/4491900.",
    sep = " "
  )
  vignette <- "Wang_2022_sglt2_inhibitors_weight"

  units <- list(
    time = "week",
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 50-100 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    DOSE_IPRA_MGD = list(
      description = "Per-arm daily ipragliflozin dose (50 or 100 mg/day in Table S4).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in NONMEM stepwise covariate selection (Methods 2.2, Eqs. 8-10; forward dOFV > 3.84, backward dOFV > 6.63) and NOT retained (Results 3.2: no significant dosage-response relationship within 50-100 mg/day)."
    ),
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S4 (arm means 66.70-96.26 kg) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S4 (arm means 52.6-65.7 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S4 (arm means 4.61-19.1 years after converting month-flagged rows, 8 of 10 trials reporting) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1161L,
    n_studies = 10L,
    age_range = "52.6-65.7 years (per-arm means; Supplement Table S4)",
    weight_range = "66.70-96.26 kg (per-arm means; Supplement Table S4)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported at arm level",
    disease_state = "Adults with type 2 diabetes mellitus (per-arm mean diabetes duration 4.61-19.1 years across 8 reporting trials; Supplement Table S4)",
    dose_range = "Ipragliflozin 50 or 100 mg/day orally versus control; treatment duration 2-24 weeks (Supplement Table S4)",
    regions = "Japan (5 trials), Multinational (3 trials), Korea (1 trial), Russia (1 trial) (Supplement Table S4)",
    notes = paste0(
      "MBMA at the study-arm level: 10 randomised controlled trials ",
      "(12 active arms and 10 control arms, 1,161 patients; Supplement ",
      "Section 4.2 and Table S4), part of the 57-trial / 20,019-patient ",
      "Wang 2022 SGLT-2 inhibitor analysis. Observations are placebo-subtracted ",
      "percentage body-weight changes from baseline (Eqs. 1-2). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 14 and Supplement Table S7(D):
    #   EFF = -3.43% * Time / (3.09 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed.
    emax <- -3.43
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 14, Results 3.2, Table S7(D): Emax = -3.43% (bootstrap median -3.43, 95% CI [-3.43, -1.62])

    let50 <- log(3.09)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 14, Results 3.2, Table S7(D): ET50 = 3.09 weeks (bootstrap median 2.74, 95% CI [0.25, 6.31])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting ipragliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 14: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
