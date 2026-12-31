Wang_2022_empagliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under empagliflozin ",
    "(10-25 mg/day) in adults with type 2 diabetes mellitus, fitted in ",
    "NONMEM to study-arm summary data from 15 randomised controlled trials ",
    "(30 active and 16 control arms, 6,559 patients, treatment duration ",
    "12-78 weeks). The endpoint is described by a two-parameter hyperbolic ",
    "Emax-in-time model, Cc(t) = Emax * t / (ET50 + t), with Emax = -5.59% ",
    "and ET50 = 16.8 weeks (80% plateau at 67.2 weeks). No covariate ",
    "(including daily dose) was retained in the final model. Although Methods ",
    "specify inter-study variability and sample-size-weighted additive ",
    "residual error, numerical variance estimates were not reported in the ",
    "paper or supplement; this file therefore encodes the typical-value ",
    "trajectory only (no random effects, addSd fixed to 0). Simulation scope ",
    "is study-arm-mean placebo-subtracted body-weight change, NOT ",
    "individual-patient weight trajectories. Companion SGLT-2 inhibitor ",
    "models from the same paper: modellib('Wang_2022_canagliflozin_mbma'), ",
    "modellib('Wang_2022_ertugliflozin_mbma'), ",
    "modellib('Wang_2022_ipragliflozin_mbma'), ",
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
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 10-25 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    DOSE_EMPA_MGD = list(
      description = "Per-arm daily empagliflozin dose (10 or 25 mg/day in Table S2).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in NONMEM stepwise covariate selection (Methods 2.2, Eqs. 8-10; forward dOFV > 3.84, backward dOFV > 6.63) and NOT retained (Results 3.2: no significant dosage-response relationship within 10-25 mg/day)."
    ),
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S2 (arm means 68.1-98.3 kg) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S2 (arm means 51.0-62.7 years, 14 of 15 trials reporting) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated for Kahl 2020 only in Supplement Table S2 (36-40 months, i.e. 3.0-3.33 years; unreported in the remaining 14 trials) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6559L,
    n_studies = 15L,
    age_range = "51.0-62.7 years (per-arm means across 14 reporting trials; Supplement Table S2)",
    weight_range = "68.1-98.3 kg (per-arm means; Supplement Table S2)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported at arm level",
    disease_state = "Adults with type 2 diabetes mellitus (Supplement Table S2)",
    dose_range = "Empagliflozin 10 or 25 mg/day orally versus control; treatment duration 12-78 weeks (Supplement Table S2)",
    regions = "Multinational (12 trials), Japan (2 trials), Germany (1 trial) (Supplement Table S2)",
    notes = paste0(
      "MBMA at the study-arm level: 15 randomised controlled trials ",
      "(30 active arms and 16 control arms, 6,559 patients; Supplement ",
      "Section 2.2 and Table S2), part of the 57-trial / 20,019-patient ",
      "Wang 2022 SGLT-2 inhibitor analysis. Observations are placebo-subtracted ",
      "percentage body-weight changes from baseline (Eqs. 1-2). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 12 and Supplement Table S7(B):
    #   EFF = -5.59% * Time / (16.8 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed.
    emax <- -5.59
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 12, Results 3.2, Table S7(B): Emax = -5.59% (bootstrap median -5.59, 95% CI [-5.59, -2.97])

    let50 <- log(16.8)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 12, Results 3.2, Table S7(B): ET50 = 16.8 weeks (bootstrap median 15.6, 95% CI [4.18, 28.4])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting empagliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 12: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
