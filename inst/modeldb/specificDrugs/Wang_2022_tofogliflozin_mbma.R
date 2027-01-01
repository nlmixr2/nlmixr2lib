Wang_2022_tofogliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under tofogliflozin ",
    "(20-40 mg/day) in adults with type 2 diabetes mellitus, fitted in NONMEM ",
    "to study-arm summary data from 3 Japanese randomised controlled trials ",
    "(5 active and 3 control arms, 579 patients, treatment duration ",
    "12-24 weeks). The endpoint is described by a two-parameter hyperbolic ",
    "Emax-in-time model, Cc(t) = Emax * t / (ET50 + t), with Emax = -2.45% ",
    "and ET50 = 3.16 weeks (80% plateau at 12.64 weeks). No covariate ",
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
    "modellib('Wang_2022_ipragliflozin_mbma') and ",
    "modellib('Wang_2022_luseogliflozin_mbma')."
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
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 20-40 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    DOSE_TOFO_MGD = list(
      description = "Per-arm daily tofogliflozin dose (20 or 40 mg/day in Table S6).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in NONMEM stepwise covariate selection (Methods 2.2, Eqs. 8-10; forward dOFV > 3.84, backward dOFV > 6.63) and NOT retained (Results 3.2: no significant dosage-response relationship within 20-40 mg/day)."
    ),
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S6 (arm means 68.06-84.91 kg) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S6 (arm means 53.9-59.1 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S6 (arm means 5.21-15.06 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 579L,
    n_studies = 3L,
    age_range = "53.9-59.1 years (per-arm means; Supplement Table S6)",
    weight_range = "68.06-84.91 kg (per-arm means; Supplement Table S6)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Japanese patients (all 3 included trials conducted in Japan; Discussion and Supplement Table S6)",
    disease_state = "Adults with type 2 diabetes mellitus (per-arm mean diabetes duration 5.21-15.06 years; Supplement Table S6)",
    dose_range = "Tofogliflozin 20 or 40 mg/day orally versus control; treatment duration 12-24 weeks (Supplement Table S6)",
    regions = "Japan (all 3 trials; Supplement Table S6)",
    notes = paste0(
      "MBMA at the study-arm level: 3 Japanese randomised controlled trials ",
      "(5 active arms and 3 control arms, 579 patients; Supplement Section 6.2 ",
      "and Table S6), part of the 57-trial / 20,019-patient Wang 2022 SGLT-2 ",
      "inhibitor analysis. Discussion notes the lack of non-Japanese cohorts ",
      "as a limitation for tofogliflozin. Observations are placebo-subtracted ",
      "percentage body-weight changes from baseline (Eqs. 1-2). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 16 and Supplement Table S7(F):
    #   EFF = -2.45% * Time / (3.16 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed. Note that Table S7(F) reports a boundary-collapsed
    # 1000-sample bootstrap 95% CI on Emax [-2.45, -2.45].
    emax <- -2.45
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 16, Results 3.2, Table S7(F): Emax = -2.45% (bootstrap median -2.45, 95% CI [-2.45, -2.45])

    let50 <- log(3.16)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 16, Results 3.2, Table S7(F): ET50 = 3.16 weeks (bootstrap median 3.09, 95% CI [2.04, 4.01])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting tofogliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 16: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
