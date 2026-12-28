Wang_2022_luseogliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under luseogliflozin ",
    "(2.5-5 mg/day) in adults with type 2 diabetes mellitus, fitted in NONMEM ",
    "to study-arm summary data from 4 Japanese randomised controlled trials ",
    "(6 active and 4 control arms, 734 patients, treatment duration ",
    "12-24 weeks). The endpoint is described by a two-parameter hyperbolic ",
    "Emax-in-time model, Cc(t) = Emax * t / (ET50 + t), with Emax = -3.04% ",
    "and ET50 = 4.38 weeks (80% plateau at 17.52 weeks). No covariate ",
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
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 2.5-5 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    DOSE_LUSEO_MGD = list(
      description = "Per-arm daily luseogliflozin dose (2.5 or 5 mg/day in Table S5).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in NONMEM stepwise covariate selection (Methods 2.2, Eqs. 8-10; forward dOFV > 3.84, backward dOFV > 6.63) and NOT retained (Results 3.2: no significant dosage-response relationship within 2.5-5 mg/day)."
    ),
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S5 (arm means 65.5-72.56 kg) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S5 (arm means 56.8-59.6 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S5 (arm means 4.5-12.1 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 734L,
    n_studies = 4L,
    age_range = "56.8-59.6 years (per-arm means; Supplement Table S5)",
    weight_range = "65.5-72.56 kg (per-arm means; Supplement Table S5)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Japanese patients (all 4 included trials conducted in Japan; Discussion and Supplement Table S5)",
    disease_state = "Adults with type 2 diabetes mellitus (per-arm mean diabetes duration 4.5-12.1 years; Supplement Table S5)",
    dose_range = "Luseogliflozin 2.5 or 5 mg/day orally versus control; treatment duration 12-24 weeks (Supplement Table S5)",
    regions = "Japan (all 4 trials; Supplement Table S5)",
    notes = paste0(
      "MBMA at the study-arm level: 4 Japanese randomised controlled trials ",
      "(6 active arms and 4 control arms, 734 patients; Supplement Section 5.2 ",
      "and Table S5), part of the 57-trial / 20,019-patient Wang 2022 SGLT-2 ",
      "inhibitor analysis. Discussion notes the lack of non-Japanese cohorts ",
      "as a limitation for luseogliflozin. Observations are placebo-subtracted ",
      "percentage body-weight changes from baseline (Eqs. 1-2). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 15 and Supplement Table S7(E):
    #   EFF = -3.04% * Time / (4.38 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed. Note that Table S7(E) reports a boundary-collapsed
    # 1000-sample bootstrap 95% CI on Emax [-3.04, -3.04].
    emax <- -3.04
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 15, Results 3.2, Table S7(E): Emax = -3.04% (bootstrap median -3.04, 95% CI [-3.04, -3.04])

    let50 <- log(4.38)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 15, Results 3.2, Table S7(E): ET50 = 4.38 weeks (bootstrap median 4.31, 95% CI [3.73, 5.19])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting luseogliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 15: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
