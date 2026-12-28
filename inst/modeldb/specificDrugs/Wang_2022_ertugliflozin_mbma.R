Wang_2022_ertugliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under ertugliflozin ",
    "(5-15 mg/day) in adults with type 2 diabetes mellitus, fitted in NONMEM ",
    "to study-arm summary data from 7 randomised controlled trials (13 active ",
    "and 7 control arms, 3,360 patients, treatment duration 12-26 weeks). ",
    "The endpoint is described by a two-parameter hyperbolic Emax-in-time ",
    "model, Cc(t) = Emax * t / (ET50 + t), with Emax = -2.84% and ET50 = ",
    "3.42 weeks (80% plateau at 13.68 weeks). No covariate (including daily ",
    "dose) was retained in the final model. Although Methods specify ",
    "inter-study variability and sample-size-weighted additive residual ",
    "error, numerical variance estimates were not reported in the paper or ",
    "supplement; this file therefore encodes the typical-value trajectory ",
    "only (no random effects, addSd fixed to 0). Simulation scope is ",
    "study-arm-mean placebo-subtracted body-weight change, NOT ",
    "individual-patient weight trajectories. Companion SGLT-2 inhibitor ",
    "models from the same paper: modellib('Wang_2022_canagliflozin_mbma'), ",
    "modellib('Wang_2022_empagliflozin_mbma'), ",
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
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 5-15 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S3 (arm means 69.5-94.2 kg, 6 of 7 trials reporting) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S3 (arm means 54.0-67.5 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S3 (arm means 4.63-14.9 years) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3360L,
    n_studies = 7L,
    age_range = "54.0-67.5 years (per-arm means; Supplement Table S3)",
    weight_range = "69.5-94.2 kg (per-arm means across 6 reporting trials; Supplement Table S3)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported at arm level",
    disease_state = "Adults with type 2 diabetes mellitus (per-arm mean diabetes duration 4.63-14.9 years, including one stage-3 CKD trial VERTIS RENAL; Supplement Table S3)",
    dose_range = "Ertugliflozin 5 or 15 mg/day orally versus control; treatment duration 12-26 weeks (Supplement Table S3)",
    regions = "Multinational (all 7 trials; Supplement Table S3)",
    notes = paste0(
      "MBMA at the study-arm level: 7 randomised controlled trials ",
      "(13 active arms and 7 control arms, 3,360 patients; Supplement ",
      "Section 3.2 and Table S3), part of the 57-trial / 20,019-patient ",
      "Wang 2022 SGLT-2 inhibitor analysis. Daily ertugliflozin dose ",
      "(5 or 15 mg/day) was also screened in NONMEM covariate selection ",
      "and not retained (documented here in prose rather than ",
      "covariatesDataExcluded because the covariate register has no ",
      "pre-existing daily-dose entry for ertugliflozin and this file does ",
      "not introduce a new canonical for a rejected covariate). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 13 and Supplement Table S7(C):
    #   EFF = -2.84% * Time / (3.42 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed.
    emax <- -2.84
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 13, Results 3.2, Table S7(C): Emax = -2.84% (bootstrap median -2.84, 95% CI [-2.84, -2.45])

    let50 <- log(3.42)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 13, Results 3.2, Table S7(C): ET50 = 3.42 weeks (bootstrap median 3.42, 95% CI [1.32, 5.49])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting ertugliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 13: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
