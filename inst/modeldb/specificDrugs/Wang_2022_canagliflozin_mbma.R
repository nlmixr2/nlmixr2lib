Wang_2022_canagliflozin_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the time course of placebo-subtracted ",
    "percentage body-weight change from baseline under canagliflozin ",
    "(100-300 mg/day) in adults with type 2 diabetes mellitus, fitted in ",
    "NONMEM to study-arm summary data from 18 randomised controlled trials ",
    "(33 active and 19 control arms, 7,626 patients, treatment duration ",
    "4-104 weeks). The endpoint is described by a two-parameter hyperbolic ",
    "Emax-in-time model, Cc(t) = Emax * t / (ET50 + t), with Emax = -3.72% ",
    "and ET50 = 3.35 weeks (80% plateau at 13.4 weeks). No covariate ",
    "(including daily dose) was retained in the final model. Although Methods ",
    "specify inter-study variability and sample-size-weighted additive ",
    "residual error, numerical variance estimates were not reported in the ",
    "paper or supplement; this file therefore encodes the typical-value ",
    "trajectory only (no random effects, addSd fixed to 0). Simulation scope ",
    "is study-arm-mean placebo-subtracted body-weight change, NOT ",
    "individual-patient weight trajectories. Companion SGLT-2 inhibitor ",
    "models from the same paper: modellib('Wang_2022_empagliflozin_mbma'), ",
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
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; daily dose 100-300 mg/day was screened as a covariate and not retained)",
    concentration = "%/arm (Cc is the study-arm mean placebo-subtracted percentage change in body weight from baseline, negative = weight loss; it is NOT a drug concentration)"
  )

  covariatesDataExcluded <- list(
    DOSE_CANA_MGD = list(
      description = "Per-arm daily canagliflozin dose (100 or 300 mg/day in Table S1).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in NONMEM stepwise covariate selection (Methods 2.2, Eqs. 8-10; forward dOFV > 3.84, backward dOFV > 6.63) and NOT retained (Results 3.2: no significant dosage-response relationship within 100-300 mg/day)."
    ),
    WT = list(
      description = "Per-arm mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S1 (arm means 68.57-111.2 kg) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    AGE = list(
      description = "Per-arm mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S1 (arm means 42.7-69.5 years, 17 of 18 trials reporting) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    ),
    T_DIAG_DIAB = list(
      description = "Per-arm mean duration of type 2 diabetes mellitus.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tabulated per arm in Supplement Table S1 (arm means 2.9-17.0 years, 16 of 18 trials reporting) and screened as a candidate covariate (Methods 2.2); NOT retained in the final model (Results 3.2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7626L,
    n_studies = 18L,
    age_range = "42.7-69.5 years (per-arm means across 17 reporting trials; Supplement Table S1)",
    weight_range = "68.57-111.2 kg (per-arm means; Supplement Table S1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported at arm level",
    disease_state = "Adults with type 2 diabetes mellitus (per-arm mean diabetes duration 2.9-17.0 years; Supplement Table S1)",
    dose_range = "Canagliflozin 100 or 300 mg/day orally versus control; treatment duration 4-104 weeks (Supplement Table S1)",
    regions = "Multinational (12 trials), Japan (4 trials), Germany (1 trial), USA (1 trial) (Supplement Table S1)",
    notes = paste0(
      "MBMA at the study-arm level: 18 randomised controlled trials ",
      "(33 active arms and 19 control arms, 7,626 patients; Supplement ",
      "Section 1.2 and Table S1), part of the 57-trial / 20,019-patient ",
      "Wang 2022 SGLT-2 inhibitor analysis. Observations are placebo-subtracted ",
      "percentage body-weight changes from baseline (Eqs. 1-2). Because ",
      "between-study and residual variances were not published, this model ",
      "simulates typical study-arm mean trajectories only and is NOT suitable ",
      "for individual-patient simulation."
    )
  )

  ini({
    # Wang 2022 Results 3.2, Eq. 11 and Supplement Table S7(A):
    #   EFF = -3.72% * Time / (3.35 + Time)
    # Bare signed emax because the maximum weight change is negative and cannot
    # be log-transformed. Note that Table S7(A) reports a boundary-collapsed
    # 1000-sample bootstrap 95% CI on Emax [-3.72, -3.72] and bootstrap median
    # 1.00 [1.00, 6.81] weeks on ET50.
    emax <- -3.72
    label("Maximum placebo-subtracted body-weight change from baseline; negative = weight loss (%)") # Wang 2022 Eq. 11, Results 3.2, Table S7(A): Emax = -3.72% (bootstrap median -3.72, 95% CI [-3.72, -3.72])

    let50 <- log(3.35)
    label("Treatment duration to reach half-maximal weight loss, ET50 (week)") # Wang 2022 Eq. 11, Results 3.2, Table S7(A): ET50 = 3.35 weeks (bootstrap median 1.00, 95% CI [1.00, 6.81])

    # Inter-study variability (Eqs. 4-7) and residual error variance sigma^2
    # (Eq. 3, weighted by N / 100) are not tabulated anywhere in the paper or
    # supplement. Encoded as typical-value only (no random effects, addSd = 0).
    addSd <- fixed(0)
    label("Additive residual SD on placebo-subtracted body-weight change; not published (%)") # Wang 2022 Methods 2.2 Eq. 3 defines sigma^2/(N/100) but omits numerical variance estimates from text and Table S7
  })

  model({
    # Purely algebraic time-course MBMA (no ODE states, no dose events).
    # `time` is treatment duration in weeks since starting canagliflozin.
    et50 <- exp(let50)

    # Wang 2022 Eq. 11: placebo-subtracted percentage weight change from baseline
    Cc <- emax * time / (et50 + time)
    Cc ~ add(addSd)
  })
}
