DeCarlo_2026_cambritaxestat <- function() {
  description <- paste(
    "Sequential two-compartment population PK and effect-compartment Imax",
    "PD model for oral cambritaxestat (IOA-289) and plasma lysophosphatidic",
    "acid (LPA C18:2) in healthy volunteers (n = 40, single dose 30-400 mg)",
    "and metastatic pancreatic cancer patients (n = 16, 100-800 mg twice",
    "daily in a 7-day monotherapy run-in cycle 0 followed by 28-day cycle 1",
    "with gemcitabine/nab-paclitaxel). PK uses zero-order oral absorption",
    "(duration Tk0 into central, dose records require rate = -2), shared",
    "linear elimination rate constant k, and population-specific V1, Tk0,",
    "k12, and k21 via DIS_CANCER; in cancer patients V1 increases by 44%",
    "from cycle 0 to cycle 1. PD uses an effect compartment (shared ke0,",
    "decreasing by 86% from cycle 0 to cycle 1 in cancer patients) driving",
    "Imax inhibition of LPA from shared baseline LPA0 with population-specific",
    "Imax and IC50. Unreported IIV on k, IOV on Tk0 and k12, and PK/PD",
    "residual errors are fixed at zero. Source: PAGE 34 (2026) Abstr 12042."
  )
  reference <- "De Carlo A, Zannoni S, van der Veen L, Deken M, Tagliavini A. PK/PD modelling and simulations of cambritaxestat-mediated inhibition of autotaxin-lysophosphatidic acid pathway in metastatic pancreatic cancer patients to inform Phase II dose selection. PAGE 34 (2026) Abstr 12042 [www.page-meeting.org/?abstract=12042]."
  vignette <- "DeCarlo_2026_cambritaxestat"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    lpa = "ng/mL"
  )

  # Dose is in mg into central (zero-order absorption over duration d1 with
  # rate = -2 on dose records) and V1 is in L, so Cc = 1000 * central / vc
  # gives plasma cambritaxestat in ng/mL, matching IC50 (ng/mL). The effect
  # compartment holds effect-site cambritaxestat concentration in ng/mL.
  compartmentData <- list(
    central = list(analyte = "cambritaxestat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cambritaxestat", units = "mg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "cambritaxestat", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    DIS_CANCER = list(
      description = "Metastatic pancreatic cancer patient indicator (1 = metastatic pancreatic cancer patient, 0 = healthy volunteer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer)",
      notes = paste(
        "Time-fixed per subject. Separates the Phase I healthy-volunteer cohort",
        "(NCT05027568, n = 40; DIS_CANCER = 0) from the Phase Ib metastatic",
        "pancreatic cancer cohort (NCT05586516, n = 16; DIS_CANCER = 1).",
        "Shifts V1/F, Tk0, k12, k21, Imax, and IC50 between subpopulations,",
        "and gates both the cycle 0-to-cycle 1 effects (on V1/F and ke0) and",
        "the unreported cancer-only random effects (IIV on k; IOV on Tk0 and k12)."
      ),
      source_name = "population (pancreatic cancer patients vs healthy volunteers)"
    ),
    CYCLE = list(
      description = "Treatment cycle number in pancreatic cancer patients (0 = 7-day cambritaxestat monotherapy run-in, 1 = cycle 1 with gemcitabine/nab-paclitaxel)",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Time-varying within cancer patients (DIS_CANCER = 1); ignored in healthy",
        "volunteers (DIS_CANCER = 0). Reference cycle is 0 (7-day monotherapy",
        "run-in); cycle 1 is combination chemotherapy with gemcitabine/nab-paclitaxel",
        "on Days 1, 8, and 15. Values >= 1 apply the cycle 1 multipliers",
        "(1 + 0.44 = 1.44 on V1/F and 1 - 0.86 = 0.14 on ke0) via the clamped",
        "indicator (CYCLE >= 1) * DIS_CANCER, preventing negative ke0 if CYCLE > 1",
        "is ever supplied."
      ),
      source_name = "treatment cycle (cycle 0 vs cycle 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 2L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = "Healthy volunteers (n = 40, Phase I NCT05027568) and metastatic pancreatic cancer patients treated in combination with gemcitabine/nab-paclitaxel (n = 16, Phase Ib NCT05586516)",
    dose_range = "30-400 mg oral single dose (healthy volunteers); 100-800 mg oral twice daily for a 7-day monotherapy run-in (cycle 0) followed by 28-day cycles with gemcitabine/nab-paclitaxel on Days 1, 8, and 15 (cancer patients)",
    regions = "not reported in abstract",
    notes = paste(
      "Source is a PAGE 34 (2026) conference abstract (Abstr 12042); baseline",
      "demographic summaries (age, weight, sex, race) and individual study",
      "sample counts were not reported. Demographics and concomitant medications",
      "were screened as potential covariates during sequential PK/PD model",
      "development in Monolix Suite; only population (healthy vs pancreatic",
      "cancer) and treatment cycle (cycle 0 vs cycle 1 in cancer patients)",
      "were reported in the final model."
    )
  )

  ini({
    # ---- Structural PK parameters (reference: healthy volunteers, DIS_CANCER = 0) ----
    lkel <- log(0.5);     label("First-order elimination rate constant k, shared across populations (1/h)")      # De Carlo 2026 PAGE 34 Abstr 12042 Results: k = 0.5 h-1
    lvc  <- log(1352.88); label("Apparent central volume of distribution V1/F in healthy volunteers (L)")        # De Carlo 2026 PAGE 34 Abstr 12042 Results: V1 = 1352.88 L (HV)
    ld1  <- log(0.52);    label("Zero-order oral absorption duration Tk0 in healthy volunteers (h)")             # De Carlo 2026 PAGE 34 Abstr 12042 Results: Tk0 = 0.52 h (HV)
    lk12 <- log(0.32);    label("Central-to-peripheral distribution rate constant k12 in healthy volunteers (1/h)") # De Carlo 2026 PAGE 34 Abstr 12042 Results: k12 = 0.32 h-1 (HV)
    lk21 <- log(0.062);   label("Peripheral-to-central distribution rate constant k21 in healthy volunteers (1/h)") # De Carlo 2026 PAGE 34 Abstr 12042 Results: k21 = 0.062 h-1 (HV)

    # ---- PK covariate effects (cancer patients vs healthy volunteers; cycle 1 vs cycle 0) ----
    cov_cancer_vc  <- log(421.96 / 1352.88); label("Log-shift in V1/F for pancreatic cancer patients at cycle 0 vs healthy volunteers (unitless)") # De Carlo 2026 PAGE 34 Abstr 12042 Results: V1 421.96 L (cancer) vs 1352.88 L (HV)
    cov_cancer_d1  <- log(1.02 / 0.52);      label("Log-shift in Tk0 for pancreatic cancer patients vs healthy volunteers (unitless)")             # De Carlo 2026 PAGE 34 Abstr 12042 Results: Tk0 1.02 h (cancer) vs 0.52 h (HV)
    cov_cancer_k12 <- log(0.42 / 0.32);      label("Log-shift in k12 for pancreatic cancer patients vs healthy volunteers (unitless)")             # De Carlo 2026 PAGE 34 Abstr 12042 Results: k12 0.42 h-1 (cancer) vs 0.32 h-1 (HV)
    cov_cancer_k21 <- log(0.16 / 0.062);     label("Log-shift in k21 for pancreatic cancer patients vs healthy volunteers (unitless)")             # De Carlo 2026 PAGE 34 Abstr 12042 Results: k21 0.16 h-1 (cancer) vs 0.062 h-1 (HV)
    cov_cycle_vc   <- 0.44;                  label("Fractional linear increase in V1/F from cycle 0 to cycle 1 in cancer patients (fraction)")     # De Carlo 2026 PAGE 34 Abstr 12042 Results: V1 linearly increased by 44% between cycle 0 and cycle 1

    # ---- Structural PD parameters (effect compartment + Imax inhibition of LPA C18:2) ----
    lrbase    <- log(27.7);                label("Baseline plasma LPA C18:2 concentration LPA0, shared across populations (ng/mL)")              # De Carlo 2026 PAGE 34 Abstr 12042 Results: LPA0 = 27.7 ng/mL
    lke0      <- log(5.75);                label("Plasma-to-effect-compartment equilibration rate constant ke0, shared at cycle 0 (1/h)")        # De Carlo 2026 PAGE 34 Abstr 12042 Results: ke0 = 5.75 h-1
    logitimax <- log(0.83 / (1 - 0.83));   label("Maximal fractional inhibition of LPA C18:2 Imax in healthy volunteers (fraction)")             # De Carlo 2026 PAGE 34 Abstr 12042 Results: Imax = 0.83 (HV)
    lic50     <- log(7.4);                 label("Effect-site concentration at half-maximal LPA inhibition IC50 in healthy volunteers (ng/mL)")  # De Carlo 2026 PAGE 34 Abstr 12042 Results: IC50 = 7.4 ng/mL (HV)

    # ---- PD covariate effects (cancer patients vs healthy volunteers; cycle 1 vs cycle 0) ----
    cov_cancer_imax <- log(0.92 / (1 - 0.92)) - log(0.83 / (1 - 0.83)); label("Logit-shift in Imax for pancreatic cancer patients vs healthy volunteers (unitless)") # De Carlo 2026 PAGE 34 Abstr 12042 Results: Imax 0.92 (cancer) vs 0.83 (HV)
    cov_cancer_ic50 <- log(16.76 / 7.4);                                label("Log-shift in IC50 for pancreatic cancer patients vs healthy volunteers (unitless)")   # De Carlo 2026 PAGE 34 Abstr 12042 Results: IC50 16.76 ng/mL (cancer) vs 7.4 ng/mL (HV)
    cov_cycle_ke0   <- -0.86;                                           label("Fractional linear decrease in ke0 from cycle 0 to cycle 1 in cancer patients (fraction)") # De Carlo 2026 PAGE 34 Abstr 12042 Results: linear decrease of 86% in ke0 between cycle 0 and cycle 1

    # ---- Inter-individual and inter-occasion variability (unreported in abstract; fixed at 0) ----
    etalkel      ~ fixed(0) # De Carlo 2026 PAGE 34 Abstr 12042 Results: moderate IIV on k in cancer patients only; value not reported
    etaiov_d1_1  ~ fixed(0) # De Carlo 2026 PAGE 34 Abstr 12042 Results: IOV on Tk0 in cycle 0; value not reported
    etaiov_d1_2  ~ fixed(0) # De Carlo 2026 PAGE 34 Abstr 12042 Results: IOV on Tk0 in cycle 1; value not reported
    etaiov_k12_1 ~ fixed(0) # De Carlo 2026 PAGE 34 Abstr 12042 Results: IOV on k12 in cycle 0; value not reported
    etaiov_k12_2 ~ fixed(0) # De Carlo 2026 PAGE 34 Abstr 12042 Results: IOV on k12 in cycle 1; value not reported

    # ---- Residual error (unreported in abstract; fixed at 0) ----
    propSd     <- fixed(0); label("Proportional residual error on plasma cambritaxestat; not reported (fraction)") # De Carlo 2026 PAGE 34 Abstr 12042: PK residual error not reported
    propSd_LPA <- fixed(0); label("Proportional residual error on plasma LPA C18:2; not reported (fraction)")      # De Carlo 2026 PAGE 34 Abstr 12042: PD residual error not reported
  })

  model({
    # 1. Derived cycle indicators (cancer patients only)
    oc0 <- (CYCLE == 0) * DIS_CANCER
    oc1 <- (CYCLE >= 1) * DIS_CANCER
    iov_d1  <- oc0 * etaiov_d1_1  + oc1 * etaiov_d1_2
    iov_k12 <- oc0 * etaiov_k12_1 + oc1 * etaiov_k12_2

    # 2. Individual PK parameters
    kel <- exp(lkel + etalkel * DIS_CANCER)
    vc  <- exp(lvc + cov_cancer_vc * DIS_CANCER) * (1 + cov_cycle_vc * oc1)
    d1  <- exp(ld1 + cov_cancer_d1 * DIS_CANCER + iov_d1)
    k12 <- exp(lk12 + cov_cancer_k12 * DIS_CANCER + iov_k12)
    k21 <- exp(lk21 + cov_cancer_k21 * DIS_CANCER)

    # 3. Individual PD parameters
    rbase <- exp(lrbase)
    ke0   <- exp(lke0) * (1 + cov_cycle_ke0 * oc1)
    imax  <- expit(logitimax + cov_cancer_imax * DIS_CANCER)
    ic50  <- exp(lic50 + cov_cancer_ic50 * DIS_CANCER)

    # 4. Two-compartment PK ODEs with zero-order absorption into central
    # Oral dose records must carry rate = -2 so rxode2 applies dur(central) = d1.
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    dur(central)      <- d1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Plasma cambritaxestat concentration (mg / L * 1000 -> ng/mL)
    Cc <- 1000 * central / vc

    # 6. Effect-compartment PD ODE (ng/mL) and Imax inhibition of plasma LPA C18:2
    d/dt(effect) <- ke0 * (Cc - effect)
    effect_pos   <- max(effect, 0)
    LPA          <- rbase * (1 - imax * effect_pos / (ic50 + effect_pos))

    # 7. Residual error models (both fixed at 0; not reported in abstract)
    Cc  ~ prop(propSd)
    LPA ~ prop(propSd_LPA)
  })
}
