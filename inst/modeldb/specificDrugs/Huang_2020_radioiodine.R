Huang_2020_radioiodine <- function() {
  description <- paste(
    "Five-compartment deterministic biokinetic model of oral radioiodine",
    "(iodine-131, 131I) in nine adult papillary thyroid cancer patients",
    "undergoing post-thyroidectomy remnant ablation with 1,110 MBq (30.0 mCi)",
    "131I capsules (Huang et al. 2020, PLoS ONE). Adapts the ICRP-30/ICRP-56",
    "and Eckerman (1994) iodine model into stomach, body fluid, residual",
    "thyroid gland, whole body, and excretion compartments, with first-order",
    "biological transfer rates derived from compartment biological half-lives",
    "and branching ratios plus physical 131I radioactive decay (physical",
    "half-life 192.48 h = 8.02 days). States hold active (non-decay-corrected)",
    "131I activity in MBq (or normalized fractional activity for a unit dose",
    "into stomach). Parameters represent cohort mean estimates from individual",
    "MATLAB fits to 1-168 h planar gamma-camera scans; no covariates, IIV, or",
    "residual-error parameters were estimated.",
    sep = " "
  )
  reference <- paste(
    "Huang CC, Lin YH, Kittipayak S, Hwua YS, Wang SY, Pan LK.",
    "Biokinetic model of radioiodine I-131 in nine thyroid cancer patients",
    "subjected to in-vivo gamma camera scanning: A simplified",
    "five-compartmental model. PLoS ONE. 2020;15(5):e0232480.",
    "doi:10.1371/journal.pone.0232480. PMID 32365074; PMCID PMC7197807.",
    "Biokinetic structure adapted from ICRP-30/ICRP-56 (1989) and",
    "Eckerman KF (1994) Internal Radiation Dosimetry Ch. 13.",
    sep = " "
  )
  vignette <- "Huang_2020_radioiodine"
  dosing <- c("stomach")
  units <- list(
    time = "h",
    dosing = "MBq",
    concentration = "MBq (compartment activity, not decay-corrected)"
  )

  # Canonical `stomach` and `thyroid` are registered; the remaining three
  # ICRP-30/ICRP-56 compartments (Fig 1) are declared as paper-specific.
  paper_specific_compartments <- c("body_fluid", "whole_body", "excretion")
  paper_specific_parameters <- c(
    "f_stomach_body_fluid",
    "f_body_fluid_thyroid",
    "f_thyroid_whole_body",
    "f_whole_body_body_fluid"
  )

  compartmentData <- list(
    stomach = list(
      analyte = "iodine-131",
      units = "MBq",
      specimen = "administration site",
      verified = TRUE
    ),
    body_fluid = list(
      analyte = "iodine-131",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    thyroid = list(
      analyte = "iodine-131",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    whole_body = list(
      analyte = "iodine-131",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    excretion = list(
      analyte = "iodine-131",
      units = "MBq",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "42-67 years",
    age_mean = "54.2 +/- 7.5 years (Table 1 prints 52.8 +/- 8.4 including excluded Case 8)",
    weight_range = "50-101 kg",
    weight_mean = "64.2 +/- 15.4 kg (Table 1 prints 62.5 +/- 15.5 including excluded Case 8)",
    sex_female_pct = 77.8,
    disease_state = paste(
      "Papillary thyroid cancer patients undergoing post-thyroidectomy",
      "residual thyroid gland ablation (25-38 days post-surgery, mean 33.2 +/- 4.1 days)"
    ),
    dose_range = "1,110 MBq (30.0 mCi) single oral 131I radiopharmaceutical capsule",
    regions = "Taiwan (Far Eastern Memorial Hospital, New Taipei City)",
    notes = paste(
      "Table 1 lists nine included patients (2 males, 7 females; height 145-168 cm).",
      "Planar whole-body gamma-camera scanning (GE Infinia Hawkeye 4 SPECT/CT) at",
      "1, 4, 24, 48, 72, and 168 h post-administration; counts normalized to initial",
      "stomach activity. Supplement S1 contains raw counts and MATLAB fits for 10",
      "cases (Case 8 excluded from the 9-patient analysis)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Biological half-lives (h), Table 2 'Average' of 9 thyroid cancer patients.
    # For reference healthy adult males (Eckerman 1994, Ref. [8]), Table 2
    # lists St = 0.696 h, BF = 6 h, Th = 1920 h, WB = 288 h.
    # ------------------------------------------------------------------
    lthalf_stomach <- log(0.54); label("Biological half-life of radioiodine in stomach, T1(1/2)(bio) (h)") # Table 2 'Average' St = 0.54 +/- 0.32 h (Abstract, Discussion)
    lthalf_body_fluid <- log(12.6); label("Biological half-life of radioiodine in body fluid, T2(1/2)(bio) (h)") # Table 2 'Average' BF&WB = 12.6 +/- 1.8 h (Abstract, Discussion)
    lthalf_thyroid <- log(42.8); label("Biological half-life of radioiodine in residual thyroid gland, T3(1/2)(bio) (h)") # Table 2 'Average' Th = 42.8 +/- 5.1 h (Abstract, Discussion)
    lthalf_whole_body <- log(12.6); label("Biological half-life of radioiodine in whole body, T4(1/2)(bio) (h)") # Table 2 'Average' BF&WB = 12.6 +/- 1.8 h (Abstract, Discussion)

    # ------------------------------------------------------------------
    # Physical radioactive decay constant of 131I (1/h), Eqs 1-4 lambda_P.
    # Physical half-life T1/2(phy) = 192.48 h (8.02 days) is tabulated in
    # Supplement S1 ('Exclude' sheet) and verified against the MATLAB curves.
    # ------------------------------------------------------------------
    kdecay_physical <- fixed(log(2) / 192.48); label("Physical radioactive decay rate constant of iodine-131, lambda_P (1/h)") # Eqs 1-4 lambda_P; Supplement S1 'Exclude' sheet T1/2 Phy = 192.48 h (8.02 d)

    # ------------------------------------------------------------------
    # Branching ratios (dimensionless fractions), Table 2 'Average'.
    # Complementary fractions are derived as I25 = 1 - I23 (= 0.79) and
    # I45 = 1 - I42 (= 0.10) to preserve branching-ratio mass balance.
    # Note: Abstract swaps 0.1 and 0.9 for I42/I45; Methods, Table 2, and
    # Supplement S1 MATLAB trajectories confirm I42 = 0.9 (WB -> BF) and
    # I45 = 0.1 (WB -> excretion).
    # ------------------------------------------------------------------
    f_stomach_body_fluid <- fixed(1.0); label("Branching ratio from stomach to body fluid, I12 (fraction)") # Table 2 I12 = 1.0 (preset across all patients and Ref. [8])
    f_body_fluid_thyroid <- 0.21; label("Branching ratio from body fluid to residual thyroid gland, I23 (fraction)") # Table 2 'Average' I23 = 0.21 +/- 0.14 (I25 = 0.79 +/- 0.14)
    f_thyroid_whole_body <- fixed(1.0); label("Branching ratio from residual thyroid gland to whole body, I34 (fraction)") # Table 2 I34 = 1.0 (preset across all patients and Ref. [8])
    f_whole_body_body_fluid <- fixed(0.9); label("Branching ratio from whole body to body fluid feedback path, I42 (fraction)") # Table 2 I42 = 0.9, Methods, and Supplement S1 MATLAB fit (I45 = 0.1)
  })

  model({
    # 1. Biological half-lives (h)
    thalf_stomach <- exp(lthalf_stomach)
    thalf_body_fluid <- exp(lthalf_body_fluid)
    thalf_thyroid <- exp(lthalf_thyroid)
    thalf_whole_body <- exp(lthalf_whole_body)

    # 2. Complementary branching ratios (unitless fractions)
    f_body_fluid_excretion <- 1 - f_body_fluid_thyroid
    f_whole_body_excretion <- 1 - f_whole_body_body_fluid

    # 3. Biological transfer rate constants (1/h): lambda_ij = i_ij * ln(2) / T_i(1/2)(bio)
    k_stomach_body_fluid <- f_stomach_body_fluid * log(2) / thalf_stomach
    k_body_fluid_thyroid <- f_body_fluid_thyroid * log(2) / thalf_body_fluid
    k_body_fluid_excretion <- f_body_fluid_excretion * log(2) / thalf_body_fluid
    k_thyroid_whole_body <- f_thyroid_whole_body * log(2) / thalf_thyroid
    k_whole_body_body_fluid <- f_whole_body_body_fluid * log(2) / thalf_whole_body
    k_whole_body_excretion <- f_whole_body_excretion * log(2) / thalf_whole_body

    # 4. Five-compartment ODE system (Eqs 1-4 plus active excretion sink, Fig 1)
    #    States hold active (non-decay-corrected) 131I radioactivity in MBq.
    d/dt(stomach) <- -(kdecay_physical + k_stomach_body_fluid) * stomach
    d/dt(body_fluid) <- k_stomach_body_fluid * stomach -
      (kdecay_physical + k_body_fluid_excretion + k_body_fluid_thyroid) * body_fluid +
      k_whole_body_body_fluid * whole_body
    d/dt(thyroid) <- k_body_fluid_thyroid * body_fluid -
      (kdecay_physical + k_thyroid_whole_body) * thyroid
    d/dt(whole_body) <- k_thyroid_whole_body * thyroid -
      (kdecay_physical + k_whole_body_body_fluid + k_whole_body_excretion) * whole_body
    d/dt(excretion) <- k_body_fluid_excretion * body_fluid +
      k_whole_body_excretion * whole_body -
      kdecay_physical * excretion

    # 5. Gamma-camera ROI observation channels (Fig 3, Fig 4, Supplement S1)
    #    Planar gamma-camera scanning measures body fluid + whole body as one combined ROI.
    Astomach <- stomach
    Athyroid <- thyroid
    Abody_fluid_whole_body <- body_fluid + whole_body
    Atotal_body <- stomach + body_fluid + thyroid + whole_body
    Aexcretion <- excretion
  })
}
