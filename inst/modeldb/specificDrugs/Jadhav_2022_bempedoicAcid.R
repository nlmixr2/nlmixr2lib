Jadhav_2022_bempedoicAcid <- function() {
  description <- paste(
    "Indirect-response dose-response PD model for serum low-density lipoprotein",
    "cholesterol (LDL-C) lowering by bempedoic acid monotherapy in adults",
    "(Jadhav 2022, Table 1). Type 1 indirect-response turnover model in which",
    "bempedoic acid daily dose (supplied via the DOSE covariate column) inhibits",
    "zero-order LDL-C production Kin via a simple Emax relationship (Hill fixed",
    "to 1, Imax = 0.34, ED50 = 44.0 mg) with first-order LDL-C elimination rate",
    "constant kout fixed to 0.01 1/h and baseline LDL-C 147.1 mg/dL. Companion",
    "models Jadhav_2022_bempedoicAcid_atorvastatin,",
    "Jadhav_2022_bempedoicAcid_simvastatin,",
    "Jadhav_2022_bempedoicAcid_rosuvastatin, and",
    "Jadhav_2022_bempedoicAcid_pravastatin implement the four statin",
    "combination fits from Table 2."
  )
  reference <- paste(
    "Jadhav SB, Crass RL, Chapel S, Kerschnitzki M, Sasiela WJ, Emery MG,",
    "Amore BM, Barrett PHR, Watts GF, Catapano AL.",
    "Pharmacodynamic effect of bempedoic acid and statin combinations:",
    "predictions from a dose-response model.",
    "Eur Heart J Cardiovasc Pharmacother. 2022;8(6):578-586.",
    "doi:10.1093/ehjcvp/pvab064.",
    sep = " "
  )
  vignette <- "Jadhav_2022_bempedoicAcid_statins"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/dL"
  )

  compartmentData <- list(
    ldl = list(
      analyte = "low-density lipoprotein cholesterol",
      units = "mg/dL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE = list(
      description = paste(
        "Current daily oral dose of bempedoic acid (mg/day) carried as a",
        "data column. Set to 0 for placebo or pre-treatment periods."
      ),
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PD-only dose-response driver (data-raw/registers/covariates/ DOSE use case (b)):",
        "drives the fractional inhibition of LDL-C production",
        "E_BA = imax * DOSE^hill / (ed50^hill + DOSE^hill) directly without a",
        "PK ODE. Commercial bempedoic acid dose is 180 mg once daily; the",
        "monotherapy phase 1 healthy-volunteer study included high doses up to",
        "140-260 mg (Supplement 1, Subjects)."
      ),
      source_name = "Dose"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1105L,
    n_studies = 14L,
    age_over_65_pct = "27.9-43.0% across the 5 modeling datasets (Supplement 1, Subjects)",
    obese_bmi_ge_30_pct = "44.6-45.5% across the 5 modeling datasets (Supplement 1, Subjects)",
    hefh_pct = "4.3-7.6% across the 5 modeling datasets (Supplement 1, Subjects)",
    disease_state = paste(
      "Adults pooled from 14 phase 1-3 clinical studies: healthy volunteers",
      "(n = 24 from 1 phase 1 study), adults with dyslipidemia or",
      "hypercholesterolemia (11 studies, including heterozygous familial",
      "hypercholesterolemia), and adults with type 2 diabetes mellitus",
      "(2 studies). Patients receiving concomitant ezetimibe were excluded;",
      "patients on stable background PCSK9 inhibitor therapy from one study",
      "were retained after sensitivity analysis."
    ),
    dose_range = "Oral bempedoic acid once daily (including 140-260 mg in phase 1 healthy subjects; clinical target 180 mg) or placebo monotherapy.",
    notes = paste(
      "Monotherapy dataset (n = 1,105) described in Jadhav 2022 Methods",
      "(Data) and Supplement 1 (Subjects). Baseline demographics are",
      "summarized only as cross-dataset percentage ranges in Supplement 1;",
      "exact age/weight medians, sex breakdown, and race distribution were",
      "not tabulated. Estimated typical pre-treatment baseline LDL-C was",
      "147.1 mg/dL (Table 1)."
    )
  )

  ini({
    # Structural parameters -- Jadhav 2022 Table 1 and Supplement 1 (Structural model)
    # Table 1 reports Emax-BA = -0.34 (signed proportional change from baseline).
    # Supplement 1 writes dR/dt = Kin * (1 - E_total) - Kout * R where E_BA is
    # positive fractional inhibition; limax encodes the magnitude 0.34 so the
    # log-normal IIV in Table 1 (36.2% CV) applies directly as exp(limax + etalimax).
    lrbase <- log(147.1)
    label("Baseline serum LDL-C concentration prior to lipid-lowering therapy (mg/dL)")  # Table 1: Baseline LDL-C = 147.1 mg/dL (SE 1.1; 95% CI 144.9, 149.3)

    lkout <- fixed(log(0.01))
    label("First-order LDL-C elimination rate constant kout; literature value (1/h)")  # Table 1: kout = 0.01 h^-1 (FIX); Methods refs 19-21

    limax <- log(0.34)
    label("Maximum fractional inhibition of LDL-C production by bempedoic acid (fraction)")  # Table 1: Emax-BA = -0.34 (SE 0.01; 95% CI -0.36, -0.32); magnitude 0.34 in 1 - E_BA

    led50 <- log(44.0)
    label("Bempedoic acid daily dose achieving 50% of maximal effect, ED50-BA (mg)")  # Table 1: ED50-BA = 44.0 mg (SE 3.8; 95% CI 36.6, 51.3)

    hill <- fixed(1)
    label("Hill coefficient for bempedoic acid dose-response (unitless)")  # Table 1: HillBA = 1 (FIX); Results: 95% CI included 1 so reduced to simple Emax

    # Inter-individual variability -- Jadhav 2022 Table 1 and Supplement 1 (Random effects model)
    # Supplement 1 defines theta_i = theta_TV * exp(eta_i) and %CV = sqrt(omega^2) * 100%,
    # so omega^2 = (CV / 100)^2.
    etalrbase ~ 0.0529    # Table 1: IIV Baseline LDL-C = 23.0% (95% CI 21.9, 24.1); 0.230^2 = 0.0529
    etalimax  ~ 0.131044  # Table 1: IIV Emax-BA = 36.2% (95% CI 32.6, 39.4); 0.362^2 = 0.131044

    # Residual error -- Jadhav 2022 Table 1 and Supplement 1: Y_ij = R_ij * (1 + eps1) + eps2
    propSd <- 0.084
    label("Proportional residual error on serum LDL-C (fraction)")  # Table 1: Proportional = 8.4% (95% CI 7.5, 9.3)

    addSd <- 11.4
    label("Additive residual error on serum LDL-C (mg/dL)")  # Table 1: Additive = 11.4 mg/dL (SE 0.6; 95% CI 10.3, 12.5)
  })

  model({
    # 1. Individual parameters (Supplement 1, Random effects model)
    rbase <- exp(lrbase + etalrbase)
    kout  <- exp(lkout)
    imax  <- exp(limax + etalimax)
    ed50  <- exp(led50)

    # Steady-state baseline relation: dR/dt = 0 at DOSE = 0 gives Kin = Kout * R0
    kin <- kout * rbase

    # 2. Bempedoic acid fractional inhibition of LDL-C production (Supplement 1)
    e_ba <- imax * (DOSE^hill) / (ed50^hill + DOSE^hill)

    # 3. Type 1 indirect-response ODE for LDL-C (Supplement 1, Structural model)
    ldl(0)   <- rbase
    d/dt(ldl) <- kin * (1 - e_ba) - kout * ldl

    # 4. Observation and combined additive + proportional residual error
    ldl ~ add(addSd) + prop(propSd)
  })
}
