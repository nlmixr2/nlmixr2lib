Cha_2025_phage_clinical_qsp <- function() {
  description <- paste(
    "QSP. In vitro two-phage (MP-A + PP-A) cocktail-bacteria dynamics model",
    "applied to 12 clinical Pseudomonas aeruginosa isolates (Cha 2025), a",
    "reduced form of the three-phage strain-15-4 model",
    "(Cha_2025_phage_invitro_qsp). Four resistance genotypes (sensitive,",
    "MP-A-resistant, PP-A-resistant, dual-resistant), each with a",
    "proliferating and a dormant state (eight bacterial ODEs), plus one ODE",
    "per phage. Genotype fractions are built from per-phage resistant",
    "fractions (logit lgfr) and a co-resistance correlation parameter theta",
    "(logit-normal): dual-resistant fraction = theta * min(fr_MPA, fr_PPA).",
    "Each strain is selected by the BACT covariate, which shifts the two",
    "wild-type adsorption rate constants and the two resistant-fraction",
    "logits by the strain-specific additive effects of Table S2 (reference",
    "strain 24_11). Nonlinear mixed-effects fit (Monolix 2023R1) with a",
    "proportional residual error on OD600 and inter-individual variability",
    "on theta and on the initial-condition scaling err1; all other",
    "parameters were fixed from sequential single-phage and host-growth",
    "fits. Initial bacterial and phage amounts carry the authors' factor-20",
    "correction relating nominal to actual dose. Values are Table S2 / S3",
    "and the authors' Monolix run pbi_cocktail_240625_01 in the Mendeley",
    "Data deposit (doi:10.17632/w9kd3tnmf3.1).",
    sep = " "
  )
  reference <- paste(
    "Cha JS, Kim K, You HJ, Kim D, Park HH, Heo S, Kim CO, Jin BH,",
    "Yong D, Chae D (2025). Model-informed development of bacteriophage",
    "therapy: bridging in vitro and in vivo efficacy against",
    "multidrug-resistant Pseudomonas aeruginosa. mSystems 10(12):e01384-25.",
    "doi:10.1128/msystems.01384-25. PMCID: PMC12710366.",
    "Two-phage clinical-isolate model: Results 'Model performance across 12",
    "additional clinical isolates' and Supplementary Methods (Eqs S26-S40);",
    "per-strain parameter estimates in Table S2, resistance probabilities in",
    "Table S3. Fitted values are from the authors' Monolix run",
    "pbi_cocktail_240625_01 in the Mendeley Data deposit",
    "doi:10.17632/w9kd3tnmf3.1.",
    sep = " "
  )
  vignette <- "Cha_2025_phage_pseudomonas"

  units <- list(
    time = "h",
    dosing = "PFU/mL",
    concentration = "OD600"
  )

  population <- list(
    species = "in vitro (12 clinical Pseudomonas aeruginosa isolates)",
    disease_state = paste(
      "12 clinical P. aeruginosa strains with varied antibiotic-resistance",
      "profiles (24_4, 24_11, 24_13, 24_17, 24_19, 24_22, 24_23, 24_32,",
      "24_33, 24_37, 24_40, 24_44)"
    ),
    dose_range = paste(
      "96-well kinetic assays, nominal initial inoculum 1e8 CFU/mL, MP-A,",
      "PP-A and MP-A + PP-A at MOI 0.01, 1 and 100"
    ),
    notes = paste(
      "Monolix 2023R1 fit; only theta and err1 carried inter-individual",
      "variability, all structural parameters fixed from single-phage fits.",
      "Reference strain for the BACT shifts is 24_11. Phage A = MP-A, phage",
      "B = PP-A (the deposited code's MXP comment in the two-phage model is a",
      "stale copy-paste; the Supplementary Methods Eqs S26-S32 define phage 1",
      "= MP-A, phage 2 = PP-A and the first/second genotype digit as MP-A /",
      "PP-A resistance)."
    )
  )

  # Mechanistic bacterial subpopulations B<P|F>ij (P proliferating, F
  # dormant; i,j = resistance to MP-A, PP-A) and the two phage titres.
  paper_specific_compartments <- c(
    "BP00",
    "BF00",
    "BP01",
    "BF01",
    "BP10",
    "BF10",
    "BP11",
    "BF11",
    "PA",
    "PB"
  )
  paper_specific_parameters <- c(
    "burst_mpa",
    "burst_ppa",
    "k_dormant_proliferating",
    "lsf_inoculum",
    "log10c",
    "log10kinfm_mpa",
    "log10kinfm_ppa",
    "log10kinfw_mpa",
    "log10kinfw_ppa",
    "od_baseline"
  )

  dosing <- c("PA", "PB")

  covariateData <- list(
    BACT = list(
      description = paste(
        "Bacterial-strain indicator selecting the strain-specific additive",
        "shifts (Table S2) on the MP-A and PP-A wild-type adsorption rate",
        "constants and on the MP-A and PP-A resistant-fraction logits."
      ),
      units = "(categorical)",
      type = "categorical",
      source_name = "Strain",
      reference_category = "11",
      notes = paste(
        "Integer strain codes are the numeric part of the clinical-isolate",
        "label: 4 = 24_4, 11 = 24_11, 13 = 24_13, 17 = 24_17, 19 = 24_19,",
        "22 = 24_22, 23 = 24_23, 32 = 24_32, 33 = 24_33, 37 = 24_37,",
        "40 = 24_40, 44 = 24_44. Reference level 11 (strain 24_11) carries",
        "zero shift; strain 24_22 also has all-zero shifts. A level selects",
        "the strain and nothing else. Per-strain shift values are the",
        "beta_* coefficients in the Monolix run pbi_cocktail_240625_01",
        "(Table S2)."
      )
    )
  )

  compartmentData <- list(
    BP00 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 00 (sensitive to both phages), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF00 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 00 (sensitive to both phages), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP01 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 01 (resistant to PP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF01 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 01 (resistant to PP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP10 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 10 (resistant to MP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF10 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 10 (resistant to MP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP11 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 11 (resistant to MP-A+PP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF11 = list(
      analyte = "clinical P. aeruginosa isolate, genotype 11 (resistant to MP-A+PP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    PA = list(analyte = "MP-A phage titre", units = "PFU/mL", specimen = "culture medium", verified = TRUE),
    PB = list(analyte = "PP-A phage titre", units = "PFU/mL", specimen = "culture medium", verified = TRUE)
  )

  ini({
    # ---- Host growth: reference strain 24_11 (Table S2; all fixed) -------
    kgrow <- fixed(1.12)
    label("Bacterial growth rate constant kgrowth (1/h)") # pbi_cocktail g_pop = 1.12
    kdeath <- fixed(0.00992)
    label("Bacterial death rate constant kdeath (1/h)") # pbi_cocktail d_pop = 0.00992
    k_dormant_proliferating <- fixed(0.00872)
    label("Dormant-to-proliferating conversion rate constant kDP (1/h)") # pbi_cocktail kFP_pop = 0.00872
    log10c <- fixed(7.81)
    label("Log10 proliferative carrying capacity log10(C) (log10 CFU/mL)") # pbi_cocktail log10C_pop = 7.81
    od_baseline <- fixed(0.00614)
    label("Baseline OD600 offset added to the bacterial density readout (unitless)") # pbi_cocktail B0_pop = 0.00614

    # ---- Phage-bacteria interaction: reference strain 24_11 (Table S2) ---
    log10kinfw_mpa <- fixed(-7.76)
    label("Log10 adsorption rate of MP-A to sensitive bacteria, strain 24_11 (log10 mL/CFU/h)") # pbi_cocktail log10kA_pop = -7.76
    log10kinfm_mpa <- fixed(-9.71)
    label("Log10 adsorption rate of MP-A to MP-A-resistant bacteria (log10 mL/CFU/h)") # pbi_cocktail log10kA2_pop = -9.71
    burst_mpa <- fixed(7.32)
    label("Burst size of MP-A (virions/cell)") # pbi_cocktail bA_pop = 7.32
    log10kinfw_ppa <- fixed(-8.74)
    label("Log10 adsorption rate of PP-A to sensitive bacteria, strain 24_11 (log10 mL/CFU/h)") # pbi_cocktail log10kB_pop = -8.74
    log10kinfm_ppa <- fixed(-9.87)
    label("Log10 adsorption rate of PP-A to PP-A-resistant bacteria (log10 mL/CFU/h)") # pbi_cocktail log10kB2_pop = -9.87
    burst_ppa <- fixed(48)
    label("Burst size of PP-A (virions/cell)") # pbi_cocktail bB_pop = 48

    # ---- Resistant-fraction logits: reference strain 24_11 (Table S2) ----
    lgfr_MPA <- fixed(-9.86)
    label("Logit of the MP-A-resistant bacterial fraction, strain 24_11 (unitless)") # pbi_cocktail lgfrA_pop = -9.86
    lgfr_PPA <- fixed(-3.41)
    label("Logit of the PP-A-resistant bacterial fraction, strain 24_11 (unitless)") # pbi_cocktail lgfrB_pop = -3.41

    # ---- Co-resistance correlation (logit-normal) and IC scaling ---------
    logitfrac_dual_resistant <- log(0.165535644803623 / (1 - 0.165535644803623))
    label("Logit of co-resistance correlation theta (unitless)") # pbi_cocktail theta_pop = 0.1655
    lsf_inoculum <- fixed(log(1))
    label("Log initial-condition scaling err1, typical value 1 (unitless)") # pbi_cocktail err1_pop = 1 fixed

    # ---- Inter-individual variability (pbi_cocktail omega; SD) -----------
    etalogitfrac_dual_resistant ~ 1.69891306572972^2 # pbi_cocktail omega_theta = 1.699
    etalsf_inoculum ~ 1.49234398304607^2 # pbi_cocktail omega_err1 = 1.492

    # ---- Residual error (proportional on OD600) --------------------------
    propSd <- 0.119
    label("Proportional residual error on the OD600 readout (fraction)") # pbi_cocktail b = 0.119 fixed
  })
  model({
    # ---- Strain-specific additive shifts selected by BACT (Table S2) -----
    # Reference strain 24_11 (and 24_22) carry zero shift.
    dkMPA <- 0
    dkPPA <- 0
    dfrMPA <- 0
    dfrPPA <- 0
    if (BACT == 4) {
      dkPPA <- 0.464
      dfrMPA <- 3.25
    }
    if (BACT == 13) {
      dkMPA <- -0.736
      dkPPA <- 1.15
      dfrPPA <- -5.73
    }
    if (BACT == 17) {
      dkPPA <- 0.443
      dfrPPA <- -1.54
    }
    if (BACT == 19) {
      dkMPA <- -1.34
      dfrMPA <- -2.6
    }
    if (BACT == 23) {
      dkPPA <- 0.905
      dfrMPA <- -2.63
      dfrPPA <- 2.45
    }
    if (BACT == 32) {
      dkMPA <- 0.946
      dkPPA <- 0.587
      dfrMPA <- 3.5
      dfrPPA <- 2.11
    }
    if (BACT == 33) {
      dkMPA <- 0.659
      dkPPA <- 1.07
      dfrMPA <- 4.07
    }
    if (BACT == 37) {
      dkPPA <- 1.1
      dfrPPA <- -3.47
    }
    if (BACT == 40) {
      dkPPA <- 0.353
      dfrMPA <- 2.86
    }
    if (BACT == 44) {
      dfrMPA <- 2.11
    }

    # ---- Individual parameters -------------------------------------------
    kinfW_MPA <- 10^(log10kinfw_mpa + dkMPA)
    kinfM_MPA <- 10^log10kinfm_mpa
    kinfW_PPA <- 10^(log10kinfw_ppa + dkPPA)
    kinfM_PPA <- 10^log10kinfm_ppa
    theta <- expit(logitfrac_dual_resistant + etalogitfrac_dual_resistant)
    sf_inoculum <- exp(lsf_inoculum + etalsf_inoculum)

    # Genotype fractions (Eqs S31-S37): per-phage resistant fractions and a
    # co-resistance correlation theta.
    frA <- expit(lgfr_MPA + dfrMPA)
    frB <- expit(lgfr_PPA + dfrPPA)
    fr11 <- theta * min(frA, frB)
    fr10 <- frA - fr11
    fr01 <- frB - fr11
    fr00 <- 1 - fr10 - fr01 - fr11

    C <- 10^log10c

    # Proliferating bacteria grouped by resistance (i = MP-A, j = PP-A).
    BP0x <- BP00 + BP01
    BP1x <- BP10 + BP11
    BPx0 <- BP00 + BP10
    BPx1 <- BP01 + BP11
    B <- BP00 + BF00 + BP01 + BF01 + BP10 + BF10 + BP11 + BF11
    kPD <- B / C

    # ---- Initial conditions (nominal inoculum 1e8 CFU/mL, factor-20 corr)--
    Binit <- (1e8 / 20) * sf_inoculum
    BP00(0) <- fr00 * Binit
    BP01(0) <- fr01 * Binit
    BP10(0) <- fr10 * Binit
    BP11(0) <- fr11 * Binit

    # ---- Bacterial dynamics (Eqs S28-S29; 2 phages, 4 genotypes) ---------
    d/dt(BP00) <- kgrow * BP00 - kPD * BP00 + k_dormant_proliferating * BF00 - kdeath * BP00 - (kinfW_MPA * PA + kinfW_PPA * PB) * BP00
    d/dt(BF00) <- kPD * BP00 - k_dormant_proliferating * BF00 - kdeath * BF00
    d/dt(BP01) <- kgrow * BP01 - kPD * BP01 + k_dormant_proliferating * BF01 - kdeath * BP01 - (kinfW_MPA * PA + kinfM_PPA * PB) * BP01
    d/dt(BF01) <- kPD * BP01 - k_dormant_proliferating * BF01 - kdeath * BF01
    d/dt(BP10) <- kgrow * BP10 - kPD * BP10 + k_dormant_proliferating * BF10 - kdeath * BP10 - (kinfM_MPA * PA + kinfW_PPA * PB) * BP10
    d/dt(BF10) <- kPD * BP10 - k_dormant_proliferating * BF10 - kdeath * BF10
    d/dt(BP11) <- kgrow * BP11 - kPD * BP11 + k_dormant_proliferating * BF11 - kdeath * BP11 - (kinfM_MPA * PA + kinfM_PPA * PB) * BP11
    d/dt(BF11) <- kPD * BP11 - k_dormant_proliferating * BF11 - kdeath * BF11

    # ---- Phage dynamics (Eq S30) -----------------------------------------
    d/dt(PA) <- (burst_mpa - 1) * (kinfW_MPA * BP0x + kinfM_MPA * BP1x) * PA
    d/dt(PB) <- (burst_ppa - 1) * (kinfW_PPA * BPx0 + kinfM_PPA * BPx1) * PB

    # ---- Observation: total bacterial density in OD600 (Eq S40) ----------
    Btot <- B / 2e8 + od_baseline
    Btot ~ prop(propSd)
  })
}
