Yang_2019_silverNanoparticle34nm_pbpk <- function() {
  description <- paste(
    "PBPK (physiologically based alveolar deposition PBAD, 4 ODEs, coupled to a",
    "3-parameter Hill inflammation PD model; originally implemented in Berkeley",
    "Madonna 8.0.1 and TableCurve 2D 5.01). Human lung burden and pulmonary",
    "inflammation risk from chronic inhalation of airborne 34 nm silver",
    "nanoparticles (AgNPs) emitted by consumer spray products (specifically",
    "deodorant with smaller AgNPs, DO_S, CMD 27.9-33.4 nm). Four first-order",
    "compartments track AgNP mass (mg) in the alveolar region (X1), alveolar",
    "macrophage region (X2), interstitial region (X3), and lymph nodes (X4),",
    "adapted from Kuempel et al. 2001 and Tran et al. 2001. Inhalation enters",
    "as a continuous zero-order alveolar deposition rate D = C * 1e-3 * DF *",
    "(ED/60) * BR (mg/day), where DF is the ICRP alveolar-interstitial",
    "deposition fraction of aerosol mass geometric mean diameter dP (um).",
    "Total lung burden X(t) = X1 + X2 + X3 drives a Hill dose-response for",
    "bronchoalveolar lavage fluid (BALF) neutrophil fold-increase (fitted to",
    "Braakhuis et al. 2016 male Fischer rat data scaled to human lung burden",
    "by weight ratio) and a hazard quotient HQ = X(t) / gamma1 relative to the",
    "conservative 1% Weibull threshold burden gamma1. Deterministic",
    "typical-value model (no IIV, no residual error); default exposure levers",
    "correspond to intensive DO_S spray use (C = 8.73 ug/m^3, dP = 2.09 um).",
    sep = " "
  )
  reference <- paste(
    "Yang YF, Wang WM, Chen CY, Lu TH, Liao CM (2019). Assessing human exposure",
    "risk and lung disease burden posed by airborne silver nanoparticles",
    "emitted by consumer spray products. International Journal of Nanomedicine",
    "14:1687-1703. doi:10.2147/IJN.S171510. PMID: 30880973. PMCID: PMC6407905.",
    "PBAD equations and literature-fixed rate constants from Table 1 (derived",
    "from Kuempel et al. 2001, Tran et al. 2001, Takenaka et al. 2001); 34 nm",
    "Hill and Weibull parameters from Results and Supplementary Tables S3-S4",
    "(Smaterial.pdf, linked from the publisher full text).",
    sep = " "
  )
  vignette <- "Yang_2019_silverNanoparticles"
  paper_specific_parameters <- c(
    "breath_rate",
    "conc_agnp",
    "dp_um",
    "exp_dur_min",
    "k_clear",
    "k_interstitium",
    "k_lnode",
    "k_phag",
    "lung_burden_threshold"
  )
  units <- list(
    time = "day",
    dosing = "mg/day (continuous alveolar inhalation deposition)",
    concentration = "mg (lung burden mass; neutrophil_fold and hq are unitless)"
  )
  dosing <- "alveolar"

  # Paper-mechanistic PBAD lung compartments (lnode is already canonical).
  paper_specific_compartments <- c("alveolar", "macrophage", "interstitium")

  # Exposure-scenario inputs (conc_agnp, dp_um, exp_dur_min, breath_rate) are
  # simulation levers carried in ini() following the inhalation-PBPK precedent
  # of Boone_2025_vinylchloride_pbpk and Campbell_2023_manganese_human_pbpk;
  # any lever can be overridden via params or as a column in the event table.
  covariateData <- list()

  compartmentData <- list(
    alveolar = list(
      analyte = "silver nanoparticles (AgNPs)",
      units = "mg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    macrophage = list(
      analyte = "silver nanoparticles (AgNPs)",
      units = "mg",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    interstitium = list(
      analyte = "silver nanoparticles (AgNPs)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    lnode = list(
      analyte = "silver nanoparticles (AgNPs)",
      units = "mg",
      specimen = "lymph",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (PBAD kinetics; Hill PD scaled from male Fischer F344/DuCrl rat BALF data)",
    n_subjects = 0L,
    n_studies = 1L,
    disease_state = "healthy consumers exposed to airborne AgNP-containing spray products",
    dose_range = paste(
      "Chronic inhalation of commercial spray products over 2-10 years at",
      "ED = 140 min/day and BR = 0.38 +/- 0.07 m^3/h. Measured mean AgNP",
      "aerosol concentrations (non-intensive / intensive): disinfectant DI",
      "2.02 / 28.35 ug/m^3 (GMD 1.78 / 1.87 um); deodorant small-AgNP DO_S",
      "0.71 / 8.73 ug/m^3 (GMD 1.94 / 2.09 um, CMD 27.9-33.4 nm); deodorant",
      "large-AgNP DO_L 0.52 / 23.09 ug/m^3 (GMD 0.48 / 0.34 um, CMD",
      "57.3-61.5 nm).",
      sep = " "
    ),
    regions = "Taiwan (typical breathing rate BR = 0.38 +/- 0.07 m^3/h; spray characterization from Hsu 2016)",
    notes = paste(
      "Forward mechanistic PBAD lung-burden model with literature-fixed kinetic",
      "rate constants (Table 1; Tran et al. 2001, Kuempel et al. 2001, Takenaka",
      "et al. 2001), coupled to a 3-parameter Hill dose-response model fitted to",
      "published male Fischer rat (F344/DuCrl) BALF neutrophil data (Braakhuis",
      "et al. 2016) extrapolated to human lung burden by weight ratio, and a",
      "3-parameter Weibull threshold model (gamma1) fitted to the EC1 CDF.",
      "No individual human kinetic data were fitted (n_subjects = 0); no IIV or",
      "residual error model is reported (uncertainty was propagated via 10,000",
      "Monte Carlo draws in Crystal Ball).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # PBAD first-order kinetic rate constants -- Table 1 (literature values,
    # not estimated in Yang 2019).
    # =====================================================================
    kphag <- fixed(0.996)
    label("Macrophage phagocytosis rate constant kp, from Tran et al. 2001 (1/day)") # Table 1: kp = 0.996 (0-0.996) day^-1
    k_clear <- fixed(1.50e-3)
    label("Physical clearance rate constant kc, from Kuempel et al. 2001 (1/day)") # Table 1: kc = 1.50e-3 (1.10e-4 to 4.40e-3) day^-1
    k_apop_macrophage <- fixed(3.30e-2)
    label("Macrophage apoptosis rate constant ka, from Tran et al. 2001 (1/day)") # Table 1: ka = 3.30e-2 day^-1
    k_interstitium <- fixed(0.42943)
    label("Alveolar-to-interstitium transfer rate constant ki, from Takenaka et al. 2001 (1/day)") # Table 1: ki = 0.42943 (0.42939-0.42946) day^-1
    k_lnode <- fixed(3.75e-3)
    label("Interstitium-to-lymph-node transfer rate constant kl, from Takenaka et al. 2001 (1/day)") # Table 1: kl = 3.75e-3 (2.74e-3 to 3.90e-3) day^-1

    # =====================================================================
    # Exposure-scenario simulation levers -- Methods & Results (Fig. 3D).
    # Defaults represent Spray DO_S intensive use (matched to 34 nm AgNPs).
    # =====================================================================
    conc_agnp <- fixed(8.73)
    label("Airborne AgNP mass concentration C, default DO_S intensive (ug/m^3)") # Results & Fig. 3D: 1504.74 ug/m^3 * 0.58% = 8.73 ug/m^3
    dp_um <- fixed(2.09)
    label("Aerosol mass geometric mean diameter dP, default DO_S intensive (um)") # Results & Fig. 3D: GMD = 2.09 um
    exp_dur_min <- fixed(140)
    label("Daily spray exposure duration ED (min/day)") # Methods 'Alveolar deposition model': ED = 140 minutes (refs 20, 21)
    breath_rate <- fixed(0.38)
    label("Typical human breathing rate BR in Taiwan (m^3/h)") # Methods 'Alveolar deposition model': BR = 0.38 +/- 0.07 m^3/h (ref 22)

    # =====================================================================
    # 34 nm AgNP Hill dose-response parameters -- Eq. (1), Results & Table S3
    # (Smaterial.pdf p. 3). Fitted by TableCurve 2D nonlinear regression.
    # =====================================================================
    lemax <- log(489.23)
    label("Maximum fold increase in BALF neutrophils Emax for 34 nm AgNPs (unitless)") # Table S3: 489.23 +/- 96.92 (p < 0.001)
    lec50 <- log(8.73)
    label("AgNP lung burden producing 50% Emax, EC50 for 34 nm AgNPs (mg)") # Results & Table S3: 8.73 +/- 2.45 mg (p < 0.01)
    hill <- 2.80
    label("Hill coefficient n for 34 nm AgNP neutrophil response (unitless)") # Results & Table S3: 2.80 +/- 1.53; natural-scale TableCurve 2D fit

    # =====================================================================
    # Conservative Weibull risk threshold -- Eq. (5), Results & Table S4
    # (Smaterial.pdf p. 4). Fitted threshold for 1% Emax (EC1 CDF).
    # =====================================================================
    lung_burden_threshold <- 0.32
    label("Conservative Weibull threshold lung burden gamma1 for 34 nm AgNPs (mg)") # Abstract, Results & Table S4: 0.32 +/- 0.22 mg
  })

  model({
    # 1. Back-transform Hill parameters
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 2. Alveolar-interstitial deposition fraction DF (Table 1, Eq. T2; dP in um)
    ln_dp <- log(dp_um)
    df_alv <- (0.0155 / dp_um) * (
      exp(-0.416 * (ln_dp + 2.84)^2) +
        19.11 * exp(-0.482 * (ln_dp - 1.362)^2)
    )

    # 3. Daily alveolar AgNP deposition rate D in mg/day (Table 1, Eq. T1)
    # Unit conversion: conc_agnp (ug/m^3) * 1e-3 (mg/ug) * df_alv (unitless) *
    # (exp_dur_min / 60) (h/day) * breath_rate (m^3/h) = mg/day.
    dose_rate <- conc_agnp * 1e-3 * df_alv * (exp_dur_min / 60) * breath_rate

    # 4. PBAD four-compartment ODE system (Table 1, Eqs. T3, T4, T5, T7; mg)
    d/dt(alveolar) <- dose_rate - kphag * alveolar - k_interstitium * alveolar + k_apop_macrophage * macrophage
    d/dt(macrophage) <- kphag * alveolar - k_clear * macrophage - k_apop_macrophage * macrophage
    d/dt(interstitium) <- k_interstitium * alveolar - k_lnode * interstitium
    d/dt(lnode) <- k_lnode * interstitium

    # 5. Total lung burden (Table 1, Eq. T6; mg) -- excludes lymph node burden X4
    lung_burden <- alveolar + macrophage + interstitium

    # 6. 34 nm Hill dose-response for BALF neutrophil fold-increase (Eq. 1)
    # Algebraically identical to Emax / (1 + (EC50 / X)^n) for X > 0 and finite
    # (0) at X = 0; max(lung_burden, 0) guards non-integer Hill power against
    # tiny negative solver noise.
    lung_burden_pos <- max(lung_burden, 0)
    neutrophil_fold <- emax * lung_burden_pos^hill / (ec50^hill + lung_burden_pos^hill)

    # 7. Hazard quotient relative to conservative threshold gamma1 (Eq. 5)
    hq <- lung_burden / lung_burden_threshold
  })
}
