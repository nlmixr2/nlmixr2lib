Lorenzutti_2021_marbofloxacin_pkpd_index <- function() {
  description <- paste(
    "In vitro (coagulase-negative staphylococci isolated from goat mastitis).",
    "Static exposure-response inhibitory sigmoid Imax model relating 24 h",
    "unbound marbofloxacin exposure (fAUC/MIC, formed from AUC_MARBOFLOXACIN /",
    "MIC) to the signed 0-24 h change in bacterial count (delta_log_cfu, in",
    "log10 CFU/mL; positive = net growth, negative = net kill) against",
    "coagulase-negative staphylococci in cation-adjusted Mueller-Hinton broth",
    "(CAMHB) and HEPES-buffered goat milk (Lorenzutti 2021 Section 2.6, Figure",
    "7, Supplementary Table S1; fitted in Monolix Suite 2020R1 to 2000",
    "simulated 24 h time-kill curves). Structural form: E = E0 - Imax *",
    "(fAUC/MIC)^gamma / ((fAUC/MIC)^gamma + IC50^gamma). Isolate MIC increases",
    "both E0 (beta = 0.391) and IC50 (beta = 0.386); goat milk (MEDIUM_MILK = 1",
    "vs CAMHB = 0) increases IC50 (beta = 0.451). Carries the full 4x4",
    "correlated log-normal IIV block across E0, IC50, Imax and gamma and a",
    "proportional residual error (b = 0.0147). Sibling models:",
    "Lorenzutti_2021_marbofloxacin_goat_pk (goat serum and milk PK) and",
    "Lorenzutti_2021_marbofloxacin_invitro_tkc (in vitro time-kill ODE PD)."
  )
  reference <- paste(
    "Lorenzutti AM, Vico JP, Serrano-Rodriguez JM, Himelfarb MA,",
    "San Andres-Larrea MI, de Lucas-Burneo JJ, Litterio NJ.",
    "PK/PD Analysis by Nonlinear Mixed-Effects Modeling of a Marbofloxacin Dose",
    "Regimen for Treatment of Goat Mastitis Produced by Coagulase-Negative",
    "Staphylococci. Animals (Basel). 2021;11(11):3098.",
    "doi:10.3390/ani11113098. PMID: 34827830. PMCID: PMC8614466.",
    "Structural equation: Section 2.6; final parameter estimates: Supplementary",
    "Table S1; VPC and exposure-response curves: Figure 7; PK/PD efficacy",
    "predictions: Figure 8 and Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Lorenzutti_2021_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (unbound 24 h marbofloxacin AUC supplied as covariate)",
    concentration = "log10 CFU/mL (0-24 h change in bacterial count)"
  )

  depends <- c("AUC_MARBOFLOXACIN")

  covariateData <- list(
    AUC_MARBOFLOXACIN = list(
      description = "Unbound 24 h marbofloxacin area under the concentration-time curve (fAUC0-24h) in serum/CAMHB or goat milk, divided by MIC to form the fAUC/MIC driver",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Lorenzutti 2021 Section 2.6 drives the Imax model with the unbound",
        "PK/PD index fAUC/MIC (h), formed here as AUC_MARBOFLOXACIN / MIC.",
        "For static time-kill incubations fAUC = 24 h * unbound concentration;",
        "for in-vivo PK/PD integration (Section 2.7, Table 3, Figure 8) fAUC is",
        "the first-dose (fAUCfirst) or 5-day mean (fAUCmean) free AUC0-24h from",
        "Lorenzutti_2021_marbofloxacin_goat_pk. Set to 0 for drug-free controls."
      ),
      source_name = "fAUC (numerator of fAUC/MIC in Section 2.6, Figure 7, Table S1)"
    ),
    MIC = list(
      description = "Marbofloxacin minimum inhibitory concentration against the challenge CNS isolate",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Lorenzutti 2021 evaluated MIC = 0.4 ug/mL (regional MIC90) and 0.8",
        "ug/mL. Enters both as the denominator of fAUC/MIC and as an uncentered",
        "exponential covariate on E0 (beta = 0.391) and IC50 (beta = 0.386).",
        "Must be strictly positive."
      ),
      source_name = "MIC (Table S1: beta_E0_MIC, beta_IC50_MIC)"
    ),
    MEDIUM_MILK = list(
      description = "Indicator for goat milk as the assay biophase/culture medium (1 = goat milk, 0 = CAMHB / serum-equivalent broth)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (cation-adjusted Mueller-Hinton broth, CAMHB, taken as equivalent to serum in Section 3.4)",
      notes = paste(
        "Goat milk increases IC50 by exp(0.451) = 1.57-fold relative to CAMHB",
        "(Supplementary Table S1)."
      ),
      source_name = "MILK (Table S1: beta_IC50_MILK)"
    )
  )

  population <- list(
    species = "in vitro (coagulase-negative staphylococci from goat mastitis; derived from 2000 simulated 24 h TKC profiles)",
    n_subjects = 2000L,
    n_studies = 1L,
    organism = "Coagulase-negative staphylococci (CNS) strains isolated from goat mastitis (MIC 0.4 and 0.8 ug/mL)",
    system = "Monolix Suite 2020R1 nonlinear mixed-effects Imax fit to 2000 simulated 0-24 h bacterial count differences (1000 CAMHB, 1000 goat milk) generated from Lorenzutti_2021_marbofloxacin_invitro_tkc in Simulx 2020R1",
    disease_state = "in vitro exposure-response PK/PD-index model of goat CNS mastitis",
    regions = "Argentina (Catholic University of Cordoba)",
    notes = "Reproduces the published fAUC/MIC cutoffs for -2 and -3 log10 CFU/mL reductions (Abstract and Section 4.3) and the serum/milk efficacy predictions of Figure 8 and Supplementary Table S2."
  )

  ini({
    # =====================================================================
    # Structural Imax parameters -- Lorenzutti 2021 Supplementary Table S1
    # Equation (Section 2.6): E = E0 - Imax * C^gamma / (C^gamma + IC50^gamma)
    # =====================================================================
    le0   <- log(1.46); label("0-24 h bacterial count change at zero exposure in MIC = 0 extrapolation E0 (log10 CFU/mL)")        # Table S1: E0pop = 1.46 (RSE 3.27%)
    hill  <- 4.59;      label("Hill sigmoidicity factor gamma (unitless)")                                                          # Table S1: gammapop = 4.59 (RSE 5.35%); Monolix natural-scale pop parameter with log-normal IIV
    limax <- log(5.59); label("Maximum reduction in 0-24 h bacterial count change Imax (log10 CFU/mL)")                             # Table S1: Imaxpop = 5.59 (RSE 0.701%)
    lic50 <- log(19.4); label("Unbound fAUC/MIC producing 50% of maximum reduction in CAMHB at MIC = 0 extrapolation IC50 (h)")     # Table S1: IC50pop = 19.4 (RSE 1.98%)

    # =====================================================================
    # Covariate effects -- Lorenzutti 2021 Supplementary Table S1
    # =====================================================================
    cov_mic_e0           <- 0.391; label("Exponential effect of isolate MIC on zero-exposure 0-24 h bacterial growth E0 (L/mg)")  # Table S1: beta_E0_MIC = 0.391 (RSE 13%)
    cov_medium_milk_ic50 <- 0.451; label("Log-scale shift in IC50 in goat milk relative to CAMHB (unitless)")                     # Table S1: beta_IC50_MILK = 0.451 (RSE 2.62%)
    cov_mic_ic50         <- 0.386; label("Exponential effect of isolate MIC on IC50 (L/mg)")                                      # Table S1: beta_IC50_MIC = 0.386 (RSE 7.7%)

    # =====================================================================
    # 4x4 Correlated IIV block -- Lorenzutti 2021 Supplementary Table S1
    # Monolix SDs: E0 = 0.16, IC50 = 0.087, Imax = 0.0988, gamma = 0.756.
    # Correlations: corr(IC50,E0)=0.163, corr(Imax,E0)=0.401,
    # corr(gamma,E0)=0.0905, corr(Imax,IC50)=0.0807,
    # corr(gamma,IC50)=0.255, corr(gamma,Imax)=-0.186.
    # Strictly positive definite (correlation eigenvalues: 1.469, 1.279, 0.741, 0.512).
    # =====================================================================
    etale0 + etalic50 + etalimax + etahill ~ c(
      0.0256,
      0.00226896,  0.007569,
      0.006339008, 0.0006936649, 0.00976144,
      0.01094688,  0.01677186,  -0.01389285, 0.571536
    )  # Table S1: 4x4 correlated IIV block on E0, IC50, Imax, gamma

    # =====================================================================
    # Residual error -- Lorenzutti 2021 Section 2.6 & Supplementary Table S1
    # =====================================================================
    propSd <- 0.0147; label("Proportional residual error on 0-24 h bacterial count change (fraction)")  # Table S1: b = 0.0147 (RSE 2.12%)
  })

  model({
    # 1. Individual Imax parameters
    e0     <- exp(le0 + cov_mic_e0 * MIC + etale0)
    ic50   <- exp(lic50 + cov_medium_milk_ic50 * MEDIUM_MILK + cov_mic_ic50 * MIC + etalic50)
    imax   <- exp(limax + etalimax)
    hill_i <- hill * exp(etahill)

    # 2. Unbound PK/PD exposure index fAUC/MIC (h)
    aucmic_unbound <- max(AUC_MARBOFLOXACIN, 0) / MIC

    # 3. Signed 0-24 h bacterial count change (log10 CFU/mL; Section 2.6)
    delta_log_cfu <- e0 - imax * aucmic_unbound^hill_i / (aucmic_unbound^hill_i + ic50^hill_i)
    delta_log_cfu ~ prop(propSd)
  })
}
