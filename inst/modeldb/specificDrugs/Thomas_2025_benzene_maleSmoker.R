Thomas_2025_benzene_maleSmoker <- function() {
  description <- paste(
    "Human benzene biomonitoring (male smokers, N = 83). Cross-sectional two-pathway",
    "Michaelis-Menten-like (saturable, Hill = 1 Emax-style) exposure-metabolism model",
    "predicting the urinary concentration of the benzene ring-opening metabolite",
    "E,E-muconic acid (EEMA) from the urinary benzene concentration, fit to 83 male",
    "smokers among 389 Tianjin (China) factory workers and controls. Predicted EEMA",
    "is a non-benzene background E0 plus a low-affinity/high-capacity pathway (large",
    "Km; hepatic CYP2E1, dominant above ~1 ppm benzene in air) plus a",
    "high-affinity/low-capacity pathway (small Km; candidate respiratory",
    "CYP2A13/CYP2F1). In smokers the high-affinity pathway is inhibited (Rate 2 only",
    "66.2, versus 642 in male nonsmokers), consistent with nicotine inhibition of",
    "CYP2A13. This is a pooled nonlinear least-squares regression of paired",
    "end-of-shift urinary biomarkers: there is no PK layer, no time axis, no dosing",
    "and no between-subject random effects. The exposure driver CONC_BENZENE_URINE_UM",
    "is itself a measured urinary biomarker (internal dose), not an administered dose",
    "or a PK-derived concentration. Companion files",
    "Thomas_2025_benzene_femaleNonsmoker and Thomas_2025_benzene_maleNonsmoker carry",
    "the other two subgroup fits; the paper's one-pathway comparator (Model 1), which",
    "for smokers is only marginally inferior, is not packaged (see the vignette).",
    sep = " "
  )

  reference <- paste(
    "Thomas R, Kim S, Lan Q, Vermeulen R, Zhang L, Rothman N, Smith MT, Rappaport SM.",
    "Benzene Metabolism Is Dominated by a High-Affinity Pathway at Ambient Exposures",
    "with Implications for Cancer Risks.",
    "Int J Mol Sci. 2025;26(17):8550. doi:10.3390/ijms26178550.",
    "PMID:40943470. PMCID:PMC12428784.",
    "Structural model: Eq. (2) (two-pathway Michaelis-Menten-like, transform-both-sides on ln[MA]).",
    "Parameter values: Table 2 'Model 2' column, Male S.",
    "Residual SD expSd back-solved from the Table 1 Model-2 AIC (215.32) via Eqs. (8) and (10)",
    "and corroborated on the Supplementary data set; see vignette Errata.",
    sep = " "
  )

  vignette <- "Thomas_2025_benzene_metabolism"

  units <- list(
    time = "n/a (cross-sectional; no within-subject time axis)",
    dosing = "n/a (no administered dose; exposure enters through the urinary benzene covariate)",
    concentration = "uM (observation Curine_eema is urinary E,E-muconic acid; driver CONC_BENZENE_URINE_UM is urinary benzene)"
  )

  covariateData <- list(
    CONC_BENZENE_URINE_UM = list(
      description = "Urinary benzene concentration, the measured internal dose of benzene (independent of inhalation / ingestion / dermal route) that drives urinary E,E-muconic acid formation.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sole exposure driver of this static Michaelis-Menten-like model; there is no",
        "dosing event and no PK layer. In the 389-subject data set the value spans",
        "0.000019-53.94 uM (Supplementary data.xlsx), equivalent to benzene air",
        "concentrations between about 0.1 ppb and >100 ppm. Set to 0 for the",
        "non-benzene reference, which collapses predicted EEMA to the background E0."
      ),
      source_name = "[UB] (Thomas 2025 Eq. 2, Figures 2-3 x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    sex_female_pct = 0,
    smoking_status = "smokers only (self-reported)",
    disease_state = "none (occupational / environmental benzene biomonitoring cohort)",
    regions = "Tianjin, China",
    dose_range = paste(
      "No administered dose; exposure is characterised by the urinary benzene",
      "biomarker (0.000019-53.94 uM across all 389 subjects)."
    ),
    notes = paste(
      "83 male smokers reanalysed from a cross-sectional study of 389 Tianjin workers",
      "(250 with occupational benzene exposure in shoe factories, 139 controls in a",
      "clothing factory). For male smokers the weight of evidence favouring the",
      "two-pathway model over the one-pathway model was only marginal (Akaike weight",
      "0.58), reflecting nicotine inhibition of the high-affinity pathway. One",
      "end-of-shift urine specimen per subject; 139 of the 389 subjects had 2-4",
      "specimens, summarised by their geometric means. Urinary benzene and",
      "E,E-muconic acid were measured by GC-MS. Model fitted by pooled nonlinear",
      "least squares (Rsolnp, 10 random starts) with transform-both-sides on ln[MA];",
      "bootstrap percentile 95% CIs. No mixed-effects / IIV."
    )
  )

  ini({
    # Thomas 2025 Table 2, 'Model 2' column, Male S (N = 83). All five are ESTIMATED
    # point estimates (bootstrap 95% CI in parentheses), so none is fixed(). Pathway
    # naming: low-affinity/high-capacity (pathway 1, large Km) and high-affinity/
    # low-capacity (pathway 2, small Km). The high-affinity Vmax,2 is larger here
    # than in nonsmokers but its Km,2 is far larger, so Rate 2 = Vmax,2/Km,2 is the
    # smallest of the three groups (smoking inhibits the high-affinity pathway).
    le0 <- log(0.892)
    label("Background (non-benzene) urinary E,E-muconic acid, E0 (uM)") # Table 2 Model 2, [MA]0(2) = 0.892 (95% CI 0.613, 1.30)
    lvmax_lowaffinity <- log(891)
    label("Maximum EEMA increment via the low-affinity/high-capacity pathway, Vmax,1 (uM)") # Table 2 Model 2, Vmax,1(2) = 891 (37.7, 5000)
    lkm_lowaffinity <- log(66.5)
    label("Urinary benzene at half-maximal EEMA via the low-affinity pathway, Km,1 (uM)") # Table 2 Model 2, Km,1(2) = 66.5 (6.38, 1000)
    lvmax_highaffinity <- log(18.6)
    label("Maximum EEMA increment via the high-affinity/low-capacity pathway, Vmax,2 (uM)") # Table 2 Model 2, Vmax,2(2) = 18.6 (7.52, 60.3)
    lkm_highaffinity <- log(0.280)
    label("Urinary benzene at half-maximal EEMA via the high-affinity pathway, Km,2 (uM)") # Table 2 Model 2, Km,2(2) = 0.280 (0.122, 1.19)

    # Log-scale residual SD of ln[MA] (Eq. 4), equivalent to a log-normal residual
    # on [MA]. Back-solved from the Table 1 Model-2 AIC (215.32) via Eqs. (8) and
    # (10); reproduced to 5 significant figures on the Supplementary data set. See
    # vignette Errata.
    expSd <- 0.83354
    label("Residual SD of ln(urinary EEMA); back-solved from the Table 1 AIC (unitless)") # Thomas 2025 Eqs. (8),(10) + Table 1 AIC 215.32; data.xlsx check 0.83355
  })

  model({
    e0 <- exp(le0)
    vmax_lowaffinity <- exp(lvmax_lowaffinity)
    km_lowaffinity <- exp(lkm_lowaffinity)
    vmax_highaffinity <- exp(lvmax_highaffinity)
    km_highaffinity <- exp(lkm_highaffinity)

    # Eq. (2): the two saturable pathways add in linear [MA] space on top of the
    # non-benzene background E0. The driver CONC_BENZENE_URINE_UM is the measured
    # urinary benzene concentration. ln[MA] was regressed on ln of this sum
    # (transform-both-sides), i.e. a log-normal residual on [MA] itself.
    Curine_eema <- e0 +
      vmax_lowaffinity * CONC_BENZENE_URINE_UM / (km_lowaffinity + CONC_BENZENE_URINE_UM) +
      vmax_highaffinity * CONC_BENZENE_URINE_UM / (km_highaffinity + CONC_BENZENE_URINE_UM)
    Curine_eema ~ lnorm(expSd)
  })
}
