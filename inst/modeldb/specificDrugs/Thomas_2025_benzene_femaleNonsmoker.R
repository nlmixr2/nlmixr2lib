Thomas_2025_benzene_femaleNonsmoker <- function() {
  description <- paste(
    "Human benzene biomonitoring (female nonsmokers, N = 243). Cross-sectional",
    "two-pathway Michaelis-Menten-like (saturable, Hill = 1 Emax-style)",
    "exposure-metabolism model predicting the urinary concentration of the benzene",
    "ring-opening metabolite E,E-muconic acid (EEMA) from the urinary benzene",
    "concentration, fit to 243 female nonsmokers among 389 Tianjin (China) factory",
    "workers and controls. Predicted EEMA is a non-benzene background E0 plus a",
    "low-affinity/high-capacity pathway (large Km; hepatic CYP2E1, dominant above",
    "~1 ppm benzene in air) plus a high-affinity/low-capacity pathway (small Km;",
    "candidate respiratory CYP2A13/CYP2F1, dominant at ambient ppb exposures). This",
    "is a pooled nonlinear least-squares regression of paired end-of-shift urinary",
    "biomarkers: there is no PK layer, no time axis, no dosing and no between-subject",
    "random effects. The exposure driver CONC_BENZENE_URINE_UM is itself a measured",
    "urinary biomarker (the internal dose of benzene regardless of exposure route),",
    "not an administered dose or a PK-derived concentration. Companion files",
    "Thomas_2025_benzene_maleNonsmoker and Thomas_2025_benzene_maleSmoker carry the",
    "other two subgroup fits; the paper's inferior one-pathway comparator (Model 1)",
    "is not packaged (see the vignette).",
    sep = " "
  )

  reference <- paste(
    "Thomas R, Kim S, Lan Q, Vermeulen R, Zhang L, Rothman N, Smith MT, Rappaport SM.",
    "Benzene Metabolism Is Dominated by a High-Affinity Pathway at Ambient Exposures",
    "with Implications for Cancer Risks.",
    "Int J Mol Sci. 2025;26(17):8550. doi:10.3390/ijms26178550.",
    "PMID:40943470. PMCID:PMC12428784.",
    "Structural model: Eq. (2) (two-pathway Michaelis-Menten-like, transform-both-sides on ln[MA]).",
    "Parameter values: Table 2 'Model 2' column, Female NS.",
    "Residual SD expSd back-solved from the Table 1 Model-2 AIC (583.84) via Eqs. (8) and (10)",
    "and corroborated on the Supplementary data set; see vignette Errata.",
    sep = " "
  )

  vignette <- "Thomas_2025_benzene_metabolism"

  # No administered dose, no time axis: both the exposure driver (urinary benzene)
  # and the response (urinary E,E-muconic acid) are end-of-shift urinary biomarker
  # concentrations in uM, measured once per subject. Same device as
  # Siemers_2025_sabirnetug (static exposure-response, no PK layer).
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
    n_subjects = 243L,
    n_studies = 1L,
    sex_female_pct = 100,
    smoking_status = "nonsmokers only (self-reported)",
    disease_state = "none (occupational / environmental benzene biomonitoring cohort)",
    regions = "Tianjin, China",
    dose_range = paste(
      "No administered dose; exposure is characterised by the urinary benzene",
      "biomarker (0.000019-53.94 uM across all 389 subjects)."
    ),
    notes = paste(
      "243 female nonsmokers, the largest of three subgroups reanalysed from a",
      "cross-sectional study of 389 Tianjin workers (250 with occupational benzene",
      "exposure in shoe factories, 139 controls in a clothing factory). One",
      "end-of-shift urine specimen per subject; 139 of the 389 subjects had 2-4",
      "specimens, summarised by their geometric means. Urinary benzene and E,E-muconic",
      "acid were measured by GC-MS. Model fitted by pooled nonlinear least squares",
      "(Rsolnp, augmented-Lagrangian, 10 random starts) with transform-both-sides on",
      "ln[MA]; bootstrap percentile 95% CIs (1000 resamples). No mixed-effects / IIV."
    )
  )

  ini({
    # Thomas 2025 Table 2, 'Model 2' column, Female NS (N = 243). All five are
    # ESTIMATED point estimates (bootstrap 95% CI in parentheses), so none is
    # fixed(). Log-transformed for positivity; labels carry the back-transformed
    # units. Pathway naming (operator-ratified): the low-affinity/high-capacity
    # arm (pathway 1, large Km) and the high-affinity/low-capacity arm (pathway 2,
    # small Km).
    le0 <- log(0.735)
    label("Background (non-benzene) urinary E,E-muconic acid, E0 (uM)") # Table 2 Model 2, [MA]0(2) = 0.735 (95% CI 0.395, 0.952)
    lvmax_lowaffinity <- log(170)
    label("Maximum EEMA increment via the low-affinity/high-capacity pathway, Vmax,1 (uM)") # Table 2 Model 2, Vmax,1(2) = 170 (80.6, 3390)
    lkm_lowaffinity <- log(6.71)
    label("Urinary benzene at half-maximal EEMA via the low-affinity pathway, Km,1 (uM)") # Table 2 Model 2, Km,1(2) = 6.71 (1.97, 255)
    lvmax_highaffinity <- log(5.61)
    label("Maximum EEMA increment via the high-affinity/low-capacity pathway, Vmax,2 (uM)") # Table 2 Model 2, Vmax,2(2) = 5.61 (1.95, 12.5)
    lkm_highaffinity <- log(0.034)
    label("Urinary benzene at half-maximal EEMA via the high-affinity pathway, Km,2 (uM)") # Table 2 Model 2, Km,2(2) = 0.034 (0.003, 0.124)

    # Log-scale residual SD of ln[MA] (Eq. 4, eps ~ N(0, sigma^2)), equivalent to a
    # log-normal residual on [MA]. Thomas 2025 omits sigma as a Table 2 cell; it was
    # back-solved from the Table 1 Model-2 AIC (583.84) via Eqs. (8) and (10) and
    # reproduced to 5 significant figures by recomputing the residuals on the
    # Supplementary data set. See vignette Errata.
    expSd <- 0.78805
    label("Residual SD of ln(urinary EEMA); back-solved from the Table 1 AIC (unitless)") # Thomas 2025 Eqs. (8),(10) + Table 1 AIC 583.84; data.xlsx check 0.78804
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
