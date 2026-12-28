Gu_2015_etomidate_cortisol <- function() {
  description <- paste(
    "In vitro (human adrenocortical cells).",
    "Static sigmoidal Emax (Hill) concentration-response model of the",
    "etomidate (ETO) inhibition of cortisol (CORT) secretion by primary",
    "cultured human adrenocortical cells (HADCC) over a 24-h incubation,",
    "with dexmedetomidine (DEX) as a covariate on the baseline E0.",
    "The Hill curve is fitted on the natural-LOG concentration axis: the",
    "driver is ln(CONC_ETOMIDATE_NM) and the effect is ln(CORT secretion",
    "in pg/h per 10 000 cells), so lec50 is the half-maximal point on the",
    "log-concentration axis and the e0 / emax asymptotes are on the",
    "log-secretion scale. The model is static (no PK, no time evolution).",
    "DEX lowers basal CORT secretion in a dose-dependent manner once",
    "ln(CONC_DEXMEDETOMIDINE_NM) >= 4.6 (DEX >~ 95 nM): E0 becomes",
    "8.57 - 0.0247*(ln[DEX nM] - 4.6), an additive (synergistic) effect on",
    "ETO inhibition of CORT (Gu 2015 Table 1 model 1.4; abstract).",
    "OUT-OF-SCOPE caveats (see vignette Errata): Gu 2015 reports only the",
    "fixed-effect estimates (Table 2) and does NOT report an IIV / BSV or a",
    "residual-error structure, so the packaged model is a typical-value",
    "mechanism with a placeholder additive (log-scale) residual SD fixed at",
    "0.1 so it remains nlmixr2-fit-compatible."
  )

  reference <- paste(
    "Gu H, Zhang M, Cai M, Liu J.",
    "Combined Use of Etomidate and Dexmedetomidine Produces an Additive",
    "Effect in Inhibiting the Secretion of Human Adrenocortical Hormones.",
    "Med Sci Monit. 2015;21:3528-3535.",
    "doi:10.12659/MSM.894728."
  )

  vignette <- "Gu_2015_etomidate_dexmedetomidine"

  paper_specific_parameters <- c("dex_on_e0")
  units <- list(
    time = "(none -- static concentration-response, no time evolution)",
    dosing = "nM (applied ETO and DEX concentrations in the well; not PK doses)",
    concentration = paste(
      "effect = ln(CORT secretion in pg/h per 10 000 cells);",
      "cort_secretion = pg/h per 10 000 cells"
    )
  )

  covariateData <- list(
    CONC_ETOMIDATE_NM = list(
      description = paste(
        "Applied (time-invariant during the 24-h incubation) etomidate",
        "concentration in the well of the in-vitro human-adrenocortical-cell",
        "assay, supplied as an exogenous covariate that drives the sigmoidal",
        "Emax CORT-secretion curve. Applied experimental concentration in",
        "the in-vitro matrix; distinct from a state-derived plasma",
        "concentration (Cc)."
      ),
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the natural-log axis:",
        "effect = e0d + (emax - e0d) * ln(C)^hill / (ln(C)^hill + lec50^hill).",
        "Experimental levels: 0, 10, 30, 100, 1000, 3000, 10 000 and",
        "100 000 nM (Gu 2015 Methods). Below 1 nM (including the drug-free",
        "control) the model floors the log driver to 0, giving the baseline",
        "effect. Registered as the canonical CONC_ETOMIDATE_NM in",
        "inst/references/covariate-columns.md."
      ),
      source_name = "(Gu 2015 Methods: ETO 0, 10, 30, 100, 1000, 3000, 10 000, 100 000 nM)"
    ),
    CONC_DEXMEDETOMIDINE_NM = list(
      description = paste(
        "Applied (time-invariant during the 24-h incubation)",
        "dexmedetomidine concentration in the well, supplied as an",
        "exogenous covariate that lowers the baseline CORT secretion E0.",
        "Applied experimental concentration in the in-vitro matrix;",
        "distinct from a state-derived plasma concentration (Cc)."
      ),
      units = "nM",
      type = "continuous",
      notes = paste(
        "Enters as a linear covariate on E0 on the natural-log DEX axis,",
        "active only when ln(CONC_DEXMEDETOMIDINE_NM) >= 4.6",
        "(DEX >~ exp(4.6) = 99 nM; Gu 2015 reports the threshold as",
        "~94.63 nM): E0 = e0 + dex_on_e0*(ln[DEX nM] - 4.6).",
        "Below the threshold (including the drug-free control) E0 = e0.",
        "Experimental levels: 0, 10, 30, 100, 1000, 3000, 10 000 nM.",
        "Registered as the canonical CONC_DEXMEDETOMIDINE_NM in",
        "inst/references/covariate-columns.md.",
        "Reference as the source reports it: 0 (drug-free; also any DEX below ~95 nM leaves E0 unchanged)."
      ),
      source_name = "(Gu 2015 Methods: DEX 0, 10, 30, 100, 1000, 3000, 10 000 nM; Table 2 'Dex on E0')"
    )
  )

  population <- list(
    species = "in vitro (human primary adrenocortical cells, HADCC; ScienCell, USA)",
    n_subjects = NA_integer_,
    n_studies = 19L,
    disease_state = paste(
      "Primary cultured human adrenocortical cells (HADCC, ScienCell),",
      "passages 3-10, seeded at 200 000 cells/well in a 24-well plate and",
      "pre-cultured FBS-free for 2-3 h, then exposed for 24 h to one of 56",
      "ETO x DEX concentration combinations. ACTH was deliberately omitted",
      "to keep cell differentiation and baseline secretion stable."
    ),
    dose_range = paste(
      "ETO 0, 10, 30, 100, 1000, 3000, 10 000, 100 000 nM crossed with",
      "DEX 0, 10, 30, 100, 1000, 3000, 10 000 nM (56 combinations per",
      "cell batch; 19 batches)."
    ),
    regions = "China",
    notes = paste(
      "n_studies is the number of independent cell-culture batches (19),",
      "not a number of human subjects. Drug-free CORT secretion was",
      "12 678.59 +/- 1965.13 pg/h per 10 000 cells (Gu 2015 Results).",
      "Introducing DEX as a linear covariate on E0 reduced the objective",
      "function by 4.55 points (dOBJ > 3.84, df = 1, P < 0.05;",
      "Gu 2015 Table 1 model 1.4)."
    )
  )

  ini({
    # ==================================================================
    # Half-maximal point on the natural-LOG ETO-concentration axis.
    # Gu 2015 states 'All parameters but gamma were natural logarithm
    # conversion values', so 9.49 = ln(EC50 in nM); back-transformed the
    # EC50 is exp(9.49) ~ 13 200 nM = 1.3e-5 M (Gu 2015 Discussion).
    # The Hill is fitted on the ln-concentration axis, so lec50 enters
    # the structural model directly (NOT exp(lec50)).
    # Gu 2015 Table 2, CORT 'EC50' = 9.49 (%RSE 6.0%); estimated.
    # ==================================================================
    lec50 <- 9.49
    label("Log of ETO EC50 on the ln-concentration axis (ln nM)")

    # Hill / sigmoidicity coefficient (gamma), natural scale.
    # Gu 2015 Table 2, CORT 'Gamma' = 37.0 (%RSE 28.1%); estimated.
    hill <- 37.0
    label("Hill coefficient (sigmoidicity) on the ln-concentration axis (unitless)")

    # Effect at saturating ETO = ln(minimal CORT secretion), bare emax on
    # the log-secretion effect scale. Gu 2015 Table 2, CORT 'Emax' = 8.16
    # (%RSE 2.7%); estimated. Emax < E0 because ETO is inhibitory.
    emax <- 8.16
    label("Effect at saturating ETO = ln(min CORT secretion) (ln pg/h/10^4 cells)")

    # Drug-free baseline effect = ln(basal CORT secretion), used directly.
    # Gu 2015 Table 2, CORT 'E0' = 8.57 (%RSE 2.8%); estimated.
    e0 <- 8.57
    label("Drug-free baseline effect = ln(basal CORT secretion) (ln pg/h/10^4 cells)")

    # Linear DEX effect on E0 (per unit of ln[DEX nM] above the 4.6
    # threshold). Gu 2015 Table 2, CORT 'Dex on E0' = -0.0247 (%RSE 48.2%);
    # estimated. Negative => DEX lowers basal CORT secretion.
    dex_on_e0 <- -0.0247
    label("Linear DEX effect on E0 per unit ln[DEX nM] above threshold (ln pg/h/10^4 cells)")

    # ==================================================================
    # Residual error. Gu 2015 Table 2 reports only the fixed-effect
    # estimates with %RSE and bootstrap CIs; no residual-error (sigma) or
    # IIV (omega) is tabulated, although the fit was a nonlinear
    # mixed-effects model. Placeholder additive residual on the log-scale
    # effect (= proportional on the natural CORT secretion), fixed at 0.1
    # so the model stays nlmixr2-fit-compatible. See vignette Errata.
    # ==================================================================
    addSd <- fixed(0.1)
    label("Placeholder additive residual SD on ln(CORT secretion); unreported in source (ln pg/h/10^4 cells)")
  })

  model({
    # ---- DEX covariate on the baseline E0 -----------------------------
    # DEX lowers basal CORT secretion once ln[DEX nM] >= 4.6
    # (DEX >~ 95 nM). Floor DEX at 1 nM before the log so the control
    # (CONC_DEXMEDETOMIDINE_NM = 0) and any sub-1 nM value avoid
    # log(0) = -Inf; below the 4.6 threshold the indicator is 0 and E0 is
    # unchanged. Gu 2015 abstract: E0 = 8.57 - 0.0247*(ln[DEX] - 4.6);
    # the single E0 parameter carries the DEX effect everywhere it appears
    # in the Hill expression (the printed Results equation substitutes DEX
    # into only one of the two E0 terms, which would leave basal secretion
    # unchanged and contradict the reported finding -- see vignette Errata).
    below1_dex <- (CONC_DEXMEDETOMIDINE_NM < 1)
    dex_safe <- CONC_DEXMEDETOMIDINE_NM * (1 - below1_dex) + 1 * below1_dex
    logDEX <- log(dex_safe)
    dexAbove <- (logDEX >= 4.6)
    e0d <- e0 + dex_on_e0 * (logDEX - 4.6) * dexAbove

    # ---- ETO Hill on the natural-LOG concentration axis ---------------
    # Floor ETO at 1 nM before the log (see sibling ALDO model).
    below1_eto <- (CONC_ETOMIDATE_NM < 1)
    eto_safe <- CONC_ETOMIDATE_NM * (1 - below1_eto) + 1 * below1_eto
    logETO <- log(eto_safe)

    hillTerm <- logETO^hill / (logETO^hill + lec50^hill)

    # Inhibitory sigmoidal Emax on the log-secretion scale, with the
    # DEX-shifted baseline e0d (Gu 2015 Methods equation; final CORT
    # equation in Results).
    effect <- e0d + (emax - e0d) * hillTerm
    cort_secretion <- exp(effect)

    effect ~ add(addSd)
  })
}
