Gu_2015_etomidate_aldosterone <- function() {
  description <- paste(
    "In vitro (human adrenocortical cells).",
    "Static sigmoidal Emax (Hill) concentration-response model of the",
    "etomidate (ETO) inhibition of aldosterone (ALDO) secretion by primary",
    "cultured human adrenocortical cells (HADCC) over a 24-h incubation.",
    "The Hill curve is fitted on the natural-LOG concentration axis: the",
    "driver is ln(CONC_ETOMIDATE_NM) and the effect is ln(ALDO secretion",
    "in pg/h per 10 000 cells), so lec50 is the half-maximal point on the",
    "log-concentration axis and the e0 / emax asymptotes are on the",
    "log-secretion scale. The model is static (no PK, no time evolution).",
    "Dexmedetomidine (DEX) had no significant effect on the ETO-ALDO curve",
    "(Gu 2015 Table 1 models 3.1-3.4, all P>0.05) and so does not enter",
    "this model; see the sibling Gu_2015_etomidate_cortisol for the CORT",
    "endpoint, where DEX enters as a covariate on E0.",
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

  units <- list(
    time = "(none -- static concentration-response, no time evolution)",
    dosing = "nM (applied ETO concentration in the well; not a PK dose)",
    concentration = paste(
      "effect = ln(ALDO secretion in pg/h per 10 000 cells);",
      "aldo_secretion = pg/h per 10 000 cells"
    )
  )

  covariateData <- list(
    CONC_ETOMIDATE_NM = list(
      description = paste(
        "Applied (time-invariant during the 24-h incubation) etomidate",
        "concentration in the well of the in-vitro human-adrenocortical-cell",
        "assay, supplied as an exogenous covariate that drives the sigmoidal",
        "Emax ALDO-secretion curve. Applied experimental concentration in",
        "the in-vitro matrix; distinct from a state-derived plasma",
        "concentration (Cc)."
      ),
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the natural-log axis:",
        "effect = e0 + (emax - e0) * ln(C)^hill / (ln(C)^hill + lec50^hill).",
        "Experimental levels: 0, 10, 30, 100, 1000, 3000, 10 000 and",
        "100 000 nM (Gu 2015 Methods). Below 1 nM (including the drug-free",
        "control) the model floors the log driver to 0, giving effect = e0",
        "(the drug-free baseline). Registered as the canonical",
        "CONC_ETOMIDATE_NM in inst/references/covariate-columns.md."
      ),
      source_name = "(Gu 2015 Methods: ETO 0, 10, 30, 100, 1000, 3000, 10 000, 100 000 nM)"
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
      "not a number of human subjects. Drug-free ALDO secretion was",
      "5.65 +/- 0.53 pg/h per 10 000 cells (Gu 2015 Results). The final",
      "ETO-ALDO model is a pure ETO Hill curve: DEX did not improve the fit",
      "on any ALDO parameter (Gu 2015 Table 1 models 3.1-3.4)."
    )
  )

  ini({
    # ==================================================================
    # Half-maximal point on the natural-LOG ETO-concentration axis.
    # Gu 2015 states 'All parameters but gamma were natural logarithm
    # conversion values', so 9.74 = ln(EC50 in nM); back-transformed the
    # EC50 is exp(9.74) ~ 17 000 nM = 1.7e-5 M (Gu 2015 Discussion).
    # The Hill is fitted on the ln-concentration axis, so lec50 enters
    # the structural model directly (NOT exp(lec50)).
    # Gu 2015 Table 2, ALDO 'EC50' = 9.74 (%RSE 3.3%); estimated.
    # ==================================================================
    lec50 <- 9.74
    label("Log of ETO EC50 on the ln-concentration axis (ln nM)")

    # Hill / sigmoidicity coefficient (gamma). Reported on the natural
    # scale (Gu 2015: 'All parameters but gamma were natural logarithm
    # conversion values'). Gu 2015 Table 2, ALDO 'Gamma' = 18.5
    # (%RSE 14.6%); estimated.
    hill <- 18.5
    label("Hill coefficient (sigmoidicity) on the ln-concentration axis (unitless)")

    # Effect at saturating ETO = ln(minimal ALDO secretion). On the
    # log-secretion effect scale and used directly (bare emax, no
    # exp back-transform). Gu 2015 Table 2, ALDO 'Emax' = 1.20
    # (%RSE 11.3%); estimated. Emax < E0 because ETO is inhibitory.
    emax <- 1.20
    label("Effect at saturating ETO = ln(min ALDO secretion) (ln pg/h/10^4 cells)")

    # Drug-free baseline effect = ln(basal ALDO secretion). Used directly
    # on the log-secretion effect scale. Gu 2015 Table 2, ALDO 'E0' = 1.33
    # (%RSE 13.5%); estimated.
    e0 <- 1.33
    label("Drug-free baseline effect = ln(basal ALDO secretion) (ln pg/h/10^4 cells)")

    # ==================================================================
    # Residual error. Gu 2015 Table 2 reports only the fixed-effect
    # estimates with %RSE and bootstrap CIs; no residual-error (sigma) or
    # IIV (omega) is tabulated, although the fit was a nonlinear
    # mixed-effects model. Placeholder additive residual on the log-scale
    # effect (= proportional on the natural ALDO secretion), fixed at 0.1
    # so the model stays nlmixr2-fit-compatible. See vignette Errata.
    # ==================================================================
    addSd <- fixed(0.1)
    label("Placeholder additive residual SD on ln(ALDO secretion); unreported in source (ln pg/h/10^4 cells)")
  })

  model({
    # Hill is fitted on the natural-LOG ETO-concentration axis. Floor the
    # applied concentration at 1 nM before taking the log so the drug-free
    # control (CONC_ETOMIDATE_NM = 0) and any sub-1 nM value map to a log
    # driver of 0 (Hill term 0 -> effect = e0), avoiding log(0) = -Inf and
    # a negative base raised to a non-integer power. All 24-h experimental
    # levels are 0 or >= 10 nM, so the floor is active only for the control.
    below1_eto <- (CONC_ETOMIDATE_NM < 1)
    eto_safe <- CONC_ETOMIDATE_NM * (1 - below1_eto) + 1 * below1_eto
    logETO <- log(eto_safe)

    hillTerm <- logETO^hill / (logETO^hill + lec50^hill)

    # Inhibitory sigmoidal Emax on the log-secretion scale
    # (Gu 2015 Methods equation; final ALDO equation in Results).
    effect <- e0 + (emax - e0) * hillTerm
    aldo_secretion <- exp(effect)

    effect ~ add(addSd)
  })
}
