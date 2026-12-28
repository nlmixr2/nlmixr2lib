FDA_2007_crohns_dcdai <- function() {
  description <- "Empirical longitudinal model of the change from baseline in the Crohn's Disease Activity Index (CDAI): a first-order exponential approach to a subject-specific maximum change that is proportional to baseline CDAI, with no drug-exposure term, fit by the FDA reviewer to pooled adalimumab and placebo data from four Crohn's disease trials (M02-403, M04-691, M02-433, M02-404; FDA 2007 pharmacometrics review)"
  reference <- "U.S. Food and Drug Administration, Center for Drug Evaluation and Research. Humira (adalimumab) BLA 125057/S-0089 approval package (Crohn's disease, approved 2007-02-27): Clinical Pharmacology and Biopharmaceutics Review, Pharmacometrics Review (Humira PM review, pp. 96-115; NONMEM control stream by C. W. Tornoe, OCP/CDER/FDA). https://www.accessdata.fda.gov/drugsatfda_docs/bla/2007/125057_S0089.pdf"
  vignette <- "FDA_2007_adalimumab"
  units <- list(time = "week", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    SCORE_CDAI = list(
      description = "Baseline Crohn's Disease Activity Index score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed baseline CDAI (control-stream column BSL; Humira PM review p. 103 and p. 115). The only significant covariate; the subject's maximum change is CDAImax = -0.362 * BSL plus an additive random effect, with no intercept. Time-fixed per subject.",
      source_name = "BSL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 4L,
    disease_state = "Moderately to severely active Crohn's disease: infliximab-naive induction (M02-403), infliximab-experienced induction (M04-691) and 52-week maintenance (M02-433, M02-404)",
    dose_range = "Placebo or adalimumab SC: induction 40/20, 80/40 or 160/80 mg at weeks 0/2; maintenance 40 mg every week or every other week",
    regions = "Multicentre",
    notes = "Pooled longitudinal CDAI data from studies 2403, 2433, 2404 and 4691, including placebo subjects; missing data were not imputed (Humira PM review pp. 96-97 and 103). The number of subjects in the analysis dataset is not stated; the four studies randomized 299, 325, 276 (37 randomized in the maintenance phase) and 778 subjects."
  )

  ini({
    # Humira PM review Table 5 (p. 103) and the $PRED block of the control stream (p. 115)
    emax <- fixed(0); label("Intercept of the maximum change from baseline CDAI; structurally zero (unitless)") # control stream p. 115: MXCDAI = TVCMX*BSL + ETA(1) has no intercept; carried as a fixed zero so the additive ETA(1) pairs with a typical value
    cov_score_cdai_emax <- -0.362; label("Maximum change from baseline CDAI per point of baseline CDAI (unitless)") # Table 5 'CDAImax,Slope' = -0.362 (RSE 2.54%); THETA(1)
    lkonset <- log(0.453); label("First-order rate constant of the CDAI change k (1/week)") # Table 5 'k' = 0.453 1/week (RSE 5.21%); THETA(2)

    etaemax ~ 7276.09 # Table 5 CDAImax IIV '85.3 (SD)' -> 85.3^2; additive ETA(1) in the control stream
    etalkonset ~ 0.835396 # Table 5 k IIV '91.4 (CV%)' -> 0.914^2, CV% read as 100*sqrt(OMEGA) as for the SD column

    addSd <- 46.3; label("Additive residual error on the change from baseline CDAI (unitless)") # Table 5 'Residual error (SD)' = 46.3 (RSE 1.91%); THETA(3) with $SIGMA 1 FIX
  })

  model({
    # MXCDAI = TVCMX * BSL + ETA(1); K = THETA(2) * EXP(ETA(2)) (p. 115)
    cdaimax <- emax + cov_score_cdai_emax * SCORE_CDAI + etaemax
    konset <- exp(lkonset + etalkonset)

    d_cdai <- cdaimax * (1 - exp(-konset * t))

    d_cdai ~ add(addSd)
  })
}
