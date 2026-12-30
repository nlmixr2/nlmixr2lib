Widmer_2008_imatinib_orr_gist_kitexon9wt <- function() {
  description <- paste(
    "Logistic-regression exposure-efficacy model for the probability of an",
    "objective tumour response (RECIST complete or partial response versus",
    "stable or progressive disease) at a routine visit in adults with",
    "gastrointestinal stromal tumours (GIST) carrying a KIT exon 9 mutation",
    "or wild-type KIT, on long-term imatinib (Widmer 2008, 7 patients, 33",
    "samples). The logit is linear in log2 of the steady-state unbound",
    "imatinib AUC over the dosing interval (AUCu = dose / CLu from the",
    "companion population PK model with alpha1-acid glycoprotein binding).",
    "The fit is near-separated: the response probability rises from about",
    "1% at 450 ug*h/L to about 99% at 1000 ug*h/L (50% at 660 ug*h/L),",
    "and Table 2 prints the odds ratio only as tending to infinity. No PK",
    "layer and no ODE: AUCu is a data column. No random effect and no",
    "residual error. Both coefficients were read from the fitted curve of",
    "Widmer 2008 Figure 2 (lower right panel). One of five",
    "concentration-effect models in the Widmer_2008_imatinib_* family."
  )
  reference <- paste(
    "Widmer N, Decosterd LA, Leyvraz S, Duchosal MA, Rosselet A,",
    "Debiec-Rychter M, Csajka C, Biollaz J, Buclin T. Relationship of",
    "imatinib-free plasma levels and target genotype with efficacy and",
    "tolerability. Br J Cancer. 2008;98(10):1633-1640.",
    "doi:10.1038/sj.bjc.6604355. Individual unbound clearances come from the",
    "alpha1-acid glycoprotein version of the companion population PK model:",
    "Widmer N, et al. Br J Clin Pharmacol. 2006;62(1):97-112."
  )
  vignette <- "Widmer_2008_imatinib_exposure_response"
  units <- list(
    time = "n/a (static per-sample concentration-effect regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_IMATINIB_UNBOUND covariate column)",
    concentration = "prob_orr (probability of a RECIST complete or partial response, 0-1; also logit_orr)"
  )

  covariateData <- list(
    AUC_IMATINIB_UNBOUND = list(
      description = "Steady-state unbound imatinib AUC over the dosing interval at the time of the sample, dose / CLu from individual post hoc Bayesian estimates",
      units = "ug*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Widmer 2008 Methods ('Assessment of imatinib exposure'): AUC defined as Dose/CL over the dosing interval, CL being the individual post hoc estimate; free parameters estimated with the AGP-binding PK model of Widmer 2006. Enters as log2(AUC_IMATINIB_UNBOUND / 500): the odds ratio is per doubling (Table 2 footnote, 'PK parameters expressed as log2 values') and 500 ug*h/L is the centring value chosen by the maintainers. The 33 digitised exon 9 / wild-type samples of Figure 2 (lower left) span 200-820 ug*h/L, median 580 ug*h/L.",
      source_name = "AUCu"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    n_observations = 33L,
    disease_state = "Gastrointestinal stromal tumour with a KIT exon 9 insertion (AY502-503 duplication) or wild-type KIT, on long-term imatinib, followed at routine visits.",
    dose_range = "Imatinib 200-800 mg daily in the GIST cohort (per-sample median 600 mg).",
    regions = "Switzerland (Lausanne University Hospital, observational cohort).",
    notes = "Widmer 2008 Results: 7 genotyped GIST patients coded 'mut = 1' (exon 9 mutation or wild type). Figure 2 caption: 23 stable or progressive disease and 10 objective-response samples with an unbound-exposure estimate (Table 2 'Free exposure' n 33)."
  )

  ini({
    # Widmer 2008 Table 2, Free exposure, 'Exon 9 mutation or wt GIST'
    # column. In the genotype-subgroup columns mut is constant, and the
    # rows sit one line down from their labels: the row printed against
    # 'mut' (OR '-> infinity', P = 0.029) is the AUCu regression. That
    # reading is confirmed by the refit below (P = 0.029) and by the exon
    # 11 column (row against 'mut': OR 1.3, P = 0.621; refit OR 1.28,
    # P = 0.621). Footnote b: 'Groups entirely distinct'.
    #
    # NEITHER COEFFICIENT IS PRINTED. Both come from the fitted curve in
    # Figure 2 (lower right panel), which is vector art: the curve is
    # logistic in log2(AUCu) (75 vertices, largest deviation from a
    # straight logit line 0.05) with slope 6.039 logit per doubling and
    # logit -2.409 at AUCu = 500 ug*h/L. Independent check: a logistic
    # refit of the 33 per-sample points of Figure 2 (lower left; marker
    # counts 23 / 10 match the caption) gives 6.053 +- 2.772 per doubling
    # and -2.437 at 500 ug*h/L, P = 0.029.
    logit_ref <- -2.41
    label("Logit of the probability of an objective response at AUCu = 500 ug*h/L (unitless)") # Figure 2 lower right (exon 9 or wild type), fitted curve: logit -2.409 at AUCu 500; digitised, not printed
    cov_auc_imatinib_unbound_logit <- 6.04
    label("Log odds ratio of an objective response per doubling of the unbound AUC (unitless)") # Figure 2 lower right, fitted curve slope 6.039 per doubling (OR about 420); Table 2 prints OR '-> infinity', P = 0.029; digitised, not printed
    # The source likelihood is Bernoulli: no omega or sigma is estimated.
    # rxode2 needs an observation declaration, so the deterministic
    # probability carries a tiny placeholder additive residual.
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Log2 exposure centred at 500 ug*h/L.
    lauc <- log2(AUC_IMATINIB_UNBOUND / 500)
    logit_orr <- logit_ref + cov_auc_imatinib_unbound_logit * lauc
    prob_orr <- expit(logit_orr)

    # Deterministic response probability; sample outcomes downstream with
    # rbinom(n, 1, prob_orr).
    prob_orr ~ add(addSd_prob_orr)
  })
}
