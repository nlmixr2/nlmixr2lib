Widmer_2008_imatinib_orr_gist_kitexon11 <- function() {
  description <- paste(
    "Logistic-regression exposure-efficacy model for the probability of an",
    "objective tumour response (RECIST complete or partial response versus",
    "stable or progressive disease) at a routine visit in adults with",
    "gastrointestinal stromal tumours (GIST) carrying a KIT exon 11",
    "mutation, on long-term imatinib (Widmer 2008, 13 patients, 78",
    "samples). The logit is linear in log2 of the steady-state unbound",
    "imatinib AUC over the dosing interval (AUCu = dose / CLu from the",
    "companion population PK model with alpha1-acid glycoprotein binding);",
    "odds ratio 1.3 per doubling, not significant (P = 0.62), so the",
    "response probability is nearly flat at about 40% over the observed",
    "exposures. No PK layer and no ODE: AUCu is a data column. No random",
    "effect and no residual error. The intercept is not printed; it was",
    "solved from the response counts over the per-sample exposures read",
    "from Widmer 2008 Figure 2. One of five concentration-effect models in",
    "the Widmer_2008_imatinib_* family."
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
      notes = "Widmer 2008 Methods ('Assessment of imatinib exposure'): AUC defined as Dose/CL over the dosing interval, CL being the individual post hoc estimate; free parameters estimated with the AGP-binding PK model of Widmer 2006. Enters as log2(AUC_IMATINIB_UNBOUND / 500): the odds ratio is per doubling (Table 2 footnote, 'PK parameters expressed as log2 values') and 500 ug*h/L is the centring value chosen by the maintainers. The 78 digitised exon 11 samples of Figure 2 (upper left) span 240-950 ug*h/L, median 490 ug*h/L.",
      source_name = "AUCu"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    n_observations = 78L,
    disease_state = "Gastrointestinal stromal tumour with a KIT exon 11 mutation (deletions, point mutations or mixed mutations), on long-term imatinib, followed at routine visits.",
    dose_range = "Imatinib 200-800 mg daily in the GIST cohort (per-sample median 600 mg).",
    regions = "Switzerland (Lausanne University Hospital, observational cohort).",
    notes = "Widmer 2008 Results: 13 genotyped GIST patients with a KIT exon 11 mutation ('mut = 0'). Figure 2 caption: 46 stable or progressive disease and 32 objective-response samples with an unbound-exposure estimate (Table 2 'Free exposure' n 78)."
  )

  ini({
    # Widmer 2008 Table 2, Free exposure, 'Exon 11 mutation GIST' column.
    # In the genotype-subgroup columns mut is constant, and the rows sit
    # one line down from their labels: the row printed against 'mut'
    # (OR 1.3 +- 0.6, P = 0.621) is the AUCu regression, as a refit of the
    # Figure 2 points confirms (OR 1.28, P = 0.621). Results: 'With exon
    # 11, this curve could not be modelled (no significant differences in
    # response according to AUCu)', so Figure 2 draws no curve for it.
    #
    # THE INTERCEPT IS NOT PRINTED. The 78 per-sample points of Figure 2
    # (upper left; vector art, marker counts 46 / 32 match the caption)
    # give it: with the slope held at the printed OR 1.3, the maximum-
    # likelihood intercept (sum(p) = 32 responders) is a logit of -0.371
    # at AUCu = 500 ug*h/L.
    logit_ref <- -0.371
    label("Logit of the probability of an objective response at AUCu = 500 ug*h/L (unitless)") # solved, not printed: response counts of Widmer 2008 Figure 2 caption over the digitised Figure 2 upper-left exposures, slope at the printed Table 2 value
    cov_auc_imatinib_unbound_logit <- log(1.3)
    label("Log odds ratio of an objective response per doubling of the unbound AUC (unitless)") # Table 2, Free exposure, Exon 11 mutation GIST, row printed against 'mut' (the AUCu regression): OR 1.3 (+-0.6), P = 0.621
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
