Widmer_2008_imatinib_orr_gist <- function() {
  description <- paste(
    "Logistic-regression exposure-efficacy model for the probability of an",
    "objective tumour response (RECIST complete or partial response versus",
    "stable or progressive disease) at a routine visit in adults with",
    "gastrointestinal stromal tumours (GIST) on long-term imatinib whose",
    "tumour KIT genotype was known (Widmer 2008, 20 patients, 111 samples).",
    "The logit is linear in log2 of the steady-state unbound imatinib AUC",
    "over the dosing interval (AUCu = dose / CLu from the companion",
    "population PK model with alpha1-acid glycoprotein binding) plus a KIT",
    "genotype term: odds ratio 2.6 per doubling of AUCu and 0.6 for an exon",
    "9 mutant or wild-type tumour versus an exon 11 mutant. No PK layer and",
    "no ODE: AUCu is a data column. No random effect and no residual error",
    "were estimated (per-sample logistic regression). The intercept is not",
    "printed; it was solved from the response counts over the per-sample",
    "exposures read from Widmer 2008 Figure 2. One of five",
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
      notes = "Widmer 2008 Methods ('Assessment of imatinib exposure'): AUC defined as Dose/CL over the dosing interval, CL being the individual post hoc estimate; free parameters estimated with the AGP-binding PK model of Widmer 2006. Enters as log2(AUC_IMATINIB_UNBOUND / 500): the odds ratio is per doubling (Table 2 footnote, 'PK parameters expressed as log2 values') and 500 ug*h/L is the centring value chosen by the maintainers. The 111 digitised samples of Figure 2 (left panels) span 200-950 ug*h/L, median 500 ug*h/L.",
      source_name = "AUCu"
    ),
    TUM_KIT_EXON11_MUT = list(
      description = "Tumour KIT exon 11 mutation indicator, 1 = exon 11 mutation, 0 = KIT exon 9 mutation or wild-type KIT",
      units = "(binary)",
      type = "binary",
      reference_category = "1 = KIT exon 11 mutation (the model's reference genotype; the genotype term is 0)",
      notes = "Widmer 2008 Methods code 'mut' = 1 for a mutation known to confer resistance to imatinib (KIT exon 9 mutation or wild-type KIT) and 0 for a KIT exon 11 mutation. Every genotyped tumour in the cohort was one of these two classes (13 exon 11, 7 exon 9 or wild type; Results), so mut = 1 - TUM_KIT_EXON11_MUT exactly and the model writes the printed coefficient on (1 - TUM_KIT_EXON11_MUT). Genotypes absent from the cohort (KIT exon 13 / 17, PDGFRA mutants) are not covered by the fit.",
      source_name = "mut"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 111L,
    age_range = "20-79 years (per-sample range of the whole GIST cohort; median 57 years)",
    disease_state = "Gastrointestinal stromal tumour on long-term imatinib, followed at routine visits, with tumour KIT genotype assessed in the EORTC soft-tissue sarcoma trial: 13 patients with KIT exon 11 mutations, 7 with an exon 9 insertion (AY502-503 duplication) or wild-type KIT.",
    dose_range = "Imatinib 200-800 mg daily in the GIST cohort (per-sample median 600 mg).",
    regions = "Switzerland (Lausanne University Hospital, observational cohort).",
    notes = "Widmer 2008 Results and Table 1: 20 of the 38 GIST patients were genotyped. Figure 2 caption counts 111 samples with an unbound-exposure estimate: exon 11, 46 stable or progressive disease and 32 objective responses; exon 9 or wild type, 23 and 10 (Table 2 'Free exposure' n 78 and 33). Response was assessed by RECIST at each sampling visit and dichotomised as complete plus partial response versus stable plus progressive disease."
  )

  ini({
    # Widmer 2008 Table 2, Free exposure, All GIST, 'Response vs AUCu + mut'
    # (multivariate logistic regression on the 111 genotyped samples):
    # OR 2.6 per doubling of AUCu and OR 0.6 for mut = 1.
    #
    # THE INTERCEPT IS NOT PRINTED. The per-sample exposures and outcomes
    # are drawn in Figure 2 (left panels): the page is vector art, so every
    # marker is a separate path object, and the marker counts match the
    # caption exactly (exon 11: 46 non-responding and 32 responding
    # samples; exon 9 or wild type: 23 and 10). A free logistic refit of
    # those 111 points reproduces the printed table row: OR 2.62 +- 1.14
    # per doubling (printed 2.6 +- 1.1), P = 0.026 (printed 0.026), and
    # OR 0.62 +- 0.28 for mut (printed 0.6 +- 0.2), P = 0.299 (printed
    # 0.299). With both slopes held at the printed values, the maximum-
    # likelihood intercept, i.e. the solution of sum(p) = 42 responders,
    # is a logit of -0.397 at AUCu = 500 ug*h/L in an exon 11 tumour (the
    # free refit gives -0.408).
    logit_ref <- -0.397
    label("Logit of the probability of an objective response at AUCu = 500 ug*h/L, KIT exon 11 tumour (unitless)") # solved, not printed: response counts of Widmer 2008 Figure 2 caption over the digitised Figure 2 per-sample exposures, slopes at the printed Table 2 values
    cov_auc_imatinib_unbound_logit <- log(2.6)
    label("Log odds ratio of an objective response per doubling of the unbound AUC (unitless)") # Table 2, Free exposure, All GIST, 'Response vs AUCu (+ mut)' OR 2.6 (+-1.1), P = 0.026; abstract 'odds ratio 2.6+-1.1; P=0.026'
    cov_kit_exon9wt_logit <- log(0.6)
    label("Log odds ratio of an objective response for a KIT exon 9 mutant or wild-type tumour versus exon 11 (unitless)") # Table 2, Free exposure, All GIST, '+ mut' OR 0.6 (+-0.2), P = 0.299

    # The source likelihood is Bernoulli: no omega or sigma is estimated.
    # rxode2 needs an observation declaration, so the deterministic
    # probability carries a tiny placeholder additive residual.
    addSd_prob_orr <- fixed(0.001)
    label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Log2 exposure centred at 500 ug*h/L; the odds ratio is per doubling.
    lauc <- log2(AUC_IMATINIB_UNBOUND / 500)
    logit_orr <- logit_ref +
      cov_auc_imatinib_unbound_logit * lauc +
      cov_kit_exon9wt_logit * (1 - TUM_KIT_EXON11_MUT)
    prob_orr <- expit(logit_orr)

    # Deterministic response probability; sample outcomes downstream with
    # rbinom(n, 1, prob_orr).
    prob_orr ~ add(addSd_prob_orr)
  })
}
