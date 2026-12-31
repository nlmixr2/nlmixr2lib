Ki_2022_propofol_chemotherapy <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax model for the probability of each Modified",
    "Observer's Assessment of Alertness/Sedation (MOAA/S) sedation level",
    "versus propofol effect-site concentration (Ce, ug/mL) during",
    "effect-site target-controlled-infusion (TCI) induction of anesthesia in",
    "the experimental (chemotherapy) group of 30 adults undergoing surgery",
    "for colorectal cancer, who had received chemotherapy within 12 months",
    "before surgery (Ki 2022). Each cumulative probability P(MOAA/S <= n),",
    "n = 0..4, is a sigmoid Emax function of Ce with its own Ce50(n) and a",
    "common Hill coefficient gamma, P(MOAA/S <= n) = Ce^gamma /",
    "(Ce^gamma + Ce50(n)^gamma); the six category probabilities follow by",
    "subtraction with P(MOAA/S <= 5) fixed at 1. The paper's target effect is",
    "loss of consciousness (LOC), MOAA/S <= 1, exposed here as the observed",
    "output prob_moaas_le1. Propofol PK is not fit in the source paper -- the",
    "effect-site concentration is supplied as the time-varying covariate",
    "CEFFECT (driven by the Schnider effect-site TCI controller in the source",
    "study). All interindividual variability was fixed at zero in the source",
    "NONMEM fit; this implementation exposes the typical-value probability",
    "with a placeholder additive residual error (see vignette Assumptions and",
    "deviations). The companion control-group fit is",
    "modellib('Ki_2022_propofol_control').",
    sep = " "
  )
  reference <- paste(
    "Ki S, Cho Y, Choi Y, Lim S, Kim M, Lee J. Effect of chemotherapy on",
    "effect-site concentration of propofol for loss of consciousness in",
    "patients with colorectal cancer. Korean J Anesthesiol.",
    "2022;75(2):160-167. doi:10.4097/kja.21327. PMID 34551470. PMC8980285.",
    sep = " "
  )
  vignette <- "Ki_2022_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT; the model outputs are MOAA/S category probabilities in 0-1)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) supplied as the PD driver of the sigmoid Emax MOAA/S probabilities",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "For this model the canonical effect-site PD driver CEFFECT carries",
        "the propofol effect-site concentration in ug/mL. In the source study",
        "CEFFECT is the Ce predicted by the Schnider propofol effect-site TCI",
        "controller (Orchestra Base Primea pump, Fresenius Kabi), stepped up",
        "from an initial target of 1.0 ug/mL in 0.2 ug/mL increments while the",
        "MOAA/S score was recorded every 30 s (Ki 2022 Methods). Cohort",
        "observed Ce at loss of verbal contact (MOAA/S 3 or 2) was 2.40 +/-",
        "0.39 ug/mL and at loss of consciousness (MOAA/S 1 or 0) 2.69 +/- 0.43",
        "ug/mL in this group (Ki 2022 Table 3). For downstream simulations",
        "users supply CEFFECT from a Schnider-style TCI simulation, from a",
        "propofol PK model in the registry chained with an external",
        "effect-site link, or from observed plasma concentrations equilibrated",
        "with an effect-site rate constant."
      ),
      source_name = "(none; effect-site Ce is computed externally by the Schnider TCI controller and not stored as a named NONMEM data column with a standard alias)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "mean +/- SD 60.33 +/- 8.47 years (Ki 2022 Table 2)",
    weight_range = "mean +/- SD 62.94 +/- 8.89 kg (Ki 2022 Table 2)",
    height_range = "mean +/- SD 165.33 +/- 7.36 cm (Ki 2022 Table 2)",
    bmi_range = "mean +/- SD 22.99 +/- 2.64 kg/m^2 (Ki 2022 Table 2); eligibility BMI 18-29.9 kg/m^2",
    sex_female_pct = 100 * 7 / 30,
    disease_state = paste(
      "Adults aged 18-75 years, ASA physical status 1-2, scheduled for",
      "surgery for colorectal cancer or colostomy reconstruction, who had",
      "received chemotherapy for colorectal cancer within 12 months before",
      "surgery (experimental 'C' group). Chemotherapy regimens: capecitabine",
      "(xelobig, 14 patients), mFOLFOX (oxaliplatin + leucovorin + 5-FU, 11),",
      "FOLFIRI (irinotecan + leucovorin + 5-FU, 3), and oxaliplatin +",
      "capecitabine (2). TNM stages 0/1/2/3/4: 1/3/12/11/3. Exclusions: a",
      "history of neurological or neuropsychiatric treatment, use of",
      "sedatives, chronic alcoholism, difficulty communicating or maintaining",
      "the airway at induction, and chemotherapy ending >= 13 months before",
      "surgery."
    ),
    dose_range = paste(
      "Propofol effect-site TCI (Schnider model) stepped up from an initial",
      "target Ce of 1.0 ug/mL in 0.2 ug/mL increments until the MOAA/S score",
      "reached 0. No fixed dose; the exposure metric is the effect-site Ce",
      "supplied via CEFFECT."
    ),
    regions = "Korea (single centre)",
    n_observations = "MOAA/S scores recorded every 30 s during propofol induction in 30 chemotherapy-group patients.",
    biomarkers = paste(
      "Modified Observer's Assessment of Alertness/Sedation (MOAA/S), a",
      "six-level ordinal sedation scale scored 5 (responds readily to name",
      "spoken in a normal tone) down to 0 (no response after a painful",
      "trapezius squeeze); Ki 2022 Table 1. Loss of verbal contact (LVC) is",
      "MOAA/S 3 or 2; loss of consciousness (LOC) is MOAA/S 1 or 0."
    ),
    notes = paste(
      "Observational cohort study (IRB 2019-01-015, CRIS KCT0003769). The PD",
      "model was fit in NONMEM 7.5 with the LAPLACE conditional likelihood; a",
      "1000-replicate nonparametric bootstrap gave the parameter CIs. Two",
      "patients were excluded for a propofol dose-adjustment error, leaving 58",
      "analysed (30 chemotherapy, 28 control). The chemotherapy and control",
      "groups were fit separately; this file is the chemotherapy ('C') group",
      "(Ki 2022 Table 4, 'Experimental (C) group' columns). A significant",
      "sex difference in Ce at LOC was observed across the whole study (2.67",
      "+/- 0.41 ug/mL male vs 2.45 +/- 0.37 ug/mL female, P = 0.04) but was",
      "not carried into the PD model, which has no covariates on its",
      "parameters."
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Effect-site concentrations producing a 50% cumulative probability of
    # each MOAA/S sedation level, Ki 2022 Table 4 'Experimental (C) group'
    # 'Estimate (RSE)' column. The Methods define the cumulative probability
    #   P(MOAA/S <= n) = Ce^gamma / (Ce^gamma + Ce50(n)^gamma)
    # for n = 0..4 (equation 1), with P(MOAA/S <= 5) identically 1 and so no
    # cutpoint of its own. Ce50 rises monotonically as the targeted sedation
    # deepens (Ce50(4) < Ce50(3) < ... < Ce50(0)), which fixes each estimate
    # to its cumulative output: lec50_moaas_le<n> is the Ce50 of
    # prob_moaas_le<n>. Values are on the natural scale in ug/mL, stored on
    # the canonical log scale.
    # -----------------------------------------------------------------------
    lec50_moaas_le4 <- log(1.85)
    label("Effect-site Ce50 for P(MOAA/S <= 4) (ug/mL)") # Ki 2022 Table 4 C group: Ce50(4) printed '85 (3.82)', a dropped-decimal typo for 1.85 confirmed by the bootstrap median 1.85 (1.71, 1.97)
    lec50_moaas_le3 <- log(2.25)
    label("Effect-site Ce50 for P(MOAA/S <= 3) (ug/mL)") # Ki 2022 Table 4 C group: Ce50(3) = 2.25 (RSE 3.49%); bootstrap median 2.24 (2.08, 2.38); Results LVC/moderate-sedation Ce50 = 2.25 ug/mL
    lec50_moaas_le2 <- log(2.62)
    label("Effect-site Ce50 for P(MOAA/S <= 2) (ug/mL)") # Ki 2022 Table 4 C group: Ce50(2) = 2.62 (RSE 3.16%); bootstrap median 2.63 (2.45, 2.77)
    lec50_moaas_le1 <- log(3.11)
    label("Effect-site Ce50 for P(MOAA/S <= 1) (ug/mL)") # Ki 2022 Table 4 C group: Ce50(1) = 3.11 (RSE 3.34%); bootstrap median 3.10 (2.89, 3.30); Results LOC/deep-sedation Ce50 = 3.11 ug/mL
    lec50_moaas_le0 <- log(3.97)
    label("Effect-site Ce50 for P(MOAA/S <= 0) (ug/mL)") # Ki 2022 Table 4 C group: Ce50(0) = 3.97 (RSE 4.99%); bootstrap median 3.94 (3.58, 4.39)

    # Shared Hill coefficient (slope steepness of the Ce-vs-response curve),
    # estimated on the natural scale and common to all five cumulative
    # probabilities. Interindividual variability on gamma was fixed at zero
    # (Ki 2022 Methods), so it carries no eta.
    hill <- 7.08
    label("Hill coefficient of the MOAA/S sigmoid Emax (unitless)") # Ki 2022 Table 4 C group: gamma = 7.08 (RSE 14.41%); bootstrap median 7.30 (5.50, 9.94)

    # -----------------------------------------------------------------------
    # Placeholder residual error. Ki 2022 fit the ordinal MOAA/S data by an
    # exact Bernoulli LAPLACE likelihood (NONMEM 7.5) and estimated no
    # residual error, and fixed all interindividual variability at zero, so
    # the model carries no eta. rxode2 / nlmixr2 require an observation model,
    # so the typical-value probability of LOC is exposed with a small
    # placeholder additive residual, following the Koo_2012_propofol.R and
    # Zhou_2018_remimazolam_moaas.R precedent. This value is NOT from the
    # source paper.
    # -----------------------------------------------------------------------
    addSd_prob_moaas_le1 <- 0.05
    label("Additive residual error on the probability of MOAA/S <= 1; placeholder (unitless)")
  })

  model({
    # Per-record propofol effect-site concentration (ug/mL) from the
    # canonical CEFFECT covariate column. max(., 0) guards the non-integer
    # Hill power against a user-supplied negative value.
    conc <- max(CEFFECT, 0)

    ce50_le4 <- exp(lec50_moaas_le4)
    ce50_le3 <- exp(lec50_moaas_le3)
    ce50_le2 <- exp(lec50_moaas_le2)
    ce50_le1 <- exp(lec50_moaas_le1)
    ce50_le0 <- exp(lec50_moaas_le0)

    # Cumulative probabilities P(MOAA/S <= n), Ki 2022 equation 1. A shared
    # Hill coefficient with monotone-increasing Ce50(n) keeps the cumulative
    # probabilities ordered prob_moaas_le0 <= ... <= prob_moaas_le4.
    conc_g <- conc^hill
    prob_moaas_le0 <- conc_g / (conc_g + ce50_le0^hill)
    prob_moaas_le1 <- conc_g / (conc_g + ce50_le1^hill)
    prob_moaas_le2 <- conc_g / (conc_g + ce50_le2^hill)
    prob_moaas_le3 <- conc_g / (conc_g + ce50_le3^hill)
    prob_moaas_le4 <- conc_g / (conc_g + ce50_le4^hill)

    # Category probabilities by subtraction (P(MOAA/S <= 5) = 1).
    prob_moaas0 <- prob_moaas_le0
    prob_moaas1 <- prob_moaas_le1 - prob_moaas_le0
    prob_moaas2 <- prob_moaas_le2 - prob_moaas_le1
    prob_moaas3 <- prob_moaas_le3 - prob_moaas_le2
    prob_moaas4 <- prob_moaas_le4 - prob_moaas_le3
    prob_moaas5 <- 1 - prob_moaas_le4

    # Expected MOAA/S score, a convenience summary of the six category
    # probabilities. Not a quantity the source paper reports.
    moaas_expected <- 0 * prob_moaas0 + 1 * prob_moaas1 + 2 * prob_moaas2 +
      3 * prob_moaas3 + 4 * prob_moaas4 + 5 * prob_moaas5

    # Observed output: the probability of loss of consciousness, MOAA/S <= 1,
    # the paper's target effect. Placeholder residual; see the ini() comment.
    prob_moaas_le1 ~ add(addSd_prob_moaas_le1)
  })
}
