Niehus_2020_esbl <- function() {
  description <- "Within-host antimicrobial-resistance dynamics (no PK). Deterministic skeleton of the Bayesian hidden-state model of Niehus 2020 for the gut carriage of the blaCTX-M extended-spectrum beta-lactamase (ESBL) resistance gene, fit to qPCR time series from 133 ESBL-positive hospital inpatients (Italy, Serbia, Romania). Two log10-abundance states follow a random walk with drift: total bacterial load (16S rRNA copy number) and the relative resistance blaCTX-M/16S; their product is the absolute blaCTX-M copy number. Each of ten antibiotic treatments (by drug and route) adds a constant daily multiplicative effect to one or both states while it is given (entered as binary daily covariate indicators), quantifying positive (cefuroxime, ceftriaxone) or negative (meropenem, piperacillin-tazobactam, oral ciprofloxacin) selection for blaCTX-M. The packaged model keeps the fitted antibiotic effects and drops the Markov process noise, so it is the typical-value trajectory, not the stochastic carriage-duration simulation of the paper."
  reference <- paste(
    "Niehus R, van Kleef E, Mo Y, Turlej-Rogacka A, Lammens C, Carmeli Y,",
    "Goossens H, Tacconelli E, Carevic B, Preotescu L, Malhotra-Kumar S,",
    "Cooper BS. (2020). Quantifying antibiotic impact on within-patient",
    "dynamics of extended-spectrum beta-lactamase resistance. eLife 9:e49206.",
    "doi:10.7554/eLife.49206. Model code and data:",
    "datadryad.org/doi:10.5061/dryad.8vf034t.",
    sep = " "
  )
  vignette <- "Niehus_2020_esbl"

  # The two log10-abundance random-walk states have no canonical compartment
  # analogue: `log16s` is log10 of the 16S rRNA copy number (total bacterial
  # load), `logratio` is log10 of the blaCTX-M / 16S ratio (relative
  # resistance). Their sum is log10 of the blaCTX-M copy number.
  paper_specific_compartments <- c("log16s", "logratio")
  # Daily log10-scale drift and per-antibiotic effects on load and on relative
  # resistance; population baselines; the detection threshold. None maps to a
  # canonical PK stem (this is not a PK model).
  paper_specific_parameters <- c(
    "drift_load",
    "drift_relres",
    "base_load",
    "base_relres",
    "ext_threshold",
    "eff_amc_load",
    "eff_amc_relres",
    "eff_ptz_load",
    "eff_ptz_relres",
    "eff_cxm_load",
    "eff_cxm_relres",
    "eff_cro_load",
    "eff_cro_relres",
    "eff_mem_load",
    "eff_mem_relres",
    "eff_ipm_load",
    "eff_ipm_relres",
    "eff_cipiv_load",
    "eff_cipiv_relres",
    "eff_cipor_load",
    "eff_cipor_relres",
    "eff_amk_load",
    "eff_amk_relres",
    "eff_mtz_load",
    "eff_mtz_relres"
  )

  dosing <- "log16s"

  units <- list(
    time = "day",
    dosing = "not applicable (antibiotic exposure enters as daily binary covariate indicators, not as dose records)",
    concentration = "gene copy number (blaCTX-M and 16S rRNA); states are log10 copy number; drift and antibiotic effects are log10 copy-number change per day; relative resistance and selection effects are unitless"
  )

  covariateData <- list(
    CONMED_AMOXICILLIN_CLAVULANATE = list(
      description = "1 = patient receiving intravenous amoxicillin-clavulanic acid on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving amoxicillin-clavulanic acid)",
      notes = "Daily treatment indicator; the effect acts only on days the antibiotic is given (Niehus 2020 Eq. 4, indicator y_z,t). n = 6 treated patients.",
      source_name = "CONMED_AMOXICILLIN_CLAVULANATE"
    ),
    CONMED_PIPERACILLIN_TAZOBACTAM = list(
      description = "1 = patient receiving intravenous piperacillin-tazobactam on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving piperacillin-tazobactam)",
      notes = "Daily treatment indicator. n = 7 treated patients.",
      source_name = "CONMED_PIPERACILLIN_TAZOBACTAM"
    ),
    CONMED_CEFUROXIME = list(
      description = "1 = patient receiving intravenous cefuroxime on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving cefuroxime)",
      notes = "Daily treatment indicator. Strongest positive selection for blaCTX-M. n = 12 treated patients.",
      source_name = "CONMED_CEFUROXIME"
    ),
    CONMED_CEFTRIAXONE = list(
      description = "1 = patient receiving intravenous ceftriaxone on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving ceftriaxone)",
      notes = "Daily treatment indicator. Positive selection for blaCTX-M. n = 64 treated patients (the most used antibiotic).",
      source_name = "CONMED_CEFTRIAXONE"
    ),
    CONMED_MEROPENEM = list(
      description = "1 = patient receiving intravenous meropenem on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving meropenem)",
      notes = "Daily treatment indicator. Negative selection for blaCTX-M. n = 10 treated patients.",
      source_name = "CONMED_MEROPENEM"
    ),
    CONMED_IMIPENEM = list(
      description = "1 = patient receiving intravenous imipenem on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving imipenem)",
      notes = "Daily treatment indicator. Effect on blaCTX-M similar to meropenem (Niehus 2020 Results). n = 5 treated patients.",
      source_name = "CONMED_IMIPENEM"
    ),
    CONMED_CIPROFLOXACIN_IV = list(
      description = "1 = patient receiving intravenous ciprofloxacin on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving intravenous ciprofloxacin)",
      notes = "Daily treatment indicator. Near-zero effect, in contrast to oral ciprofloxacin (Niehus 2020 Results). n = 21 treated patients.",
      source_name = "CONMED_CIPROFLOXACIN_IV"
    ),
    CONMED_CIPROFLOXACIN_OR = list(
      description = "1 = patient receiving oral ciprofloxacin on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving oral ciprofloxacin)",
      notes = "Daily treatment indicator. Negative selection for blaCTX-M; route-distinct from intravenous ciprofloxacin. n = 14 treated patients.",
      source_name = "CONMED_CIPROFLOXACIN_OR"
    ),
    CONMED_AMIKACIN = list(
      description = "1 = patient receiving intravenous amikacin on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving amikacin)",
      notes = "Daily treatment indicator. No clear effect on blaCTX-M (Niehus 2020 Results). n = 9 treated patients.",
      source_name = "CONMED_AMIKACIN"
    ),
    CONMED_METRONIDAZOLE = list(
      description = "1 = patient receiving intravenous metronidazole on this day, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving metronidazole)",
      notes = "Daily treatment indicator. No clear effect on blaCTX-M (Niehus 2020 Results). n = 12 treated patients.",
      source_name = "CONMED_METRONIDAZOLE"
    )
  )

  compartmentData <- list(
    log16s = list(
      analyte = "16S rRNA gene abundance (total bacterial load), as log10 copy number",
      units = "log10 copy number",
      specimen = "faeces",
      verified = TRUE
    ),
    logratio = list(
      analyte = "blaCTX-M / 16S rRNA ratio (relative resistance), as log10 of the ratio",
      units = "log10 (ratio)",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 133,
    n_studies = 1,
    age_range = "23-88 years (median 59)",
    sex_female_pct = 46,
    disease_state = "Adult medical and surgical inpatients who were rectal-swab carriers of ESBL-producing Enterobacteriaceae at admission; 833 rectal swabs, 3361 qPCR measurements, median 5 swabs/patient.",
    dose_range = "Not applicable (antibiotic treatment recorded as type, route and duration; no doses modelled).",
    regions = "Three hospitals in Serbia, Italy and Romania (SATURN consortium, NCT01208519), January 2011 to December 2012.",
    notes = "Observational prospective cohort. 86% of patients received antibiotics; the model fit the ten antibiotic-by-route treatments that occurred in five or more patients. Outcomes are gut abundances of the blaCTX-M ESBL gene family and of 16S rRNA, measured by singleplex qPCR. Bayesian fit in Stan (4 chains, 80,000 draws); no between-subject random effects beyond the model's Markov process noise, which the packaged typical-value model drops."
  )

  ini({
    # ---- Population baseline abundances (Figure 2: per-patient posterior means, log10 copy number) ----
    base_load <- 4.2; label("Baseline log10 16S rRNA copy number at t=0 (unitless)") # Figure 2, 16S panel: per-patient means cluster near 4.2 on the log10 copy-number scale
    base_relres <- -1.9; label("Baseline log10 blaCTX-M/16S ratio at t=0 (unitless)") # Figure 2: blaCTX-M mean ~2.3 minus 16S mean ~4.2 = -1.9 on log10 scale

    # ---- Neutral (no-treatment) daily drift, log10 per day ----
    # 16S load has no net neutral drift: total bacterial load sits at carrying
    # capacity and fluctuates around a stable per-patient mean (Figure 2), a
    # zero-drift random walk. The 16S and ratio drifts are not separately
    # identifiable from the untreated blaCTX-M decline, so the load drift is
    # held at 0 and the whole untreated decline is carried by the ratio.
    drift_load <- fixed(0); label("Neutral daily drift of log10 16S load (1/day)") # Eq. 4 term a for b=16S; 16S held at carrying capacity (see vignette Assumptions)
    # Ratio neutral drift back-solved so the untreated blaCTX-M trajectory
    # reaches the detection threshold (0.25 copies, log10 = -0.602) from the
    # baseline (2.3) in 30 days, the median ESBL carriage duration the authors
    # calibrated to (Arcilla 2017): (-0.602 - 2.3) / 30 = -0.0967 log10/day.
    drift_relres <- -0.0967; label("Neutral daily drift of log10 blaCTX-M/16S ratio (1/day)") # Eq. 4 term a for b=ratio; back-solved from the 30-day untreated-extinction calibration (see vignette Assumptions)

    # ---- Detection threshold ----
    ext_threshold <- fixed(0.25); label("blaCTX-M detection threshold (count)") # Methods 'Dynamic within-host model': '0.25 blaCTX-M copy numbers' chosen to match a 30-day median carriage

    # ---- Daily antibiotic effects, log10 per day (Figure 4; Results text) ----
    # For each drug: effect on 16S load (eff_*_load) and on the blaCTX-M/16S
    # ratio (eff_*_relres). The effect on absolute blaCTX-M is their sum. Values
    # are log10(1 + percent/100). Text gives exact percentages for five drugs;
    # the rest are read from Figure 4 and carry wide credible intervals
    # spanning zero.
    eff_amc_load <- -0.01323; label("Amoxicillin-clavulanate daily effect on log10 16S load (1/day)") # Figure 4, 16S ~ -3% (no clear effect; 95% HPDI spans 0)
    eff_amc_relres <- 0.02183; label("Amoxicillin-clavulanate daily effect on log10 blaCTX-M/16S (1/day)") # Figure 4: blaCTX-M ~ +2%, 16S ~ -3% -> ratio +5%
    eff_ptz_load <- -0.01323; label("Piperacillin-tazobactam daily effect on log10 16S load (1/day)") # Results: 16S -3% [-8%, 1%]
    eff_ptz_relres <- -0.02228; label("Piperacillin-tazobactam daily effect on log10 blaCTX-M/16S (1/day)") # Results: relative resistance -5% [-14%, 5%]
    eff_cxm_load <- 0.02588; label("Cefuroxime daily effect on log10 16S load (1/day)") # Results: blaCTX-M +21%, relative +14% -> 16S +6%
    eff_cxm_relres <- 0.05690; label("Cefuroxime daily effect on log10 blaCTX-M/16S (1/day)") # Results: relative resistance +14% [-1%, 30%]
    eff_cro_load <- -0.00393; label("Ceftriaxone daily effect on log10 16S load (1/day)") # Results: blaCTX-M +10%, relative +11% -> 16S -1%
    eff_cro_relres <- 0.04532; label("Ceftriaxone daily effect on log10 blaCTX-M/16S (1/day)") # Results: relative resistance +11% [5%, 17%]
    eff_mem_load <- -0.01323; label("Meropenem daily effect on log10 16S load (1/day)") # Results: 16S -3% [-7%, 1%]
    eff_mem_relres <- -0.02228; label("Meropenem daily effect on log10 blaCTX-M/16S (1/day)") # Results: relative resistance -5% [-14%, 4%]
    eff_ipm_load <- -0.00877; label("Imipenem daily effect on log10 16S load (1/day)") # Figure 4, 16S ~ -2%; Results 'similar to meropenem'
    eff_ipm_relres <- -0.02274; label("Imipenem daily effect on log10 blaCTX-M/16S (1/day)") # Figure 4: blaCTX-M ~ -7%, 16S ~ -2% -> ratio -5%
    eff_cipiv_load <- -0.00436; label("Intravenous ciprofloxacin daily effect on log10 16S load (1/day)") # Figure 4, 16S ~ -1% (near zero)
    eff_cipiv_relres <- -0.00441; label("Intravenous ciprofloxacin daily effect on log10 blaCTX-M/16S (1/day)") # Figure 4: blaCTX-M ~ -2%, 16S ~ -1% -> ratio -1%; Results 'near zero'
    eff_cipor_load <- -0.00436; label("Oral ciprofloxacin daily effect on log10 16S load (1/day)") # Results: 16S -1% [-6%, 3%]
    eff_cipor_relres <- -0.03152; label("Oral ciprofloxacin daily effect on log10 blaCTX-M/16S (1/day)") # Results: relative resistance -7% [-15%, 3%]
    eff_amk_load <- -0.01323; label("Amikacin daily effect on log10 16S load (1/day)") # Figure 4, 16S ~ -3% (no clear effect; 95% HPDI spans 0)
    eff_amk_relres <- 0.02607; label("Amikacin daily effect on log10 blaCTX-M/16S (1/day)") # Figure 4: blaCTX-M ~ +3%, 16S ~ -3% -> ratio +6%
    eff_mtz_load <- -0.01773; label("Metronidazole daily effect on log10 16S load (1/day)") # Figure 4, 16S ~ -4% (no clear effect; 95% HPDI spans 0)
    eff_mtz_relres <- 0.00896; label("Metronidazole daily effect on log10 blaCTX-M/16S (1/day)") # Figure 4: blaCTX-M ~ -2%, 16S ~ -4% -> ratio +2%
  })
  model({
    # Niehus 2020 Eq. 4: on the log10 scale the expected day-to-day change in
    # each abundance is a constant neutral drift plus the summed effects of the
    # antibiotics given that day. With daily-constant covariate indicators the
    # continuous integral over a day equals the paper's discrete daily step.

    # ---- 16S rRNA total bacterial load (log10 copy number) ----
    log16s(0) <- base_load
    d/dt(log16s) <- drift_load +
      eff_amc_load * CONMED_AMOXICILLIN_CLAVULANATE +
      eff_ptz_load * CONMED_PIPERACILLIN_TAZOBACTAM +
      eff_cxm_load * CONMED_CEFUROXIME +
      eff_cro_load * CONMED_CEFTRIAXONE +
      eff_mem_load * CONMED_MEROPENEM +
      eff_ipm_load * CONMED_IMIPENEM +
      eff_cipiv_load * CONMED_CIPROFLOXACIN_IV +
      eff_cipor_load * CONMED_CIPROFLOXACIN_OR +
      eff_amk_load * CONMED_AMIKACIN +
      eff_mtz_load * CONMED_METRONIDAZOLE

    # ---- blaCTX-M / 16S relative resistance (log10 of the ratio) ----
    logratio(0) <- base_relres
    d/dt(logratio) <- drift_relres +
      eff_amc_relres * CONMED_AMOXICILLIN_CLAVULANATE +
      eff_ptz_relres * CONMED_PIPERACILLIN_TAZOBACTAM +
      eff_cxm_relres * CONMED_CEFUROXIME +
      eff_cro_relres * CONMED_CEFTRIAXONE +
      eff_mem_relres * CONMED_MEROPENEM +
      eff_ipm_relres * CONMED_IMIPENEM +
      eff_cipiv_relres * CONMED_CIPROFLOXACIN_IV +
      eff_cipor_relres * CONMED_CIPROFLOXACIN_OR +
      eff_amk_relres * CONMED_AMIKACIN +
      eff_mtz_relres * CONMED_METRONIDAZOLE

    # ---- Outputs (real scale) ----
    # blaCTX-M copy number = 16S * ratio, i.e. log10 sum then exponentiate.
    log_ctxm <- log16s + logratio
    ctxm <- 10^(log_ctxm) # absolute blaCTX-M copy number
    bacterial_load <- 10^(log16s) # 16S rRNA copy number
    rel_resistance <- 10^(logratio) # blaCTX-M / 16S relative resistance
    # Positive while blaCTX-M is above the detection threshold, negative below
    # it (the carriage-duration endpoint crosses zero at extinction).
    log_detect_margin <- log_ctxm - log10(ext_threshold)
  })
}
