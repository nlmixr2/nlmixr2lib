Irby_2025_elranatamab <- function() {
  description <- paste(
    "Two-part mixture model for the incidence and daily time course of",
    "any-grade cytokine release syndrome (CRS) over the first 22 days of",
    "SC or IV elranatamab (BCMA x CD3 bispecific antibody) in relapsed or",
    "refractory multiple myeloma (Irby 2025; 324 patients, four phase I/II",
    "studies). Part 1 (incidence) is a logistic regression for the",
    "probability that a patient has any CRS in the window, prob_crs, driven",
    "by log of the peak free elranatamab concentration up to the first CRS",
    "event (CMAX, ng/mL). Part 2 is a two-state (CRS-no 0 / CRS-yes 1)",
    "discrete-time Markov model with daily transitions, conditional on the",
    "CRS-yes subpopulation; its transition logits carry a simplified",
    "Bateman response function for 0 -> 1 and a tolerance function for",
    "1 -> 0, both with an individual change-point at the time of the first",
    "CRS event (T_FIRST_AE), and covariates Day-1 peak free elranatamab",
    "(CMAX_D1), premedication (CONMED_DEXAMETHASONE) and time-varying",
    "tocilizumab/siltuximab (CONMED_IL6RI). Outputs p00, p01, p10, p11 are",
    "the conditional one-day transition probabilities; the Markov chain is",
    "advanced outside the model (see the vignette). No PK and no ODE:",
    "exposures are data columns, derived in the source from the",
    "elranatamab target-binding PK model. No random effects.",
    sep = " "
  )
  reference <- paste(
    "Irby D, Hibma J, Elmeliegy M, Wang D, Vandendries E, Poels K,",
    "Shtylla B, Williams JH. A Novel Two-Part Mixture Model for the Incidence and Time",
    "Course of Cytokine Release Syndrome After Elranatamab Dosing in",
    "Multiple Myeloma Patients. Clin Pharmacol Ther. 2025;117(6):1687-1695.",
    "doi:10.1002/cpt.3533.",
    "Model code: Supplemental Methods M1 (NONMEM estimation) and M2",
    "(mrgsolve simulation, final estimates).",
    sep = " "
  )
  vignette <- "Irby_2025_elranatamab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the CMAX and CMAX_D1 covariate columns)",
    concentration = paste(
      "prob_crs (probability of any-grade CRS within 22 days, 0-1);",
      "p00, p01, p10, p11 (conditional one-day CRS state-transition",
      "probabilities in the CRS-yes subpopulation, 0-1)"
    )
  )

  covariateData <- list(
    CMAX = list(
      description = "Peak FREE elranatamab plasma concentration up to the first CRS event (Cmax,event).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) FREE (unbound) elranatamab. (b) Event-time window, single",
        "subject-specific value: the maximum concentration from the first",
        "dose up to the time of the first CRS event; for a patient with no",
        "CRS event, the maximum on the day after the main CRS-instigating",
        "dose of the cohort (Methods, Patients and data). (c) Predicted",
        "from individual parameters of the elranatamab semi-mechanistic",
        "target-binding PK model (packaged as Hibma_2026_elranatamab). Enters",
        "Part 1 only, as 1.82 * log(CMAX + 0.0001) (natural log; M1",
        "'$MIX'). Table S1: median 207.2 ng/mL overall (range 0.0148 to",
        "11292); 167.24, 155.4 and 495.8 ng/mL for the 4/20/76, 12/32/76",
        "and 44/0/76 mg regimens. In simulation it depends on the",
        "simulated first-event time, so Part 2 must be run first."
      ),
      source_name = "CMAXCRSFPK"
    ),
    CMAX_D1 = list(
      description = "Peak FREE elranatamab plasma concentration within the first 24 h after the first dose (Cmax,D1).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) FREE elranatamab. (b) Single first dose, 0-24 h window",
        "(Day 1), fixed per subject. (c) Predicted from individual",
        "parameters of the elranatamab target-binding PK model (packaged as",
        "Hibma_2026_elranatamab). Enters Part 2 only, normalised by 108.78",
        "ng/mL, the median in the CRS-yes subset (M1 comments), as power",
        "terms on the 0 -> 1 Bateman amplitude and the 1 -> 0 tolerance",
        "elimination time, and as an ADDITIVE power term (CMAX_D1 /",
        "108.78)^0.327 on the 1 -> 0 logit. Table S1 medians 57.72, 100.64",
        "and 442.52 ng/mL for the 4/20/76, 12/32/76 and 44/0/76 mg",
        "regimens; 10th / 90th percentiles of the analysis data 36 and 488",
        "ng/mL (Results). Not interchangeable with CMAX: the windows differ."
      ),
      source_name = "CMAX24F"
    ),
    CONMED_DEXAMETHASONE = list(
      description = "Premedication before the first elranatamab dose: 1 = premedication cocktail given, 0 = none.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Source column PREMED: a cocktail of dexamethasone, acetaminophen",
        "and diphenhydramine given before the first elranatamab dose",
        "(Table 1 footnote b); time-fixed per subject. The three agents are",
        "not separable in the data, so the effect is that of the cocktail;",
        "the paper's Results call it 'premedication with corticosteroids'.",
        "Use 76.9% (Table S1) overall; 100% in the 4/20/76 and 12/32/76 mg",
        "regimens and 44.2% in the 44/0/76 mg regimen. Multiplies the 0 ->",
        "1 Bateman amplitude by 0.695 and the 1 -> 0 tolerance elimination",
        "time by 0.699."
      ),
      source_name = "PREMED"
    ),
    CONMED_IL6RI = list(
      description = "Tocilizumab or siltuximab use, time-varying: 1 on records after the first administration, 0 before and in patients never given either.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Source TOCI, switched on when TIME > FTOCI (time of the first",
        "tocilizumab or siltuximab administration, M1 '$PRED'), so on a",
        "daily grid the effect starts the day after the first dose of",
        "either agent. Pools the IL-6 receptor antibody tocilizumab with",
        "the IL-6 ligand antibody siltuximab (IL-6 pathway blockade for CRS",
        "management). Never given prophylactically in these studies, so",
        "the effect is confounded with the CRS event. In the authors'",
        "simulation code (M2) it is switched on for a random fraction of",
        "CRS-yes patients one day after their first CRS event. Adds 0.753",
        "to the 1 -> 0 logit and multiplies the 0 -> 1 mean absorption",
        "time by 5.01."
      ),
      source_name = "TOCI (TIME > FTOCI)"
    ),
    T_FIRST_AE = list(
      description = "Time of the subject's first CRS event on the model time axis (days after the first dose).",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source FDV, the individual change-point of the Part 2 Bateman",
        "functions: TAE = 0 for time < FDV, time - FDV otherwise (Eq. 9).",
        "Fixed at the first event; for a subject who has not (yet) had CRS",
        "it is set beyond the 22-day horizon (the authors' simulation code",
        "uses 100). In simulation it is updated as the Markov chain is",
        "advanced, so every record after the first CRS day carries the",
        "same value."
      ),
      source_name = "FDV"
    )
  )

  covariatesDataExcluded <- list(
    SBCMA = list(
      description = "Baseline free soluble BCMA concentration",
      units = "ng/mL",
      type = "continuous",
      notes = "Screened in the incidence and Markov models (Table S1) and not retained."
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Screened (Table S1) and not retained."
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table S1) and not retained."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = Asian, 0 = non-Asian",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table S1, missing imputed to the mode) and not retained."
    ),
    EMD = list(
      description = "Extramedullary disease at baseline (investigator assessment)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Table S1, missing imputed to the mode) and not retained. Prior antibody-drug conjugate therapy, prior CAR-T therapy and penta-refractory status were likewise screened and not retained; a second-order Markov term and time-varying dexamethasone given to treat CRS were also tested and dropped (Supplement S3)."
    )
  )

  paper_specific_parameters <- c(
    "logit_tr_crs_nocrs",
    "dos_crs_nocrs",
    "ldos_nocrs_crs",
    "lmat_nocrs_crs",
    "lmet_nocrs_crs",
    "lmet_crs_nocrs",
    "logit_crs",
    "logit_tr_nocrs_crs"
  )

  population <- list(
    species = "human",
    n_subjects = 324L,
    n_studies = 4L,
    n_observations = "Daily CRS state records over the first 22 days; 203 patients (62.7%) had any-grade CRS (Results; Supplement S3)",
    age_range = "36-89 years (median 66; Table S1)",
    sex_female_pct = 48.1,
    race_ethnicity = "Asian 15.7%, non-Asian 68.8%, missing 15.4% (Table S1)",
    disease_state = "Relapsed or refractory multiple myeloma",
    dose_range = paste(
      "Non-priming IV 0.1-50 ug/kg QW and SC 80-1000 ug/kg QW; SC priming",
      "600 ug/kg D1 then 1000 ug/kg; 44 mg D1 then 76 mg QW; 12/32 mg",
      "D1/D4 then 76 mg QW (n = 183); 4/20 mg D1/D4 then 76 mg QW (n = 45)",
      "(Table 1)"
    ),
    regions = "Multinational (studies C1071001, C1071002, C1071003 MagnetisMM-3, C1071009)",
    premedication = "Dexamethasone + acetaminophen + diphenhydramine before the first dose in 76.9% (Table S1)",
    notes = paste(
      "CRS graded by ASTCT (CTCAE v4.03 for the IV cohort). Observed CRS",
      "incidence 60.0%, 57.4% and 88.4% for the 4/20/76, 12/32/76 and",
      "44/0/76 mg regimens, 62.7% overall. Tocilizumab/siltuximab given",
      "in 28.9%, 19.7% and 69.8% of these regimens. Median time to CRS",
      "onset 2 days (IQR 1-3). Incidence-model AUROC 0.873."
    )
  )

  ini({
    # Part 2, Markov model (CRS-yes subpopulation). Supplemental Methods M2
    # '$PARAM' prints the final estimates; MAT01 and the covariate effects
    # carry one more significant figure there than Table 2 (0.721 vs 0.72,
    # 0.161 vs 0.16, 0.327 vs 0.33, 0.753 vs 0.75, 0.699 vs 0.70, 0.695 vs
    # 0.69), and every M2 value rounds to its Table 2 entry.
    logit_tr_nocrs_crs <- -5.58; label("Baseline logit of the one-day 0 -> 1 (CRS onset) transition probability (unitless)") # Table 2 LGT01 = -5.58; M2 TVLGT01 = -5.58
    logit_tr_crs_nocrs <- -1.58; label("Baseline logit of the one-day 1 -> 0 (CRS resolution) transition probability (unitless)") # Table 2 LGT10 = -1.58; M2 TVLGT10 = -1.58
    lmet_nocrs_crs <- log(4.17); label("Mean elimination time of the 0 -> 1 response effect after the first CRS event (day)") # Table 2 MET01 = 4.17; M2 TVMET01 = 4.17
    lmet_crs_nocrs <- log(0.55); label("Mean elimination time of the 1 -> 0 tolerance effect after the first CRS event (day)") # Table 2 MET10 = 0.55; M2 TVMET10 = 0.55
    ldos_nocrs_crs <- log(7.4); label("Amplitude of the 0 -> 1 Bateman response effect on the logit, theta01 (unitless)") # Table 2 Theta01 = 7.40; M2 TVDOS01 = 7.4
    dos_crs_nocrs <- fixed(10); label("Amplitude of the 1 -> 0 tolerance effect, subtracted from the logit, theta10 (unitless)") # Table 2 Theta10 = 10.00 (fixed, CI 10.00-10.00); M1 '$THETA' 10 FIX; M2 TVDOS10 = 10
    lmat_nocrs_crs <- log(0.721); label("Mean absorption time of the 0 -> 1 response effect from the first dose (day)") # Table 2 MAT01 = 0.72; M2 TVMAT01 = 0.721

    cov_cmax_d1_dos_nocrs_crs <- 0.161; label("Power exponent of CMAX_D1/108.78 on the 0 -> 1 Bateman amplitude (unitless)") # Table 2 'Cmax,D1 on Theta01' = 0.16; M2 PCMAXF_DOS01 = 0.161
    cov_cmax_d1_logit_tr_crs_nocrs <- 0.327; label("Power exponent of CMAX_D1/108.78 in the additive term on the 1 -> 0 logit (unitless)") # Table 2 'Cmax,D1 on LGT10' = 0.33; M2 PCMAXF_LGT10 = 0.327
    cov_cmax_d1_met_crs_nocrs <- 0.3; label("Power exponent of CMAX_D1/108.78 on the 1 -> 0 tolerance elimination time (unitless)") # Table 2 'Cmax,D1 on MET10' = 0.30; M2 PCMAXF_MET10 = 0.3
    cov_il6ri_logit_tr_crs_nocrs <- 0.753; label("Shift of the 1 -> 0 logit with tocilizumab/siltuximab (unitless)") # Table 2 'TOCI on LGT10' = 0.75; M2 PTOCI_LGT10 = 0.753
    cov_il6ri_mat_nocrs_crs <- 5.01; label("Multiplicative factor on the 0 -> 1 mean absorption time with tocilizumab/siltuximab (unitless)") # Table 2 'TOCI on MAT01' = 5.01; M2 PTOCI_MAT01 = 5.01
    cov_dexamethasone_met_crs_nocrs <- 0.699; label("Multiplicative factor on the 1 -> 0 tolerance elimination time with premedication (unitless)") # Table 2 'PREMED on MET10' = 0.70; M2 PPREMED_MET10 = 0.699
    cov_dexamethasone_dos_nocrs_crs <- 0.695; label("Multiplicative factor on the 0 -> 1 Bateman amplitude with premedication (unitless)") # Table 2 'PREMED on Theta01' = 0.69; M2 PPREMED_DOS01 = 0.695

    # Part 1, incidence (mixture probability), M1 '$MIX'. M2 does not carry
    # these, so Table 2 is the only source of the final values.
    logit_crs <- -8.82; label("Logit of the probability of any-grade CRS at CMAX = 1 ng/mL (unitless)") # Table 2 PROB = -8.82
    cov_cmax_logit_crs <- 1.82; label("Change in the CRS-incidence logit per unit natural log of CMAX in ng/mL (unitless)") # Table 2 'Cmax,event on PROB' = 1.82 (OR 6.2)

    # No IIV ($OMEGA 0 FIX, M1) and no residual error (Bernoulli mixture /
    # Markov likelihood). The fixed additive SD lets rxode2 attach an error
    # model to the probability output; it is not a published quantity.
    addSd_prob_crs <- fixed(0.001); label("Placeholder additive residual SD on prob_crs; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Part 1: incidence (M1 '$MIX'; Eq. 1). The 0.0001 offset is in the
    # source code and keeps the log finite at CMAX = 0.
    logit_crs_i <- logit_crs + cov_cmax_logit_crs * log(CMAX + 0.0001)
    prob_crs <- expit(logit_crs_i)

    # Part 2: covariate-adjusted Markov parameters (M1 '$PRED', MIXNUM = 1).
    cmaxd1_rel <- CMAX_D1 / 108.78
    met_nocrs_crs <- exp(lmet_nocrs_crs)
    met_crs_nocrs <- exp(lmet_crs_nocrs) *
      cmaxd1_rel^cov_cmax_d1_met_crs_nocrs *
      cov_dexamethasone_met_crs_nocrs^CONMED_DEXAMETHASONE
    dos_nocrs_crs <- exp(ldos_nocrs_crs) *
      cmaxd1_rel^cov_cmax_d1_dos_nocrs_crs *
      cov_dexamethasone_dos_nocrs_crs^CONMED_DEXAMETHASONE
    mat_nocrs_crs <- exp(lmat_nocrs_crs) * cov_il6ri_mat_nocrs_crs^CONMED_IL6RI
    ke_nocrs_crs <- 1 / met_nocrs_crs
    ka_nocrs_crs <- 1 / mat_nocrs_crs
    ke_crs_nocrs <- 1 / met_crs_nocrs

    # Individual change-point (Eq. 9): time after the first CRS event.
    tae <- 0
    if (t >= T_FIRST_AE) {
      tae <- t - T_FIRST_AE
    }

    # Simplified Bateman response and tolerance functions (Eqs. 8 and 10).
    # The response rises from the first dose and decays only after the
    # first event; the tolerance term starts at dos10 and decays after it.
    teff_nocrs_crs <- dos_nocrs_crs * (exp(-ke_nocrs_crs * tae) - exp(-ka_nocrs_crs * t))
    teff_crs_nocrs <- dos_crs_nocrs * exp(-ke_crs_nocrs * tae)

    # Transition logits (Eqs. 2 and 5 as coded in M1). The CMAX_D1 term on
    # the 1 -> 0 logit is a power function ADDED to the logit, not a
    # coefficient times the covariate.
    lgt_nocrs_crs <- logit_tr_nocrs_crs + teff_nocrs_crs
    lgt_crs_nocrs <- logit_tr_crs_nocrs - teff_crs_nocrs + cmaxd1_rel^cov_cmax_d1_logit_tr_crs_nocrs + cov_il6ri_logit_tr_crs_nocrs * CONMED_IL6RI
    p01 <- expit(lgt_nocrs_crs)
    p10 <- expit(lgt_crs_nocrs)

    # Probability bounds of the source code ([1e-5, 0.99999]).
    if (p01 < 0.00001) {
      p01 <- 0.00001
    }
    if (p01 > 0.99999) {
      p01 <- 0.99999
    }
    if (p10 < 0.00001) {
      p10 <- 0.00001
    }
    if (p10 > 0.99999) {
      p10 <- 0.99999
    }
    p00 <- 1 - p01
    p11 <- 1 - p10

    prob_crs ~ add(addSd_prob_crs)
  })
}
