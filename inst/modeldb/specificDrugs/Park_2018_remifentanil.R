Park_2018_remifentanil <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax model for the probability of reaching an",
    "adequate sedation depth (Modified Observer's Assessment of",
    "Alertness/Sedation, MOAA/S, score of 3) versus remifentanil effect-site",
    "concentration (Ce, ng/mL) during plate removal of the maxilla under",
    "dexmedetomidine sedation in 18 ASA I-II adults aged 18-35 years",
    "(Park 2018). Remifentanil effect-site concentration was targeted by a",
    "Minto 1997 target-controlled-infusion (TCI) controller in a Dixon",
    "up-and-down crossover design (start 1.5 ng/mL, +/- 0.3 ng/mL steps); the",
    "paper fits only the downstream PD layer, so the model has no PK component",
    "(no dose, no ODE) and consumes the effect-site concentration as the",
    "time-varying covariate CEFFECT. The probability INCREASES with",
    "concentration: prob_sedation = Ce^gamma / (Ce50^gamma + Ce^gamma), with",
    "Ce50 = 1.28 ng/mL (50% probability) and Ce95 = 2.51 ng/mL (95%",
    "probability). The steepness gamma = 4.3723 is back-solved exactly from",
    "the two reported quantiles (gamma = ln(19) / ln(Ce95 / Ce50)); the paper",
    "does not print gamma directly. Inter-individual variability could not be",
    "estimated (one observation per subject; naive-pooled NONMEM Bernoulli",
    "LAPLACE likelihood), so the model carries no IIV and exposes the",
    "typical-value probability with a placeholder additive residual (see",
    "vignette Assumptions and deviations), following the Koo_2012_propofol.R",
    "precedent.",
    sep = " "
  )
  reference <- paste(
    "Park JH, Yoon JY, Kim EJ, Yoon JU, Choi BM, Ahn JH. (2018).",
    "Optimal effective-site concentration of remifentanil for sedation during",
    "plate removal of maxilla.",
    "Journal of Dental Anesthesia and Pain Medicine 18(5):295-300.",
    "doi:10.17245/jdapm.2018.18.5.295. PMC6218391.",
    sep = " "
  )
  vignette <- "Park_2018_remifentanil"
  units <- list(
    time = "min",
    dosing = "(not applicable; remifentanil effect-site concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ng/mL (remifentanil effect-site concentration via CEFFECT)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying remifentanil effect-site concentration (ng/mL) supplied as the PD driver of the sigmoid Emax probability of adequate sedation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "For this model the canonical effect-site PD driver CEFFECT carries",
        "the remifentanil effect-site concentration in ng/mL. In the source",
        "study, CEFFECT is the Ce targeted by the Minto 1997 remifentanil TCI",
        "controller (Orchestra Base Primea pump, Fresenius-Vial, France);",
        "infusion was started at a target of 1.5 ng/mL on the first patient",
        "and adjusted +/- 0.3 ng/mL for each subsequent patient by the Dixon",
        "up-and-down rule (Park 2018 Methods). The effect-site concentrations",
        "evaluated across the 18 patients ranged approximately 0.9-2.1 ng/mL",
        "(Park 2018 Results). For downstream simulations, users supply CEFFECT",
        "from a Minto-style TCI simulation, from a registered remifentanil",
        "PK + effect-site model (e.g. the remifentanil layer of",
        "modellib('Vellinga_2025_remimazolam')), or from observed plasma",
        "concentrations equilibrated with an effect-site rate constant."
      ),
      source_name = "Ce (Park 2018 Methods; the per-patient remifentanil effect-site concentration targeted by the Minto 1997 TCI controller, ng/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "18-35 years (eligibility); cohort mean +/- SD 23.7 +/- 4.25 years (Park 2018 Table 1)",
    weight_range = "cohort mean +/- SD 61.46 +/- 14.1 kg (Park 2018 Table 1)",
    height_range = "cohort mean +/- SD 168 +/- 7.43 cm (Park 2018 Table 1)",
    sex_female_pct = 100 * 8 / 18,
    disease_state = paste(
      "ASA physical status I-II adults scheduled for elective plate removal",
      "after orthognathic surgery (Le Fort I osteotomy and bilateral sagittal",
      "split osteotomy). Patients with cardiovascular, pulmonary, renal or",
      "hepatic disease were excluded (Park 2018 Materials and methods;",
      "ASA I/II = 17/1)."
    ),
    dose_range = paste(
      "Sedation with dexmedetomidine: loading dose 1.0 ug/kg over 10 min,",
      "then maintenance 0.7 ug/kg/h. Remifentanil co-administered by",
      "effect-site TCI (Minto 1997 model); the first patient's target",
      "effect-site concentration was 1.5 ng/mL, and each subsequent patient's",
      "target was raised by 0.3 ng/mL after a 'response' (MOAA/S = 3) or",
      "lowered by 0.3 ng/mL after 'no response' (MOAA/S 4-6), per the Dixon",
      "up-and-down method. No premedication."
    ),
    regions = "Korea (Pusan National University Dental Hospital, Yangsan)",
    notes = paste(
      "Single-centre prospective up-and-down crossover study (IRB",
      "PNUDH-2018-022). Sedation depth was assessed with the MOAA/S scale at",
      "the moment the surgeon removed the plate; a MOAA/S score of 3",
      "('responds only after mild prodding or shaking') was defined as a",
      "'response' (adequate sedation), and scores of 4/5/6 as 'no response'.",
      "The study ended after eight crossovers between consecutive response and",
      "no-response states; the eight crossover midpoints were averaged to",
      "estimate Ce50. Because only one effect-site concentration /",
      "observation was available per subject, inter-individual variability",
      "could not be estimated and a naive-pooled-data approach was used",
      "(NONMEM 7 level 4, 'LIKELIHOOD LAPLACE METHOD=conditional'). No",
      "complications (hypotension defined as MBP < 55 mmHg, bradycardia < 40",
      "beats/min, SpO2 < 90%, or respiratory distress) occurred. Sex 10 M / 8",
      "F; ASA I/II = 17/1."
    )
  )

  ini({
    # ==================================================================
    # Source: Park 2018 Results and Figure 1. The PD model is the sigmoid
    # Emax (logistic) relationship between the remifentanil effect-site
    # concentration (Ce) and the probability of reaching MOAA/S = 3:
    #     P(MOAA/S = 3) = Ce^gamma / (Ce50^gamma + Ce^gamma)
    # (Park 2018 Methods, equation image eq1, and Results text). The
    # probability increases from 0 at Ce = 0 to 1 as Ce -> infinity, with
    # P = 0.5 at Ce = Ce50.
    #
    # Park 2018 reports two quantiles of this curve (Results; Figure 1):
    #     Ce50 = 1.28 ng/mL (50% probability of MOAA/S = 3)
    #     Ce95 = 2.51 ng/mL (95% probability of MOAA/S = 3)
    # Ce50 is an estimated parameter. gamma is not printed directly, but it
    # is fixed exactly by the two quantiles: at Ce = Ce95,
    #     0.95 = Ce95^gamma / (Ce50^gamma + Ce95^gamma)
    #  => (Ce95 / Ce50)^gamma = 19
    #  => gamma = ln(19) / ln(Ce95 / Ce50)
    #           = ln(19) / ln(2.51 / 1.28) = 4.372349.
    # This is an exact algebraic back-solve from the two reported values,
    # not a digitisation or a fit; the vignette gates on the Ce95 identity
    # (the packaged curve reaches P = 0.95 at Ce = 2.51 ng/mL to < 1e-3).
    #
    # Both parameters are estimated typical values (naive-pooled NONMEM),
    # so neither is wrapped in fixed().
    # ==================================================================
    lce50 <- log(1.28)
    label("Log of remifentanil effect-site Ce50 for adequate sedation (ng/mL)")
    # Park 2018 Results / Figure 1: Ce50 = 1.28 ng/mL (50% probability of MOAA/S = 3).

    lgamma <- log(4.372349)
    label("Log of the Hill steepness gamma of the concentration-response relationship (unitless)")
    # Park 2018: back-solved from Ce50 = 1.28 and Ce95 = 2.51 ng/mL as gamma = ln(19) / ln(2.51 / 1.28) = 4.372349.

    # No between-subject variability: Park 2018 could not estimate IIV with
    # only one observation per subject and used a naive-pooled-data approach
    # (Methods, 'Statistics'). No eta is included.

    # Residual-error placeholder. Park 2018's likelihood is Bernoulli
    # (NONMEM 'LIKELIHOOD LAPLACE METHOD=conditional' on the binary MOAA/S =
    # 3 outcome; Methods). nlmixr2 / rxode2 do not natively express a
    # Bernoulli observation for a probability output in ini() / model(); the
    # Koo_2012_propofol.R precedent exposes the typical-value probability
    # with a placeholder additive residual the user can tune at fit time.
    # Following that precedent here. See vignette 'Assumptions and
    # deviations'.
    addSd_prob_sedation <- 0.05
    label("Placeholder additive residual error on the typical-value probability of adequate sedation; NOT from Park 2018 (unitless)")
  })

  model({
    # 1. Per-record remifentanil effect-site concentration (ng/mL) from the
    #    canonical CEFFECT covariate column.
    conc <- CEFFECT

    # 2. Structural parameters (naive-pooled typical values; no IIV).
    ce50 <- exp(lce50)
    gamma <- exp(lgamma)

    # 3. Sigmoid Emax (logistic) probability of adequate sedation, the
    #    INCREASING form exactly as printed in Park 2018 (equation image eq1):
    #        P(MOAA/S = 3) = Ce^gamma / (Ce50^gamma + Ce^gamma).
    #    P increases monotonically from 0 at Ce = 0 to 1 as Ce -> infinity,
    #    with P = 0.5 at Ce = Ce50. (Contrast Koo_2012_propofol.R, where high
    #    effect-site concentration SUPPRESSES the event and the Ce50 and Ce
    #    terms are swapped in the numerator.)
    prob_sedation <- conc^gamma / (ce50^gamma + conc^gamma)

    # 4. Observation. Placeholder additive residual on the typical-value
    #    probability; see ini() block comment and vignette 'Assumptions and
    #    deviations' for the deviation rationale relative to the source
    #    Bernoulli likelihood.
    prob_sedation ~ add(addSd_prob_sedation)
  })
}
