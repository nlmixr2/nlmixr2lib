Chon_2024_remimazolam_moaas <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid model of the cumulative probability of reaching",
    "each Modified Observer's Assessment of Alertness/Sedation (MOAA/S) level",
    "(MOAA/S <= 4, 3, 2 and 1) versus remimazolam effect-site concentration",
    "during stepwise effect-site target-controlled-infusion (TCI) induction",
    "in 50 ASA I-II adults undergoing minimally invasive surgery (Chon 2024).",
    "Four level-specific Ce50 values share one steepness coefficient; no",
    "inter-individual variability (naive pooled fit). The model has no PK",
    "component: the effect-site concentration is the time-varying covariate",
    "CEFFECT (in the source study predicted by the Schuttler 2020 remimazolam",
    "TCI model with ke0 = 0.27 /min). Each cumulative level is a Bernoulli",
    "observation, as in the source NONMEM likelihood.",
    sep = " "
  )
  reference <- paste(
    "Chon JY, Seo KH, Lee J, Lee S. (2024).",
    "Target-controlled infusion of remimazolam effect-site concentration for",
    "total intravenous anesthesia in patients undergoing minimal invasive",
    "surgeries. Frontiers in Medicine 11:1364357.",
    "doi:10.3389/fmed.2024.1364357. PMC11061366.",
    sep = " "
  )
  vignette <- "Chon_2024_remimazolam"
  units <- list(
    time = "min",
    dosing = "(not applicable; remimazolam effect-site concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (remimazolam effect-site concentration via CEFFECT); outputs are probabilities in 0-1"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying remimazolam effect-site concentration (ug/mL) driving the probability of each MOAA/S sedation level",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study this is the effect-site concentration predicted",
        "by the Asan pump TCI software programmed with the Schuttler 2020",
        "remimazolam PK/PD model and the MOAA/S blood-brain equilibration",
        "rate constant ke0 = 0.27 /min (Chon 2024 Methods 2.2). During",
        "induction the target Ce started at 0.25 ug/mL and was raised in",
        "0.05 ug/mL steps until MOAA/S <= 1; the MOAA/S was scored once the",
        "target was reached, so the fit treats each scored Ce as a",
        "steady-state effect-site concentration. Users supply CEFFECT from a",
        "TCI simulation or from a remimazolam PK model with an effect",
        "compartment."
      ),
      source_name = "Ce"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "22-75 years (median 50)",
    weight_range = "40.7-95.7 kg (median 64.53)",
    height_range = "150.7-182 cm (median 165.5)",
    bmi_range = "16.3-29.7 kg/m^2 (median 23.13); BMI > 30 excluded",
    sex_female_pct = 100 * 27 / 50,
    race_ethnicity = "Korean (single centre in Seoul; race not tabulated)",
    disease_state = paste(
      "ASA physical status I (n = 23) or II (n = 27) adults scheduled for",
      "minimally invasive surgery under 2 h under total intravenous",
      "anesthesia: laparoscopic cholecystectomy (30), hysteroscopy (8),",
      "transurethral resection of bladder or prostate tumour (7), other (5)."
    ),
    dose_range = paste(
      "Remimazolam effect-site TCI (Schuttler 2020 model, ke0 0.27 /min)",
      "starting at a target of 0.25 ug/mL, raised by 0.05 ug/mL per step to",
      "MOAA/S <= 1; total dose median 55.96 mg (32.2-82.0), mean infusion",
      "rate 0.87 mg/kg/h (0.51-1.74). Remifentanil 0.2-0.5 ug/kg/min was",
      "started only after MOAA/S 1, so the sedation model describes",
      "remimazolam alone."
    ),
    regions = "Korea (Yeouido St. Mary's Hospital, The Catholic University of Korea)",
    notes = paste(
      "Single-arm prospective trial (CRIS KCT0008210). 54 eligible, 4",
      "dropped for a pump-software connection error, 50 analysed (Chon 2024",
      "Table 1). Fit in NONMEM 7.4 with LIKELIHOOD LAPLACE METHOD =",
      "conditional; 2000 non-parametric bootstrap replicates."
    )
  )

  ini({
    # Chon 2024 Table 2 (final sedation model; 'No interindividual random
    # variability was assumed'). Ce50 values are effect-site concentrations
    # in ug/mL.
    lec50_moaas_le4 <- log(0.302)
    label("Remimazolam Ce at 50% probability of MOAA/S <= 4 (ug/mL)") # Table 2: Ce50 MOAAS <= 4 = 0.302 (RSE 3.510%); bootstrap median 0.305 (0.29-0.318)
    lec50_moaas_le3 <- log(0.397)
    label("Remimazolam Ce at 50% probability of MOAA/S <= 3 (ug/mL)") # Table 2: Ce50 MOAAS <= 3 = 0.397 (RSE 3.123%); bootstrap median 0.402 (0.386-0.417)
    lec50_moaas_le2 <- log(0.483)
    label("Remimazolam Ce at 50% probability of MOAA/S <= 2 (ug/mL)") # Table 2: Ce50 MOAAS <= 2 = 0.483 (RSE 2.629%); bootstrap median 0.487 (0.471-0.503)
    lec50_moaas_le1 <- log(0.654)
    label("Remimazolam Ce at 50% probability of MOAA/S <= 1, loss of consciousness (ug/mL)") # Table 2: Ce50 MOAAS <= 1 = 0.654 (RSE 3.792%); bootstrap median 0.664 (0.634-0.692)
    hill <- 7.74
    label("Steepness coefficient gamma shared by the four MOAA/S levels (unitless)") # Table 2: gamma = 7.74 (RSE 10.271%); bootstrap median 7.72 (6.84-8.92)
  })

  model({
    # Effect-site remimazolam concentration (ug/mL) from the CEFFECT column.
    ce <- CEFFECT

    ec50_moaas_le4 <- exp(lec50_moaas_le4)
    ec50_moaas_le3 <- exp(lec50_moaas_le3)
    ec50_moaas_le2 <- exp(lec50_moaas_le2)
    ec50_moaas_le1 <- exp(lec50_moaas_le1)

    # Chon 2024 Methods 2.5:
    #   P(MOAA/S <= n) = Ce^gamma / (Ce^gamma + Ce50(MOAA/S <= n)^gamma).
    # The scale was titrated only to MOAA/S 1, so MOAA/S 0 and 1 are not
    # separated: the deepest level modelled is MOAA/S <= 1.
    prob_moaas_le4 <- ce^hill / (ce^hill + ec50_moaas_le4^hill)
    prob_moaas_le3 <- ce^hill / (ce^hill + ec50_moaas_le3^hill)
    prob_moaas_le2 <- ce^hill / (ce^hill + ec50_moaas_le2^hill)
    prob_moaas_le1 <- ce^hill / (ce^hill + ec50_moaas_le1^hill)

    # Probability of each individual level (Figure 3 right panel), by
    # differencing adjacent cumulative probabilities.
    prob_moaas5 <- 1 - prob_moaas_le4
    prob_moaas4 <- prob_moaas_le4 - prob_moaas_le3
    prob_moaas3 <- prob_moaas_le3 - prob_moaas_le2
    prob_moaas2 <- prob_moaas_le2 - prob_moaas_le1

    # Bernoulli observations, Chon 2024 Methods 2.5:
    #   Likelihood = R * P + (1 - R) * (1 - P),
    # with R = 1 when the scored MOAA/S is at or below level n.
    moaas_le4 ~ dbinom(1, prob_moaas_le4)
    moaas_le3 ~ dbinom(1, prob_moaas_le3)
    moaas_le2 ~ dbinom(1, prob_moaas_le2)
    moaas_le1 ~ dbinom(1, prob_moaas_le1)
  })
}
