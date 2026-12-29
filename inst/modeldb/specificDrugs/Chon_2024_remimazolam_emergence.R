Chon_2024_remimazolam_emergence <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid models of the probability of recovery of",
    "responsiveness (ROR) and of endotracheal extubation versus falling",
    "remimazolam effect-site concentration during emergence from",
    "remimazolam-remifentanil total intravenous anesthesia in 50 ASA I-II",
    "adults undergoing minimally invasive surgery (Chon 2024). Each endpoint",
    "has its own Ce50 and steepness; no inter-individual variability (naive",
    "pooled fit). The model has no PK component: the effect-site",
    "concentration is the time-varying covariate CEFFECT (in the source",
    "study predicted by the Schuttler 2020 remimazolam TCI model with ke0 =",
    "0.27 /min). Each endpoint is a Bernoulli observation, as in the source",
    "NONMEM likelihood. The two steepness values are assigned as run, which",
    "is the reverse of the Table 3 row order (see the vignette).",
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
      description = "Time-varying remimazolam effect-site concentration (ug/mL) driving the probability of recovery of responsiveness and of extubation",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study this is the effect-site concentration predicted",
        "by the Asan pump TCI software programmed with the Schuttler 2020",
        "remimazolam PK/PD model and ke0 = 0.27 /min (Chon 2024 Methods",
        "2.2), recorded after the remimazolam and remifentanil infusions",
        "stopped at the end of surgery. Users supply CEFFECT from a TCI",
        "simulation or from a remimazolam PK model with an effect",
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
      "titrated to BIS 40-70 with remifentanil 0.2-0.5 ug/kg/min; target Ce",
      "cut by about 20-30% some 5 min before the end of surgery, then both",
      "infusions stopped. Total remimazolam dose median 55.96 mg",
      "(32.2-82.0); anesthesia duration median 60 min (40-95). Sugammadex",
      "2 mg/kg reversed rocuronium; flumazenil 0.2 mg was given to 2",
      "patients who had not woken within 15 min."
    ),
    regions = "Korea (Yeouido St. Mary's Hospital, The Catholic University of Korea)",
    notes = paste(
      "Single-arm prospective trial (CRIS KCT0008210). 50 patients analysed",
      "(Chon 2024 Table 1). ROR = response to verbal stimuli and mild",
      "shaking; extubation marks full recovery of spontaneous breathing.",
      "Fit in NONMEM 7.4 with LIKELIHOOD LAPLACE METHOD = conditional; 2000",
      "non-parametric bootstrap replicates."
    )
  )

  ini({
    # Chon 2024 Table 3 (final emergence models; 'No interindividual random
    # variability was assumed').
    lec50_ror <- log(0.368)
    label("Remimazolam Ce at 50% probability of recovery of responsiveness (ug/mL)") # Table 3: Ce50ROR = 0.368 (RSE 3.913%); bootstrap median 0.372 (0.353-0.39)
    lec50_extubation <- log(0.345)
    label("Remimazolam Ce at 50% probability of endotracheal extubation (ug/mL)") # Table 3: Ce50extubation = 0.345 (RSE 3.623%); bootstrap median 0.349 (0.332-0.364)
    # The steepness values below follow the model the authors ran, which is
    # the reverse of the Table 3 row order. Table 3 prints gamma = 5.67 under
    # Ce50ROR and 6.47 under Ce50extubation, but the paper's own Ce95ROR =
    # 0.232 and Ce95extubation = 0.204 ug/mL (Results; Figure 4 caption)
    # follow from 6.47 and 5.67 respectively (0.233 and 0.205; the printed
    # row order gives 0.219 and 0.219), and the Figure 4 curves refit to
    # 6.48 (ROR) and 5.67 (extubation). See the vignette.
    hill_ror <- 6.47
    label("Steepness coefficient gamma of the recovery-of-responsiveness curve (unitless)") # Table 3: gamma = 6.47 (RSE 12.241%), printed in the extubation row; assigned to ROR by the Ce95ROR = 0.232 ug/mL and Figure 4 checks
    hill_extubation <- 5.67
    label("Steepness coefficient gamma of the extubation curve (unitless)") # Table 3: gamma = 5.67 (RSE 12.998%), printed in the ROR row; assigned to extubation by the Ce95extubation = 0.204 ug/mL and Figure 4 checks
  })

  model({
    # Effect-site remimazolam concentration (ug/mL) from the CEFFECT column.
    ce <- CEFFECT

    ec50_ror <- exp(lec50_ror)
    ec50_extubation <- exp(lec50_extubation)

    # Chon 2024 Methods 2.5:
    #   P(ROR or extubation) = 1 - Ce^gamma / (Ce^gamma + Ce50^gamma),
    # which falls from 1 at Ce = 0 to 0 at high Ce.
    prob_ror <- 1 - ce^hill_ror / (ce^hill_ror + ec50_ror^hill_ror)
    prob_extubation <- 1 - ce^hill_extubation /
      (ce^hill_extubation + ec50_extubation^hill_extubation)

    # Bernoulli observations, Chon 2024 Methods 2.5:
    #   Likelihood = R * P + (1 - R) * (1 - P),
    # with R = 1 for recovery of responsiveness (or extubation) and R = 0
    # while unresponsive (or still intubated).
    ror ~ dbinom(1, prob_ror)
    extubation ~ dbinom(1, prob_extubation)
  })
}
