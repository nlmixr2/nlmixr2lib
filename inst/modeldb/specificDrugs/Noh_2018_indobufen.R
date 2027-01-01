Noh_2018_indobufen <- function() {
  description <- paste(
    "In vitro (human platelet-rich plasma). Population response-surface",
    "pharmacodynamic model of collagen-induced maximal platelet aggregation",
    "(MPA, %) for the S- and R-enantiomers of indobufen spiked alone or",
    "together into platelet-rich plasma from 24 healthy Korean men (Noh",
    "2018). The enantiomer concentrations are normalised to their potencies",
    "(U_S = C_S / C50_S, U_R = C_R / C50_R) and combined in the Minto",
    "response-surface form with a quadratic interaction on the normalised",
    "potency U50; the S:R interaction ISR was fixed to 0 in the final model,",
    "so the two enantiomers act additively in potency-normalised units.",
    "MPA follows an inhibitory sigmoid Imax model from the subject's",
    "drug-free baseline MPA (a per-subject covariate) down to the asymptotic",
    "aggregation Imax at saturating concentration. Exponential IIV on C50_S,",
    "C50_R, the Hill coefficient and Imax; additive residual error."
  )
  reference <- paste(
    "Noh Y-H, Lim H-S, Jung J-A, Song TH, Bae K-S. Prediction of the human",
    "in vivo antiplatelet effect of S- and R-indobufen using population",
    "pharmacodynamic modeling and simulation based on in vitro platelet",
    "aggregation test. Transl Clin Pharmacol. 2018;26(4):160-165.",
    "doi:10.12793/tcp.2018.26.4.160"
  )
  vignette <- "Noh_2018_indobufen"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; the S- and R-indobufen concentrations spiked into platelet-rich plasma enter as the CONC_INDOBUFEN_S_MGL and CONC_INDOBUFEN_R_MGL covariate columns)",
    concentration = "mg/L"
  )

  covariateData <- list(
    CONC_INDOBUFEN_S_MGL = list(
      description = paste(
        "S-indobufen concentration spiked into the platelet-rich plasma",
        "sample (mg/L). Static for the 5 min incubation and 10 min",
        "aggregation recording; 0 for samples without S-indobufen."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Noh 2018 Methods 'Pharmacodynamic plasma sample analyses': 0.25,",
        "1, 2, 4, 8, 16, 24, 32, 64 and 128 mg/L, alone or in randomly",
        "selected combination with R-indobufen; 366 of the 892 samples had",
        "no S-indobufen. For an in vivo projection supply the steady-state",
        "plasma concentration of S-indobufen, as the paper does (Figure 4)."
      ),
      source_name = "Sconc"
    ),
    CONC_INDOBUFEN_R_MGL = list(
      description = paste(
        "R-indobufen concentration spiked into the platelet-rich plasma",
        "sample (mg/L). Static for the incubation; 0 for samples without",
        "R-indobufen."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Noh 2018 Methods 'Pharmacodynamic plasma sample analyses': same",
        "concentration grid as S-indobufen; 364 of the 892 samples had no",
        "R-indobufen."
      ),
      source_name = "Rconc"
    ),
    PLATELET_AGGREGATION_BASE = list(
      description = paste(
        "Subject's drug-free baseline maximal platelet aggregation (%),",
        "measured by light-transmission aggregometry on the same",
        "platelet-rich plasma with collagen 2 ug/mL and no indobufen."
      ),
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Noh 2018 Methods 'Pharmacodynamic evaluation': 'Base represents",
        "baseline MPA measured in plasma with neither S- nor R-indobufen'",
        "and 'the baseline MPA measured without indobufen ... [was] used as",
        "they are'. Table 1 carries no Base estimate, so Base is the",
        "observed per-subject value. The paper's simulations (Figure 4)",
        "start every curve at about 90%, which the validation vignette uses",
        "as the typical value."
      ),
      source_name = "Base"
    )
  )

  paper_specific_parameters <- c(
    "lrmax_platelet_aggregation",
    "minto_int"
  )

  population <- list(
    species = "in vitro (human platelet-rich plasma)",
    n_subjects = 24L,
    n_studies = 1L,
    n_observations = 892L,
    age_range = "21-35 years",
    age_mean = "25.5 years (SD 3.2)",
    weight_mean = "70.0 kg (SD 6.4)",
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Healthy drug-free Korean male volunteers (plasma donors only; no",
      "drug was administered)."
    ),
    dose_range = paste(
      "No dosing. S- and R-indobufen were spiked into platelet-rich plasma",
      "at 0, 0.25, 1, 2, 4, 8, 16, 24, 32, 64 or 128 mg/L each, alone or in",
      "combination."
    ),
    regions = "South Korea (Asan Medical Center, Seoul)",
    notes = paste(
      "Noh 2018 Results 'Study population' (age, weight) and Methods",
      "'Subjects'. The printed weight range '56-69.5 kg' cannot hold a",
      "70.0 kg mean and is not reproduced. Collagen-induced (2 ug/mL)",
      "aggregation was read on a Chrono-Log 570VS four-channel aggregometer",
      "for up to 10 min; MPA is the maximal percentage change of light",
      "transmission against platelet-poor plasma. Age, body weight, height",
      "and platelet count were screened but none was retained."
    )
  )

  ini({
    # Noh 2018 Table 1, 'Estimate' column (NONMEM 7.2 FOCE-I).
    lec50_s_enant <- log(6.75)
    label("S-indobufen concentration at half-maximal inhibition, C50,S (mg/L)") # Table 1 'C50, S' = 6.75 (RSE 26.8%)
    lec50_r_enant <- log(48.7)
    label("R-indobufen concentration at half-maximal inhibition, C50,R (mg/L)") # Table 1 'C50, R' = 48.7 (RSE 3.6%)
    hill <- 2.54
    label("Hill coefficient of the sigmoid Imax model, gamma (unitless)") # Table 1 'gamma' = 2.54 (RSE 11.5%)
    lrmax_platelet_aggregation <- log(6.38)
    label("Maximal platelet aggregation reached at saturating indobufen, Imax (%)") # Table 1 'Imax' = 6.38 (RSE 28.8%); a level, E -> Imax as U -> infinity (equation image e002)
    minto_int <- fixed(0)
    label("S-R interaction coefficient on the normalised potency U50, ISR (unitless)") # Results 'Pharmacodynamic model': estimated -0.647 (SE 0.432), 95% CI included 0, fixed to 0 in the final model

    # IIV: Table 1 'Inter-individual variability (CV, %)'. Variance =
    # log(1 + CV^2). That reading, not omega = (CV/100)^2, reproduces the
    # Figure 4 95% prediction bands (see the vignette).
    etalec50_s_enant ~ 1.61024 # Table 1 'IIV of C50, S' = 200.1% CV; log(1 + 2.001^2)
    etalec50_r_enant ~ 0.00703122 # Table 1 'IIV of C50,R' = 8.4% CV; log(1 + 0.084^2)
    etahill ~ 0.188159 # Table 1 'IIV of gamma' = 45.5% CV; log(1 + 0.455^2)
    etalrmax_platelet_aggregation ~ 0.677148 # Table 1 'IIV of Imax' = 98.4% CV; log(1 + 0.984^2)

    addSd <- 12.10
    label("Additive residual error on maximal platelet aggregation (%)") # Table 1 'epsilon (additive)' = 12.10, footnote: represents the standard deviation
  })
  model({
    c50_s_enant <- exp(lec50_s_enant + etalec50_s_enant)
    c50_r_enant <- exp(lec50_r_enant + etalec50_r_enant)
    hill_i <- hill * exp(etahill)
    rmax_platelet_aggregation <- exp(lrmax_platelet_aggregation + etalrmax_platelet_aggregation)

    # Potency-normalised concentrations (Noh 2018 Methods: UR = Rconc/C50R,
    # US = Sconc/C50S) and their sum U, the total normalised dose of the
    # Minto response surface.
    u_s <- CONC_INDOBUFEN_S_MGL / c50_s_enant
    u_r <- CONC_INDOBUFEN_R_MGL / c50_r_enant
    u_total <- u_s + u_r

    # Fraction of U contributed by S-indobufen (the paper's printed UT,
    # Minto 2000 eq. 4); undefined and irrelevant when no drug is present.
    theta_s <- 0
    if (u_total > 0) {
      theta_s <- u_s / u_total
    }
    # Minto 2000 eq. 9 as printed by Noh 2018; equals 1 with ISR fixed to 0.
    u50 <- 1 - minto_int * theta_s + minto_int * theta_s^2

    # Inhibitory sigmoid Imax model (Noh 2018 equation image e002), falling
    # from the drug-free baseline to the plateau level Imax.
    platelet_aggregation <- PLATELET_AGGREGATION_BASE -
      (PLATELET_AGGREGATION_BASE - rmax_platelet_aggregation) *
        (u_total / u50)^hill_i / (1 + (u_total / u50)^hill_i)
    platelet_aggregation ~ add(addSd)
  })
}
