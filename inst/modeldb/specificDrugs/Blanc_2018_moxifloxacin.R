Blanc_2018_moxifloxacin <- function() {
  description <- paste0(
    "Preclinical (rabbit). Tissue drug-distribution covariate model for ",
    "moxifloxacin (MXF) abundance within tuberculosis lung lesions, from ",
    "Blanc 2018 (eLife). There is no PK axis (no time, dose or ODE): the ",
    "response is the relative MALDI mass-spectrometry-imaging signal of MXF ",
    "(drug ion counts / internal-standard ion counts) in regions of interest ",
    "(ROIs) of a single necrotic granuloma from an M. tuberculosis-infected ",
    "New Zealand White rabbit given a single 100 mg/kg oral dose. A NONMEM ",
    "nonlinear mixed-effects model explains the typical ROI abundance as a ",
    "baseline times multiplicative covariate effects: an exponential term in ",
    "the ROI histiocyte (macrophage) area fraction (centred at 0.35), an ",
    "exponential term in the relative distance of the ROI across the cellular ",
    "rim (centred at 0.65, a vascular-efficiency surrogate), and a four-level ",
    "categorical necrosis effect. Between-ROI variability is a log-normal eta ",
    "on the baseline; within-ROI variability is a proportional residual. ",
    "Fitted with NONMEM FOCE-I on 5053 pixel observations across 35 ROIs."
  )
  reference <- paste(
    "Blanc L, Daudelin IB, Podell BK, Chen PY, Zimmerman M, Martinot AJ,",
    "Savic RM, Prideaux B, Dartois V.",
    "High-resolution mapping of fluoroquinolones in TB rabbit lesions reveals",
    "specific distribution in immune cell types.",
    "Elife. 2018 Nov 13;7:e41115. doi:10.7554/eLife.41115."
  )
  vignette <- "Blanc_2018_moxifloxacin"
  units <- list(
    time = "n/a (no time axis; spatial tissue-distribution model)",
    dosing = "n/a (single 100 mg/kg oral MXF dose given to the rabbit; not a model input)",
    concentration = paste0(
      "abund (relative MXF MALDI-MSI abundance: drug ion counts / ",
      "internal-standard ion counts, per ROI)"
    )
  )

  covariateData <- list(
    FRAC_HISTIOCYTE = list(
      description = paste0(
        "ROI area fraction (0-1) of histiocytes (macrophages and foamy ",
        "macrophages), pathologist-scored on the co-registered H&E section. ",
        "Positive driver of MXF abundance; centred at 0.35 in the model."
      ),
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Centring value 0.35 (Figure 4 / Methods equation). ROI area fraction ",
        "from tissue histology of a single lesion section, not a whole-organ ",
        "or dissociated-cell fraction. Source column HIS."
      ),
      source_name = "HIS"
    ),
    DIST_RATIO_LESION = list(
      description = paste0(
        "Relative distance (0-1) of the ROI across the granuloma cellular rim: ",
        "0 at the OUTER granuloma edge (best vascularised), increasing inward ",
        "to 1 at the cellular/caseum interface (least vascularised). A ",
        "vascular-efficiency surrogate; centred at 0.65 in the model."
      ),
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Centring value 0.65 (Figure 4 / Methods equation). Negative effect ",
        "coefficient: abundance falls as the ROI lies deeper toward the ",
        "caseum. Source column RAT (Figure 3-figure supplement 3, d = a / b)."
      ),
      source_name = "RAT"
    ),
    FRAC_NECROSIS = list(
      description = paste0(
        "ROI area fraction (0-1) of necrotic (caseous) tissue, ",
        "pathologist-scored on the co-registered H&E section. Enters as a ",
        "four-level categorical effect (none / low / medium / high) derived ",
        "from the fraction by thresholds in model()."
      ),
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Category boundaries from the source Methods: no necrosis (0), low ",
        "(0 < f <= 0.05), medium (0.05 < f < 0.9), high (f >= 0.9). Source ",
        "column NEC (discrete representative fractions 0, 0.05, 0.3, 0.5, ",
        "0.75, 0.8, 0.9, 0.95, 1 in the training data)."
      ),
      source_name = "NEC"
    )
  )

  # Screened in the Blanc 2018 covariate search but NOT retained in the final
  # model (no significant association with MXF abundance). Registered and
  # documented here so the covariate screen stays part of the replicable fit;
  # not referenced in model().
  covariatesDataExcluded <- list(
    FRAC_LYMPHOCYTE = list(
      description = "ROI area fraction (0-1) of lymphocytes and plasma cells, pathologist-scored on H&E.",
      units = "(fraction)",
      type = "continuous",
      notes = "Screened (Spearman rho = 0.124, ns) but not retained in the final model. Source column LYM.",
      source_name = "LYM"
    ),
    FRAC_NEUTROPHIL = list(
      description = "ROI area fraction (0-1) of neutrophils, pathologist-scored on H&E.",
      units = "(fraction)",
      type = "continuous",
      notes = "Screened (Spearman rho = -0.051, ns) but not retained in the final model. Source column NEU.",
      source_name = "NEU"
    ),
    FRAC_EPITHELIAL = list(
      description = "ROI area fraction (0-1) of epithelial / stromal cells, pathologist-scored on H&E.",
      units = "(fraction)",
      type = "continuous",
      notes = "Screened (Spearman rho = 0.273, ns) but not retained in the final model. Source column EPI.",
      source_name = "EPI"
    )
  )

  # labund is the paper's bespoke log-baseline abundance parameter; it is not a
  # canonical PK structural name, so it is declared paper-specific (same escape
  # hatch Oniki_2018_nafld_risk uses for base_logit). The cov_* effect
  # parameters validate by the cov_ prefix pattern and need no declaration.
  paper_specific_parameters <- c("labund")

  population <- list(
    species = "rabbit (New Zealand White)",
    n_subjects = 1L,
    n_studies = 1L,
    n_observations = paste0(
      "5053 pixel observations across 35 ROIs of one necrotic granuloma ",
      "(48-429 pixels per ROI); below-LOQ pixels set to zero (Methods, ",
      "Nonlinear Mixed Effect Modeling)."
    ),
    age_range = NA_character_,
    weight_range = "2.2-2.6 kg at infection (Methods, Rabbit infection and drug administration)",
    sex_female_pct = 100,
    race_ethnicity = NA_character_,
    disease_state = paste0(
      "Active pulmonary tuberculosis; aerosol infection with M. tuberculosis ",
      "HN878, mature necrotic granulomas at 16-20 weeks post-infection."
    ),
    dose_range = paste0(
      "Single 100 mg/kg oral moxifloxacin dose by gavage; tissue resected ",
      "2-12 h post-dose (between peak plasma and end of distribution phase)."
    ),
    regions = "preclinical study, USA",
    notes = paste0(
      "MALDI mass-spectrometry imaging of MXF [M + K]+ normalised to a ",
      "deuterated internal standard, co-registered with H&E histology of the ",
      "same section; ROIs scored for cellular composition by a blinded ",
      "veterinary pathologist. The modelled response is a relative imaging ",
      "signal, not an absolute tissue concentration."
    )
  )

  ini({
    # ================================================================
    # Final parameter estimates are from Blanc 2018 Supplementary file
    # 1B ('Full model', full dataset); the NONMEM control stream in
    # supplement 3 carries INITIAL values (and disagrees on the
    # necrosis thetas), so the final table is authoritative. The fit
    # is FOCE-I (METHOD=1 INTER) on 5053 pixel observations. The
    # response 'abund' is a relative MALDI imaging signal.
    # ================================================================

    # ----- Typical baseline abundance (log-transformed) -----
    # NONMEM: TVS0 = THETA(1); S0 = TVS0 * S0COV * EXP(ETA1). THETA(1)
    # final = 0.0104 (RSE 4%). Log-transformed here so the between-ROI
    # EXP(ETA1) term is a log-normal eta on this baseline.
    labund <- log(0.0104) ; label("Log typical baseline MXF abundance at the covariate reference (unitless)") # Suppl file 1B Theta1 = 0.0104 (4%); abundance is a dimensionless ion/internal-standard ratio

    # ----- Covariate effects on abundance (cov_ prefix) -----
    # Exponential (log-linear) effect of ROI histiocyte fraction,
    # centred at 0.35: S0HIS = exp(cov_histiocyte_abund * (HIS - 0.35)).
    cov_histiocyte_abund <- 0.8886 ; label("Exponential coefficient of ROI histiocyte fraction on abundance, centred at 0.35 (unitless)") # Suppl file 1B '% Histiocytes' = 0.8886 (12.2%)

    # Exponential effect of relative distance across the rim, centred at
    # 0.65: S0RAT = exp(cov_dist_ratio_abund * (RAT - 0.65)). Negative:
    # abundance falls toward the caseum.
    cov_dist_ratio_abund <- -0.9864 ; label("Exponential coefficient of ROI relative distance on abundance, centred at 0.65 (unitless)") # Suppl file 1B 'Distance Ratio' = -0.9864 (9%)

    # Four-level categorical necrosis effect, entered as (1 + coef).
    # Reference = no necrosis (coef 0).
    cov_necrosis_low_abund <- 0.0722 ; label("Multiplicative (1 + coef) necrosis effect on abundance, low category (0 < f <= 0.05) (unitless)") # Suppl file 1B necrosis <=0.05 = 0.0722 (94%)
    cov_necrosis_med_abund <- 0.2232 ; label("Multiplicative (1 + coef) necrosis effect on abundance, medium category (0.05 < f < 0.9) (unitless)") # Suppl file 1B necrosis 0.05-0.9 = 0.2232 (54%)
    cov_necrosis_high_abund <- 0.2965 ; label("Multiplicative (1 + coef) necrosis effect on abundance, high category (f >= 0.9) (unitless)") # Suppl file 1B necrosis >=0.9 = 0.2965 (82%)

    # ----- Between-ROI variability (log-normal eta on the baseline) -----
    # Reported as 18.9% (RSE 15%). For a log-normal CV, omega^2 =
    # log(1 + 0.189^2) = 0.0351.
    etalabund ~ 0.0351 # Suppl file 1B between-ROI variability 18.9% (15%); omega^2 = log(1 + 0.189^2)

    # ----- Within-ROI variability (proportional residual) -----
    # NONMEM: W = THETA(2); Y = IPRED * (1 + W * EPS1), SIGMA 1 FIX.
    # THETA(2) final = 0.494 -> proportional SD 49.4%.
    propSd <- 0.494 ; label("Within-ROI proportional residual SD (fraction)") # Suppl file 1B within-ROI variability 49.4% (8%)
  })

  model({
    # ----- Histiocyte and distance exponential effects -----
    s0his <- exp(cov_histiocyte_abund * (FRAC_HISTIOCYTE - 0.35))
    s0rat <- exp(cov_dist_ratio_abund * (DIST_RATIO_LESION - 0.65))

    # ----- Four-level categorical necrosis effect -----
    # Thresholds from the source Methods category definitions
    # (no / <5% / 5-90% / >=90%). The continuous-threshold form
    # reproduces the control stream's discrete per-value mapping and
    # also covers intermediate fractions (e.g. 0.95 -> high). rxode2 has
    # no min()/max() in model(); category membership is expressed with
    # sign-based selectors (Oniki 2018 pattern). Reference (no necrosis)
    # contributes 0.
    nec_low <- (FRAC_NECROSIS > 0) * (FRAC_NECROSIS <= 0.05)
    nec_med <- (FRAC_NECROSIS > 0.05) * (FRAC_NECROSIS < 0.9)
    nec_high <- (FRAC_NECROSIS >= 0.9)
    s0nec <- 1 +
      nec_low * cov_necrosis_low_abund +
      nec_med * cov_necrosis_med_abund +
      nec_high * cov_necrosis_high_abund

    # ----- Typical ROI abundance with between-ROI log-normal eta -----
    # NONMEM: S0 = TVS0 * S0COV * EXP(ETA1), S0COV = S0NEC * S0RAT * S0HIS.
    abund <- exp(labund + etalabund) * s0nec * s0rat * s0his

    # ----- Observation: relative MXF abundance, proportional residual -----
    abund ~ prop(propSd)
  })
}
