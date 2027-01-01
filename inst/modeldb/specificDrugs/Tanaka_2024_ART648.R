Tanaka_2024_ART648 <- function() {
  description <- paste(
    "Direct sigmoidal Imax exposure-response model of ex vivo whole-blood",
    "lipopolysaccharide (LPS)-induced TNF-alpha inhibition for ART-648",
    "(also known as TAK-648), an orally available selective",
    "phosphodiesterase 4 (PDE4) inhibitor, in healthy Japanese adults",
    "(phase I single rising dose study, UMIN000034454, Tanaka 2024).",
    "Placebo-adjusted percent inhibition of LPS-induced TNF-alpha",
    "production is modelled as I0 + Imax * C^gamma / (IC50^gamma + C^gamma)",
    "with I0 fixed to 0, Imax = 99.05%, IC50 = 8.33 ng/mL, and Hill",
    "coefficient gamma = 3.18, fitted by Bayesian estimation in rstanemax",
    "and driven by plasma ART-648 concentration supplied as the covariate",
    "CEFFECT (ng/mL). Typical-value PD-only model: no inter-individual",
    "variability or residual-error magnitude is reported in the source,",
    "and no ART-648 PK model is packaged here because Tanaka 2024",
    "analysed the current study's PK non-compartmentally (Table 2) and",
    "did not publish the parameter values of the prior-study (NCT02684396)",
    "two-compartment NONMEM model used only for pre-study dose-selection",
    "simulations (Figure 2b). Users must supply their own plasma ART-648",
    "concentration trajectory in CEFFECT.",
    sep = " "
  )

  reference <- paste(
    "Tanaka A, Nagabukuro H, Kuniyeda K, Ando H, Higashi T, Wakuda H,",
    "Otani N, Kudo H, Kuranari M, Furuie H, Uemura N.",
    "Safety, pharmacokinetics, and pharmacodynamics of ART-648, a PDE4",
    "inhibitor in healthy subjects: A randomized, placebo-controlled phase I",
    "study. Clin Transl Sci. 2024;17(10):e70024. doi:10.1111/cts.70024.",
    sep = " "
  )

  vignette <- "Tanaka_2024_ART648"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external ART-648 plasma-concentration covariate)",
    concentration = paste(
      "(observation tnfaInhibition is the placebo-adjusted percent inhibition",
      "of ex vivo LPS-induced TNF-alpha production in %; driving covariate",
      "CEFFECT is the plasma ART-648 concentration in ng/mL)"
    )
  )

  covariateData <- list(
    CEFFECT = list(
      description = paste(
        "Instantaneous plasma ART-648 concentration at the time of each ex vivo",
        "whole-blood PD observation, supplied as a time-varying covariate from",
        "observed plasma samples or an upstream PK source."
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the direct sigmoidal Imax expression",
        "tnfaInhibition = e0 + imax * CEFFECT^hill / (ic50^hill + CEFFECT^hill).",
        "In Tanaka 2024, plasma ART-648 concentrations were measured by validated",
        "LC-MS/MS (LLOQ 0.01 ng/mL) concurrently with ex vivo whole-blood samples",
        "collected at pre-dose (0 h), 3 h, and 8 h post-dose in the Part I single",
        "rising dose study (1, 2, 4, and 8 mg oral ART-648 under fasted",
        "conditions). Because the PD assay operates directly on whole blood",
        "collected from dosed subjects, total plasma ART-648 concentration enters",
        "the Emax/Imax model directly as the effect-site concentration with no",
        "delay compartment (Tanaka 2024 Methods 'PK/PD analysis' and Figure 4b).",
        "Observed mean (SD) single-dose Cmax values in Part I were 10.7 (2.5),",
        "22.4 (6.7), 44.9 (14.3), and 57.2 ng/mL (n = 1) at 1, 2, 4, and 8 mg,",
        "respectively; observed steady-state mean (SD) Cmax values in Parts II-III",
        "were 34.2 (11.0), 49.5 (15.6), and 95.6 (26.2) ng/mL at 2, 4, and 6 mg",
        "BID (Table 2). Set CEFFECT = 0 for the drug-free reference, which",
        "collapses tnfaInhibition to e0 = 0%. Reuses the general-scope CEFFECT",
        "canonical for a PD-only concentration driver, with molecule identity and",
        "ng/mL units specified by this per-model entry."
      ),
      source_name = "Plasma ART-648 concentration (C in Tanaka 2024 Methods 'PK/PD analysis' equation and Figure 4b x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "20-44 years (Part I SRD; protocol eligibility 20-45 years)",
    age_median = "33 years (Part I SRD)",
    weight_range = "44.3-91.0 kg (Part I SRD; protocol eligibility >= 40 kg)",
    weight_median = "64.5 kg (Part I SRD)",
    sex_female_pct = 47.1,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Healthy Japanese adults (BMI 18.7-28.7 kg/m^2, median 22.0 kg/m^2 in Part I; free of kidney or liver disease)",
    dose_range = paste(
      "Part I SRD (ex vivo PD cohort): single oral doses of 1, 2, 4, and 8 mg",
      "fasted (n = 6 active per 1-4 mg step; n = 1 sentinel at 8 mg; placebo",
      "n = 7). Parts II-III MRD (PK/safety only, no ex vivo PD): 2, 4, and",
      "6 mg BID for 7-13 days with dose titration."
    ),
    regions = "Japan (Oita University Hospital and OPHAC Hospital, Osaka)",
    notes = paste(
      "Phase I randomized, double-blind, placebo-controlled, three-part study",
      "(UMIN000034454; total N = 45 enrolled: Part I SRD n = 17, Part II MRD",
      "n = 16, Part III MRD n = 12; baseline demographics in Tanaka 2024",
      "Table 1). The ex vivo whole-blood LPS-induced TNF-alpha inhibition assay",
      "and sigmoidal Emax/Imax PK/PD fit were conducted exclusively on Part I",
      "SRD samples collected at pre-dose, 3 h, and 8 h post-dose (Methods 'Ex",
      "vivo whole-blood assay' and 'PK/PD analysis'; Figure 4a-b). One Part I",
      "subject withdrew after Step 1 due to an unrelated adverse event and was",
      "replaced (hence n = 17 total across Groups A and B); the Step 4 (8 mg)",
      "follower group was not dosed after a severe drug-related adverse event",
      "(abnormal feeling) in the active sentinel subject. In the PK/PD analysis,",
      "PD was defined as the change from the mean of each time point in the",
      "placebo group rather than change from within-subject baseline (t = 0).",
      "No between-subject variability, residual-error SD, or covariate effects",
      "are reported, so this model is typical-value only."
    )
  )

  ini({
    # Direct sigmoidal Imax exposure-response model for placebo-adjusted
    # inhibition of ex vivo LPS-induced TNF-alpha production (%):
    #   Dose response = I0 + (Imax * C^gamma) / (IC50^gamma + C^gamma)
    # (Tanaka 2024 Methods 'PK/PD analysis', fitted in rstanemax v0.1.3).
    #
    # Imax, gamma, and IC50 are PRINTED in the results table embedded beneath
    # Figure 4b (Tanaka_2024_PMC11445709_fig4.jpg); IC50 (8.33 ng/mL, 95% CI
    # 3.16-19.18) is independently corroborated in Results text and Figure 4c
    # caption. Imax and gamma appear only in the Figure 4b embedded table.
    # No IIV or residual-error SD is reported, so the model is typical-value
    # only.
    e0 <- fixed(0); label("Placebo-adjusted baseline TNF-alpha inhibition at zero plasma ART-648 concentration, I0 (%)") # Tanaka 2024 Methods 'PK/PD analysis': 'In this study, I0 was fixed to zero.'

    limax <- log(99.05); label("Log maximum placebo-adjusted inhibition of LPS-induced TNF-alpha production, Imax (%)") # Tanaka 2024 Figure 4b embedded parameter table: Imax = 99.05 (SE 31.50; posterior 5th-95th percentile 62.00-159.82)

    lic50 <- log(8.33); label("Log plasma ART-648 concentration eliciting half-maximal TNF-alpha inhibition, IC50 (ng/mL)") # Tanaka 2024 Figure 4b embedded parameter table: IC50 = 8.33 (SE 5.83; posterior 5th-95th percentile 3.16-19.18); corroborated in Results text and Figure 4c caption

    hill <- 3.18; label("Hill coefficient of the sigmoidal TNF-alpha inhibition curve, gamma (unitless)") # Tanaka 2024 Figure 4b embedded parameter table: gamma = 3.18 (SE 2.65; posterior 5th-95th percentile 0.69-8.66); natural scale per data-raw/registers/parameters/ hill convention
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # Placebo-adjusted percent inhibition of ex vivo LPS-induced TNF-alpha
    # production (%). CEFFECT is the per-record plasma ART-648 concentration
    # in ng/mL.
    tnfaInhibition <- e0 + imax * CEFFECT^hill / (ic50^hill + CEFFECT^hill)
  })
}
