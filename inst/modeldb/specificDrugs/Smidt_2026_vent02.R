Smidt_2026_vent02 <- function() {
  description <- paste(
    "Sigmoidal Emax exposure-response model of VENT-02 (an orally bioavailable,",
    "CNS-penetrant, selective small-molecule NLRP3 inflammasome inhibitor)",
    "inhibition of ex vivo IL-1beta release in LPS/ATP-stimulated whole blood,",
    "driven by an externally supplied VENT-02 plasma concentration",
    "(CP_VENT02_NGML). Smidt 2026 fitted this relationship in a naive-pooled",
    "fashion (NONMEM) to data from a first-in-human study in healthy volunteers",
    "(single doses up to 1000 mg and 75 mg b.i.d.), contrasting percent",
    "inhibition of IL-1beta release against time-matched plasma concentrations.",
    "PD-only model: the plasma PK of VENT-02 was characterized only by",
    "non-compartmental analysis in the source paper, so no VENT-02 population PK",
    "model is packaged and users must supply their own concentration trajectory.",
    "Because the fit was naive-pooled, the model carries no inter-individual",
    "variability and no residual error (typical-value only).",
    sep = " "
  )

  reference <- paste(
    "Smidt LCA, Moerland M, Jansen MAA, Kremer PHC, Sille AAJ, Strugala PK,",
    "Klaassen ES, Auger A, Jananji S, Faidi R, Pike KA, Warner L, Matta A,",
    "Valencia X, Spiegelstein O.",
    "First-In-Human Safety, Pharmacokinetics, and Pharmacodynamics of VENT-02",
    "Freebase, a CNS-Penetrant NLRP3 Inhibitor.",
    "Clin Transl Sci. 2026;19(5):e70578. doi:10.1111/cts.70578.",
    sep = " "
  )

  vignette <- "Smidt_2026_vent02"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external VENT-02 plasma-concentration covariate)",
    concentration = "(observation il1bInhibition is the percent inhibition of ex vivo IL-1beta release, 0-100; driving covariate CP_VENT02_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_VENT02_NGML = list(
      description = paste(
        "Instantaneous VENT-02 plasma concentration at the time of each PD",
        "observation, supplied as a time-varying covariate from observed plasma",
        "samples or an upstream PK source."
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the sigmoidal Emax expression",
        "il1bInhibition = imax * CP_VENT02_NGML^hill / (ic50^hill + CP_VENT02_NGML^hill).",
        "Smidt 2026 contrasted percent inhibition of ex vivo IL-1beta release",
        "against time-matched plasma concentrations (Smidt 2026 Methods,",
        "'Exposure-Response Relationship'), so plasma concentrations drive the",
        "curve directly with no protein-binding or whole-blood adjustment.",
        "Set to 0 outside the drug-exposure window; the inhibition then",
        "collapses to 0."
      ),
      source_name = "VENT-02 plasma concentration (Smidt 2026 Figure S5, x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67L,
    n_studies = 1,
    age_range = "18-65 years (SAD/MAD 18-55; CSF cohort 45-65)",
    weight_range = "mean 69.7-72.6 kg across study parts",
    sex_female_pct = 57.3,
    race_ethnicity = "majority White (83.1% of enrolled); also Asian, Black or African American, multiple and other",
    disease_state = "Healthy volunteers",
    dose_range = "Exposure-response fit used single doses up to 1000 mg and 75 mg twice daily (fasted)",
    regions = "The Netherlands (single-centre; Centre for Human Drug Research, Leiden)",
    notes = paste(
      "First-in-human, randomized, double-blind, placebo-controlled study",
      "(EU trial 2023-505546-26-00) with single ascending dose (25-1600 mg),",
      "multiple ascending dose (75-400 mg b.i.d. for 6.5 days), a food-effect",
      "arm and a CSF-sampling cohort. 87 participants were enrolled; 67 received",
      "VENT-02. The exposure-response analysis of IL-1beta inhibition was",
      "performed in a naive-pooled fashion (NONMEM 7.5, irrespective of",
      "individual participants) on data from participants who received single",
      "doses up to 1000 mg and multiple doses of 75 mg b.i.d. (Smidt 2026",
      "Methods, 'Exposure-Response Relationship'). No between-subject",
      "variability or residual error was reported for this fit, so this model",
      "is typical-value only."
    )
  )

  ini({
    # IL-1beta inhibition potency -- ex vivo LPS/ATP-stimulated whole blood,
    # naive-pooled sigmoidal Emax fit (NONMEM 7.5). Smidt 2026 Results,
    # 'Exposure-Response Relationship': the model estimated an IC50 of
    # 129 ng/mL and an IC90 of 383 ng/mL (also printed on Figure 3 as the
    # dotted IC50/IC90 reference lines). Reproduced here, not re-estimated,
    # hence fixed().
    lic50 <- fixed(log(129)); label("VENT-02 plasma concentration producing 50% of maximal IL-1beta-release inhibition (ng/mL)")  # Smidt 2026 Results, 'Exposure-Response Relationship': IC50 = 129 ng/mL

    # Maximal inhibition (Emax) is not printed as a number in Smidt 2026; the
    # fitted sigmoid in Figure S5 plateaus at ~100% and the observed per-dose
    # maximal inhibition was '> 99% at doses of 225 mg and higher' (Smidt 2026
    # Results, 'Ex Vivo Whole Blood Assay'), so the asymptote is taken as 100%.
    # The reported IC50 and IC90 are defined as the concentrations giving 50%
    # and 90% 'of maximal inhibition', so fixing Emax at 100% makes the
    # inhibition read directly as percent. Non-paper provenance: read from the
    # Figure S5 model curve (digitised by the maintainers), not a printed value.
    limax <- fixed(log(100)); label("Maximal inhibition of ex vivo IL-1beta release (%)")  # Smidt 2026 Figure S5 model-curve plateau (~100%); observed max '> 99%' at >= 225 mg single dose

    # The Hill coefficient is not printed in Smidt 2026. Under the sigmoidal
    # Emax form used here the published IC50/IC90 pair inverts exactly to the
    # Hill coefficient:
    #   hill = ln(9) / ln(IC90 / IC50) = ln(9) / ln(383 / 129) = 2.019
    # so this value reproduces BOTH published potency anchors by construction
    # (50% inhibition at 129 ng/mL, 90% inhibition at 383 ng/mL).
    lhill <- fixed(log(2.019)); label("Hill coefficient of the IL-1beta inhibition curve; derived from the published IC50/IC90 pair, not printed in the paper (unitless)")  # derived from Smidt 2026: IC50 = 129 ng/mL, IC90 = 383 ng/mL
  })

  model({
    ic50 <- exp(lic50)
    imax <- exp(limax)
    hill <- exp(lhill)

    # Sigmoidal Emax inhibition of ex vivo LPS/ATP-stimulated whole-blood
    # IL-1beta release, expressed as percent inhibition (0-100).
    # CP_VENT02_NGML is supplied per event row (ng/mL).
    il1bInhibition <- imax * CP_VENT02_NGML^hill / (ic50^hill + CP_VENT02_NGML^hill)
  })
}
