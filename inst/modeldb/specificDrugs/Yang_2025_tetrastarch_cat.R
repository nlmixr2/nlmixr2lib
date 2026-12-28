Yang_2025_tetrastarch_cat <- function() {
  description <- paste(
    "Veterinary (cat). One-volume of fluid space (1-VOFS) population volume",
    "kinetic (VK) model for intravenous 6% tetrastarch 130/0.4 (Voluven",
    "hydroxyethyl starch colloid solution, 5 mL/kg infused over 15 min) in",
    "healthy intact male domestic shorthair cats, pooling 10 anesthetized",
    "cats (E = 10) with 10 conscious cat experiments from Yiew et al. (2020)",
    "(total E = 20). Parameterized in microconstant form (V, k10) fitted in",
    "Phoenix NLME 8.3 (FOCE-ELS) to fractional plasma dilution (v - V)/V",
    "without urinary output (because tetrastarch elimination is not solely",
    "renal). General anesthesia (ANESTH_GA = 1) enters exponentially on the",
    "first-order elimination rate constant k10 (exp(1.827)), increasing k10",
    "from 0.0043/min in conscious cats to 0.0267/min under isoflurane",
    "anesthesia and shortening intravascular volume expansion. Inter-individual",
    "variability variances and residual error magnitudes were not published",
    "by the source; the model therefore encodes typical structural parameters",
    "with residual SD held at zero (Yang 2025).",
    sep = " "
  )
  reference <- paste(
    "Yang CHK, Yiew XT, Hahn RG, Muir W, Kerr C, Bateman S. Volume kinetics",
    "of crystalloid and colloid solutions administered to healthy",
    "anesthetized cats. PLoS One. 2025;20(9):e0333135.",
    "doi:10.1371/journal.pone.0333135. PMID: 40982536. PMCID: PMC12453228.",
    "Conscious-cat cohort pooled from Yiew XT, Bateman SW, Hahn RG,",
    "Bersenas AME. Front Vet Sci. 2020;7:587564.",
    "doi:10.3389/fvets.2020.587564.",
    sep = " "
  )
  vignette <- "Yang_2025_plasmalyteA_tetrastarch_cat"

  # Volume kinetics uses fluid volume infused (mL) as the dose input, time in
  # min, central excess fluid volume (v - V) in mL, and fractional plasma
  # dilution Cc = (v - V) / V (dimensionless fraction, mL/mL) as observation.
  units <- list(time = "min", dosing = "mL", concentration = "fraction")

  compartmentData <- list(
    central = list(
      analyte = "6% tetrastarch 130/0.4",
      units = "mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    ANESTH_GA = list(
      description = "General anesthesia cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (conscious, unanesthetized cats)",
      notes = paste(
        "Time-fixed per-experiment cohort indicator. ANESTH_GA = 1 identifies",
        "the 10 cats anesthetized with hydromorphone 0.05 mg/kg IV and",
        "midazolam 0.3 mg/kg IV premedication, propofol 2-4 mg/kg IV",
        "induction, and isoflurane in oxygen maintenance with mechanical",
        "ventilation (Yang 2025, Methods 'Instrumentation'). ANESTH_GA = 0",
        "identifies the conscious cat cohort from Yiew et al. (2020) [ref 8].",
        "Anesthesia is confounded with study cohort, age (median 12 vs 8",
        "months, p < 0.001), mechanical ventilation, and lower blood pressure",
        "(median MAP 57 vs 86 mmHg, p < 0.001; Table 1). Enters exponentially",
        "on k10 per Equation 8 and Table 2.",
        sep = " "
      ),
      source_name = "anesthesia"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in eta-covariate plots and stepwise covariate search (Methods 'Covariate analyses') but not retained in the final 1-VOFS T-HES model."
    ),
    HR = list(
      description = "Heart rate",
      units = "beats/min",
      type = "continuous",
      notes = "Screened as a time-varying hemodynamic covariate (Methods 'Covariate analyses') but not retained in the final 1-VOFS T-HES model."
    ),
    SBP = list(
      description = "Oscillometric systolic arterial blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Reported as SAP in Table 1; screened among time-varying hemodynamic parameters (along with MAP) but not retained in the final model."
    ),
    DBP = list(
      description = "Oscillometric diastolic arterial blood pressure",
      units = "mmHg",
      type = "continuous",
      notes = "Reported as DAP in Table 1 (distinct from Doppler blood pressure, which was not measured in the conscious cohort); screened among time-varying hemodynamic parameters but not retained."
    )
  )

  population <- list(
    species = "cat (domestic shorthair)",
    n_subjects = 20,
    n_studies = 2,
    n_experiments_thes = 20,
    age_median = "12 months (anesthetized); 8 months (conscious)",
    age_iqr = "11.0-16.5 months (anesthetized; also reported as range in Methods); 6.9-8.4 months (conscious)",
    weight_mean = "4.64 +/- 0.46 kg (anesthetized); 4.81 +/- 0.69 kg (conscious)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "5 mL/kg IV over 15 min (mean 23.2 +/- 2.49 mL in anesthetized cats; 25 mL simulated for a 5 kg cat)",
    regions = "Canada (University of Guelph, Ontario)",
    notes = paste(
      "Combined T-HES dataset (E = 20 experiments): 10 healthy intact male",
      "anesthetized cats (E = 10, current study) pooled with 10 conscious",
      "healthy intact male cat T-HES experiments from Yiew et al. (2020)",
      "(Table 1). Companion crystalloid model (Plasma-Lyte A) is in",
      "Yang_2025_plasmalyteA_cat.",
      sep = " "
    )
  )

  ini({
    # Structural volume kinetic parameters -- Table 2, 'T-HES (E = 20)',
    # '1-VOFS with significant covariate' (combined anesthetized + conscious
    # dataset; conscious cats are the reference group for k10). Note that the
    # 'CV (%)' column in Table 2 is Phoenix NLME parameter-estimate RSE%
    # (SE / Estimate x 100), not inter-individual variability.
    lvc <- log(77.85)
    label("Expandable central body fluid volume V (mL)")
    # Table 2, row 'T-HES (E = 20) / 1-VOFS with significant covariate / V':
    # 77.85 mL (95% CI 63.41-92.28, RSE 9.4%); Table 3: 77.85 mL.

    lkel <- log(0.0043)
    label("First-order elimination rate constant k10, conscious cats (1/min)")
    # Table 2, row 'T-HES (E = 20) / 1-VOFS with significant covariate / k10':
    # 0.0043/min (95% CI 0.0016-0.0070, RSE 31.6%); Table 3 conscious: 0.0043/min.

    # Covariate effect of general anesthesia on k10 -- Equation 8 and Table 2.
    # Gives k10_anesthetized = 0.0043 * exp(1.827) = 0.02673/min
    # (reported as 0.0267/min in Table 3).
    cov_anesth_ga_kel <- 1.827
    label("Log-scale effect of general anesthesia on k10 (unitless)")
    # Table 2, row 'Effect of anesthesia on k10 (covariance)':
    # 1.827 (95% CI 1.16-2.49, RSE 18.5%); Equation 8.

    # Inter-individual variability (omega): Phoenix NLME FOCE-ELS included
    # random effects (eta boxplots shown in Figure 4), but no numeric omega
    # variances or IIV CV% values are reported anywhere in the paper or
    # supplements. Etas are therefore omitted (typical-value structural model)
    # rather than encoded with singular zero variances.

    # Residual error: neither the functional form nor the residual variance
    # magnitude is reported by the source. Observed plasma dilution spans
    # negative values through zero (Figure 6), so an additive error form is
    # declared with SD held at zero per standing convention for unreported RUV.
    addSd <- fixed(0)
    label("Additive residual SD on fractional plasma dilution; not reported in source (fraction)")
    # Methods 'Volume kinetic modeling' and Figure 6; magnitude not reported.
  })

  model({
    # 1. Structural parameters (typical values; Equation 8 for anesthesia on k10)
    vc <- exp(lvc)
    kel <- exp(lkel + cov_anesth_ga_kel * ANESTH_GA)

    # 2. ODE system -- 1-VOFS volume kinetics (Equation 4) written in terms
    #    of absolute central volume expansion central = v - V (mL). Intravenous
    #    infusion R0 (mL/min) enters `central` via the dosing event table
    #    (amt in mL, dur = 15 min). Cumulative urine output was excluded from
    #    T-HES fitting because tetrastarch elimination is not solely renal
    #    (Methods 'Volume kinetic modeling').
    d/dt(central) <- -kel * central

    # 3. Observation -- fractional plasma dilution (v - V) / V (Equations 1-3).
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
