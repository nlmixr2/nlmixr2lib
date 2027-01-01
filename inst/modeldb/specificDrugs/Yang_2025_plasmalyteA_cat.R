Yang_2025_plasmalyteA_cat <- function() {
  description <- paste(
    "Veterinary (cat). Two-volume of fluid space (2-VOFS) population volume",
    "kinetic (VK) model for intravenous Plasma-Lyte A (balanced isotonic",
    "crystalloid solution, 20 mL/kg infused over 15 min) in healthy intact",
    "male domestic shorthair cats, pooling 10 anesthetized cats (E = 10)",
    "with 9 conscious cat experiments from Yiew et al. (2020) (total E = 19).",
    "Parameterized in microconstant form (V, k10, k12, k21) fitted in",
    "Phoenix NLME 8.3 (FOCE-ELS) to fractional plasma dilution (v_c - V_c)/V_c",
    "and cumulative urine output simultaneously. General anesthesia",
    "(ANESTH_GA = 1) enters exponentially on the peripheral-to-central return",
    "rate constant k21 (exp(-6.028)), reducing k21 from 0.1608/min in",
    "conscious cats to 0.0004/min under isoflurane anesthesia and causing",
    "marked peripheral fluid retention and reduced urinary excretion.",
    "Inter-individual variability variances and residual error magnitudes",
    "were not published by the source; the model therefore encodes typical",
    "structural parameters with residual SDs held at zero (Yang 2025).",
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
  # min, central/peripheral excess fluid volumes (v - V) in mL, and fractional
  # plasma dilution Cc = (v_c - V_c) / V_c (dimensionless fraction, mL/mL)
  # alongside cumulative urine output (mL) as observations.
  units <- list(time = "min", dosing = "mL", concentration = "fraction")

  compartmentData <- list(
    central = list(
      analyte = "Plasma-Lyte A",
      units = "mL",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Plasma-Lyte A",
      units = "mL",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "Plasma-Lyte A",
      units = "mL",
      specimen = "urine",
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
        "on k21 per Equation 7 and Table 2.",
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
      notes = "Screened in eta-covariate plots and stepwise covariate search (Methods 'Covariate analyses') but not retained in the final 2-VOFS PLA model."
    ),
    HR = list(
      description = "Heart rate",
      units = "beats/min",
      type = "continuous",
      notes = "Screened as a time-varying hemodynamic covariate; identified on k21 for PLA but excluded because the 95% CI included zero (Results 'Population VK analysis')."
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
    n_experiments_pla = 19,
    age_median = "12 months (anesthetized); 8 months (conscious)",
    age_iqr = "11.0-16.5 months (anesthetized; also reported as range in Methods); 6.9-8.4 months (conscious)",
    weight_mean = "4.64 +/- 0.46 kg (anesthetized); 4.81 +/- 0.69 kg (conscious)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "20 mL/kg IV over 15 min (mean 92.8 +/- 8.95 mL in anesthetized cats; 100 mL simulated for a 5 kg cat)",
    regions = "Canada (University of Guelph, Ontario)",
    notes = paste(
      "Combined PLA dataset (E = 19 experiments): 10 healthy intact male",
      "anesthetized cats (E = 10, current study) pooled with 9 conscious",
      "healthy intact male cat PLA experiments from Yiew et al. (2020)",
      "(Table 1). Companion colloid model (6% tetrastarch 130/0.4) is in",
      "Yang_2025_tetrastarch_cat.",
      sep = " "
    )
  )

  ini({
    # Structural volume kinetic parameters -- Table 2, 'PLA (E = 19)',
    # '2-VOFS with significant covariate' (combined anesthetized + conscious
    # dataset; conscious cats are the reference group for k21). Note that the
    # 'CV (%)' column in Table 2 is Phoenix NLME parameter-estimate RSE%
    # (SE / Estimate x 100), not inter-individual variability.
    lvc <- log(355.82)
    label("Expandable central body fluid volume V (mL)")
    # Table 2, row 'PLA (E = 19) / 2-VOFS with significant covariate / V':
    # 355.82 mL (95% CI 217.87-493.79, RSE 19.7%); Table 3: 355.82 mL.

    lkel <- log(0.0029)
    label("First-order elimination rate constant k10 (1/min)")
    # Table 2, row 'PLA (E = 19) / 2-VOFS with significant covariate / k10':
    # 0.0029/min (95% CI 0.0019-0.0039, RSE 17.3%); Table 3: 0.0029/min.

    lk12 <- log(0.0319)
    label("Central-to-peripheral intercompartmental rate constant k12 (1/min)")
    # Table 2, row 'PLA (E = 19) / 2-VOFS with significant covariate / k12':
    # 0.0319/min (95% CI 0.0220-0.0419, RSE 15.8%); Table 3: 0.0319/min.

    lk21 <- log(0.1608)
    label("Peripheral-to-central intercompartmental rate constant k21, conscious cats (1/min)")
    # Table 2, row 'PLA (E = 19) / 2-VOFS with significant covariate / k21':
    # 0.1608/min (95% CI -0.082-0.404, RSE 76.8%); Table 3 conscious: 0.1608/min.

    # Covariate effect of general anesthesia on k21 -- Equation 7 and Table 2.
    # Gives k21_anesthetized = 0.1608 * exp(-6.028) = 0.0003876/min
    # (reported as 0.0004/min in Table 3).
    cov_anesth_ga_k21 <- -6.028
    label("Log-scale effect of general anesthesia on k21 (unitless)")
    # Table 2, row 'Effect of anesthesia on k21 (covariance)':
    # -6.028 (95% CI -9.492 to -2.564, RSE -29.2%); Equation 7.

    # Inter-individual variability (omega): Phoenix NLME FOCE-ELS included
    # random effects (eta boxplots shown in Figure 3), but no numeric omega
    # variances or IIV CV% values are reported anywhere in the paper or
    # supplements. Etas are therefore omitted (typical-value structural model)
    # rather than encoded with singular zero variances.

    # Residual error: neither the functional form nor the residual variance
    # magnitudes are reported by the source. Observed plasma dilution spans
    # negative values through zero (Figure 5), so additive error forms are
    # declared with SDs held at zero per standing convention for unreported RUV.
    addSd <- fixed(0)
    label("Additive residual SD on fractional plasma dilution; not reported in source (fraction)")
    # Methods 'Volume kinetic modeling' and Figure 5; magnitude not reported.

    addSd_urine <- fixed(0)
    label("Additive residual SD on cumulative urine output; not reported in source (mL)")
    # Methods 'Volume kinetic modeling' and Figure 5; magnitude not reported.
  })

  model({
    # 1. Structural parameters (typical values; Equation 7 for anesthesia on k21)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21 + cov_anesth_ga_k21 * ANESTH_GA)

    # 2. ODE system -- 2-VOFS volume kinetics (Equations 5-6) written in terms
    #    of absolute volume expansions central = v_c - V_c (mL) and
    #    peripheral1 = v_p - V_p (mL), plus cumulative urinary excretion
    #    urine (mL). Intravenous infusion R0 (mL/min) enters `central` via the
    #    dosing event table (amt in mL, dur = 15 min).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- kel * central

    # 3. Observations -- fractional plasma dilution (v_c - V_c) / V_c
    #    (Equation 1-3) and cumulative urine output (mL; Methods & Figure 5).
    Cc <- central / vc
    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
