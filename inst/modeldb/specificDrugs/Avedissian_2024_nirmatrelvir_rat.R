Avedissian_2024_nirmatrelvir_rat <- function() {
  description <- paste(
    "Preclinical (rat). Plasma and cerebrospinal-fluid population PK model of",
    "oral nirmatrelvir co-administered with ritonavir in male Sprague-Dawley",
    "rats (30 mg/kg nirmatrelvir + 10 mg/kg ritonavir by gavage twice daily",
    "for 5 days). Three compartments: first-order oral absorption into a",
    "central (plasma) compartment with linear clearance, and a one-way",
    "first-order transfer from central into a CSF compartment that has its own",
    "first-order elimination (no return to plasma). Relative bioavailability",
    "is a per-dose data covariate (FRACABS), set by the authors to each dose's",
    "post-dose peak divided by the animal's highest peak. Fitted",
    "non-parametrically with NPAG in Pmetrics 1.5.0; typical values are the",
    "medians of the NPAG marginal distributions, and each parameter carries an",
    "independent log-normal IIV derived from the printed CV%.",
    sep = " "
  )
  reference <- paste(
    "Avedissian SN, Malik JR, Podany AT, Neely M, Rhodes NJ, Scarsi KK,",
    "Scheetz MH, Duryee MJ, Modebelu UO, Mykris TM, Winchester LC,",
    "Byrareddy SN, Fletcher CV. In-vitro and in-vivo assessment of",
    "nirmatrelvir penetration into CSF, central nervous system cells, tissues,",
    "and peripheral blood mononuclear cells. Sci Rep. 2024;14:10709.",
    "doi:10.1038/s41598-024-60935-5. PMID 38729980; PMCID PMC11087525.",
    "Parameter values are Table 1a; the structure and differential equations",
    "are Supplemental Figure 1; the residual-error polynomial is the",
    "Supplemental Figure 2 legend.",
    sep = " "
  )
  vignette <- "Avedissian_2024_nirmatrelvir_rat"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FRACABS = list(
      description = paste(
        "Per-dose RELATIVE bioavailability of the oral nirmatrelvir dose",
        "(fraction, 0-1), supplied on each dose record"
      ),
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods, 'NMR PK and drug exposure': 'We modeled the relative",
        "bioavailability (F) for each dose in a given rat ... by taking the",
        "maximum post-dose peak concentration observed for that rat over all",
        "doses and calculating F for each dose as the peak after that dose",
        "divided by the maximum peak. The dose which was followed by the",
        "maximum peak then had F=1, and all other doses were F<=1.' F was",
        "therefore an input computed from the data, not an estimated",
        "parameter. Table 1b lists each rat's average F (0.32-0.62, IQR",
        "0.45-0.58); the Discussion gives the median as 54.5%. Because F is",
        "relative to each rat's best-absorbed dose, the absolute oral",
        "bioavailability is absorbed into the apparent CL and volumes.",
        "Set FRACABS = 1 to reproduce the best-absorbed dose, or 0.545 for an",
        "average dose."
      ),
      source_name = "F"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "nirmatrelvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nirmatrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "nirmatrelvir", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "approximately 65-70 days",
    weight_range = "mean 306 g (range not reported)",
    sex_female_pct = 0,
    disease_state = "healthy (not infected with SARS-CoV-2)",
    dose_range = paste(
      "30 mg/kg nirmatrelvir + 10 mg/kg ritonavir orally by gavage twice",
      "daily for 5 days (60 mg/kg/day nirmatrelvir)"
    ),
    regions = "United States (University of Nebraska Medical Center, Omaha, NE)",
    notes = paste(
      "Methods, 'Experimental design and animals' and Results,",
      "'Characteristics of animal cohort'. Rats carried an internal jugular",
      "vein catheter (blood) and an intracisternal catheter (CSF); 327 plasma",
      "and 83 CSF concentrations in total. One rat had intracisternal",
      "catheter failure before any CSF sample, and rat 7 completed only 1 day",
      "of treatment. Food and water were not restricted. Concentrations below",
      "the LLOQ (plasma 20 ng/mL, CSF 1 ng/mL) were entered as 0. Ritonavir",
      "was given at a single dose level in every animal, so its boosting",
      "effect is embedded in the nirmatrelvir parameters and is not a",
      "covariate."
    )
  )

  ini({
    # =====================================================================
    # STRUCTURAL PARAMETERS -- Avedissian 2024 Table 1a, 'Median' column.
    # Each value is the median of the NPAG marginal support-point
    # distribution and is carried as the median of a log-normal marginal.
    # Units: Ka, K23, K30 in 1/h; CL in L/h; Vc and Vcsf in L for the
    # studied ~306 g rats, dosed with the absolute amount in mg. The typical
    # terminal half-life ln(2) / (CL/Vc + K23) = 2.58 h reproduces the
    # Table 1b median individual half-life of 2.55 h.
    # =====================================================================
    lka <- log(0.51)
    label("First-order absorption rate constant, Ka (1/h)") # Table 1a, 'Ka (hr-1)' median 0.51
    lcl <- log(0.23)
    label("Clearance from the central compartment, CL (L/h)") # Table 1a, 'CL (L/hr)' median 0.23
    lvc <- log(1.05)
    label("Central (plasma) volume of distribution, Vc (L)") # Table 1a, 'Vc (L)' median 1.05
    lk_central_csf <- log(0.05)
    label("One-way transfer rate constant central -> CSF, K23 (1/h)") # Table 1a, 'K23 (hr-1)' median 0.05
    lkel_csf <- log(0.24)
    label("Elimination rate constant out of the CSF compartment, K30 (1/h)") # Table 1a, 'K30 (hr-1)' median 0.24
    lv_csf <- log(3.46)
    label("Apparent CSF compartment volume, Vcsf (L)") # Table 1a, 'Vcsf (L)' median 3.46

    # =====================================================================
    # INTER-INDIVIDUAL VARIABILITY -- Table 1a, 'CV%' column, converted to
    # a log-normal variance omega^2 = log(1 + CV^2). The NPAG joint density
    # is not published, so the marginals are INDEPENDENT. The Table 1a
    # 'Variance' column is the linear-scale variance of each marginal
    # (sqrt(variance) / CV recovers a marginal mean, e.g. Ka 0.67 against a
    # 0.51 median), so it is not an omega and is not used directly.
    # =====================================================================
    etalka ~ 0.200899 # Table 1a Ka: CV 47.17%; log(1 + 0.4717^2)
    etalcl ~ 0.222984 # Table 1a CL: CV 49.98%; log(1 + 0.4998^2)
    etalvc ~ 0.156222 # Table 1a Vc: CV 41.12%; log(1 + 0.4112^2)
    etalk_central_csf ~ 0.752414 # Table 1a K23: CV 105.93%; log(1 + 1.0593^2)
    etalkel_csf ~ 0.174987 # Table 1a K30: CV 43.73%; log(1 + 0.4373^2)
    etalv_csf ~ 0.343124 # Table 1a Vcsf: CV 63.98%; log(1 + 0.6398^2)

    # =====================================================================
    # RESIDUAL ERROR -- Supplemental Figure 2 legend: 'error = (SD^2 +
    # lambda^2)^0.5 where SD for each matrix = C0 + C1*Y (with inputs of
    # C0 = 0.1 mg/L and C1 = 0.15 in plasma and inputs of C0 = 0.01 mg/L,
    # C1 = 0.15 in CSF'. Pmetrics sums C0 and C1*Y linearly, hence
    # combined1(). The fitted additive lambda is not reported, so these SDs
    # correspond to lambda = 0. The coefficients were fixed inputs.
    # =====================================================================
    addSd <- fixed(0.1)
    label("Additive residual SD for plasma, Pmetrics C0 (mg/L)") # Supplemental Figure 2 legend, plasma C0 = 0.1 mg/L
    propSd <- fixed(0.15)
    label("Proportional residual SD for plasma, Pmetrics C1 (fraction)") # Supplemental Figure 2 legend, plasma C1 = 0.15
    addSd_Ccsf <- fixed(0.01)
    label("Additive residual SD for CSF, Pmetrics C0 (mg/L)") # Supplemental Figure 2 legend, CSF C0 = 0.01 mg/L
    propSd_Ccsf <- fixed(0.15)
    label("Proportional residual SD for CSF, Pmetrics C1 (fraction)") # Supplemental Figure 2 legend, CSF C1 = 0.15
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    kel_csf <- exp(lkel_csf + etalkel_csf)
    v_csf <- exp(lv_csf + etalv_csf)

    kel <- cl / vc

    # Supplemental Figure 1 differential equations:
    #   dX1/dt = -Ka*X1
    #   dX2/dt = Ka*X1 - (Kel + K23)*X2
    #   dX3/dt = K23*X2 - K30*X3
    # X1 oral, X2 central, X3 CSF. K23 is one-way: drug that enters the CSF
    # leaves the system through K30 and never returns to plasma.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k_central_csf) * central
    d/dt(csf) <- k_central_csf * central - kel_csf * csf

    # Per-dose relative bioavailability supplied as data (Methods).
    f(depot) <- FRACABS

    # mg / L = mg/L, the units of the Pmetrics fit (Supplemental Figure 2).
    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf) + combined1()
  })
}
