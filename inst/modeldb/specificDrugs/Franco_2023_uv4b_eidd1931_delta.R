Franco_2023_uv4b_eidd1931_delta <- function() {
  description <- paste0(
    "In vitro (ACE2-A549 human lung cells; SARS-CoV-2 delta variant). ",
    "Static-concentration Greco Universal Response Surface Approach (URSA) drug-drug interaction model ",
    "for the antiviral effect of UV-4B (host-targeting ER alpha-glucosidase inhibitor) in combination ",
    "with EIDD-1931 (beta-D-N4-hydroxycytidine, molnupiravir active circulating metabolite) against ",
    "SARS-CoV-2 delta (lineage B.1.617.2, strain GNL-1205) measured as day-3 infectious viral burden ",
    "(log10 PFU/mL). Fitted in the ID module of ADAPT5 to a 6 x 6 factorial concentration grid ",
    "(UV-4B 0-27 ug/mL, EIDD-1931 0-1 ug/mL). Equation 1 prints (E / (Econ - E))^(1/m) with ",
    "positive Hill constants m1, m2 in Table 2; for an inhibitory surface (viral burden decreasing ",
    "from Econ toward 0 as concentration rises), the fitted equation uses ((Econ - E) / E)^(1/m), ",
    "matching Greco 1995 with negative m and confirmed here against Figure 1C (R^2 = 0.98, matching ",
    "the published r^2 = 0.983). The implicit Greco equation is solved to machine precision inside ",
    "model() via six unrolled Newton-Raphson iterations on h(u) = log(g(u)) = 0 where ",
    "u = log((Econ - E) / E) and E = Econ / (1 + exp(u)), with exact closed-form branches when ",
    "either drug concentration is zero. Parameters from Table 2 (Delta block, r^2 = 0.983): ",
    "Econ = 6.478 log10 PFU/mL, EC50,D1 = 3.105 ug/mL, EC50,D2 = 0.478 ug/mL, m1 = 0.947, ",
    "m2 = 1.447, greco_alpha = 2.576 (95% CI 0.919 to 4.233; statistically significant synergy). ",
    "No PK component, no IIV, and no residual SD are reported, so addSd is held at 0 for ",
    "deterministic typical-value evaluation. ",
    "Sibling models from the same paper: Franco_2023_uv4b_eidd1931_beta and Franco_2023_uv4b_eidd1931_omicron."
  )
  reference <- paste(
    "Franco EJ, Drusano GL, Hanrahan KC, Warfield KL, Brown AN. (2023).",
    "Combination Therapy with UV-4B and Molnupiravir Enhances SARS-CoV-2 Suppression.",
    "Viruses 15(5):1175. doi:10.3390/v15051175. PMID: 37243261. PMCID: PMC10224493.",
    "Model equation: Section 2.4 Eq. 1. Parameter estimates: Table 2, Delta block.",
    "Combination viral burden data: Figure 1C.",
    sep = " "
  )
  vignette <- "Franco_2023_uv4b_eidd1931"

  units <- list(
    time = "day",
    dosing = "none (static in-vitro concentrations supplied as covariates CONC_UV4B_MGL and CONC_EIDD1931_MGL in mg/L = ug/mL)",
    concentration = "log10 PFU/mL (observation: day-3 infectious viral burden)"
  )

  covariateData <- list(
    CONC_UV4B_MGL = list(
      description = "Static in-vitro UV-4B concentration in ACE2-A549 culture medium (1 mg/L = 1 ug/mL)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Static drug concentrations evaluated against the delta variant in combination studies ",
        "(Section 3.2, Figure 1C): 0, 0.33, 1, 3, 9, and 27 ug/mL (= mg/L). Set to 0 for ",
        "no-treatment controls or EIDD-1931 monotherapy arms."
      ),
      source_name = "D1 (Franco 2023 Section 2.4 Eq. 1; [UV-4B] in Figure 1C)"
    ),
    CONC_EIDD1931_MGL = list(
      description = "Static in-vitro EIDD-1931 (beta-D-N4-hydroxycytidine) concentration in ACE2-A549 culture medium (1 mg/L = 1 ug/mL)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Static drug concentrations evaluated against the delta variant in combination studies ",
        "(Section 3.2, Figure 1C): 0, 0.0625, 0.125, 0.25, 0.5, and 1 ug/mL (= mg/L). ",
        "EIDD-1931 was tested directly rather than the prodrug molnupiravir. Set to 0 for ",
        "no-treatment controls or UV-4B monotherapy arms."
      ),
      source_name = "D2 (Franco 2023 Section 2.4 Eq. 1; [EIDD-1931] in Figure 1C)"
    )
  )

  paper_specific_parameters <- c("greco_alpha")

  population <- list(
    species = "in vitro (ACE2-A549 human lung epithelial cells)",
    n_subjects = 36L,
    n_studies = 1L,
    organism = "SARS-CoV-2 delta variant (lineage B.1.617.2, strain GNL-1205; UTMB Arbovirus Reference Collection), propagated and plaqued on Vero E6 cells",
    system = "Static-concentration 6-well plate antiviral combination assay in ACE2-transfected A549 cells (DMEM + 10% FBS + 1% penicillin-streptomycin, 37 C, 5% CO2), infected at MOI 0.01 for 1 h, washed twice with warm PBS, then exposed to a 6 x 6 factorial grid of UV-4B (0-27 ug/mL) and EIDD-1931 (0-1 ug/mL); two independent samples per regimen harvested on day 3 (peak control titer) and quantified undiluted by Vero E6 plaque assay (LOD 10 PFU/mL = 1.0 log10 PFU/mL)",
    disease_state = "in vitro SARS-CoV-2 delta variant infection",
    dose_range = "UV-4B 0, 0.33, 1, 3, 9, 27 ug/mL; EIDD-1931 0, 0.0625, 0.125, 0.25, 0.5, 1 ug/mL (static)",
    regions = "USA (Institute for Therapeutic Innovation, University of Florida, Orlando, FL)",
    notes = paste0(
      "n_subjects = 36 denotes the 6 x 6 factorial concentration regimens (each tested in duplicate, ",
      "Figure 1C). Delta replicated most robustly in ACE2-A549 cells (peak control titer 6.3 log10 PFU/mL; ",
      "dynamic range 5.3 log10 PFU/mL above the 1.0 log10 PFU/mL LOD), yielding the best-identified Greco ",
      "URSA surface (r^2 = 0.983) and statistically significant synergy (alpha = 2.576, 95% CI 0.919-4.233). ",
      "WST-1 assays showed >=86% viability across all regimens (Figure 2). Franco 2023 fitted the Greco ",
      "URSA model independently to beta, omicron BA.2, and delta in ADAPT5 (Table 2); all three are ",
      "packaged as separate files sharing the vignette Franco_2023_uv4b_eidd1931."
    )
  )

  ini({
    # =================================================================
    # Franco 2023 Table 2, Delta block -- Greco URSA combination model
    # ADAPT5 ID module fit (r^2 = 0.983). Verbatim printed estimates.
    # =================================================================
    # Equation 1 as printed writes (E / (Econ - E))^(1/m) alongside
    # positive m1, m2 in Table 2; for inhibition (E decreasing from
    # Econ to 0), the Greco 1995 convention uses negative m, which is
    # algebraically identical to ((Econ - E) / E)^(1/m) with positive m.
    le0 <- log(6.478)
    label("Log viral replication in the absence of drug Econ (log10 PFU/mL)")  # Franco 2023 Table 2, Delta block, row 'Econ' = 6.478 Log10 PFU/mL
    lec50_uv4b <- log(3.105)
    label("Log UV-4B concentration producing half-maximal antiviral effect EC50,D1 (ug/mL)")  # Franco 2023 Table 2, Delta block, row 'EC50, D1' = 3.105 ug/mL
    lec50_eidd1931 <- log(0.478)
    label("Log EIDD-1931 concentration producing half-maximal antiviral effect EC50,D2 (ug/mL)")  # Franco 2023 Table 2, Delta block, row 'EC50, D2' = 0.478 ug/mL
    hill_uv4b <- 0.947
    label("Hill constant for UV-4B m1 (unitless)")  # Franco 2023 Table 2, Delta block, row 'm1' = 0.947 (natural scale per ADAPT5 fit)
    hill_eidd1931 <- 1.447
    label("Hill constant for EIDD-1931 m2 (unitless)")  # Franco 2023 Table 2, Delta block, row 'm2' = 1.447 (natural scale per ADAPT5 fit)
    greco_alpha <- 2.576
    label("Greco URSA drug-drug interaction parameter alpha; 95% CI 0.919 to 4.233 (unitless)")  # Franco 2023 Table 2, Delta block, row 'alpha (95% C.I.)' = 2.576 (0.919-4.233)

    # =================================================================
    # Residual error
    # =================================================================
    # Franco 2023 Table 2 reports r^2 = 0.983 and the 95% CI of alpha
    # only, with no residual SD or IIV; addSd is held at 0 for
    # deterministic typical-value evaluation.
    addSd <- fixed(0)
    label("Additive residual SD on day-3 viral burden; not reported in Franco 2023 (log10 PFU/mL)")  # Franco 2023 Table 2: no residual error magnitude reported
  })

  model({
    e0 <- exp(le0)
    ec50_uv4b <- exp(lec50_uv4b)
    ec50_eidd1931 <- exp(lec50_eidd1931)

    a1 <- CONC_UV4B_MGL / ec50_uv4b
    a2 <- CONC_EIDD1931_MGL / ec50_eidd1931

    # Inhibitory Greco URSA equation (Franco 2023 Eq. 1 with positive m1, m2):
    #   1 = a1 / x^(1/m1) + a2 / x^(1/m2) + greco_alpha * a1 * a2 / x^(1/(2*m1) + 1/(2*m2))
    # where x = (e0 - E) / E = exp(u) and E = e0 / (1 + exp(u)).
    # For a1 > 0, a2 > 0, and greco_alpha >= 0, h(u) = log(g(u)) is strictly
    # decreasing and globally convex with lower bound u0 where 0 < h(u0) <= log(3).
    # Six unrolled Newton-Raphson iterations on h(u) = 0 reach machine precision.
    if (a1 <= 0 && a2 <= 0) {
      log10_viral_load <- e0
    } else if (a2 <= 0) {
      log10_viral_load <- e0 / (1 + a1^hill_uv4b)
    } else if (a1 <= 0) {
      log10_viral_load <- e0 / (1 + a2^hill_eidd1931)
    } else {
      p1 <- 1 / hill_uv4b
      p2 <- 1 / hill_eidd1931
      p3 <- 0.5 * (p1 + p2)
      la1 <- log(a1)
      la2 <- log(a2)
      la12 <- la1 + la2

      u <- max(hill_uv4b * la1, hill_eidd1931 * la2)
      if (greco_alpha > 0) {
        u <- max(u, (log(greco_alpha) + la12) / p3)
      }

      # Iteration 1
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      # Iteration 2
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      # Iteration 3
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      # Iteration 4
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      # Iteration 5
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      # Iteration 6
      t1 <- exp(la1 - p1 * u)
      t2 <- exp(la2 - p2 * u)
      t3 <- greco_alpha * exp(la12 - p3 * u)
      g <- t1 + t2 + t3
      gp <- -p1 * t1 - p2 * t2 - p3 * t3
      u <- u - g * log(g) / gp

      if (u > 0) {
        log10_viral_load <- e0 * exp(-u) / (1 + exp(-u))
      } else {
        log10_viral_load <- e0 / (1 + exp(u))
      }
    }

    log10_viral_load ~ add(addSd)
  })
}
