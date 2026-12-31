Bartha_2022_nirmatrelvir <- function() {
  description <- paste(
    "One-compartment oral PK model with direct Hill viral-production inhibition",
    "for nirmatrelvir administered alone or co-administered with ritonavir 100 mg",
    "every 12 h (Paxlovid) in adults (Bartha 2022). Extracted from the standalone",
    "ODE drug-concentration and efficacy layer (Equations 3-4) of a hybrid",
    "multiscale SARS-CoV-2 framework calibrated to Phase 1 human plasma",
    "nirmatrelvir data (Singh 2022) assuming rapid alveolar-capillary",
    "equilibration between blood and lung epithelium. First-order transfer from",
    "stomach (depot) to lung/plasma (central) and first-order elimination, with",
    "binary ritonavir boosting (CONMED_RTV) scaling absorption rate (x 1/4),",
    "elimination rate (x 1/3), and relative oral bioavailability (x 3.8) per the",
    "authors' deposited simulation code (NirmatrelvirExperiments.java), coupled",
    "to a Hill inhibition function (EC50 = 62 nM) on SARS-CoV-2 budding.",
    "Deterministic typical-value model with no between-subject variability or",
    "residual error. The coupled 2D spatial reaction-diffusion PDE for virus",
    "spread and 200x200 stochastic agent-based epithelial-cell lattice (HAL;",
    "inherited from Marzban 2021) is not an ODE system and is not included.",
    sep = " "
  )
  reference <- paste(
    "Bartha FA, Juhasz N, Marzban S, Han R, Rost G.",
    "In Silico Evaluation of Paxlovid's Pharmacometrics for SARS-CoV-2:",
    "A Multiscale Approach.",
    "Viruses. 2022;14(5):1103. doi:10.3390/v14051103.",
    "PMID 35632843. PMCID PMC9146265.",
    "ODE structure from Section 2.1.3 Equation 3 and Section 2.2 Equation 4;",
    "parameter values from Table 1 and the authors' deposited code",
    "NirmatrelvirExperiments.java and paxlovid_config.nb",
    "(https://github.com/epidelay/paxlovid-x-sars-cov-2, ref 25).",
    sep = " "
  )
  vignette <- "Bartha_2022_nirmatrelvir"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_RTV = list(
      description = "Concomitant ritonavir (100 mg every 12 h PK booster) coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (nirmatrelvir alone, without ritonavir)",
      notes = paste(
        "Binary indicator r in Section 2.1.3 and boolean isRitonavirBoosted in",
        "NirmatrelvirExperiments.java: 0 = nirmatrelvir 300 mg q12h alone",
        "(r = false), 1 = nirmatrelvir 300 mg + ritonavir 100 mg q12h",
        "(Paxlovid, r = true). Ritonavir is not modeled as a separate",
        "compartment; instead CONMED_RTV scales ka, kel, and relative oral",
        "bioavailability fdepot."
      ),
      source_name = "r"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Healthy adult volunteers (calibration data from Singh et al. 2022",
      "Phase 1 single-dose plasma nirmatrelvir profiles, ref 20); in silico",
      "simulations evaluate SARS-CoV-2 lung epithelial infection"
    ),
    co_medication = paste(
      "Two regimens compared: nirmatrelvir 300 mg alone vs nirmatrelvir",
      "300 mg coadministered with ritonavir 100 mg every 12 h (Paxlovid)"
    ),
    dose_range = paste(
      "300 mg oral nirmatrelvir every 12 h (720 min) for 5 days (10 doses),",
      "with or without 100 mg ritonavir; calibrated against single-dose",
      "Phase 1 plasma curves digitized in paxlovid_config.nb"
    ),
    notes = paste(
      "No population mixed-effects model was fitted. PK rate constants and",
      "stomach concentration inputs were visually calibrated in Wolfram",
      "Mathematica (paxlovid_config.nb) to mean plasma nirmatrelvir curves",
      "digitized from Figure 2A of Singh et al. 2022 (Clin Pharmacol Ther",
      "2022, doi:10.1002/cpt.2603, ref 20; 8 time points unboosted, 10 time",
      "points ritonavir-boosted), then encoded as boosted multipliers on the",
      "unboosted rates in NirmatrelvirExperiments.java."
    )
  )

  ini({
    # ---- Structural PK parameters: unboosted nirmatrelvir (CONMED_RTV = 0) ----
    # Deterministic calibrated values (no SEs, no IIV, no residual error).
    # Time unit is minutes (tau = 1 min; Section 2.1.3, Table 1, paxlovid_config.nb).
    lka <- fixed(log(0.015)); label("First-order absorption rate constant from stomach without ritonavir (1/min)") # Table 1 'mu_c(false)' = 0.015 /tau; NirmatrelvirExperiments.java line 139 drugDecayStomach = 0.015
    lkel <- fixed(log(0.013)); label("First-order elimination rate constant from lung/plasma without ritonavir (1/min)") # Table 1 'mu_N(false)' = 0.013 /tau; NirmatrelvirExperiments.java line 137 drugDecay = 0.013
    # Implied apparent volume for a 300 mg oral dose producing K(false) = 1800 ng/mL:
    # V/F = (300 mg * 1000 (ng/mL)/(mg/L)) / (1800 ng/mL) = 500/3 L ~= 166.67 L.
    lvc <- fixed(log(500 / 3)); label("Apparent distribution volume without ritonavir, from 300 mg dose and K = 1800 ng/mL (L)") # Table 1 'K(false)' = 1800 ng/mL/tau; NirmatrelvirExperiments.java line 138 drugSourceStomach = 1800; FDA EUA 300 mg dose (ref 3)
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability anchor without ritonavir (fraction)") # Structural reference anchor for unboosted nirmatrelvir (CONMED_RTV = 0)

    # ---- Ritonavir boosting multipliers (CONMED_RTV = 1) ----
    # Deposited Java simulation code (NirmatrelvirExperiments.java lines 146-150)
    # that generated Figures 6 and 9 applies exact multipliers 1/4, 1/3, and 3.8
    # to the unboosted parameters (giving ka = 0.00375 /min, kel = 0.004333 /min,
    # K = 6840 ng/mL), rather than the rounded Table 1 / paxlovid_config.nb
    # values (0.005 /min, 0.004 /min, 6800 ng/mL). Published simulation code
    # takes precedence; both parameterizations are compared in the vignette.
    cov_rtv_ka <- fixed(1 / 4); label("Multiplicative effect of ritonavir boosting on absorption rate constant ka (unitless)") # NirmatrelvirExperiments.java line 148: drugDecayStomach = drugDecayStomach / 4.0 (Table 1 prints 0.005 /tau)
    cov_rtv_kel <- fixed(1 / 3); label("Multiplicative effect of ritonavir boosting on elimination rate constant kel (unitless)") # NirmatrelvirExperiments.java line 147: drugDecay = drugDecay / 3.0 (Table 1 prints 0.004 /tau)
    cov_rtv_fdepot <- fixed(3.8); label("Multiplicative effect of ritonavir boosting on relative oral bioavailability F (unitless)") # NirmatrelvirExperiments.java line 149: drugSourceStomach = drugSourceStomach * 3.8 (Table 1 prints 6800 ng/mL/tau)

    # ---- Direct antiviral efficacy parameter (Equation 4) ----
    lec50 <- fixed(log(62)); label("Nirmatrelvir concentration for 50% inhibition of viral production, EC50 (nM)") # Section 2.2 Eq 4: EC50 ~= 62 nM (ref 3 FDA EUA); NirmatrelvirExperiments.java line 116: EC50 = 62
  })

  model({
    # 1. Individual parameters (deterministic; ritonavir boosting via CONMED_RTV)
    ka <- exp(lka) * (1 - CONMED_RTV + cov_rtv_ka * CONMED_RTV)
    kel <- exp(lkel) * (1 - CONMED_RTV + cov_rtv_kel * CONMED_RTV)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot) * (1 - CONMED_RTV + cov_rtv_fdepot * CONMED_RTV)
    ec50 <- exp(lec50)

    # 2. ODE system (Equation 3, mass-balance form in mg; dividing both states
    #    by vc/1000 yields c(t) and N(t) in ng/mL identically)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 3. Relative bioavailability
    f(depot) <- fdepot

    # 4. Observations: central/lung concentration N(t) in ng/mL, stomach
    #    concentration c(t) in ng/mL, molar concentration in nM (molar mass
    #    499.535 g/mol, NirmatrelvirExperiments.java line 117), and Hill
    #    viral-production inhibition efficacy eta_N(N(t)) in [0, 1] (Eq 4).
    Cc <- central / vc * 1000
    Cdepot <- depot / vc * 1000
    Cc_nm <- Cc * 1000 / 499.535
    eff <- Cc_nm / (ec50 + Cc_nm)
  })
}
