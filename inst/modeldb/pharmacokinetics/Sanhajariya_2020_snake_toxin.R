Sanhajariya_2020_snake_toxin <- function() {
  description <- paste(
    "Methodology reference. Molecular-weight-dependent one-compartment population PK",
    "simulation model for individual snake-venom protein toxins in humans (Sanhajariya 2020).",
    "Typical clearance (CL, L/h) and volume of distribution (V, L) are predicted from toxin",
    "molecular weight (MW in g/mol, converted to kDa) using log-linear regressions calibrated",
    "on 18 literature proteins and allometrically scaled snake toxins (Appendix A Table A1,",
    "Figures A1-A2, Appendix B). Supports subcutaneous depot dosing into 'depot' (ka = 1.4 1/h,",
    "F = 1, Equation 5 'likely field case') and instantaneous IV bolus dosing into 'central'",
    "(Equation 4 'best field case'). Exponential between-subject variability (omega_CL^2 = 0.175,",
    "omega_V^2 = 0.0852) and combined residual error (propSd = 0.217, addSd = 0.001) are taken",
    "from Sanhajariya 2018 (Table A2). All parameters are fixed() because the paper is an in",
    "silico SSE study reporting no fitted NONMEM estimates; trial-level prior uncertainty",
    "(sigma_prior,lnCL = 1.6528, sigma_prior,lnV = 0.7525) is set to 0 here (matching Supplement",
    "S1 'perfect case'). Whole-venom profiles are formed by summing component toxin profiles.",
    sep = " "
  )
  reference <- paste(
    "Sanhajariya S, Isbister GK, Duffull SB. The Influence of the Different Disposition",
    "Characteristics of Snake Toxins on the Pharmacokinetics of Snake Venom.",
    "Toxins (Basel). 2020;12(3):188. doi:10.3390/toxins12030188. PMID 32188075.",
    "PMCID PMC7150903. Between-subject variability and residual error constants inherited",
    "from Sanhajariya et al. (2018) Toxins (Basel) 10(2):73; see",
    "modellib('Sanhajariya_2018_snake_venom').",
    sep = " "
  )
  vignette <- "Sanhajariya_2020_snake_toxin"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "dose_unit", concentration = "dose_unit/L")

  compartmentData <- list(
    depot = list(
      analyte = "snake venom toxin",
      units = "dose_unit",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "snake venom toxin",
      units = "dose_unit",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    MW = list(
      description = "Molecular weight of the snake-venom protein toxin component",
      units = "g/mol",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied in g/mol (equivalently Da) per the canonical MW register entry and",
        "converted internally to kDa via mw_kda = MW / 1000 before entering the Appendix A/B",
        "log-linear regressions. Calibrated over 3.5-149 kDa (3,500-149,000 g/mol, Table A1);",
        "simulated Table 2 venom mixtures span 10-100 kDa (10,000-100,000 g/mol). Property of",
        "each simulated toxin component rather than of the patient.",
        sep = " "
      ),
      source_name = "MW"
    )
  )

  population <- list(
    species = "human (in silico virtual patients; prior regressions calibrated from 18 literature human and allometrically scaled protein PK records)",
    n_subjects = 100L,
    n_studies = 100L,
    age_range = "Not applicable (in silico virtual patients; Table A1 reference proteins scaled to a 70 kg adult human).",
    weight_range = "70 kg assumed adult reference weight for allometric scaling of animal snake toxins and per-kg protein clearances in Table A1.",
    sex_female_pct = "Not applicable (in silico virtual patients).",
    race_ethnicity = "Not applicable (in silico virtual patients).",
    disease_state = "Virtual snake envenomation across 16 toxin admixtures (A1-J, 2-9 toxins each); Mixture J approximates Sri Lankan hump-nosed pit viper (Hypnale hypnale) venom composition (Tan et al. 2015, Table 1).",
    dose_range = "Arbitrary total venom dose indexed to 10,000 dose_unit split across component toxins by Table 2 relative abundance fractions; administered either as an instantaneous IV bolus into central (Eq. 4, best field case) or SC depot injection into depot with F = 1 and ka = 1.4 1/h (Eq. 5, likely field case).",
    regions = "Not applicable (in silico simulation study; Hypnale hypnale venom composition from Sri Lanka).",
    notes = paste(
      "Stochastic simulation and estimation (SSE) study conducted in MATLAB 2018a (simulation)",
      "and NONMEM 7.3 (estimation). Sixteen toxin mixtures x 2 input routes x 100 replicated",
      "virtual studies x 100 virtual patients per study (320,000 simulated profiles, 12 blood",
      "samples per patient). Prior MW-PK regressions (Appendix A Figs A1-A2) were fitted to 18",
      "literature proteins (Table A1, 3.5-149 kDa: human protein drugs plus Naja sumatrana",
      "neurotoxin, cardiotoxin, and PLA2 allometrically scaled to 70 kg humans). No fitted",
      "NONMEM parameter estimates are reported in the paper; this model packages the Appendix",
      "A/B generative simulation model for individual toxins with trial-level sigma_prior set",
      "to 0 (Supplement S1 perfect case). Composite whole-venom concentration is obtained by",
      "summing component toxin profiles across a mixture's MWs and dose fractions.",
      sep = " "
    )
  )

  ini({
    # Log-linear MW regression intercepts and slopes (Appendix A Figs A1-A2, Appendix B)
    lcl       <- fixed(2.566);    label("Clearance intercept at MW = 0 kDa (L/h)")                                 # Appendix A Fig A1 and Appendix B: ln(CL) = -0.04548 * MW + 2.566
    lvc       <- fixed(3.117);    label("Volume of distribution intercept at MW = 0 kDa (L)")                      # Appendix A Fig A2 and Appendix B: ln(V) = -0.01073 * MW + 3.117
    cov_mw_cl <- fixed(-0.04548); label("Log-linear slope of molecular weight on clearance (1/kDa)")               # Appendix A Fig A1 and Appendix B: ln(CL) = -0.04548 * MW + 2.566
    cov_mw_vc <- fixed(-0.01073); label("Log-linear slope of molecular weight on volume of distribution (1/kDa)")  # Appendix A Fig A2 and Appendix B: ln(V) = -0.01073 * MW + 3.117

    # Subcutaneous depot absorption parameters (Section 5.1.3 Eq 5)
    lka       <- fixed(log(1.4)); label("First-order subcutaneous absorption rate constant (1/h)")                 # Section 5.1.3 Eq 5: ka = 1.4 h^-1 (t1/2,abs ~ 0.5 h, Tmax ~ 1.5 h)
    lfdepot   <- fixed(log(1));   label("Subcutaneous bioavailability (fraction)")                                 # Section 5.1.3 Eq 5: F = 1

    # Subject-level exponential BSV variances (Section 5.1.3 Eq 3, Appendix B Table A2;
    # inherited from Sanhajariya 2018 [18])
    etalcl ~ fixed(0.175)   # Appendix B Table A2: omega_CL^2 = 0.175 (44% BSV from Sanhajariya 2018)
    etalvc ~ fixed(0.0852)  # Appendix B Table A2: omega_V^2 = 0.0852 (30% BSV from Sanhajariya 2018)

    # Combined residual unexplained variability (Section 5.1.3 Eq 6, Appendix B Table A2;
    # inherited from Sanhajariya 2018 [18])
    propSd <- fixed(0.217); label("Proportional residual error SD (fraction)")                                     # Section 5.1.3 Eq 6 and Appendix B Table A2: sigma_prop = 0.217
    addSd  <- fixed(0.001); label("Additive residual error SD (dose_unit/L)")                                      # Section 5.1.3 Eq 6 and Appendix B Table A2: sigma_add = 0.001
  })

  model({
    # Convert canonical MW (g/mol = Da) to kDa for Appendix A/B regressions
    mw_kda <- MW / 1000

    # Individual toxin PK parameters (Appendix A/B regressions + Eq 3 exponential BSV;
    # trial-level prior uncertainty sigma_prior set to 0 per Supplement S1 perfect case)
    cl     <- exp(lcl + cov_mw_cl * mw_kda + etalcl)
    vc     <- exp(lvc + cov_mw_vc * mw_kda + etalvc)
    ka     <- exp(lka)
    fdepot <- exp(lfdepot)

    # First-order elimination rate constant
    kel <- cl / vc

    # One-compartment disposition with subcutaneous depot (Eq 5, likely field case).
    # Dose into cmt = 'depot' for SC depot administration (Eq 5) or into
    # cmt = 'central' for instantaneous IV bolus administration (Eq 4, best field case).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    f(depot) <- fdepot

    # Plasma toxin concentration (dose_unit/L) with combined residual error (Eq 6)
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
