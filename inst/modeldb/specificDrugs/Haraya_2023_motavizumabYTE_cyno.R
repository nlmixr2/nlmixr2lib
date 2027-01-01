Haraya_2023_motavizumabYTE_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey) with allometric projection to humans.",
    "Linear two-compartment intravenous PK model of Motavizumab-YTE (MEDI-524-YTE),",
    "an anti-respiratory syncytial virus IgG1 monoclonal antibody carrying the M252Y/S254T/T256E (YTE)",
    "FcRn-binding Fc mutations (Haraya 2023). Typical values are the cynomolgus",
    "monkey parameters of Table 1 at a 3 kg reference weight; clearances and volumes",
    "scale with body weight (WT) using the exponents Haraya 2023 optimised for",
    "FcRn-engineered antibodies (CL 0.55, Q 0.6, Vc 0.95, Vp 0.95), so WT = 3 kg",
    "gives the monkey model and a human body weight gives the predicted human",
    "profile of Figure 3. Typical values only: no between-subject variability or",
    "residual error is reported. Companion models: the other eight",
    "Haraya_2023_*_cyno antibodies of Table 1."
  )
  reference <- paste(
    "Haraya K, Tsutsui H, Komori Y, Tachibana T. Translational Approach for",
    "Predicting Human Pharmacokinetics of Engineered Therapeutic Monoclonal",
    "Antibodies with Increased FcRn-Binding Mutations. BioDrugs. 2023;37(1):99-108.",
    "doi:10.1007/s40259-022-00566-2"
  )
  vignette <- "Haraya_2023_fcrn_engineered_mab_allometry"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "Motavizumab-YTE (MEDI-524-YTE)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "Motavizumab-YTE (MEDI-524-YTE)", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size covariate, referenced to a 3 kg cynomolgus monkey (the weight",
        "Haraya 2023 Methods applies when a source reports none). WT = 3 gives the",
        "monkey parameters; WT = 75 (the paper's default human weight) gives the",
        "predicted human parameters. The exponents were optimised for the",
        "monkey-to-human step, not for weight differences within a species."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "cynomolgus monkey (typical values) with allometric projection to human",
    n_subjects = NA,
    n_studies = NA,
    weight_range = "not reported per antibody; Haraya 2023 assumed 3 kg (monkey) and 75 kg (human) when a source gave no weight",
    disease_state = "healthy cynomolgus monkeys (preclinical PK); human projection compared against published clinical PK",
    dose_range = "single intravenous doses in the cited monkey and human studies",
    notes = paste(
      "Haraya 2023 collected linear two-compartment parameters of nine FcRn-engineered",
      "IgG1 antibodies from published monkey and human studies (Table 1; this antibody:",
      "refs 9, 11), refitting digitised profiles in SAAM II where a source printed no",
      "parameters. Only antibodies with linear, non-TMDD PK in both species were used."
    )
  )

  ini({
    # Table 1 prints weight-normalised cynomolgus monkey values (mL/day/kg, mL/kg);
    # they are converted to L/day and L at the 3 kg reference weight.
    lcl <- log(2.54 * 3 / 1000); label("Clearance at WT = 3 kg (L/day)") # Table 1, Motavizumab-YTE (MEDI-524-YTE), cynomolgus monkeys CL = 2.54 mL/day/kg
    lvc <- log(51 * 3 / 1000); label("Central volume at WT = 3 kg (L)") # Table 1, Motavizumab-YTE (MEDI-524-YTE), cynomolgus monkeys Vc = 51 mL/kg
    lq <- log(20.5 * 3 / 1000); label("Intercompartmental clearance at WT = 3 kg (L/day)") # Table 1, Motavizumab-YTE (MEDI-524-YTE), cynomolgus monkeys Q = 20.5 mL/day/kg
    lvp <- log(27.3 * 3 / 1000); label("Peripheral volume at WT = 3 kg (L)") # Table 1, Motavizumab-YTE (MEDI-524-YTE), cynomolgus monkeys Vp = 27.3 mL/kg

    # Optimised exponents for FcRn-engineered mAbs, chosen by grid search in 0.05 steps;
    # no uncertainty is reported.
    cov_wt_cl <- fixed(0.55); label("Allometric exponent on CL (unitless)") # Results 3.2 and Abstract, optimal exponent for CL = 0.55
    cov_wt_q <- fixed(0.6); label("Allometric exponent on Q (unitless)") # Results 3.2 and Abstract, optimal exponent for Q = 0.6
    cov_wt_vc <- fixed(0.95); label("Allometric exponent on Vc (unitless)") # Results 3.2 and Abstract, optimal exponent for Vc = 0.95
    cov_wt_vp <- fixed(0.95); label("Allometric exponent on Vp (unitless)") # Results 3.2 and Abstract, optimal exponent for Vp = 0.95

    # Not reported: the paper gives typical values only.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)")
  })

  model({
    # Methods 2.2 equations: P_human = P_monkey * (BW_human / BW_monkey)^e
    cl <- exp(lcl) * (WT / 3)^cov_wt_cl
    vc <- exp(lvc) * (WT / 3)^cov_wt_vc
    q <- exp(lq) * (WT / 3)^cov_wt_q
    vp <- exp(lvp) * (WT / 3)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg over L gives mg/L = ug/mL, the units of Figure 3.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
