Sichova_2025_hexahydrocannabinol_9S_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment population PK model with first-order",
    "absorption, absorption lag time, and first-order elimination for",
    "(9S)-hexahydrocannabinol ((9S)-HHC) in serum of male Wistar rats",
    "following a single intragastric gavage dose of a 1:1 epimer mixture of",
    "(9R)-HHC and (9S)-HHC (10 mg/kg total HHC; 5 mg/kg per epimer in",
    "sunflower oil). Fitted in Monolix Suite 2021R2 (SAEM) on absolute",
    "per-animal volume (Vd/F, mL) and clearance (CL/F, mL/h); no covariates",
    "were included. Compared with (9R)-HHC, (9S)-HHC shows ~52% higher",
    "apparent clearance (3732.1 vs 2457.4 mL/h) with similar absorption and",
    "distribution parameters. Because Ka (0.41 1/h) is smaller than",
    "kel = CL/Vd (1.94 1/h), the model exhibits flip-flop kinetics.",
    "Inter-individual variability (log-normal random effects) and residual",
    "unexplained variability magnitudes were not reported in the source",
    "publication and are held at zero, so simulations reflect typical values.",
    "See the companion file Sichova_2025_hexahydrocannabinol_9R_rat for the",
    "separately fitted (9R)-HHC epimer model.",
    sep = " "
  )
  reference <- paste(
    "Sichova K, Mallarino B, Janeckova L, Palivec P, Vagnerova M,",
    "Vejmola C, Nikolic M, Ladislavova L, Mazochova K, Rysanek P, Sima M,",
    "Safanda A, Hiep BQ, Koutrouli IRA, Kuchar M, Palenicek T (2025).",
    "Hexahydrocannabinol: pharmacokinetics, systemic toxicity, and acute",
    "behavioral effects in Wistar rats.",
    "Int J Neuropsychopharmacol 28(8):pyaf041.",
    "doi:10.1093/ijnp/pyaf041. PMID: 40643195. PMCID: PMC12342381.",
    sep = " "
  )
  vignette <- "Sichova_2025_hexahydrocannabinol_rat"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "(9S)-hexahydrocannabinol",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "(9S)-hexahydrocannabinol",
      units = "ng",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 48L,
    n_studies = 1L,
    weight_range = "200-275 g at start of behavioral testing",
    sex_female_pct = 0,
    disease_state = "Healthy male Wistar rats (VELAZ, Prague, Czech Republic)",
    dose_range = paste(
      "Single 10 mg/kg intragastric gavage of a 1:1 mixture of (9R)-HHC and",
      "(9S)-HHC (5 mg/kg of each epimer) dissolved in sunflower oil at",
      "0.5 mL/kg."
    ),
    regions = "Czech Republic (National Institute of Mental Health, Klecany; Charles University and UCT Prague)",
    notes = paste(
      "Destructive sampling by decapitation at 0.5, 1, 2, 4, 8, and 24 h",
      "post-dose (n = 8 rats per time point; 48 male rats total: 8 naive",
      "rats at 0.5 h plus 40 rats previously used in behavioral tasks).",
      "Serum (9R)-HHC and (9S)-HHC were quantified by LC-MS/MS (LLOQ",
      "1 ng/mL in serum, 10 ng/g in brain tissue). Brain concentrations",
      "were measured descriptively and not modeled compartmentally.",
      "Toxicity (OECD 423, n = 9 female rats) and behavioral tests (n = 80",
      "male rats) were analyzed separately without PK/PD modeling.",
      "See Sichova 2025 Materials and Methods and Table 1."
    )
  )

  ini({
    # Structural parameters -- Sichova 2025 Table 1, 'S-HHC population PK model'
    # Parameterized in terms of Tlag, Ka, Vd/F (mL), and CL/F (mL/h); all four
    # were estimated in Monolix Suite 2021R2 (SAEM). Dose in ng with Vd/F in mL
    # yields serum concentration directly in ng/mL.
    ltlag <- log(0.49);   label("Absorption lag time Tlag (h)")                     # Table 1, S-HHC Tlag = 0.49 h (RSE 10.0%)
    lka   <- log(0.41);   label("First-order absorption rate constant Ka (1/h)")    # Table 1, S-HHC Ka = 0.41 1/h (RSE 18.8%)
    lvc   <- log(1925.9); label("Apparent volume of distribution Vd/F (mL)")        # Table 1, S-HHC Vd/F = 1925.9 mL (RSE 33.4%)
    lcl   <- log(3732.1); label("Apparent clearance CL/F (mL/h)")                   # Table 1, S-HHC CL/F = 3732.1 mL/h (RSE 23.8%)

    # Inter-individual variability -- Methods states 'The model parameters were
    # assumed to be log-normally distributed' and Figure 1 displays 90%
    # prediction intervals from Simulx Monte Carlo simulations, but no omega
    # estimates are reported anywhere in the paper. Held at zero rather than
    # invented; see vignette Assumptions and deviations.
    etaltlag ~ fixed(0)  # Methods: log-normal IIV assumed; omega(Tlag) not reported in Table 1 or text
    etalka   ~ fixed(0)  # Methods: log-normal IIV assumed; omega(Ka) not reported in Table 1 or text
    etalvc   ~ fixed(0)  # Methods: log-normal IIV assumed; omega(Vd/F) not reported in Table 1 or text
    etalcl   ~ fixed(0)  # Methods: log-normal IIV assumed; omega(CL/F) not reported in Table 1 or text

    # Residual unexplained variability -- error model form and magnitudes are
    # not reported in Sichova 2025. Both proportional and additive terms are
    # declared and held at zero; see vignette Assumptions and deviations.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)")  # Sichova 2025: residual error model and magnitude not reported
    addSd  <- fixed(0); label("Additive residual error; not reported (ng/mL)")         # Sichova 2025: residual error model and magnitude not reported
  })

  model({
    # 1. Individual parameters (log-normal distribution per Methods)
    tlag <- exp(ltlag + etaltlag)
    ka   <- exp(lka + etalka)
    vc   <- exp(lvc + etalvc)
    cl   <- exp(lcl + etalcl)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment oral ODE system with absorption lag time
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Lag time on oral depot
    alag(depot) <- tlag

    # 5. Serum concentration (ng / mL = ng/mL) and residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
