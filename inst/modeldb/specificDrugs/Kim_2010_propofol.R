Kim_2010_propofol <- function() {
  description <- paste(
    "Three-compartment Schnider pharmacokinetic model for propofol linked to an",
    "effect-site compartment (ke0 = 0.3692 /min) and probit concentration-response",
    "model for probability of loss of responsiveness (LOR) in 90 ASA physical",
    "status I female surgical patients undergoing gynecologic surgery under",
    "propofol target-controlled infusion (Kim 2010). Plasma PK parameters",
    "(Vc, Cl1, Cl2, V2, K13, K31) and covariate equations (AGE on V2 and Cl2;",
    "WT, LBM, and HT on Cl1) are fixed to the Schnider 1998 model printed in",
    "Kim 2010 Table 2. The plasma-effect-site equilibrium rate constant ke0 was",
    "titrated via the Concentration-Probability-Time link method (primary;",
    "ke0 = 0.3692 /min, t1/2ke0 = 1.87 min; secondary median-Ce minimal-",
    "discrepancy method gave 0.3788 /min). Effect-site concentration drives",
    "the probit probability of LOR (Ce50 = 4.52 ug/mL, Ce95 = 5.82 ug/mL).",
    "Deterministic structural PK-PD model (no IIV or residual error estimated",
    "in the source).",
    sep = " "
  )
  reference <- paste(
    "Kim JY, Park SY, Park SK, Kim JS, Min SK. (2010). Titration of the plasma",
    "effect site equilibrium rate constant of propofol; a link method of",
    "'Concentration-Probability-Time'. Korean J Anesthesiol 58(3):231-238.",
    "doi:10.4097/kjae.2010.58.3.231. PMID: 20498770. PMCID: PMC2872834.",
    "Plasma PK parameters from Schnider TW, Minto CF, Gambus PL, Andresen C,",
    "Goodale DB, Shafer SL. (1998). Anesthesiology 88(5):1170-1182.",
    "doi:10.1097/00000542-199805000-00006.",
    sep = " "
  )
  vignette <- "Kim_2010_propofol"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effects centred at 53 years on fast peripheral volume",
        "V2 = 18.9 - 0.391 * (AGE - 53) and fast inter-compartmental clearance",
        "Cl2 = 1.29 - 0.024 * (AGE - 53) (Kim 2010 Table 2 footnote).",
        "Cohort eligibility 20-60 years; group means +/- SD: 34.7 +/- 6.9,",
        "36.6 +/- 8.1, and 36.2 +/- 10.5 years (Table 1)."
      ),
      source_name = "age"
    ),
    WT = list(
      description = "Total body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect centred at 77 kg on elimination clearance Cl1",
        "(Kim 2010 Table 2 footnote: +0.0456 * (mass - 77)).",
        "Cohort eligibility 70%-150% ideal body weight; group means +/- SD:",
        "56.6 +/- 6.9, 57.4 +/- 6.3, and 58.4 +/- 7.9 kg (Table 1)."
      ),
      source_name = "mass"
    ),
    LBM = list(
      description = "Lean body mass at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect centred at 59 kg on elimination clearance Cl1",
        "(Kim 2010 Table 2 footnote: -0.0681 * (lbm - 59)).",
        "Table 1 reports baseline LBM (group means +/- SD: 42.1 +/- 3.29,",
        "41.9 +/- 3.10, and 41.2 +/- 4.50 kg), matching the James female",
        "formula 1.07 * WT - 148 * (WT / HT)^2 used internally by STANPUMP."
      ),
      source_name = "lbm"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect centred at 177 cm on elimination clearance Cl1",
        "(Kim 2010 Table 2 footnote: +0.0264 * (height - 177)).",
        "Group means +/- SD: 161.3 +/- 4.0, 158.9 +/- 4.8, and 158.6 +/- 6.3 cm",
        "(Table 1)."
      ),
      source_name = "height"
    )
  )

  compartmentData <- list(
    central = list(analyte = "propofol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "propofol", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "propofol", units = "mg", specimen = "not applicable", verified = TRUE),
    effect = list(analyte = "propofol", units = "ug/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 90L,
    n_studies = 1L,
    age_range = "20-60 years (group means +/- SD: Group I 34.7 +/- 6.9, Group II 36.6 +/- 8.1, Group III 36.2 +/- 10.5 years; Table 1)",
    weight_range = "group means +/- SD: Group I 56.6 +/- 6.9, Group II 57.4 +/- 6.3, Group III 58.4 +/- 7.9 kg (70%-150% ideal body weight; Table 1)",
    height_range = "group means +/- SD: Group I 161.3 +/- 4.0, Group II 158.9 +/- 4.8, Group III 158.6 +/- 6.3 cm (Table 1)",
    lbm_range = "group means +/- SD: Group I 42.1 +/- 3.29, Group II 41.9 +/- 3.10, Group III 41.2 +/- 4.50 kg (Table 1)",
    bsa_range = "group means +/- SD: Group I 1.59 +/- 0.09, Group II 1.58 +/- 0.09, Group III 1.58 +/- 0.13 m^2 (Table 1)",
    sex_female_pct = 100,
    disease_state = paste(
      "ASA physical status I female patients scheduled for gynecologic surgery",
      "under general anesthesia (excluded: <70% or >150% ideal body weight,",
      "CNS medications, chronic pain, neurological disorders)"
    ),
    dose_range = paste(
      "Intravenous propofol (1% Diprivan) target-controlled infusion via",
      "STANPUMP / Graseby 3500 (max 1,200 mL/h) targeting plasma concentration",
      "5.4 (Group I, n = 30), 8.1 (Group II, n = 30), or 10.8 ug/mL (Group III,",
      "n = 30); mean propofol infused until LOR 138.1 +/- 28.05, 118.5 +/- 18.74,",
      "and 107.3 +/- 20.83 mg (Table 3)"
    ),
    regions = "South Korea (Ajou University Hospital, Suwon)",
    co_medication = "Glycopyrrolate 0.2 mg IV premedication and lidocaine 30 mg IV prior to propofol; no other sedatives before or during the 10-min study period",
    notes = paste(
      "Demographics and hemodynamics from Kim 2010 Table 1 (30 subjects per",
      "TCI group, no significant inter-group differences). LOR assessed every",
      "10 s by a blinded investigator via mild shoulder prodding and verbal",
      "command to open eyes."
    )
  )

  ini({
    # Schnider 1998 three-compartment propofol PK model, held constant during
    # ke0 titration (Kim 2010 Table 2 and footnote).
    lvc <- fixed(log(4.27)); label("Central compartment volume Vc from Schnider 1998 (L)") # Table 2: Vc = 4.27 L
    lcl <- fixed(log(1.89)); label("Elimination clearance Cl1 at WT 77 kg, LBM 59 kg, HT 177 cm from Schnider 1998 (L/min)") # Table 2 footnote: Cl1 intercept = 1.89 L/min
    cov_wt_cl <- fixed(0.0456); label("Linear slope of Cl1 on body weight from Schnider 1998 (L/min/kg)") # Table 2 footnote: +0.0456 (mass - 77)
    cov_lbm_cl <- fixed(-0.0681); label("Linear slope of Cl1 on lean body mass from Schnider 1998 (L/min/kg)") # Table 2 footnote: -0.0681 (lbm - 59)
    cov_ht_cl <- fixed(0.0264); label("Linear slope of Cl1 on height from Schnider 1998 (L/min/cm)") # Table 2 footnote: +0.0264 (height - 177)
    lq <- fixed(log(1.29)); label("Fast inter-compartmental clearance Cl2 at age 53 years from Schnider 1998 (L/min)") # Table 2 footnote: Cl2 intercept = 1.29 L/min
    cov_age_q <- fixed(-0.024); label("Linear slope of Cl2 on age from Schnider 1998 (L/min/year)") # Table 2 footnote: -0.024 (age - 53)
    lvp <- fixed(log(18.9)); label("Fast peripheral compartment volume V2 at age 53 years from Schnider 1998 (L)") # Table 2 footnote: V2 intercept = 18.9 L
    cov_age_vp <- fixed(-0.391); label("Linear slope of V2 on age from Schnider 1998 (L/year)") # Table 2 footnote: -0.391 (age - 53)
    lk13 <- fixed(log(0.1958)); label("Central to slow peripheral rate constant K13 from Schnider 1998 (1/min)") # Table 2: K13 = 0.1958 /min
    lk31 <- fixed(log(0.0035)); label("Slow peripheral to central rate constant K31 from Schnider 1998 (1/min)") # Table 2: K31 = 0.0035 /min

    # Kim 2010 effect-site link and probit LOR pharmacodynamics (primary
    # Concentration-Probability-Time link method, Results p. 236, Fig. 4,
    # Table 5; secondary median-Ce minimal-discrepancy method gave
    # ke0 = 0.3788 /min, Ce50 = 4.56 ug/mL, Ce95 = 5.86 ug/mL).
    lke0 <- log(0.3692); label("Plasma-effect-site equilibrium rate constant ke0, primary link method (1/min)") # Results p. 236, Fig. 4, Table 5: ke0 = 0.3692 /min
    lec50 <- log(4.52); label("Effect-site propofol concentration for 50% probability of LOR Ce50 (ug/mL)") # Table 5 (ke0 = 0.3692 /min): Ce50 = 4.52 ug/mL (95% CI 4.46-4.57)
    slope <- 1.265272; label("Probit slope of LOR probability on effect-site concentration, derived from Ce50 and Ce95 (mL/ug)") # Table 5 (ke0 = 0.3692 /min): qnorm(0.95) / (Ce95 - Ce50) = 1.644854 / (5.82 - 4.52) = 1.265272 mL/ug
  })

  model({
    # 1. Individual PK parameters (Kim 2010 Table 2; Schnider 1998 additive
    #    linear covariate equations).
    vc <- exp(lvc)
    cl <- exp(lcl) + cov_wt_cl * (WT - 77) + cov_lbm_cl * (LBM - 59) + cov_ht_cl * (HT - 177)
    q <- exp(lq) + cov_age_q * (AGE - 53)
    vp <- exp(lvp) + cov_age_vp * (AGE - 53)

    # 2. Micro-constants (Kim 2010 Table 2).
    kel <- cl / vc
    k12 <- q / vc
    k13 <- exp(lk13)
    k21 <- q / vp
    k31 <- exp(lk31)
    ke0 <- exp(lke0)

    # 3. Three-compartment mammillary PK ODEs (amounts in mg, time in min).
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Plasma concentration (mg/L = ug/mL).
    Cc <- central / vc

    # 4. Effect-site compartment (ug/mL; negligible mass transfer, k1e = ke0).
    d/dt(effect) <- ke0 * (Cc - effect)

    # 5. Probit concentration-response model for probability of loss of
    #    responsiveness (LOR) (Kim 2010 Methods p. 234, Fig. 3, Table 5).
    ec50 <- exp(lec50)
    prob_lor <- pnorm(slope * (effect - ec50))
  })
}
