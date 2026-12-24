vanOs_2024_ceftaroline <- function() {
  description <- paste0(
    "Semi-mechanistic target-site pharmacokinetic/pharmacodynamic model of ceftaroline against ",
    "methicillin-resistant Staphylococcus aureus (MRSA). The pharmacokinetic layer is the previously ",
    "reported two-compartment plasma model of Helfer et al. 2022, with separate muscle, subcutaneous ",
    "adipose and cerebrospinal-fluid (CSF) tissue compartments linked to the central compartment by ",
    "bidirectional intercompartmental clearance; its parameters describe unbound ceftaroline ",
    "concentrations and are reproduced here as fixed, inherited values (creatinine clearance on ",
    "clearance, body weight on the central volume). The pharmacokinetic model is coupled, for ",
    "simulation, to an in vitro time-kill pharmacodynamic model (sigmoidal Emax bacterial killing with ",
    "the minimum inhibitory concentration, MIC, entering the EC50 through a power function, plus a ",
    "concentration-driven adaptive-resistance compartment that empirically captures ceftaroline ",
    "regrowth). Three independent bacterial populations grow logistically towards a shared maximum ",
    "density and are killed by the unbound ceftaroline concentration in plasma, subcutaneous ISF and ",
    "muscle ISF respectively, so that one solve reproduces the paper's plasma- versus soft-tissue-driven ",
    "bacterial response. Doses are entered as milligrams of the administered prodrug ceftaroline ",
    "fosamil; the model converts to ceftaroline via the fixed bioavailability 0.883 (600 mg fosamil = ",
    "530 mg ceftaroline), assuming complete and instantaneous prodrug conversion. Companion model for ",
    "the second antibiotic of the same paper: vanOs_2024_lefamulin."
  )
  reference <- paste0(
    "van Os W, Pham AD, Eberl S, Minichmayr IK, van Hasselt JGC, Zeitlinger M. Integrative model-based ",
    "comparison of target site-specific antimicrobial effects: a case study with ceftaroline and lefamulin. ",
    "Int J Antimicrob Agents. 2024;63(5):107148. doi:10.1016/j.ijantimicag.2024.107148. ",
    "Pharmacodynamic parameter estimates: Table 3, column Ceftaroline. The ceftaroline prodrug correction ",
    "(600 mg fosamil = 530 mg ceftaroline, complete and instantaneous conversion) and the simulated ",
    "healthy population (creatinine clearance 90-150 mL/min, body weight 60-100 kg, CSF glucose 3.9 mmol/L) ",
    "are Methods section 2.2; the initial inoculum for the coupled bacterial-response simulations ",
    "(10^6 CFU/mL) is Methods section 2.7. The ceftaroline population pharmacokinetic model, its structural ",
    "differential equations and covariate relationships are adopted from Helfer VE, Zavascki AP, Zeitlinger ",
    "M, de Araujo BV, Dalla Costa T. Population Pharmacokinetic Modeling and Probability of Target ",
    "Attainment of Ceftaroline in Brain and Soft Tissues. Antimicrob Agents Chemother. 2022;66(10):e00741-22. ",
    "doi:10.1128/aac.00741-22 (final parameter estimates Table 2, covariate equations and differential ",
    "equations in the Results and the van Os 2024 Supplementary material)."
  )
  vignette <- "vanOs_2024_ceftaroline_lefamulin"
  units <- list(
    time = "h",
    dosing = "mg (ceftaroline fosamil, the administered prodrug)",
    concentration = "mg/L (unbound ceftaroline)"
  )

  # The three driven bacterial populations use the registry-wide "^bact_"
  # paper-specific compartment family; the per-site adaptive-resistance states
  # and the three microdialysis tissue compartments are paper-mechanistic.
  paper_specific_compartments <- c(
    "muscle",
    "subcutis",
    "csf",
    "bact_plasma",
    "bact_subcutis",
    "bact_muscle",
    "ar_plasma",
    "ar_subcutis",
    "ar_muscle"
  )

  compartmentData <- list(
    central = list(analyte = "ceftaroline (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ceftaroline (unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    muscle = list(
      analyte = "ceftaroline (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    subcutis = list(
      analyte = "ceftaroline (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    csf = list(analyte = "ceftaroline (unbound)", units = "mg", specimen = "CSF", verified = TRUE),
    bact_plasma = list(
      analyte = "MRSA (killed by unbound plasma concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_subcutis = list(
      analyte = "MRSA (killed by unbound subcutaneous ISF concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_muscle = list(
      analyte = "MRSA (killed by unbound muscle ISF concentration)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    ar_plasma = list(
      analyte = "adaptive-resistance fraction (plasma-driven population)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    ar_subcutis = list(
      analyte = "adaptive-resistance fraction (subcutaneous-driven population)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    ar_muscle = list(
      analyte = "adaptive-resistance fraction (muscle-driven population)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    MIC = list(
      description = paste0(
        "Minimum inhibitory concentration of ceftaroline against the MRSA isolate (broth microdilution). ",
        "Enters the EC50 of the bacterial-kill function through a power function (EC50_eff = EC50 * MIC^gamma). ",
        "The six study isolates had ceftaroline MICs of 0.25-2 mg/L (Table 2); the MRSA MIC90 is 1 mg/L ",
        "(Figure 5). Simulations should stay within the experimentally tested MIC range."
      ),
      units = "mg/L",
      type = "continuous",
      source_name = "MIC"
    ),
    CRCL = list(
      description = paste0(
        "Creatinine clearance estimated by the Cockcroft-Gault equation, reported in raw mL/min (not ",
        "BSA-normalized). Enters ceftaroline clearance via the Helfer 2022 exponential relationship, ",
        "centred at the development-cohort median of 125.7 mL/min. Adopted as a fixed, inherited effect."
      ),
      units = "mL/min",
      type = "continuous",
      source_name = "CRCL"
    ),
    WT = list(
      description = paste0(
        "Total body weight. Enters the ceftaroline central volume of distribution via the Helfer 2022 ",
        "exponential relationship, centred at the development-cohort reference of 76.5 kg. Adopted as a ",
        "fixed, inherited effect."
      ),
      units = "kg",
      type = "continuous",
      source_name = "WT"
    )
  )

  population <- list(
    species = "in vitro (MRSA); pharmacokinetics from healthy adults",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = paste0(
      "The ceftaroline pharmacokinetic model of Helfer et al. 2022 was built from 12 healthy volunteers ",
      "(plasma and muscle/subcutaneous microdialysis) and 9 neurosurgical patients (plasma and CSF); for ",
      "this study it was simulated for a healthy population with normal renal function (creatinine clearance ",
      "90-150 mL/min, body weight 60-100 kg, uniform distributions; CSF glucose 3.9 mmol/L). The ",
      "pharmacodynamic layer describes six MRSA isolates (ATCC 33592, DSM 23622 and four clinical ",
      "soft-tissue-infection strains)."
    ),
    strain = paste0(
      "Six MRSA isolates with ceftaroline MICs 0.25-2 mg/L (Table 2), covering 93% of the ceftaroline MIC ",
      "values reported for MRSA by EUCAST."
    ),
    model_system = paste0(
      "In vitro static time-kill experiments in cation-adjusted Mueller-Hinton broth at 37 degrees C, in ",
      "triplicate, inoculated at ~10^6 CFU/mL, with ceftaroline at 0.125-8x MIC in two-fold steps plus a ",
      "growth control, sampled at 0, 2, 4, 6, 8, 10 and 24 h. The limit of detection was 50 CFU/mL; ",
      "observations below it were handled with the M3 method."
    ),
    dose_range = "Standard ceftaroline dosage used for the target-site simulations: ceftaroline fosamil 600 mg every 12 h as a 1 h intravenous infusion.",
    regions = "Austria (Medical University of Vienna)",
    notes = paste0(
      "The in vitro pharmacodynamic model was estimated in NONMEM 7.4 (Laplacian with interaction), PsN ",
      "5.3.0 and Pirana 21.11.1. The ceftaroline pharmacokinetic parameters are inherited from Helfer et ",
      "al. 2022 and are not re-estimated here, hence fixed(); the concentrations are unbound (Helfer fitted ",
      "plasma data corrected by 20% protein binding). The central volume uses the healthy-subject form of ",
      "the Helfer covariate equation (base 18 L); the neurosurgical-patient adjustment (+48.1% on V1) and ",
      "the CSF-glucose effect on CSF penetration are omitted because the comparison is in healthy subjects ",
      "with CSF glucose fixed at 3.9 mmol/L, leaving the CSF intercompartmental clearance at its reference ",
      "value. The CSF compartment is retained for structural fidelity to the adopted model but is not used ",
      "as a bacterial-kill driver (the paper compares MRSA soft-tissue effects). The in vitro degradation ",
      "rate kdeg is an experimental-tube artifact and is not applied in the coupled simulation. No ",
      "inter-individual variability was estimated on the pharmacodynamic parameters; the random effects are ",
      "the pharmacokinetic ones inherited from Helfer 2022. The coupled Monte-Carlo simulations ",
      "(Methods 2.7) propagated the PK inter-individual variability but not the residual variability of ",
      "either model, and set the bacterial population at time zero to 10^6 CFU/mL."
    )
  )

  ini({
    # ---- Ceftaroline pharmacokinetics (Helfer 2022 Table 2; inherited) -----
    # Not estimated in this paper, hence fixed(). Concentrations are unbound.
    # Creatinine-clearance effect on CL (0.00495 per mL/min, centred 125.7) and
    # body-weight effect on Vc (0.0119 per kg, centred 76.5) are fixed inherited
    # coefficients inlined in model().
    lcl <- fixed(log(12.8)); label("Clearance at the reference creatinine clearance (L/h)")   # Helfer Table 2: CL 12.8
    lvc <- fixed(log(18)); label("Central volume of distribution in healthy subjects Vc (L)") # Helfer Table 2: V1 18 (healthy form)
    lq  <- fixed(log(4.57)); label("Intercompartmental clearance central-peripheral Q (L/h)") # Helfer Table 2: Q2 4.57
    lvp <- fixed(log(8.11)); label("Peripheral volume of distribution Vp (L)")                # Helfer Table 2: V2 8.11
    qin_mus  <- fixed(5.96);   label("Intercompartmental clearance into muscle Qin,mus (L/h)")   # Helfer Table 2: Qin,muscle 5.96
    qout_mus <- fixed(11.4);   label("Intercompartmental clearance out of muscle Qout,mus (L/h)") # Helfer Table 2: Qout,muscle 11.4
    vmus     <- fixed(3.91);   label("Muscle ISF volume Vmus (L)")                               # Helfer Table 2: Vmuscle 3.91, fixed (physiological)
    qin_sub  <- fixed(3.3);    label("Intercompartmental clearance into subcutaneous tissue Qin,sub (L/h)")  # Helfer Table 2: Qin,subcutaneous 3.3
    qout_sub <- fixed(5.69);   label("Intercompartmental clearance out of subcutaneous tissue Qout,sub (L/h)") # Helfer Table 2: Qout,subcutaneous 5.69
    vsub     <- fixed(2.29);   label("Subcutaneous ISF volume Vsub (L)")                         # Helfer Table 2: Vsubcutaneous 2.29, fixed (physiological)
    qin_csf  <- fixed(0.00142); label("Intercompartmental clearance into CSF at reference glucose Qin,CSF (L/h)")  # Helfer Table 2: Qin,CSF 1.42 mL/h, at CSF glucose 3.9
    qout_csf <- fixed(0.0163);  label("Intercompartmental clearance out of CSF Qout,CSF (L/h)")  # Helfer Table 2: Qout,CSF 16.3 mL/h
    vcsf     <- fixed(0.15);    label("CSF volume VCSF (L)")                                      # Helfer Table 2: VCSF 0.15, fixed
    f_fosamil <- fixed(0.8833); label("Bioavailability converting ceftaroline fosamil dose to ceftaroline (fraction)") # Methods 2.2: 600 mg fosamil = 530 mg ceftaroline

    # ---- In vitro pharmacodynamic model (Table 3, Ceftaroline) -------------
    # Shared bacteria-related parameters (estimated jointly for both drugs of
    # the paper); the same values appear in vanOs_2024_lefamulin.
    kg        <- 1.01; label("Bacterial growth rate constant kg (1/h)")        # Table 3: kg 1.01, %RSE 2.9
    log10bmax <- 8.57; label("Maximum bacterial density Bmax (log10 CFU/mL)")  # Table 3: Bmax 8.57, %RSE 0.4

    emax  <- 2.37;  label("Maximum drug effect rate constant Emax (1/h)")                       # Table 3 (Ceftaroline): Emax 2.37, %RSE 4.1
    ec50  <- 0.549; label("Unbound concentration at half-maximal effect at MIC 1 mg/L, EC50 (mg/L)") # Table 3 (Ceftaroline): EC50 0.549, %RSE 3.2
    hill  <- 1.76;  label("Hill coefficient in the drug-effect equation (unitless)")            # Table 3 (Ceftaroline): h 1.76, %RSE 5.4
    gamma <- 0.841; label("Power exponent of the MIC-EC50 relationship (unitless)")             # Table 3 (Ceftaroline): gamma 0.841, %RSE 2.9

    kar   <- 0.108; label("Rate constant of adaptive-resistance development kAR (L/(mg*h))")    # Table 3 (Ceftaroline): kAR 0.108, %RSE 18.2
    armax <- 0.44;  label("Maximum fractional reduction in drug effect from adaptive resistance ARmax (fraction)") # Table 3 (Ceftaroline): ARmax 0.44, %RSE 5.3

    # The in vitro zero-order drug degradation rate kdeg (Table 3: -0.012) is an
    # experimental-tube artifact and is NOT carried into this coupled model,
    # where the driving concentration is the PK model output.

    # Coupled-simulation initial inoculum (Methods 2.7): the in vitro fitted
    # initial size was CFUt0 5.87 log10 CFU/mL (Table 3), but the target-site
    # bacterial-response simulations set the population at time zero to 10^6.
    log10cfu0 <- fixed(6); label("Bacterial population at time zero, coupled simulation (log10 CFU/mL)") # Methods 2.7

    # ---- Pharmacokinetic inter-individual variability (Helfer Table 2, CV%) -
    # omega^2 = log(CV^2 + 1); inherited from Helfer 2022, hence fixed().
    etalcl      ~ fixed(0.033296) # Helfer Table 2: IIV CL 18.4 %CV
    etalvc      ~ fixed(0.026222) # Helfer Table 2: IIV V1 16.3 %CV
    etaqin_mus ~ fixed(0.086178) # Helfer Table 2: IIV Qin,muscle 30 %CV
    etaqin_sub ~ fixed(0.105161) # Helfer Table 2: IIV Qin,subcutaneous 33.3 %CV
    etaqin_csf ~ fixed(0.286513) # Helfer Table 2: IIV Qin,CSF and Qout,CSF 57.6 %CV (shared between Qin,CSF and Qout,CSF)

    # ---- Residual unexplained variability (Table 3) ------------------------
    # One additive error on the log10 bacterial count was estimated in vitro
    # (RUVadd 0.605); it is applied to each site output, so the three
    # parameters below carry the same single Table 3 value.
    addSd_CFU_plasma <- 0.605; label("Additive residual SD on the log10 plasma-driven count (log10 CFU/mL)")   # Table 3 (Ceftaroline): RUVadd 0.605, %RSE 2.3
    addSd_CFU_subcutis <- 0.605; label("Additive residual SD on the log10 subcutis-driven count (log10 CFU/mL)") # Table 3 (Ceftaroline): RUVadd 0.605
    addSd_CFU_muscle <- 0.605; label("Additive residual SD on the log10 muscle-driven count (log10 CFU/mL)")   # Table 3 (Ceftaroline): RUVadd 0.605
  })

  model({
    eps <- 1e-30

    # ---- Individual pharmacokinetic parameters (Helfer 2022 covariate model)-
    # CL = 12.8*exp(0.00495*(CrCL-125.7)); Vc = 18*exp(0.0119*(WT-76.5)) healthy.
    cl <- exp(lcl + 0.00495 * (CRCL - 125.7) + etalcl)
    vc <- exp(lvc + 0.0119 * (WT - 76.5) + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    qinm <- qin_mus * exp(etaqin_mus)
    qins <- qin_sub * exp(etaqin_sub)
    qinc <- qin_csf * exp(etaqin_csf)
    qoutc <- qout_csf * exp(etaqin_csf)

    # ---- Two-compartment plasma + muscle/subcutaneous/CSF tissues ----------
    # Supplement, Equations ceftaroline PK model (Helfer et al. 2022).
    d/dt(central) <- -(cl + q + qinm + qins + qinc) / vc * central +
      q / vp * peripheral1 + qout_mus / vmus * muscle +
      qout_sub / vsub * subcutis + qoutc / vcsf * csf
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(muscle) <- qinm / vc * central - qout_mus / vmus * muscle
    d/dt(subcutis) <- qins / vc * central - qout_sub / vsub * subcutis
    d/dt(csf) <- qinc / vc * central - qoutc / vcsf * csf

    # Dose is entered as ceftaroline fosamil; convert to ceftaroline.
    f(central) <- f_fosamil

    # ---- Unbound site concentrations (mg/L) --------------------------------
    Cc <- central / vc
    Csub <- subcutis / vsub
    Cmus <- muscle / vmus

    # ---- Adaptive resistance (empirical ceftaroline-regrowth function) ------
    # Supplement: dAR/dt = kAR*C*(1 - AR/ARmax), AR(0) = 0. One per driven site.
    d/dt(ar_plasma)   <- kar * Cc * (1 - ar_plasma / armax)
    d/dt(ar_subcutis) <- kar * Csub * (1 - ar_subcutis / armax)
    d/dt(ar_muscle)   <- kar * Cmus * (1 - ar_muscle / armax)

    # ---- Bacterial kill (sigmoidal Emax; MIC on EC50 by power function) -----
    bmax <- 10^log10bmax
    ec_eff <- ec50 * MIC^gamma
    kkill_p <- emax * Cc^hill / (ec_eff^hill + Cc^hill)
    kkill_s <- emax * Csub^hill / (ec_eff^hill + Csub^hill)
    kkill_m <- emax * Cmus^hill / (ec_eff^hill + Cmus^hill)

    # ---- Three independently driven bacterial populations ------------------
    d/dt(bact_plasma)   <- kg * (1 - bact_plasma / bmax) * bact_plasma     - kkill_p * (1 - ar_plasma) * bact_plasma
    d/dt(bact_subcutis) <- kg * (1 - bact_subcutis / bmax) * bact_subcutis - kkill_s * (1 - ar_subcutis) * bact_subcutis
    d/dt(bact_muscle)   <- kg * (1 - bact_muscle / bmax) * bact_muscle     - kkill_m * (1 - ar_muscle) * bact_muscle

    bact_plasma(0)   <- 10^log10cfu0
    bact_subcutis(0) <- 10^log10cfu0
    bact_muscle(0)   <- 10^log10cfu0

    # ---- Observations (log10 CFU/mL) ---------------------------------------
    CFU_plasma   <- log10(max(bact_plasma, eps))
    CFU_subcutis <- log10(max(bact_subcutis, eps))
    CFU_muscle   <- log10(max(bact_muscle, eps))

    CFU_plasma   ~ add(addSd_CFU_plasma)
    CFU_subcutis ~ add(addSd_CFU_subcutis)
    CFU_muscle   ~ add(addSd_CFU_muscle)
  })
}
