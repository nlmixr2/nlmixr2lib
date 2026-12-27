KloppSchulze_2022_enpatoran <- function() {
  description <- paste(
    "Two-compartment population PK/PD model for oral enpatoran (M5049),",
    "a dual TLR7/8 inhibitor, in healthy adult participants (Klopp-Schulze",
    "2022). PK: first-order absorption with absorption lag time and linear",
    "elimination, with a correlated 3x3 IIV block on CL/F, Q/F, and V3/F",
    "and independent IIV on V2/F and ka; proportional residual error. PD:",
    "direct-response inhibitory sigmoidal Emax models with proportional",
    "decrease from baseline and fixed complete inhibition (IMAX = 1) for",
    "ex vivo R848-stimulated IL-6 and IFN-alpha secretion, each with IIV",
    "on IC50 and baseline and combined additive plus proportional residual",
    "error."
  )
  reference <- paste(
    "Klopp-Schulze L, Shaw JV, Dong JQ, Khandelwal A, Vazquez-Mateo C,",
    "Goteti K. Applying Modeling and Simulations for Rational Dose",
    "Selection of Novel Toll-Like Receptor 7/8 Inhibitor Enpatoran for",
    "Indications of High Medical Need. Clin Pharmacol Ther.",
    "2022;112(2):297-306. doi:10.1002/cpt.2606"
  )
  vignette <- "KloppSchulze_2022_enpatoran"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "enpatoran",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "enpatoran",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "enpatoran",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 1L,
    age_range = "20-45 years",
    age_gmean = "32 years",
    bmi_range = "20-29 kg/m^2",
    bmi_gmean = "25 kg/m^2",
    sex_female_pct = 2.8,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy adult participants",
    dose_range = "Single oral doses 1-200 mg or multiple daily oral doses 9-200 mg (q.d. or b.i.d.) for 14 days",
    regions = "Germany (Munich; phase I first-in-human study NCT03676322)",
    notes = paste(
      "Phase I randomized, double-blind, placebo-controlled SAD/MAD study",
      "NCT03676322 (clinical data reported in Port et al. 2021, Pharmacol",
      "Res Perspect 9:e00842, doi:10.1002/prp2.842). Final PopPK/PD dataset:",
      "72 healthy White adults (2 female, 2.8%), geometric mean age 32",
      "(range 20-45) years, geometric mean BMI 25 (range 20-29) kg/m^2",
      "(body weight not reported), contributing 1,223 PK and 814 PD (IL-6",
      "and IFN-alpha) observations (Methods). No covariates were included",
      "due to the homogeneity of the healthy volunteer population."
    )
  )

  ini({
    # ---- Structural PK parameters (Supplementary Table S1) ----
    lka   <- log(0.383); label("First-order absorption rate constant (1/h)")                     # Table S1: 'Ka, 1/h' = 0.383 (RSE 10.8%)
    lcl   <- log(144);   label("Apparent oral clearance CL/F (L/h)")                             # Table S1: 'CL/F, L/h' = 144 (RSE 3.30%)
    lvc   <- log(11.1);  label("Apparent central volume of distribution V2/F (L)")               # Table S1: 'V2/F, L' = 11.1 (RSE 44.6%)
    lq    <- log(175);   label("Apparent intercompartmental clearance Q/F (L/h)")                # Table S1: 'Q/F, L/h' = 175 (RSE 16.6%)
    lvp   <- log(909);   label("Apparent peripheral volume of distribution V3/F (L)")            # Table S1: 'V3/F, L' = 909 (RSE 7.20%)
    ltlag <- log(0.481); label("Oral absorption lag time (h)")                                   # Table S1: 'tlag, h' = 0.481 (RSE 1.70%)

    # ---- Structural PD parameters: ex vivo-stimulated IL-6 (Supplementary Table S2) ----
    limax_il6  <- fixed(log(1)); label("Maximum fractional inhibition of ex vivo-stimulated IL-6 secretion (fraction)")            # Table S2 (IL-6): 'IMAX' = 1 (footnote *: 'Fixed to plausible value')
    lec50_il6  <- log(4.42);     label("Enpatoran plasma concentration at half-maximal IL-6 inhibition, IC50 (ng/mL)")             # Table S2 (IL-6): 'IC50, ng/mL' = 4.42 (RSE 8.00%)
    hill_il6   <- 1.75;          label("Hill factor for ex vivo-stimulated IL-6 inhibition (unitless)")                            # Table S2 (IL-6): 'Hill factor' = 1.75 (RSE 7.10%); natural scale (log-scale estimation not stated)
    lrbase_il6 <- log(12800);    label("Baseline ex vivo-stimulated IL-6 concentration (pg/mL)")                                   # Table S2 (IL-6): 'Baseline, pg/mL' = 12800 (RSE 5.80%)

    # ---- Structural PD parameters: ex vivo-stimulated IFN-alpha (Supplementary Table S2) ----
    limax_ifna  <- fixed(log(1)); label("Maximum fractional inhibition of ex vivo-stimulated IFN-alpha secretion (fraction)")      # Table S2 (IFN-alpha): 'IMAX' = 1 (footnote *: 'Fixed to plausible value')
    lec50_ifna  <- log(6.77);     label("Enpatoran plasma concentration at half-maximal IFN-alpha inhibition, IC50 (ng/mL)")       # Table S2 (IFN-alpha): 'IC50, ng/mL' = 6.77 (RSE 14.3%)
    hill_ifna   <- 1.86;          label("Hill factor for ex vivo-stimulated IFN-alpha inhibition (unitless)")                      # Table S2 (IFN-alpha): 'Hill factor' = 1.86 (RSE 13.8%); natural scale (log-scale estimation not stated)
    lrbase_ifna <- log(2210);     label("Baseline ex vivo-stimulated IFN-alpha concentration (pg/mL)")                             # Table S2 (IFN-alpha): 'Baseline, pg/mL' = 2210 (RSE 6.10%)

    # ---- PK inter-individual variability (Supplementary Table S1, omega^2 variances/covariances) ----
    etalcl + etalq + etalvp ~ c(
      0.0729,
      0.0739, 0.460,
      0.0599, 0.202, 0.110
    )                # Table S1: 'IIV CL/F' = 0.0729 (27.5% CV, RSE 16.5%), 'Covar CL/F-Q/F' = 0.0739 (40.4% corr, RSE 40.1%), 'IIV Q/F' = 0.460 (76.4% CV, RSE 46.3%), 'Covar CL/F-V3/F' = 0.0599 (66.9% corr, RSE 25.5%), 'Covar Q/F-V3/F' = 0.202 (89.8% corr, RSE 49.5%), 'IIV V3/F' = 0.110 (34.1% CV, RSE 42.6%)
    etalvc ~ 0.351   # Table S1: 'IIV V2/F' = 0.351 (64.8% CV, RSE 34.8%, shrinkage 14.1%)
    etalka ~ 0.155   # Table S1: 'IIV ka' = 0.155 (40.9% CV, RSE 40.8%, shrinkage 12.6%)

    # ---- PD inter-individual variability (Supplementary Table S2, omega^2 variances) ----
    etalec50_il6   ~ 0.0673  # Table S2 (IL-6): 'IIV IC50' = 0.0673 (26.4% CV, RSE 31.8%, shrinkage 14.3%)
    etalrbase_il6  ~ 0.24    # Table S2 (IL-6): 'IIV Baseline' = 0.24 (52.1% CV, RSE 25.40%, shrinkage 1.2%)
    etalec50_ifna  ~ 0.208   # Table S2 (IFN-alpha): 'IIV IC50' = 0.208 (48.1% CV, RSE 20.6%, shrinkage 11%)
    etalrbase_ifna ~ 0.252   # Table S2 (IFN-alpha): 'IIV Baseline' = 0.252 (53.5% CV, RSE 21.6%, shrinkage 1.9%)

    # ---- Residual unexplained variability (Supplementary Tables S1 and S2) ----
    propSd      <- 0.17;  label("Proportional residual error SD for plasma enpatoran (fraction)")                 # Table S1: 'Proportional RUV (SD)' = 0.17 (17.0%, RSE 5.30%)
    addSd_IL6   <- 39.7;  label("Additive residual error SD for ex vivo-stimulated IL-6 (pg/mL)")                 # Table S2 (IL-6): 'Additive RUV, pg/mL' = 39.7 (RSE 63.0%)
    propSd_IL6  <- 0.257; label("Proportional residual error SD for ex vivo-stimulated IL-6 (fraction)")          # Table S2 (IL-6): 'Proportional RUV (SD)' = 0.257 (RSE 7.40%)
    addSd_IFNa  <- 26.3;  label("Additive residual error SD for ex vivo-stimulated IFN-alpha (pg/mL)")            # Table S2 (IFN-alpha): 'Additive RUV, pg/mL' = 26.3 (RSE 59.7%)
    propSd_IFNa <- 0.311; label("Proportional residual error SD for ex vivo-stimulated IFN-alpha (fraction)")     # Table S2 (IFN-alpha): 'Proportional RUV (SD)' = 0.311 (RSE 8.00%)
  })

  model({
    # 1. Individual PK parameters (Table S1)
    ka   <- exp(lka + etalka)
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc + etalvc)
    q    <- exp(lq + etalq)
    vp   <- exp(lvp + etalvp)
    tlag <- exp(ltlag)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment oral PK ODE system with absorption lag time
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Absorption lag time
    alag(depot) <- tlag

    # 5. Plasma enpatoran concentration (mg/L * 1000 = ng/mL)
    Cc <- central / vc * 1000

    # Clamp numerical solver undershoot before fractional Hill exponents
    Cc_pos <- max(Cc, 0)

    # 6. Direct-response inhibitory sigmoidal Emax PD models (Methods; Table S2)
    imax_il6  <- exp(limax_il6)
    ec50_il6  <- exp(lec50_il6 + etalec50_il6)
    rbase_il6 <- exp(lrbase_il6 + etalrbase_il6)
    IL6 <- rbase_il6 * (1 - imax_il6 * Cc_pos^hill_il6 / (ec50_il6^hill_il6 + Cc_pos^hill_il6))

    imax_ifna  <- exp(limax_ifna)
    ec50_ifna  <- exp(lec50_ifna + etalec50_ifna)
    rbase_ifna <- exp(lrbase_ifna + etalrbase_ifna)
    IFNa <- rbase_ifna * (1 - imax_ifna * Cc_pos^hill_ifna / (ec50_ifna^hill_ifna + Cc_pos^hill_ifna))

    # 7. Observations and residual error models
    Cc   ~ prop(propSd)
    IL6  ~ add(addSd_IL6) + prop(propSd_IL6)
    IFNa ~ add(addSd_IFNa) + prop(propSd_IFNa)
  })
}
