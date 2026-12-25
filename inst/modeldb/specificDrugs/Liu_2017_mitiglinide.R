Liu_2017_mitiglinide <- function() {
  description <- "Sequential two-compartment oral PK with lag time and effect-compartment inhibitory sigmoid Emax PD model for mitiglinide plasma concentrations and blood glucose lowering in healthy Chinese adult male volunteers after a single 10 mg oral dose."
  reference <- paste(
    "Liu S, Chen P, Zhao Y, Dai G, Sun B, Wang Y, Ding A, Ju W.",
    "Pharmacokinetic and pharmacodynamic modeling of oral mitiglinide on glucose",
    "lowering in healthy Chinese volunteers.",
    "BMC Pharmacol Toxicol. 2017;18:54.",
    "doi:10.1186/s40360-017-0161-6",
    sep = " "
  )
  vignette <- "Liu_2017_mitiglinide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot       = list(analyte = "mitiglinide", units = "mg",    specimen = "administration site", verified = TRUE),
    central     = list(analyte = "mitiglinide", units = "mg",    specimen = "plasma",              verified = TRUE),
    peripheral1 = list(analyte = "mitiglinide", units = "mg",    specimen = "plasma",              verified = TRUE),
    effect      = list(analyte = "mitiglinide", units = "ug/mL", specimen = "not applicable",      verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species        = "human",
    n_subjects     = 18L,
    n_studies      = 1L,
    age_range      = "18-40 years",
    age_median     = "24 years (mean)",
    weight_range   = "56-80 kg",
    weight_median  = "67.5 kg (mean)",
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state  = "Healthy adult male Chinese volunteers",
    dose_range     = "10 mg oral single dose (tablet) with 250 mL water after a 10 h overnight fast",
    regions        = "China (Affiliated Hospital of Nanjing University of Chinese Medicine, Nanjing)",
    n_observations = "11 scheduled blood samples per subject at 0, 0.08, 0.17, 0.25, 0.33, 0.5, 0.75, 1, 1.5, 2, and 3 h post-dose (198 planned PK and 198 planned PD samples)",
    notes          = paste(
      "Single-dose fasted PK-PD study in 18 healthy Chinese male volunteers (Methods",
      "'Subjects' and 'Experimental design'). All PK clearance and volume estimates are",
      "apparent oral parameters (CL/F, V/F, CL2/F, V2/F). Plasma mitiglinide was",
      "assayed by LC-MS/MS and blood glucose by an enzymatic autoanalyzer (Tosoh G8).",
      "PK and PD were fitted sequentially in Phoenix NLME using FOCE.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (two-compartment oral with lag time; apparent oral CL/F, V/F, CL2/F, V2/F)
    # Liu 2017 Table 2 (mean +/- SD, n = 18) and Eqs. 1-11
    lka   <- log(9.57);   label("First-order oral absorption rate constant ka (1/h)")                # Liu 2017 Table 2, row 'Ka (/h)' = 9.57 +/- 2.38
    ltlag <- log(0.09);   label("Oral absorption lag time Tlag (h)")                               # Liu 2017 Table 2, row 'Tlag (h)' = 0.09 +/- 0.01
    lvc   <- log(6.15);   label("Apparent central volume of distribution V/F (L)")                 # Liu 2017 Table 2, row 'V (L)' = 6.15 +/- 0.33
    lcl   <- log(0.03);   label("Apparent central clearance CL/F (L/h)")                           # Liu 2017 Table 2, row 'CL (L/h)' = 0.03 +/- 0.01
    lvp   <- log(104.69); label("Apparent peripheral volume of distribution V2/F (L)")             # Liu 2017 Table 2, row 'V2 (L)' = 104.69 +/- 11.37
    lq    <- log(9.85);   label("Apparent inter-compartmental clearance CL2/F (L/h)")              # Liu 2017 Table 2, row 'Cl2 (L/h)' = 9.85 +/- 0.51

    # Structural PD parameters (effect-compartment inhibitory sigmoid Emax model for plasma glucose)
    # Liu 2017 Table 2 and Eqs. 12-17
    lke0  <- log(7.47);   label("Effect-compartment equilibration rate constant Ke0 (1/h)")        # Liu 2017 Table 2, row 'Ke0 (/h)' = 7.47 +/- 1.89
    le0   <- log(4.65);   label("Baseline fasting plasma glucose E0 (mmol/L)")                     # Liu 2017 Table 2, row 'E0 (mmol/L)' = 4.65 +/- 0.09
    lic50 <- log(1.13);   label("Effect-site concentration for 50% maximal glucose inhibition IC50 (ug/mL)") # Liu 2017 Table 2, row 'IC50 (ug/mL)' = 1.13 +/- 0.08
    hill  <- 1.66;        label("Hill sigmoidicity exponent Gamma (unitless)")                     # Liu 2017 Table 2, row 'Gamma' = 1.66 +/- 0.18; Eq. 16 natural-scale Gam = tvGam * exp(etaGam)

    # Inter-individual variability (log-normal exponential model, Eqs. 6-11 and 14-17)
    # Converted from Table 2 CV% via omega^2 = log(1 + CV^2).
    # IIV on CL, V2, and IC50 was excluded by the authors due to high shrinkage (> 0.5; Table 2 '-').
    etalka   ~ 0.612708   # Liu 2017 Table 2, row 'Ka (/h)' IIV = 91.95% CV -> log(1 + 0.9195^2) = 0.612708
    etaltlag ~ 0.405458   # Liu 2017 Table 2, row 'Tlag (h)' IIV = 70.71% CV -> log(1 + 0.7071^2) = 0.405458
    etalvc   ~ 0.030540   # Liu 2017 Table 2, row 'V (L)' IIV = 17.61% CV -> log(1 + 0.1761^2) = 0.030540
    etalq    ~ 0.048023   # Liu 2017 Table 2, row 'Cl2 (L/h)' IIV = 22.18% CV -> log(1 + 0.2218^2) = 0.048023
    etalke0  ~ 0.599395   # Liu 2017 Table 2, row 'Ke0 (/h)' IIV = 90.61% CV -> log(1 + 0.9061^2) = 0.599395
    etale0   ~ 0.001890   # Liu 2017 Table 2, row 'E0 (mmol/L)' IIV = 4.35% CV -> log(1 + 0.0435^2) = 0.001890
    etahill  ~ 0.034263   # Liu 2017 Table 2, row 'Gamma' IIV = 18.67% CV -> log(1 + 0.1867^2) = 0.034263

    # Residual unexplained variability
    # Liu 2017 does not report the residual-error model form or magnitude for either
    # plasma mitiglinide or plasma glucose; both are set to 0 so no variance is invented.
    propSd        <- fixed(0); label("Proportional residual SD on plasma mitiglinide; not reported (fraction)") # Not reported in Liu 2017
    addSd_glucose <- fixed(0); label("Additive residual SD on plasma glucose; not reported (mmol/L)")            # Not reported in Liu 2017
  })

  model({
    # 1. Individual PK parameters (Liu 2017 Eqs. 6-11)
    ka   <- exp(lka   + etalka)
    tlag <- exp(ltlag + etaltlag)
    vc   <- exp(lvc   + etalvc)
    cl   <- exp(lcl)
    vp   <- exp(lvp)
    q    <- exp(lq    + etalq)

    # 2. Individual PD parameters (Liu 2017 Eqs. 14-17)
    ke0    <- exp(lke0 + etalke0)
    e0     <- exp(le0  + etale0)
    ic50   <- exp(lic50)
    hill_i <- hill * exp(etahill)

    # 3. Micro-rate constants (equivalent to Liu 2017 Eqs. 1-5)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. PK ODE system (Liu 2017 Eqs. 1-5 and Fig. 1)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # 5. Absorption lag time (Liu 2017 Eq. 11 and Fig. 1)
    alag(depot) <- tlag

    # 6. Central concentration in mg/L = ug/mL (Liu 2017 Eq. 4)
    Cc <- central / vc

    # 7. Effect-compartment PD ODE and inhibitory sigmoid Emax model (Liu 2017 Eqs. 12-13)
    d/dt(effect) <- ke0 * (Cc - effect)
    ce_pos       <- max(effect, 0)
    glucose      <- e0 * (1 - (ce_pos^hill_i) / (ic50^hill_i + ce_pos^hill_i))

    # 8. Observations and residual error (magnitudes unreported in Liu 2017)
    Cc      ~ prop(propSd)
    glucose ~ add(addSd_glucose)
  })
}
