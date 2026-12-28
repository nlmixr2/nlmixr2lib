AnlikerOrt_2023_ACT10146470 <- function() {
  description <- "Sequential population PK and concentration-QT model for ACT-1014-6470 (an oral complement factor 5a receptor 1 antagonist) in healthy adults (Anliker-Ort 2023). PK: three-compartment disposition with parallel linear (CL) and Michaelis-Menten (Vm, Km) elimination from the central compartment and simultaneous zero-order (fraction F over Tk0, lag Tlag0, directly into central) and first-order (fraction 1 - F, rate ka, lag Tlag1, via depot) absorption; lean body mass (Hume) scales CL and Vc and body fat (weight minus lean body mass) scales Q1 and Vp1 as power functions. QT: change from baseline in QTcF is a 24-hour cosine (amplitude A, phase shift phi, on the time scale with t = 0 at the morning dose) plus a sigmoidal Emax function of an effect-compartment concentration with ke0 fixed to 0.0001 1/h. Log-normal IIV on all parameters except Emax and EC50; CL-Vc correlation 0.999; separate combined additive and proportional residual errors on plasma concentration and on change from baseline in QTcF."
  reference <- paste(
    "Anliker-Ort M, Hsin C, Krause A, Pfister M, van den Anker J,",
    "Dingemanse J, Kaufmann P.",
    "Modeling time-delayed concentration-QT effects with ACT-1014-6470, a",
    "novel oral complement factor 5a receptor 1 (C5a1 receptor) antagonist.",
    "Pharmacol Res Perspect. 2023;11(4):e01112.",
    "doi:10.1002/prp2.1112.",
    sep = " "
  )
  vignette <- "AnlikerOrt_2023_ACT10146470"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    LBM = list(
      description = "Lean body mass by the Hume (1966) formula from screening body weight (BW, kg) and height (HT, cm): 0.32810 * BW + 0.33929 * HT - 29.5336 for men and 0.29569 * BW + 0.41813 * HT - 43.2933 for women.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL (exponent 1.023) and Vc (exponent 1.031) (Supplementary Table S4). The paper does not print the normalising (reference) lean body mass; 55 kg is used here as a rounded central value of the cohort (39 men and 15 women with mean BMI 24.5 kg/m^2 give a Hume lean body mass near 55 kg), and the Table S4 typical values CL = 0.99 L/h and Vc = 8.38 L are read as the values at that reference. Formula from Methods 'Concentration-QT modeling' (Hume 1966, reference 16).",
      source_name = "LBM"
    ),
    FM = list(
      description = "Body fat (fat mass), computed as screening body weight minus the Hume (1966) lean body mass (see LBM).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on the first inter-compartmental clearance Q1 and the first peripheral volume Vp1 (exponent 0.965 on each; Supplementary Table S4). The paper calls it body fat (BF) and defines it as BW - lean body mass with the Hume formula, not the Janmahasatian fat-free mass complement. The normalising (reference) value is not printed; 20 kg is used here as a rounded central value of the cohort, and the Table S4 typical values Q1 = 10.6 L/h and Vp1 = 1040 L are read as the values at that reference.",
      source_name = "BF"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ACT-1014-6470", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ACT-1014-6470", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ACT-1014-6470", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "ACT-1014-6470", units = "mg", specimen = "not applicable", verified = TRUE),
    effect = list(
      analyte = "ACT-1014-6470 (hypothetical effect site)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 2L,
    age_mean = "40.7 years (SD 11.2), Holter cohorts",
    bmi_mean = "24.5 kg/m^2 (SD 2.8), Holter cohorts",
    sex_female_pct = 27.8,
    race_ethnicity = "93% White (Holter cohorts).",
    disease_state = "Healthy adult volunteers (first-in-human single-ascending-dose study, men only; multiple-ascending-dose study, men and women of non-childbearing potential 1:1).",
    dose_range = "Oral ACT-1014-6470 under fed conditions: single doses of 0.5-200 mg (PK; Holter ECG at 30, 100 and 200 mg) and twice-daily doses for 4.5 days (Holter ECG at 30, 60 and 120 mg b.i.d.).",
    regions = "The Netherlands and Germany.",
    notes = "54 subjects (39 men, 15 women) contributed Holter ECG data: SAD 3 cohorts x 8 (6 active, 2 placebo), MAD 3 cohorts x 10 (8 active, 2 placebo) (Methods 'Study design'; Results 'Subject disposition'). The PK sub-model was fit to all SAD and MAD PK data (Supplementary Figure S8 shows SAD cohorts 0.5-200 mg and MAD cohorts 30-120 mg); the total PK sample size is not stated in this paper. Monolix 2021R1, SAEM; below-LLOQ concentrations handled with the M4 method. Per-cohort demographics are in the SAD and MAD study reports (Anliker-Ort 2022 Basic Clin Pharmacol Toxicol; Anliker-Ort 2023 Br J Clin Pharmacol)."
  )

  ini({
    # PK structural parameters: Supplementary Table S4 (final concentration-QT
    # model, 'Population parameter' estimate column). CL / Vc are at the
    # reference lean body mass (55 kg) and Q1 / Vp1 at the reference body fat
    # (20 kg); neither reference is printed (see covariateData).
    ld1 <- log(2.11); label("Duration of the zero-order absorption Tk0 (h)") # Table S4 Tk0 = 2.11 h (RSE 3.9%)
    lka <- log(0.0929); label("First-order absorption rate constant ka (1/h)") # Table S4 ka = 0.0929 1/h (RSE 4.3%)
    ltlag2 <- log(0.855); label("Lag time of the zero-order absorption Tlag0 (h)") # Table S4 t_lag,0 = 0.855 h (RSE 5.6%)
    ltlag <- log(0.505); label("Lag time of the first-order absorption Tlag1 (h)") # Table S4 t_lag,1 = 0.505 h (RSE 4.3%)
    logitfrel <- log(0.478 / (1 - 0.478)); label("Logit of the fraction F of the dose absorbed by zero-order kinetics (unitless)") # Table S4 F = 0.478 (RSE 3.2%)
    lcl <- log(0.99); label("Linear clearance CL at LBM 55 kg (L/h)") # Table S4 CL = 0.99 L/h (RSE 18.7%)
    lvc <- log(8.38); label("Central volume Vc at LBM 55 kg (L)") # Table S4 Vc = 8.38 L (RSE 20.8%)
    lq <- log(10.6); label("Inter-compartmental clearance Q1 (central - first peripheral) at body fat 20 kg (L/h)") # Table S4 Q1 = 10.6 L/h (RSE 10.4%)
    lvp <- log(1040); label("First peripheral volume Vp1 at body fat 20 kg (L)") # Table S4 Vp,1 = 1040 L (no RSE printed)
    lq2 <- log(8.24); label("Inter-compartmental clearance Q2 (central - second peripheral) (L/h)") # Table S4 Q2 = 8.24 L/h (RSE 4.5%)
    lvp2 <- log(7940); label("Second peripheral volume Vp2 (L)") # Table S4 Vp,2 = 7940 L (RSE 3.7%)
    lvmax <- log(0.981); label("Maximum Michaelis-Menten elimination rate Vm (mg/h)") # Table S4 Vm = 0.981 mg/h (RSE 2.0%)
    lkm <- log(0.0865); label("Michaelis-Menten constant Km (mg/L)") # Table S4 Km = 0.0865 mg/L (RSE 2.9%)

    # Covariate effects (power exponents): Table S4 'Covariate effect' rows.
    cov_lbm_cl <- 1.023; label("Power exponent of LBM / 55 kg on CL (unitless)") # Table S4 'Covariate effect of LBM' on CL = 1.023 (RSE 15.4%)
    cov_lbm_vc <- 1.031; label("Power exponent of LBM / 55 kg on Vc (unitless)") # Table S4 'Covariate effect of LBM' on Vc = 1.031 (RSE 12.8%)
    cov_fm_q <- 0.965; label("Power exponent of body fat / 20 kg on Q1 (unitless)") # Table S4 'Covariate effect of BF' on Q1 = 0.965 (RSE 14.3%)
    cov_fm_vp <- 0.965; label("Power exponent of body fat / 20 kg on Vp1 (unitless)") # Table S4 'Covariate effect of BF' on Vp,1 = 0.965 (RSE 28%)

    # QT structural parameters: Table S4.
    lamp <- log(5.02); label("Amplitude A of the 24-h circadian cosine on change from baseline in QTcF (ms)") # Table S4 A = 5.02 (RSE 17.4%)
    ltacro <- log(17.5); label("Phase shift phi of the 24-h circadian cosine (h)") # Table S4 phi = 17.5 h (RSE 1.6%)
    emax <- 18.8; label("Maximum drug effect Emax on QTcF (ms)") # Table S4 Emax = 18.8 ms (RSE 7.2%); normally distributed, no IIV (Results)
    lec50 <- log(4.17); label("Effect-compartment concentration giving half of Emax EC50 (ng/mL)") # Table S4 EC50 = 4.17 ng/mL (RSE 8.5%)
    lke0 <- fixed(log(0.0001)); label("Effect-compartment equilibration rate constant ke0 (1/h)") # Table S4 ke0 = 0.0001 (fixed); Results: estimated < 0.001 in all runs, then fixed
    lhill <- log(2.33); label("Sigmoidicity gamma of the Emax model (unitless)") # Table S4 gamma = 2.33 (RSE 39.9%)

    # IIV: Table S4 'Interindividual variability, Estimate (SD)' column gives
    # omega, the SD of each log-normal (logit-normal for F) random effect;
    # variances below are omega^2.
    etald1 ~ 0.101124 # Table S4 omega Tk0 = 0.318
    etalka ~ 0.163216 # Table S4 omega ka = 0.404
    etaltlag2 ~ 0.274576 # Table S4 omega t_lag,0 = 0.524
    etaltlag ~ 0.104329 # Table S4 omega t_lag,1 = 0.323
    etalogitfrel ~ 0.404496 # Table S4 omega F = 0.636 (logit scale assumed; see vignette)
    # CL-Vc block: omega CL = 0.147, omega Vc = 0.199, correlation 0.999
    # (Table S4 'Corr VcCL'); covariance = 0.999 * 0.147 * 0.199.
    etalcl + etalvc ~ c(0.021609, 0.029223747, 0.039601)
    etalq ~ 0.0169 # Table S4 omega Q1 = 0.13
    etalvp ~ 0.028224 # Table S4 omega Vp,1 = 0.168
    etalq2 ~ 0.241081 # Table S4 omega Q2 = 0.491
    etalvp2 ~ 0.00632025 # Table S4 omega Vp,2 = 0.0795
    etalvmax ~ 0.025281 # Table S4 omega Vm = 0.159
    etalkm ~ 0.014641 # Table S4 omega Km = 0.121
    etalamp ~ 0.571536 # Table S4 omega A = 0.756
    etaltacro ~ 0.00418609 # Table S4 omega phi = 0.0647
    etalke0 ~ 1.1025 # Table S4 omega ke0 = 1.05
    etalhill ~ 2.1904 # Table S4 omega gamma = 1.48

    # Residual error: Table S4 'Error model parameters'. a1 is printed as
    # 2.36e-6 in the model's mg/L concentration units and is converted here to
    # ng/mL (x 1000).
    addSd <- 0.00236; label("Additive residual error a1 on plasma concentration (ng/mL)") # Table S4 a1 = 2.36e-6 (mg/L)
    propSd <- 0.188; label("Proportional residual error b1 on plasma concentration (fraction)") # Table S4 b1 = 0.188 (RSE 1.64%)
    addSd_QTcF <- 5.6; label("Additive residual error a2 on change from baseline in QTcF (ms)") # Table S4 a2 = 5.6 (RSE 3.3%)
    propSd_QTcF <- 0.002; label("Proportional residual error b2 on change from baseline in QTcF (fraction)") # Table S4 b2 = 0.002 (RSE 1240%)
  })

  model({
    # Absorption: two dose records per administration, one to depot
    # (first-order arm) and one to central with rate = -2 (zero-order arm).
    d1 <- exp(ld1 + etald1)
    ka <- exp(lka + etalka)
    tlag2 <- exp(ltlag2 + etaltlag2)
    tlag <- exp(ltlag + etaltlag)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel <- expit(logitfrel_ind)

    # Disposition with power covariate effects (references 55 kg LBM, 20 kg
    # body fat; see covariateData).
    cl <- exp(lcl + etalcl) * (LBM / 55)^cov_lbm_cl
    vc <- exp(lvc + etalvc) * (LBM / 55)^cov_lbm_vc
    q <- exp(lq + etalq) * (FM / 20)^cov_fm_q
    vp <- exp(lvp + etalvp) * (FM / 20)^cov_fm_vp
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    # Central concentration in mg/L (dose mg / volume L), the unit of Km.
    cmgl <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * cmgl - vmax * cmgl / (km + cmgl) -
      q * cmgl + q * peripheral1 / vp - q2 * cmgl + q2 * peripheral2 / vp2
    d/dt(peripheral1) <- q * cmgl - q * peripheral1 / vp
    d/dt(peripheral2) <- q2 * cmgl - q2 * peripheral2 / vp2

    f(depot) <- 1 - frel
    alag(depot) <- tlag
    f(central) <- frel
    alag(central) <- tlag2
    dur(central) <- d1

    # Plasma concentration in ng/mL (mg/L x 1000).
    Cc <- 1000 * cmgl

    # Effect compartment (Figure 3), concentration in ng/mL.
    ke0 <- exp(lke0 + etalke0)
    d/dt(effect) <- ke0 * (Cc - effect)

    # Change from baseline in QTcF: 24-h cosine (Equation 1, one oscillator,
    # additive amplitude in ms) plus the sigmoidal Emax drug effect.
    amp <- exp(lamp + etalamp)
    tacro <- exp(ltacro + etaltacro)
    ec50 <- exp(lec50)
    hill <- exp(lhill + etalhill)
    circ <- amp * cos(2 * pi * (t - tacro) / 24)
    # Sigmoidal Emax, emax * Ce^gamma / (EC50^gamma + Ce^gamma), written as
    # emax / (1 + (EC50 / Ce)^gamma): with omega(gamma) = 1.48 an individual
    # gamma can exceed 100, where Ce^gamma overflows to Inf and the first form
    # returns Inf / Inf = NaN. At Ce = 0 the second form gives emax / Inf = 0.
    drug_effect <- emax / (1 + (ec50 / effect)^hill)
    QTcF <- circ + drug_effect

    Cc ~ add(addSd) + prop(propSd)
    QTcF ~ add(addSd_QTcF) + prop(propSd_QTcF)
  })
}
