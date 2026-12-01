Miyazaki_2020_insulin_IR_rat <- function() {
  description <- paste(
    "Preclinical (rat). IR (insulin-receptor) pharmacokinetic-pharmacodynamic",
    "model of intravenous human insulin and its hypoglycaemic effect in",
    "fasted male Wistar rats (Miyazaki 2020), one of the two single-mechanism",
    "alternatives to the paper's final IR-GT model. Plasma insulin follows a",
    "two-compartment model with parallel linear and Michaelis-Menten",
    "elimination from the central compartment and a zero-order endogenous",
    "secretion that holds the basal concentration (1.06 ng/mL).",
    "Insulin-receptor occupancy above its basal value (Kd = 2.062 nmol/L)",
    "directly stimulates first-order glucose elimination through a sigmoid",
    "Emax term in an indirect-response model of plasma glucose. Fitted to",
    "single-bolus data; the paper shows it slightly over-predicts the effect",
    "of pulsatile dosing (Fig. 5). Naive-pooled least-squares fit to mean",
    "data; no between-animal variability and no residual-error model reported."
  )
  reference <- paste(
    "Miyazaki M, Hayata M, Samukawa N, Iwanaga K, Nagai J (2020).",
    "Pharmacokinetic-pharmacodynamic modelling of the hypoglycaemic effect",
    "of pulsatile administration of human insulin in rats.",
    "Scientific Reports 10:18837. doi:10.1038/s41598-020-76007-3.",
    "PMCID PMC7608663."
  )
  vignette <- "Miyazaki_2020_insulin_rat"

  units <- list(
    time = "min",
    dosing = "ng/kg",
    concentration = paste(
      "Insulin Cc in ng/mL; plasma glucose in mg/dL. Doses are amounts of",
      "human insulin per kg body weight in ng/kg (the paper reports doses in",
      "IU/kg and does not state its IU-to-mass conversion; the vignette uses",
      "1 IU = 38.46 ug, the WHO human-insulin standard 83/500 of 26.0 IU/mg)."
    )
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "insulin (exogenous human + endogenous)",
      units = "ng/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(analyte = "insulin", units = "ng/kg", specimen = "tissue", verified = TRUE),
    glucose = list(analyte = "glucose", units = "mg/dL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "270-320 g",
    sex_female_pct = 0,
    disease_state = "Healthy, fasted, conscious and unrestrained cannulated rats.",
    dose_range = paste(
      "Model fitted to single intravenous bolus doses of 0.05, 0.1, 0.17, 0.25",
      "and 0.5 IU/kg; validated against 0.5 IU/kg given as 2-20 equal",
      "intravenous pulses over 2 h and as a 2-h infusion of 0.25 IU/kg/h."
    ),
    regions = "Japan",
    notes = paste(
      "Miyazaki 2020 Materials and methods, 'Animal experiments'. n = 3-5",
      "rats per dose group (figure legends); the total number of animals is",
      "not reported. Plasma insulin was measured by ELISA and plasma glucose",
      "by the mutarotase glucose-oxidase method. Parameters were fitted to",
      "mean profiles with the nonlinear least-squares program FKDM; PK",
      "parameters were estimated first and then held fixed for the PD fit."
    )
  )

  ini({
    # Pharmacokinetics -- Supplementary Table S1, estimated from the bolus
    # insulin profiles and then held fixed while the pharmacodynamics were
    # fitted (Methods, 'Modelling, simulation, and data analysis', step 2).
    lk12 <- fixed(log(0.843))
    label("Central-to-peripheral transfer rate constant k12 (1/min)") # Table S1: k12 = 0.843 +/- 0.25 (held fixed for the PD fit)
    lk21 <- fixed(log(0.419))
    label("Peripheral-to-central transfer rate constant k21 (1/min)") # Table S1: k21 = 0.419 +/- 0.073 (held fixed for the PD fit)
    lkel <- fixed(log(0.000314))
    label("Linear elimination rate constant k10 (1/min)") # Table S1: k10 = 0.000314 +/- 0.0079 (held fixed for the PD fit)
    lkm <- fixed(log(1538))
    label("Michaelis-Menten constant Km, as an amount in the central compartment (ng/kg)") # Table S1: Km = 1538 +/- 624 (held fixed for the PD fit)
    lvmax <- fixed(log(3243))
    label("Maximum Michaelis-Menten elimination rate Vmax (ng/kg/min)") # Table S1: Vmax = 3243 +/- 649 (held fixed for the PD fit)
    lvc <- fixed(log(29.3))
    label("Central (plasma) volume of distribution Vc (mL/kg)") # Table S1: Vc = 29.3 +/- 6.6 (held fixed for the PD fit)


    # Basal values: the observed means, used for the steady-state endogenous
    # insulin secretion (Eq. 4) and the glucose production rate KGin.
    lrbase_insulin <- fixed(log(1.06))
    label("Basal plasma insulin concentration C00 (ng/mL)") # Theoretical, after Eq. 4: C00 = 1.06 ng/mL (observed mean)
    lrbase_glucose <- fixed(log(105.12))
    label("Basal plasma glucose concentration G00 (mg/dL)") # Theoretical, after Eq. 5: G00 = 105.12 mg/dL

    # Insulin-receptor occupancy (Eq. 6)
    lkd <- fixed(log(2.062))
    label("Insulin-receptor dissociation constant Kd, rat soleus muscle (nmol/L)") # Table S1: Kd = 2.062 FIX; Eq. 6 text
    lrbase_occupancy <- fixed(log(8.12))
    label("Basal insulin-receptor occupancy phi00 (%)") # Theoretical, after Eq. 6: phi00 = 8.12%

    # Indirect-response pharmacodynamics (Eq. 5) -- IR-model estimates
    lec50 <- log(7.60)
    label("Receptor occupancy above basal producing half of Smax, SC50 (%)") # Table S1: SC50IR = 7.60 +/- 1.8 (%)
    lemax <- log(3.01)
    label("Maximum stimulation of glucose elimination Smax (unitless)") # Table S1: SmaxIR = 3.01 +/- 0.31
    lhill <- log(2.25)
    label("Hill coefficient gamma (unitless)") # Table S1: gammaIR = 2.25 +/- 1.8
    lkout_glucose <- log(0.0208)
    label("First-order glucose elimination rate constant kGout (1/min)") # Table S1: kGoutIR = 0.0208 +/- 0.0018

    # No residual-error model is reported (naive-pooled least-squares fit to
    # mean data), so both residual terms are zero rather than invented.
    addSd <- fixed(0)
    label("Additive residual SD on plasma insulin (ng/mL; not reported)") # Methods: least-squares fit; no residual model reported
    addSd_glucose <- fixed(0)
    label("Additive residual SD on plasma glucose (mg/dL; not reported)") # Methods: least-squares fit; no residual model reported
  })

  model({
    # Molecular weight used by the paper to convert insulin between ng/mL and
    # nmol/L for receptor occupancy ('ca. 5800', text after Eq. 6).
    mw_insulin <- 5800

    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    km <- exp(lkm)
    vmax <- exp(lvmax)
    vc <- exp(lvc)
    rbase_insulin <- exp(lrbase_insulin)
    rbase_glucose <- exp(lrbase_glucose)
    kd <- exp(lkd)
    rbase_occupancy <- exp(lrbase_occupancy)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    hill <- exp(lhill)
    kout_glucose <- exp(lkout_glucose)

    # Eq. 4: zero-order endogenous insulin secretion that balances linear
    # and Michaelis-Menten elimination at the basal amount C00 * Vc.
    abase_insulin <- rbase_insulin * vc
    kins <- abase_insulin * vmax / (km + abase_insulin) + abase_insulin * kel
    # KGin = kGout * G00 (text after Eq. 5)
    kin_glucose <- kout_glucose * rbase_glucose

    # Eqs. 1-3 (Eq. 10 for an infusion: the infusion rate is supplied by the
    # dosing record into `central`).
    d/dt(central) <- kins + k21 * peripheral1 - (k12 + kel + vmax / (km + central)) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Eq. 6: receptor occupancy above basal (%), with Cc converted to nmol/L
    cc_nm <- Cc * 1000 / mw_insulin
    phi <- cc_nm * 100 / (kd + cc_nm) - rbase_occupancy

    # Eq. 5 with SIG = phi. The signal is non-negative over the dosing
    # scenarios the model describes; max() keeps a negative value (insulin
    # below its basal level) out of the fractional power.
    sig <- max(phi, 0)
    stim <- emax * sig^hill / (ec50^hill + sig^hill)
    d/dt(glucose) <- kin_glucose - (1 + stim) * kout_glucose * glucose

    # Basal steady state before dosing. The paper states Ins1(0) = C00 * Vc;
    # the peripheral amount is set to its equilibrium with that value.
    central(0) <- abase_insulin
    peripheral1(0) <- abase_insulin * k12 / k21
    glucose(0) <- rbase_glucose

    Cc ~ add(addSd)
    glucose ~ add(addSd_glucose)
  })
}
