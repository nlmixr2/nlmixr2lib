Benguigui_2018_paclitaxel_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Semi-mechanistic PK/PD host-response model",
    "(selected Global Model 3) describing the dose- and time-dependence of",
    "three pro-tumorigenic host-mediated responses to single-dose",
    "intraperitoneal paclitaxel (PTX): peripheral-blood viable circulating",
    "endothelial progenitor cells (CEPs) and the ex vivo pro-migratory and",
    "pro-invasive activity of treated-mouse plasma on MDA-MB-231 breast",
    "carcinoma cells. One-compartment intraperitoneal PTX PK (fixed from",
    "Innocenti et al. 1995) drives two parallel systemic-factor compartments",
    "for migration and CEP mobilization via a shared Hill/Emax function,",
    "while tumor cell invasion is driven by a separate dose-activated",
    "three-compartment cascade triggered at t = 0 by a Hill threshold on the",
    "administered dose. Deterministic naive-pooled maximum-likelihood fit",
    "(no IIV; unreported additive residual SDs held at 0)."
  )
  reference <- paste(
    "Benguigui M, Alishekevitz D, Timaner M, Shechter D, Raviv Z,",
    "Benzekry S, Shaked Y. Dose- and time-dependence of the host-mediated",
    "response to paclitaxel therapy: a mathematical modeling approach.",
    "Oncotarget. 2018;9(2):2574-2590. doi:10.18632/oncotarget.23514.",
    "Paclitaxel mouse IP PK parameters (Vd, k01, k10) from Innocenti F,",
    "Danesi R, Di Paolo A, et al. Drug Metab Dispos. 1995;23(7):713-717."
  )
  vignette <- "Benguigui_2018_paclitaxel_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/(kg*mL)")

  paper_specific_compartments <- c(
    "factor_mig",
    "factor_cep",
    "inv_act0",
    "inv_act1",
    "factor_inv"
  )

  covariateData <- list(
    DOSE_PACLITAXEL_MGKG = list(
      description = paste(
        "Single intraperitoneal paclitaxel dose normalised to body weight",
        "(0 for untreated controls). Drives the t = 0 Hill activation initial",
        "condition of the invasion cascade; set equal to the depot dose amt."
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Calibration doses: 0, 5, 10, and 25 mg/kg;",
        "prospective validation dose: 15 mg/kg."
      ),
      source_name = "D"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "paclitaxel",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "paclitaxel",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    factor_mig = list(
      analyte = "paclitaxel-induced pro-migratory systemic factor",
      units = "mg/(kg*mL)",
      specimen = "not applicable",
      verified = TRUE
    ),
    factor_cep = list(
      analyte = "paclitaxel-induced CEP-mobilizing systemic factor",
      units = "mg/(kg*mL)",
      specimen = "not applicable",
      verified = TRUE
    ),
    inv_act0 = list(
      analyte = "paclitaxel-triggered invasion activation signal (compartment 0)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    inv_act1 = list(
      analyte = "paclitaxel-triggered invasion activation signal (compartment 1)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    factor_inv = list(
      analyte = "paclitaxel-induced pro-invasive systemic factor",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    disease_state = paste(
      "non-tumor bearing BALB/c mice (ex vivo migration and invasion assays",
      "conducted with MDA-MB-231 human breast carcinoma cells exposed to 5%",
      "treated-mouse plasma)"
    ),
    dose_range = "0-25 mg/kg single intraperitoneal (IP) bolus (0, 5, 10, 15, 25 mg/kg)",
    notes = paste(
      "Destructive cardiac-puncture sampling in 8-10 week old non-tumor",
      "bearing BALB/c mice (Envigo, Israel). Dose-response calibration at",
      "t = 24 h (0, 5, 10, 25 mg/kg; Figure 1) and duration calibration at",
      "25 mg/kg MTD (24, 48, 72, 96, 168 h; Figure 2). Prospective host-effect",
      "validation at 15 mg/kg (72 h) and 25 mg/kg (24 h; Figure 6A-D).",
      "Total BALB/c mouse count for calibration is not tabulated; Boyden",
      "chamber assays were run in triplicate across at least two independent",
      "experiments (>= 10 microscope fields per group). Separate survival",
      "validation used 10-week-old female NOD-SCID mice (n = 7-8 per group;",
      "Figure 6E, not fitted in the ODE model)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Intraperitoneal paclitaxel PK (Supplementary Table 2; literature
    # values from Innocenti et al. 1995, ref. 24).
    # ------------------------------------------------------------------
    lvc  <- fixed(log(18.5));  label("Central volume of distribution Vd, from Innocenti 1995 (mL)")       # Supp Table 2, row 'Vd' = 18.5 ml, status fixed
    lka  <- fixed(log(0.99));  label("Intraperitoneal absorption rate k01, from Innocenti 1995 (1/h)")    # Supp Table 2, row 'k01' = 0.99 hour^-1, status fixed
    lkel <- fixed(log(0.231)); label("Central elimination rate k10, from Innocenti 1995 (1/h)")           # Supp Table 2, row 'k10' = 0.231 hour^-1, status fixed

    # ------------------------------------------------------------------
    # PK-driven systemic factors and shared Hill/Emax parameters for
    # migration and viable CEPs (Global Model 3, Supplementary Table 2).
    # ------------------------------------------------------------------
    lkout_mig <- log(0.033);   label("Elimination rate of migration systemic factor k20,mig (1/h)")       # Supp Table 2, row 'k20,mig' = 0.033 hour^-1, status fit
    lkout_cep <- log(0.0615);  label("Elimination rate of CEP systemic factor k20,CEP (1/h)")             # Supp Table 2, row 'k20,CEP' = 0.0615 hour^-1, status fit
    lec50     <- log(0.726);   label("Shared half-maximal systemic-factor concentration EC50 (mg/(kg*mL))") # Supp Table 2, row 'EC50' = 0.726 mg.kg^-1.ml^-1, status fit
    hill      <- 7.91;         label("Shared concentration-effect Hill coefficient gamma_C (unitless)")   # Supp Table 2, row 'gamma_C' = 7.91, status fit (natural scale, MATLAB fminsearch)

    lrbase_mig <- fixed(log(23));   label("Baseline tumor cell migration coverage eps_mig, from control data (%)") # Supp Table 2, row 'eps_mig' = 23 % pixels, status fixed
    lemax_mig  <- log(35.4);        label("Maximal tumor cell migration coverage Emax,mig (%)")           # Supp Table 2, row 'Emax,mig' = 35.4 % pixels, status fit
    lrbase_cep <- fixed(log(1.48)); label("Baseline viable CEP level eps_CEP, from control data (cells/uL)") # Supp Table 2, row 'eps_CEP' = 1.48 Viable CEPs/uL blood, status fixed
    lemax_cep  <- log(3.46);        label("Maximal viable CEP level Emax,CEP (cells/uL)")                 # Supp Table 2, row 'Emax,CEP' = 3.46 Viable CEPs/uL blood, status fit

    # ------------------------------------------------------------------
    # Dose-activated three-compartment cascade for tumor cell invasion
    # (Global Model 3, Supplementary Table 2).
    # ------------------------------------------------------------------
    led50      <- fixed(log(7));    label("Dose threshold for invasion activation ED50 (mg/kg)")          # Supp Table 2, row 'ED50' = 7 mg.kg^-1, status fixed
    hill_inv   <- fixed(28);        label("Dose-activation Hill coefficient gamma_D (unitless)")          # Supp Table 2, row 'gamma_D' = 28, status fixed
    lktr_inv   <- log(0.0294);      label("Common transfer and elimination rate of invasion cascade k2 (1/h)") # Supp Table 2, row 'k2' = 0.0294 hour^-1, status fit
    lrbase_inv <- fixed(log(2));    label("Baseline tumor cell invasion coverage eps_inv, from control data (%)") # Supp Table 2, row 'eps_inv' = 2 % pixels, status fixed
    lslope_inv <- log(0.794);       label("Linear efficacy coefficient on invasion factor e_inv (%)")     # Supp Table 2, row 'e_inv' = 0.794 % pixels, status fit

    # ------------------------------------------------------------------
    # Residual error: Methods Eq. 4 assumes additive Gaussian error
    # N(0, sigma^2), but the estimated SDs are not reported in the paper
    # or supplement; held at 0 for deterministic simulation.
    # ------------------------------------------------------------------
    addSd_cep       <- fixed(0); label("Additive residual SD on viable CEP level; not reported in the source (cells/uL)") # Methods Eq. 4; sigma not tabulated
    addSd_migration <- fixed(0); label("Additive residual SD on migration coverage; not reported in the source (%)")      # Methods Eq. 4; sigma not tabulated
    addSd_invasion  <- fixed(0); label("Additive residual SD on invasion coverage; not reported in the source (%)")       # Methods Eq. 4; sigma not tabulated
  })

  model({
    # 1. Back-transformed structural parameters
    vc  <- exp(lvc)
    ka  <- exp(lka)
    kel <- exp(lkel)

    kout_mig  <- exp(lkout_mig)
    kout_cep  <- exp(lkout_cep)
    ec50      <- exp(lec50)
    rbase_mig <- exp(lrbase_mig)
    emax_mig  <- exp(lemax_mig)
    rbase_cep <- exp(lrbase_cep)
    emax_cep  <- exp(lemax_cep)

    ed50      <- exp(led50)
    ktr_inv   <- exp(lktr_inv)
    rbase_inv <- exp(lrbase_inv)
    slope_inv <- exp(lslope_inv)

    # 2. Intraperitoneal paclitaxel PK (Methods, Global model equation).
    # depot and central hold amounts in mg/kg; dividing by vc (mL) yields
    # concentrations C0 and C1 = Cc in mg/(kg*mL).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    Cc <- central / vc

    # 3. PK-driven systemic factor compartments for migration (C2^m) and
    # viable CEPs (C2^c); implicit unit transfer constant (1/h) multiplies Cc.
    d/dt(factor_mig) <- Cc - kout_mig * factor_mig
    d/dt(factor_cep) <- Cc - kout_cep * factor_cep

    # 4. Dose-activated three-compartment cascade for invasion (E0^i, E1^i, E2^i).
    # Initial condition E0^i(0) = E00(D) is triggered at t = 0 by the IP dose.
    inv_act0(0)      <- DOSE_PACLITAXEL_MGKG^hill_inv / (ed50^hill_inv + DOSE_PACLITAXEL_MGKG^hill_inv)
    d/dt(inv_act0)   <- -ktr_inv * inv_act0
    d/dt(inv_act1)   <-  ktr_inv * inv_act0 - ktr_inv * inv_act1
    d/dt(factor_inv) <-  inv_act1 - ktr_inv * factor_inv

    # 5. Host-response PD observables (clamp tiny negative solver noise before
    # non-integer Hill exponentiation).
    c2_mig    <- max(factor_mig, 0)
    c2_cep    <- max(factor_cep, 0)
    migration <- rbase_mig + (emax_mig - rbase_mig) * c2_mig^hill / (ec50^hill + c2_mig^hill)
    cep       <- rbase_cep + (emax_cep - rbase_cep) * c2_cep^hill / (ec50^hill + c2_cep^hill)
    invasion  <- rbase_inv + slope_inv * factor_inv

    cep       ~ add(addSd_cep)
    migration ~ add(addSd_migration)
    invasion  ~ add(addSd_invasion)
  })
}
