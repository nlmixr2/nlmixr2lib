Lescroart_2022_amiodarone_pig <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment population PK model for a single",
    "300 mg intravenous bolus of amiodarone during cardiopulmonary",
    "resuscitation in adult male Landrace pigs with double-hit ARDS and",
    "potassium-induced cardiac arrest, with or without veno-venous",
    "extracorporeal membrane oxygenation (VV ECMO) (Lescroart 2022).",
    "VV ECMO increases both clearance and central volume as Monolix",
    "exponential covariate effects (exp(0.69) = 1.99-fold on CL;",
    "exp(1.10) = 3.00-fold on Vc). Proportional residual error. Time is in",
    "minutes; Table 3 misprints CL and Q units as L/h instead of L/min and",
    "Section 3.2.3 prints the Monolix covariate betas as bases instead of",
    "exponents."
  )
  reference <- paste(
    "Lescroart M, Pressiat C, Pequignot B, Tran N, Hebert JL, Alsagheer N,",
    "Gambier N, Ghaleh B, Scala-Bertola J, Levy B. Impaired Pharmacokinetics",
    "of Amiodarone under Veno-Venous Extracorporeal Membrane Oxygenation:",
    "From Bench to Bedside. Pharmaceutics. 2022;14(5):974.",
    "doi:10.3390/pharmaceutics14050974. PMC9147299."
  )
  vignette <- "Lescroart_2022_amiodarone_pig"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  # Amiodarone 300 mg IV bolus was administered into plasma and assayed in
  # separated porcine plasma by LC-MS/MS (Lescroart 2022 Sections 2.2.4, 2.3).
  compartmentData <- list(
    central     = list(analyte = "amiodarone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amiodarone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    ECMO_STATUS = list(
      description        = "Veno-venous extracorporeal membrane oxygenation support indicator (1 = VV ECMO, 0 = control)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (control group, no ECMO)",
      notes              = "The paper's 'ECMO' covariate (Table 3 rows beta_ECMO/Cl and beta_ECMO/Vc). Group-level, time-fixed: 5 pigs received VV ECMO (3.5-4.0 L/min pump flow, 770 mL 0.9% saline priming) and 4 pigs were controls during the 12 min CPR sampling period after a single 300 mg IV amiodarone bolus. Enters clearance and central volume as Monolix exponential effects exp(0.69 * ECMO_STATUS) and exp(1.10 * ECMO_STATUS).",
      source_name        = "ECMO"
    )
  )

  population <- list(
    species        = "pig (Landrace)",
    n_subjects     = 9L,
    n_studies      = 1L,
    n_observations = 108L,
    weight_range   = "45-65 kg (inclusion specification, Section 2.2.2); Table 1 medians exceed 65 kg",
    weight_median  = "65 (62-68) kg control; 67 (66-73) kg VV ECMO (median (IQR), Table 1)",
    sex_female_pct = 0,
    disease_state  = "Double-hit acute respiratory distress syndrome (ARDS; repeated warm saline lung lavages to PaO2/FiO2 < 250 mmHg plus 2 h injurious ventilation) followed by potassium-chloride-induced cardiac arrest and continuous mechanical CPR (LUCAS II, 110 compressions/min); 5 pigs on VV ECMO (3.5-4.0 L/min, Maquet Rotaflow + PLS-I oxygenator, 770 mL 0.9% saline priming) and 4 controls.",
    dose_range     = "Single 300 mg IV bolus of amiodarone hydrochloride diluted in 10 mL of 5% glucose solution administered after cardiac arrest induction (Section 2.2.4).",
    regions        = "France (Nancy University)",
    notes          = "Prospective preclinical study approved by Nancy University Ethics Committee (APAFIS 26921). Ten adult male Landrace pigs were prepared; one control pig died before measurements, leaving 9 pigs (4 control, 5 VV ECMO). Twelve arterial blood samples per pig were drawn from the thoracic ascending aorta over 12 min (30, 60, 90, 120, 150, 180, 240, 300 s, and 6, 8, 10, 12 min); LLOQ 70 ug/L (0.07 mg/L) by LC-MS/MS (Section 2.3). Fitted in Monolix 2020.R1 (SAEM) on peak-to-valley plasma concentrations (Section 2.4.2). A companion in vitro closed-loop ECMO adsorption study (100 and 300 mg in 770 mL PBS) was analyzed by ANOVA only and is not modeled here."
  )

  ini({
    # Structural PK parameters (Table 3).
    # Time in the Monolix model is in minutes (Figures 3, 4, S1D; AUC in
    # min*mg/L in Tables 2 and 4 and Figure 5). Table 3 misprints the units
    # of Cl and Q as 'L/h'; in L/min, Cl = 0.39 L/min and Q = 0.33 L/min
    # reproduce Figure S1A population predictions to 3 significant figures
    # (199.4, 147.3, 111.2, 86.2 mg/L at 0.5-2.0 min control), Figure 4
    # PC-VPC bands, Table 4 AUCs (300/0.39 = 769 min*mg/L control), and
    # Figure 5 Monte Carlo simulations. Using L/h makes concentrations ~17x
    # too high at 12 min and AUC0-inf 60x too high.
    lcl <- log(0.39); label("Clearance in control pigs without VV ECMO (L/min)") # Lescroart 2022 Table 3: Cl = 0.39 (RSE 18.3%), printed as L/h but fitted in L/min
    lvc <- log(1.09); label("Central volume of distribution in control pigs without VV ECMO (L)") # Lescroart 2022 Table 3: Vc = 1.09 L (RSE 28.5%)
    lq  <- log(0.33); label("Inter-compartmental clearance (L/min)") # Lescroart 2022 Table 3: Q = 0.33 (RSE 10.4%), printed as L/h but fitted in L/min
    lvp <- log(1.64); label("Peripheral volume of distribution (L)") # Lescroart 2022 Table 3: Vp = 1.64 L (RSE 24.4%)

    # Monolix categorical covariate effects: log(theta) = log(theta_pop) + beta * ECMO.
    # Section 3.2.3 misprints these betas as bases, 'Cl = 0.39 x (0.69)^ECMO'
    # and 'Vc = 1.09 x (1.1)^ECMO', which predicts higher concentrations and
    # higher AUC under VV ECMO than control, contradicting every experimental
    # result. Under the Monolix exponential form, CL_ECMO = 0.39 * exp(0.69) =
    # 0.778 L/min (AUC0-inf = 386 min*mg/L vs Table 4 median 400 min*mg/L) and
    # Vc_ECMO = 1.09 * exp(1.10) = 3.27 L, matching Figure S1A, Figure 4B,
    # Table 4, and Figure 5.
    cov_ecmo_status_cl <- 0.69; label("Log-scale effect of VV ECMO on CL (unitless)") # Lescroart 2022 Table 3: beta_ECMO/Cl = 0.69 (RSE 34.7%)
    cov_ecmo_status_vc <- 1.10; label("Log-scale effect of VV ECMO on Vc (unitless)") # Lescroart 2022 Table 3: beta_ECMO/Vc = 1.10 (RSE 29.9%)

    # Between-subject variability: Table 3 caption states BSV is expressed as
    # CV% of the non-log-transformed parameter; variance = log(CV^2 + 1).
    etalcl ~ 0.1143 # Lescroart 2022 Table 3: 'omega Cl (%)' = 34.8 (RSE 25.6%); log(0.348^2 + 1) = 0.1143
    etalvc ~ 0.1094 # Lescroart 2022 Table 3: 'omega Vc (%)' = 34.0 (RSE 29.5%); log(0.340^2 + 1) = 0.1094

    # Residual variability (proportional error, Section 3.2.3 and Table 3).
    propSd <- 0.183; label("Proportional residual error (fraction)") # Lescroart 2022 Table 3: 'sigma (%)' = 18.3 (RSE 9.2%)
  })

  model({
    cl <- exp(lcl + cov_ecmo_status_cl * ECMO_STATUS + etalcl)
    vc <- exp(lvc + cov_ecmo_status_vc * ECMO_STATUS + etalvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
