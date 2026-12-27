Pypendop_2021_butorphanol_cat <- function() {
  description <- "Preclinical/clinical veterinary (cat). Three-compartment population PK model for intravenous butorphanol in young healthy male neutered domestic shorthair cats anesthetized with isoflurane, parameterised per kg body weight (Pypendop 2021)"
  reference <- paste(
    "Pypendop BH, Shilo-Benjamini Y. Pharmacokinetics of butorphanol in male",
    "neutered cats anesthetized with isoflurane. J Vet Pharmacol Ther.",
    "2021;44(6):883-887. doi:10.1111/jvp.13014.",
    "Phoenix NLME model text in Supporting Information (supplement 1);",
    "individual plasma concentration-time data in Supporting Information (supplement 2).",
    sep = " "
  )
  vignette <- "Pypendop_2021_butorphanol_cat"
  # Volumes are published in mL/kg and clearances in mL/min/kg (Table 1).
  # Doses are entered in ug/kg (matching the clinical loading/infusion regimen
  # equations in Results and Figure 2; the 1 mg/kg study infusion is 1000 ug/kg
  # over 5 min = 200 ug/kg/min). central / vc is ug/mL; * 1000 converts to ng/mL.
  units <- list(time = "min", dosing = "ug/kg", concentration = "ng/mL")

  dosing <- c("central")
  compartmentData <- list(
    central     = list(analyte = "butorphanol", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "butorphanol", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "butorphanol", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species        = "cat (domestic shorthair; Felis catus)",
    n_subjects     = 6L,
    n_studies      = 1L,
    age_range      = "1-2 years",
    weight_range   = "not reported (all PK parameters scaled per kg body weight)",
    sex_female_pct = 0,
    disease_state  = "Healthy young male neutered purpose-bred research cats anesthetized with isoflurane",
    dose_range     = "1 mg/kg (1000 ug/kg) butorphanol tartrate IV over 5 min (200 ug/kg/min)",
    regions        = "USA (University of California, Davis)",
    notes          = paste(
      "Methods 'METHODS' and 'RESULTS': six 1- to 2-year-old male neutered domestic shorthair,",
      "purpose-bred research cats anesthetized with isoflurane (MAC 1.93 +/- 0.11%; end-tidal",
      "isoflurane during blood sampling 1.66 +/- 0.27%; body temperature 39.1 +/- 0.3 degC).",
      "Jugular venous plasma sampled pre-dose and at 2, 4, 6, 7, 9, 13, 20, 35, 65, 125, 245,",
      "and 365 min after starting the 5-min infusion (72 post-dose observations; raw data in",
      "Supplement 2). Plasma butorphanol assayed by LC-MS/MS (LLOQ 0.1 ng/mL).",
      sep = " "
    )
  )

  ini({
    # ---- Structural parameters (Table 1; Phoenix NLME model text in Supplement 1) ----
    # Note: Table 1 reports the final estimates (Vss = V1 + V2 + V3 = 3921 mL/kg;
    # T1/2alpha = 0.6 min, T1/2beta = 12.4 min, T1/2gamma = 172 min). The Abstract
    # prints slightly different rounded values (V1 = 230, V2 = 1095, CL2 = 169.6)
    # and a typo for CL IIV (72% vs Table 1's 5%; raw Supplement 2 AUC CV is 5.9%).
    lcl  <- log(18.4);  label("Metabolic clearance CL (mL/min/kg)")                         # Table 1, row 'CL (ml/min/kg)': 18.4 (5%)
    lvc  <- log(231);   label("Central compartment volume V1 (mL/kg)")                      # Table 1, row 'V1 (ml/kg)': 231 (73%)
    lq   <- log(170.3); label("First intercompartmental distribution clearance CL2 (mL/min/kg)")  # Table 1, row 'CL2 (ml/min/kg)': 170.3 (53%)
    lvp  <- log(1094);  label("First peripheral compartment volume V2 (mL/kg)")             # Table 1, row 'V2 (ml/kg)': 1094 (no IIV; shrinkage > 0.4)
    lq2  <- log(55.0);  label("Second intercompartmental distribution clearance CL3 (mL/min/kg)") # Table 1, row 'CL3 (ml/min/kg)': 55.0 (43%)
    lvp2 <- log(2596);  label("Second peripheral compartment volume V3 (mL/kg)")            # Table 1, row 'V3 (ml/kg)': 2596 (no IIV; shrinkage > 0.4)

    # ---- Inter-individual variability (Table 1; Methods: IIV% = sqrt(exp(omega^2) - 1) * 100) ----
    # Converted via omega^2 = log((IIV%/100)^2 + 1). V2 and V3 had IIV removed due to
    # shrinkage > 0.4 (Table 1 footnote a; Supplement 1 stparm(V2 = tvV2), stparm(V3 = tvV3)).
    # Results and Supplement 1 note a correlated random-effect block for (V1, CL2, CL3),
    # but final off-diagonal covariances/correlations are not reported in the paper or
    # supplement; diagonal variances are therefore encoded here (documented in vignette Errata).
    etalcl ~ 0.00249688 # Table 1, row 'CL (ml/min/kg)': IIV 5%; omega^2 = log(0.05^2 + 1)
    etalvc ~ 0.427161   # Table 1, row 'V1 (ml/kg)': IIV 73%; omega^2 = log(0.73^2 + 1)
    etalq  ~ 0.247563   # Table 1, row 'CL2 (ml/min/kg)': IIV 53%; omega^2 = log(0.53^2 + 1)
    etalq2 ~ 0.169658   # Table 1, row 'CL3 (ml/min/kg)': IIV 43%; omega^2 = log(0.43^2 + 1)

    # ---- Residual error (Results and Supplement 1) ----
    # Results: 'An additive and multiplicative error structure was used.'
    # Supplement 1: observe(CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev/sigma())^2)),
    # equivalent to combined additive + proportional error (combined2 in nlmixr2).
    # Final residual error estimates are not reported in the paper or supplement
    # (Supplement 1 lists only Phoenix NLME initial values 0.1 and 1); set to fixed(0).
    addSd  <- fixed(0); label("Additive residual SD; not reported (ng/mL)")       # Results & Supplement 1; magnitude not reported
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # Results & Supplement 1; magnitude not reported
  })

  model({
    # 1. Individual parameters (Supplement 1 stparm block)
    cl  <- exp(lcl + etalcl)
    vc  <- exp(lvc + etalvc)
    q   <- exp(lq + etalq)
    vp  <- exp(lvp)
    q2  <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2)

    # 2. Micro-constants (Supplement 1 cfMicro and secondary definitions)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment mammillary ODE system with zero-order IV input into central
    d/dt(central)     <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Observation and combined additive + proportional residual error
    # central (ug/kg) / vc (mL/kg) = ug/mL; * 1000 converts to ng/mL
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
