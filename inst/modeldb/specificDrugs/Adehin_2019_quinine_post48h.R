# Population pharmacokinetic model for oral quinine after 48 h of chronic
# dosing (48-208 h, steady-state assumed) in Nigerian patients with
# uncomplicated malaria (Adehin 2019, Curr Ther Res Clin Exp 91:33-38;
# doi:10.1016/j.curtheres.2019.100567). Stratified post-48 h re-fit
# (Dataset 2, Table 3 right column). Primary pooled 0-48 h model:
# Adehin_2019_quinine.R.

Adehin_2019_quinine_post48h <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "oral quinine after 48 h of chronic dosing (48-208 h, steady-state",
    "assumed) in Nigerian patients with uncomplicated malaria (n = 6)",
    "(Adehin 2019, Dataset 2). Re-estimates typical V (130.703 L), CL",
    "(10.485 L/h), and their IIVs while holding F (0.9), ka (1.716 1/h),",
    "allometric exponents (2.198 on V, 0.722 on CL), and malaria infection",
    "effect on V (0.993) fixed from Dataset 1, reflecting post-parasitaemia",
    "-clearance expansion of quinine V and CL.",
    sep = " "
  )
  reference <- paste(
    "Adehin A, Igbinoba SI, Soyinka JO, Onyeji CO, Babalola CP, Bolaji OO",
    "(2019). Pharmacokinetic Parameters of Quinine in Healthy Subjects and",
    "in Patients with Uncomplicated Malaria in Nigeria: Analysis of Data",
    "using a Population Approach. Current Therapeutic Research, Clinical",
    "and Experimental 91:33-38. doi:10.1016/j.curtheres.2019.100567.",
    sep = " "
  )
  vignette <- "Adehin_2019_quinine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot   = list(analyte = "quinine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "quinine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed baseline body weight. Table 1 reports mean (SD) body",
        "weight of 34.50 (16.27) kg in the malaria-infected cohort",
        "(n = 6). Power scaling centered at the pooled Dataset 1 median",
        "weight of 59 kg with exponents carried forward fixed from",
        "Dataset 1 (0.722 on CL, 2.198 on V; Table 3 right column).",
        sep = " "
      ),
      source_name        = "WT"
    ),
    DIS_MALARIA_ACUTE = list(
      description        = "Malaria-infected cohort indicator carried from Dataset 1 (set to 1 for the malaria patient cohort modeled in Dataset 2)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (healthy / uninfected reference from Dataset 1)",
      notes              = paste(
        "Dataset 2 was fitted exclusively to the 6 malaria-infected",
        "patients during post-48 h chronic dosing (48-208 h, after",
        "parasites had cleared by 24 h), retaining the Dataset 1 model",
        "structure with beta_V, infection status = 0.993 fixed (Table 3",
        "right column). Pass DIS_MALARIA_ACUTE = 1 when simulating the",
        "malaria patient cohort so the carried-forward covariate",
        "parameterization reproduces the Table 3/Table 4 post-48 h",
        "estimates (~109-157 L for V at the 34.5 kg malaria cohort).",
        sep = " "
      ),
      source_name        = "infection status"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened during Dataset 1 covariate model building (Methods) and",
        "not retained. Table 1 reports mean (SD) age 13 (4.82) years in",
        "the 6 malaria-infected patients.",
        sep = " "
      ),
      source_name        = "age"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 6L,
    n_studies      = 1L,
    age_range      = "mean 13 (SD 4.82) years (range not reported; Table 1)",
    weight_range   = "mean 34.50 (SD 16.27) kg (range not reported; Table 1)",
    weight_median  = "59 kg (reference weight carried from pooled Dataset 1 model)",
    sex_female_pct = 50,
    race_ethnicity = c(Black = 100),
    disease_state  = paste(
      "Nigerian patients with acute symptomatic uncomplicated malaria",
      "(n = 6) during post-48 h chronic quinine administration (48-208 h,",
      "after complete parasitaemia clearance within 24 h; Discussion)."
    ),
    dose_range     = paste(
      "8 mg/kg oral quinine base (as quinine dihydrochloride) every 8 h",
      "after 48 h (15 additional oral doses following the 5 doses in the",
      "first 48 h; Table 3 footnote and Methods)."
    ),
    regions        = "Nigeria",
    notes          = paste(
      "Demographics from Adehin 2019 Table 1 (malaria-infected patients",
      "from Babalola et al. 1998, Ref 11: 3 male, 3 female; HPLC-UV",
      "LLOQ 0.03 ug/mL; post-48 h sampling at 48, 51, 72, 96, 120, 123,",
      "144, 147, 160, 162, 164, 168, 172, 184, 196, 208 h). Fitted in",
      "Monolix 4.4.0 (SAEM) assuming steady state after 48 h."
    )
  )

  ini({
    # Parameters carried forward fixed from Dataset 1 (Table 3 right column:
    # F and ka explicitly marked '(fixed)'; covariate betas carry identical
    # Dataset 1 values with no RSE reported).
    lfdepot <- fixed(log(0.9))   ; label("Oral bioavailability F (fraction)")                  # Adehin 2019 Table 3 (Dataset 2): F = 0.9 (fixed)
    lka     <- fixed(log(1.716)) ; label("Absorption rate constant ka (1/h)")                  # Adehin 2019 Table 3 (Dataset 2): ka = 1.716 (fixed)

    # Re-estimated structural PK parameters from Adehin 2019 Table 3
    # (Dataset 2, 'Model estimate' column).
    lvc     <- log(130.703)      ; label("Volume of distribution V at 59 kg ref, post-48 h (L)")  # Adehin 2019 Table 3 (Dataset 2): V = 130.703 L (RSE 22%; bootstrap mean 157.415, 95% CI 93.918-241.983)
    lcl     <- log(10.485)       ; label("Clearance CL at 59 kg ref, post-48 h (L/h)")            # Adehin 2019 Table 3 (Dataset 2): CL = 10.485 L/h (RSE 15%; bootstrap mean 8.893, 95% CI 5.878-12.944)

    # Covariate effects carried forward from Dataset 1 (no RSE in Table 3
    # right column).
    e_wt_vc                <- fixed(2.198) ; label("Allometric exponent of body weight on V (unitless)")          # Adehin 2019 Table 3 (Dataset 2): beta_V, body weight = 2.198 (RSE '-')
    e_wt_cl                <- fixed(0.722) ; label("Allometric exponent of body weight on CL (unitless)")         # Adehin 2019 Table 3 (Dataset 2): beta_CL, body weight = 0.722 (no RSE)
    e_dis_malaria_acute_vc <- fixed(0.993) ; label("Log-scale effect of malaria cohort indicator on V (unitless)") # Adehin 2019 Table 3 (Dataset 2): beta_V, infection status = 0.993 (RSE '-')

    # Inter-individual variability (diagonal; no IIV on ka in Dataset 2,
    # Table 3 dash). Monolix reports omega as log-scale SD; nlmixr2 takes
    # variances omega^2.
    etalvc ~ 0.568^2  # Adehin 2019 Table 3 (Dataset 2): omega_V = 0.568 (RSE 29%), log-scale SD -> variance 0.322624
    etalcl ~ 0.375^2  # Adehin 2019 Table 3 (Dataset 2): omega_CL = 0.375 (RSE 28%), log-scale SD -> variance 0.140625

    # Residual error. Combined error model selected in Results, but no
    # residual-error parameter values are reported anywhere in the paper.
    # Both set to fixed(0) per library policy; see vignette Assumptions
    # and deviations.
    addSd  <- fixed(0) ; label("Additive residual SD; not reported in source (mg/L)")          # Adehin 2019 Results: combined error model selected, magnitude not reported
    propSd <- fixed(0) ; label("Proportional residual SD; not reported in source (fraction)")  # Adehin 2019 Results: combined error model selected, magnitude not reported
  })

  model({
    # 1. Individual PK parameters (Adehin 2019 Table 3 Dataset 2)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 59)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 59)^e_wt_vc * exp(e_dis_malaria_acute_vc * DIS_MALARIA_ACUTE)

    # 2. Elimination rate constant
    kel <- cl / vc

    # 3. One-compartment ODE system with first-order oral absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Fixed oral bioavailability (F = 0.9)
    f(depot) <- exp(lfdepot)

    # 5. Plasma quinine concentration (mg/L == ug/mL) and combined error model
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
