# Population pharmacokinetic model for oral quinine during the first 48 h
# of dosing in healthy Nigerian subjects and Nigerian patients with acute
# uncomplicated malaria (Adehin 2019, Curr Ther Res Clin Exp 91:33-38;
# doi:10.1016/j.curtheres.2019.100567). Primary pooled model (Dataset 1,
# Table 3 left column). Companion post-48 h chronic-dosing re-fit in
# malaria patients: Adehin_2019_quinine_post48h.R.

Adehin_2019_quinine <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "oral quinine over the first 48 h of dosing in healthy Nigerian adults",
    "(n = 24) and Nigerian patients with acute symptomatic uncomplicated",
    "malaria (n = 6) (Adehin 2019, Dataset 1). Absolute bioavailability is",
    "fixed at 0.9; clearance and volume scale allometrically with body",
    "weight centered at 59 kg (estimated exponents 0.722 and 2.198), and",
    "acute malaria infection status enters exponentially on volume of",
    "distribution (beta = 0.993, Monolix log-scale parameterization).",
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
        "weight of 61.63 (7.64) kg in healthy Nigerian subjects (n = 24)",
        "and 34.50 (16.27) kg in malaria-infected patients (n = 6). Power",
        "scaling centered at the pooled cohort median weight of 59 kg",
        "with estimated exponents 0.722 on CL and 2.198 on V (Results",
        "equations and Table 3).",
        sep = " "
      ),
      source_name        = "WT"
    ),
    DIS_MALARIA_ACUTE = list(
      description        = "Acute symptomatic uncomplicated malaria infection status (1 = infected, 0 = healthy/uninfected)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (healthy / uninfected)",
      notes              = paste(
        "Binary indicator matching the source paper's 1_{infection status =",
        "infected} = 1 for patients with acute symptomatic uncomplicated",
        "malaria during the first 48 h of dosing and 0 for healthy",
        "subjects. Enters V on the log scale as exp(e_dis_malaria_acute_vc",
        "* DIS_MALARIA_ACUTE) with beta = 0.993 (Monolix 4.4.0 standard",
        "categorical parameterization on a log-normal parameter; the",
        "printed inline equation in Results omits 'e^' before beta_V,",
        "which would otherwise force V = 0 for all healthy subjects).",
        "Because body weight and infection status are strongly confounded",
        "in the pooled cohort (healthy mean 61.63 kg vs malaria mean",
        "34.50 kg), the steep weight exponent (2.198) and positive",
        "infection coefficient (+0.993) act jointly to yield lower typical",
        "V in the 34.5 kg malaria patients (~87-98 L) than in the 61.6 kg",
        "healthy adults (~130-140 L, Table 4); do not extrapolate the",
        "malaria term to high adult body weights outside the observed",
        "malaria cohort.",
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
        "Screened in forward BIC / backward LRT covariate selection on CL",
        "and V (Methods) but not retained in the final model (Table 2).",
        "Table 1 reports mean (SD) age 23.95 (2.53) years in healthy",
        "subjects and 13 (4.82) years in malaria-infected patients.",
        sep = " "
      ),
      source_name        = "age"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 30L,
    n_studies      = 2L,
    age_range      = "healthy mean 23.95 (SD 2.53) years; malaria mean 13 (SD 4.82) years (range not reported; Table 1)",
    weight_range   = "healthy mean 61.63 (SD 7.64) kg; malaria mean 34.50 (SD 16.27) kg (range not reported; Table 1)",
    weight_median  = "59 kg (pooled reference weight in Results equations)",
    sex_female_pct = 30,
    race_ethnicity = c(Black = 100),
    disease_state  = paste(
      "Pooled healthy Nigerian volunteers (n = 24) and Nigerian patients",
      "with acute symptomatic uncomplicated malaria (n = 6) over the",
      "first 48 h of quinine administration."
    ),
    dose_range     = paste(
      "Healthy subjects: single oral 600 mg quinine sulphate (~8 mg/kg",
      "quinine base; Methods); malaria patients: 8 mg/kg oral quinine",
      "base (as quinine dihydrochloride) every 12 h on day 1 and every",
      "8 h on day 2 (5 doses in the first 48 h). Replicating Figure 2C",
      "shows the healthy dataset was dosed at 600 mg in Monolix."
    ),
    regions        = "Nigeria",
    notes          = paste(
      "Demographics from Adehin 2019 Table 1. Pooled re-analysis of",
      "previously published plasma quinine concentration-time data from",
      "24 healthy Nigerian volunteers (18 male, 6 female; Igbinoba et al.",
      "2015, Ref 10; HPLC-UV LLOQ 0.37 ug/mL; samples at 0, 1, 2, 4, 6,",
      "8, 12, 24, 36, 48 h) and 6 Nigerian patients with acute",
      "uncomplicated malaria (3 male, 3 female; Babalola et al. 1998,",
      "Ref 11; HPLC-UV LLOQ 0.03 ug/mL; 0-48 h subset: 0, 0.5, 1, 2, 4,",
      "6, 8, 12, 24, 27, 48 h). At least 301 plasma concentration points",
      "were analyzed in Monolix 4.4.0 (SAEM). Note that 1 mg/L = 1 ug/mL."
    )
  )

  ini({
    # Bioavailability fixed at 0.9 per Adehin 2019 Methods and Table 3
    # (based on Paintaud et al. 1993, Ref 5).
    lfdepot <- fixed(log(0.9)) ; label("Oral bioavailability F (fraction)")                    # Adehin 2019 Table 3 (Dataset 1): F = 0.9 (fixed)

    # Structural PK parameters from Adehin 2019 Table 3 (Dataset 1,
    # 'Model estimate' column). Reference individual: 59 kg healthy
    # (uninfected) subject.
    lka     <- log(1.716)      ; label("Absorption rate constant ka (1/h)")                    # Adehin 2019 Table 3 (Dataset 1): ka = 1.716 h^-1 (RSE 20%; bootstrap mean 1.684, 95% CI 1.371-2.0428)
    lvc     <- log(117.793)    ; label("Volume of distribution V at 59 kg healthy ref (L)")    # Adehin 2019 Table 3 (Dataset 1): V = 117.793 L (RSE 7%; bootstrap mean 129.624, 95% CI 112.362-146.534)
    lcl     <- log(9.139)      ; label("Clearance CL at 59 kg reference (L/h)")                # Adehin 2019 Table 3 (Dataset 1): CL = 9.139 L/h (RSE 5%; bootstrap mean 9.019, 95% CI 8.101-9.879)

    # Estimated covariate effects from Adehin 2019 Table 3 (Dataset 1)
    # and Results equations.
    e_wt_vc                <- 2.198 ; label("Allometric exponent of body weight on V (unitless)")          # Adehin 2019 Table 3 (Dataset 1): beta_V, body weight = 2.198 (RSE 15%)
    e_wt_cl                <- 0.722 ; label("Allometric exponent of body weight on CL (unitless)")         # Adehin 2019 Table 3 (Dataset 1): beta_CL, body weight = 0.722 (RSE 19%)
    e_dis_malaria_acute_vc <- 0.993 ; label("Log-scale effect of acute malaria infection on V (unitless)") # Adehin 2019 Table 3 (Dataset 1): beta_V, infection status = 0.993 (RSE 27%)

    # Inter-individual variability (diagonal variance-covariance matrix).
    # Monolix 4.4.0 reports omega as log-scale SD (confirmed by Results
    # prose stating variability of CL = 22.7% and V = 32.9%, matching
    # omega_CL = 0.227 and omega_V = 0.329 in Table 3); nlmixr2 takes
    # variances omega^2.
    etalka ~ 0.833^2  # Adehin 2019 Table 3 (Dataset 1): omega_Ka = 0.833 (RSE 21%), log-scale SD -> variance 0.693889
    etalvc ~ 0.329^2  # Adehin 2019 Table 3 (Dataset 1): omega_V = 0.329 (RSE 15%), log-scale SD -> variance 0.108241
    etalcl ~ 0.227^2  # Adehin 2019 Table 3 (Dataset 1): omega_CL = 0.227 (RSE 15%), log-scale SD -> variance 0.051529

    # Residual error. Results states 'a combined error model was found
    # most suitable', but neither the additive nor the proportional
    # residual-error parameter estimate is reported anywhere in the
    # paper (Tables 1-4, text, or Figures 1-2). Both are set to fixed(0)
    # per library policy (never invent unreported error magnitudes); see
    # vignette Assumptions and deviations.
    addSd  <- fixed(0) ; label("Additive residual SD; not reported in source (mg/L)")          # Adehin 2019 Results: combined error model selected, magnitude not reported
    propSd <- fixed(0) ; label("Proportional residual SD; not reported in source (fraction)")  # Adehin 2019 Results: combined error model selected, magnitude not reported
  })

  model({
    # 1. Individual PK parameters (Adehin 2019 Results equations and Table 3)
    ka <- exp(lka + etalka)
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
