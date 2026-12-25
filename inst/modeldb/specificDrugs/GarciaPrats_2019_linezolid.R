GarciaPrats_2019_linezolid <- function() {
  description <- "One-compartment population PK model with first-order absorption and first-order linear elimination for oral linezolid in children (0.6-15.3 years) treated for multidrug-resistant tuberculosis (MDR-TB) in Cape Town, South Africa (Garcia-Prats 2019). Apparent clearance (CL/F) and apparent volume of distribution (V/F) are allometrically scaled by body weight referenced to 70 kg with fixed exponents 0.75 and 1, respectively. The absorption rate constant is parameterised as ka = theta_ka + CL/V to prevent flip-flop kinetics during estimation. Between-subject variability is exponential on CL/F and V/F, and residual error is combined additive plus proportional. No other evaluated covariates (age, sex, HIV status, height, ethnicity, WAZ, HAZ, BMI, administration route, formulation, single vs multiple dose, or concomitant drugs) were retained after accounting for weight."
  reference <- paste(
    "Garcia-Prats AJ, Schaaf HS, Draper HR, Garcia-Cremades M, Winckler J,",
    "Wiesner L, Hesseling AC, Savic RM. Pharmacokinetics, optimal dosing, and",
    "safety of linezolid in children with multidrug-resistant tuberculosis:",
    "Combined data from two prospective observational studies. PLoS Med.",
    "2019;16(4):e1002789. doi:10.1371/journal.pmed.1002789.",
    sep = " "
  )
  vignette <- "GarciaPrats_2019_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Used for allometric scaling of CL/F as (WT/70)^0.75 and V/F as (WT/70)^1 (Table 2). Observed cohort range 7.15-57.6 kg (median 14.55 kg at first PK occasion in S1 Data); dosing simulations evaluated 5-56 kg (Table 4, Fig 2).",
      source_name        = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at pharmacokinetic sampling",
      units       = "years",
      type        = "continuous",
      notes       = "Screened by stepwise covariate modelling (S3 Table: linear on CL/F PE -0.0141, 95% CI [-0.044, 0.016]; linear on V/F PE 0.0111, 95% CI [-0.037, 0.015]; centered at 4.58 years) and not retained after accounting for weight."
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened as Gender (S3 Table: male vs female on CL/F PE -0.0756, 95% CI [-0.305, 0.154]; on V/F PE 0.25, 95% CI [-0.015, 0.515]) and not retained."
    ),
    HIV_POS = list(
      description = "HIV infection status (1 = HIV-infected, 0 = HIV-uninfected)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened (3 of 48 children HIV-infected; S3 Table: on CL/F PE 0.0812, 95% CI [-0.389, 0.552]; on V/F PE -0.324, 95% CI [-0.435, -0.213]) and not retained in the final model."
    ),
    HT = list(
      description = "Height",
      units       = "cm",
      type        = "continuous",
      notes       = "Screened by stepwise covariate modelling (S3 Table: centered at 100.4 cm; on CL/F PE -0.00181, 95% CI [-0.007, 0.004]; on V/F PE 0.0021, 95% CI [-0.006, 0.002]) and not retained."
    ),
    RACE_MULTI = list(
      description = "Mixed-race ethnicity indicator (1 = Mixed race, 0 = Black)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened as Ethnicity (Black n = 25, Mixed race n = 23; S3 Table: Mixed vs Black on CL/F PE -0.0427, 95% CI [-0.278, 0.193]; on V/F PE 0.0528, 95% CI [-0.188, 0.294]) and not retained."
    ),
    WAZ = list(
      description = "Weight-for-age z-score (British reference)",
      units       = "(unitless)",
      type        = "continuous",
      notes       = "Screened by stepwise covariate modelling (S3 Table: on CL/F PE 0.0655, 95% CI [-0.161, 0.031]; on V/F PE -0.0054, 95% CI [-0.104, 0.093]) and not retained."
    ),
    HAZ = list(
      description = "Height-for-age z-score (British reference)",
      units       = "(unitless)",
      type        = "continuous",
      notes       = "Screened by stepwise covariate modelling (Results 'Pharmacokinetic model') and not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units       = "kg/m^2",
      type        = "continuous",
      notes       = "Screened by stepwise covariate modelling (Results 'Pharmacokinetic model') and not retained."
    ),
    ROUTE_NGT = list(
      description = "Nasogastric tube administration indicator (1 = NGT, 0 = oral)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on PK sampling day (12 NGT, 36 oral; Methods and Results 'Pharmacokinetic model') and not retained. Formulation (whole tablet vs crushed tablet vs 20 mg/mL suspension), single vs steady-state dosing, and concomitant drugs were likewise screened and not retained."
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 48L,
    n_studies      = 2L,
    n_observations = 196L,
    age_range      = "0.6-15.3 years",
    age_median     = "4.6 years (mean 5.9 years)",
    weight_range   = "7.15-57.6 kg (S1 Data)",
    weight_median  = "14.55 kg at first PK occasion (S1 Data)",
    sex_female_pct = 50.0,
    race_ethnicity = c(Black = 52.1, Mixed = 47.9),
    disease_state  = "Children with probable or confirmed multidrug-resistant tuberculosis (MDR-TB); 6.3% (3/48) HIV-infected; 18.8% (9/48) WAZ < -2",
    dose_range     = "Routine care: 10 mg/kg twice daily (<10 years) or 10 mg/kg once daily (>=10 years), max 600 mg/day; PK day single/observed doses 60-600 mg (6.5-19.7 mg/kg) as 600 mg whole/crushed tablet or 20 mg/mL oral suspension (31 single-dose, 17 multiple-dose at steady state)",
    regions        = "Cape Town, South Africa (single site; MDRPK1 2011-2015 and MDRPK2 2016-2018)",
    samples        = "196 plasma linezolid concentrations across 54 PK occasions in 48 children (5 children sampled on 2-3 occasions); no concentrations below LLOQ (0.100 ug/mL = 0.100 mg/L; LC-MS/MS)",
    estimation     = "NONMEM 7.4.1, FOCE with interaction; PsN 4.6.0 SCM",
    notes          = "Baseline demographics in Table 1; individual PK records in S1 Data (supplement9.csv) and demographics/safety in S2 Data (supplement11.xlsx). Nine children from MDRPK1 (all multiple-dose) and 39 from MDRPK2 (8 multiple-dose, 31 single-dose). None were <6 months of age."
  )

  ini({
    # Structural PK parameters -- Garcia-Prats 2019 Table 2 (n = 48 children).
    # ka is parameterised as ka = theta_ka + CL/V to ensure ka > kel and avoid
    # flip-flop kinetics during estimation (Table 2; Results 'Pharmacokinetic model').
    lka <- log(0.77);  label("Additive term theta_ka in ka = theta_ka + CL/V (1/h)")       # Table 2: 'Ka (h^-1) theta_Ka + (CL/V)', theta_Ka = 0.77 (RSE 25%)
    lcl <- log(4.73);  label("Apparent clearance CL/F at 70 kg reference weight (L/h)")    # Table 2: 'CL/F (L/h) = theta_CL x (WT / 70)^0.75', theta_CL = 4.73 (RSE 8%)
    lvc <- log(54.8);  label("Apparent volume of distribution V/F at 70 kg reference weight (L)") # Table 2: 'V/F (L) = theta_V x (WT / 70)', theta_V = 54.8 (RSE 8%)

    # Allometric scaling exponents referenced to 70 kg (canonical values, no RSE reported)
    e_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F (unitless)")                # Table 2 & Results: CL/F exponent 0.75 on (WT / 70)
    e_wt_vc <- fixed(1);    label("Allometric exponent on V/F (unitless)")                 # Table 2 & Results: V/F exponent 1 on (WT / 70)

    # Inter-individual variability -- exponential BSV reported as %CV in Table 2,
    # converted to log-normal variance via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.37^2) # Table 2: 'BSV_CL/F (%)' = 37% (RSE 16%), omega^2 = log(1 + 0.37^2) = 0.1283
    etalvc ~ log(1 + 0.32^2) # Table 2: 'BSV_V/F (%)' = 32% (RSE 23%), omega^2 = log(1 + 0.32^2) = 0.0975

    # Combined additive and proportional residual error -- Table 2
    addSd  <- 0.78; label("Additive residual error (mg/L)")                                # Table 2: 'Additive error (mg/L)' = 0.78 (RSE 91%)
    propSd <- 0.25; label("Proportional residual error (fraction)")                        # Table 2: 'Proportional error (%)' = 25% (RSE 30%)
  })

  model({
    # Individual allometrically scaled apparent PK parameters (referenced to 70 kg)
    cl <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc

    # First-order elimination rate constant and flip-flop-guarded absorption rate
    kel <- cl / vc
    ka  <- exp(lka) + kel

    # One-compartment oral disposition model
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Plasma linezolid concentration (mg / L = mg/L) and combined error model
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
