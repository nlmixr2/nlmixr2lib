Bentley_2021_posaconazole <- function() {
  description <- "One-compartment population PK model for posaconazole gastroresistant tablets in children and adolescents with cystic fibrosis (Bentley 2021)"
  reference <- paste(
    "Bentley S, Davies JC, Gastine S, Donovan J, Standing JF.",
    "Clinical pharmacokinetics and dose recommendations for posaconazole",
    "gastroresistant tablets in children with cystic fibrosis.",
    "J Antimicrob Chemother. 2021;76(12):3247-3254.",
    "doi:10.1093/jac/dkab312.",
    sep = " "
  )
  vignette <- "Bentley_2021_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte  = "posaconazole",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "posaconazole",
      units    = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Used for allometric size scaling normalized to 70 kg: (WT/70)^(-0.25) on Ka (per published NONMEM control stream), (WT/70)^0.75 on CL/F, and (WT/70)^1 on V/F.",
      source_name        = "WT"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 37L,
    n_studies      = 1L,
    age_range      = "7-17 years",
    age_median     = "14 years",
    weight_range   = "25-82.8 kg",
    weight_median  = "45.55 kg",
    sex_female_pct = 64.9,
    disease_state  = "Children and adolescents with cystic fibrosis receiving posaconazole gastroresistant tablets for CF-related fungal lung disease (ABPA 53%, Scedosporium 26%, Aspergillus 17%, Exophiala 4% of samples)",
    dose_range     = "100-600 mg/day oral gastroresistant tablets (median 300 mg/day; 3.45-14.05 mg/kg/day)",
    regions        = "United Kingdom (single tertiary paediatric CF centre, Royal Brompton Hospital, London)",
    notes          = "Demographics per Bentley 2021 Table 1 (100 serum TDM concentrations from 37 children across 65 treatment courses; median 2 samples/patient, range 1-9; sampling 1-31 h post-dose; baseline FEV1 predicted median 76%, range 42-105%; baseline BMI median 18.55 kg/m^2, range 14.55-25.38 kg/m^2). Concomitant medications by sample: PPI or H2-receptor antagonist 76%, rifabutin 11%, lumacaftor/ivacaftor (Orkambi) 3%, clarithromycin 2%, rifampicin 2%; normal liver function tests in 40% of samples. None of these covariates reached significance in stepwise covariate modelling."
  )

  ini({
    # Structural parameters at 70 kg reference weight (exact final estimates from
    # supplementary NONMEM control stream PosaPK_NonMem Suppl file.mod, matching Table 2)
    lka <- log(0.160588); label("Absorption rate constant at 70 kg reference weight (1/h)") # Supplement .mod $THETA(1) = 0.160588; Table 2 reports 0.16 h^-1 (55.5% RSE)
    lcl <- log(8.42888);  label("Apparent clearance at 70 kg reference weight (L/h)") # Supplement .mod $THETA(2) = 8.42888; Table 2 reports 8.43 L/h (8.7% RSE)
    lvc <- log(185.675);  label("Apparent central volume of distribution at 70 kg reference weight (L)") # Supplement .mod $THETA(3) = 185.675; Table 2 reports 186 L (55.4% RSE)

    # Allometric weight scaling exponents normalized to 70 kg
    cov_wt_ka <- fixed(-0.25); label("Allometric body weight exponent on Ka (unitless)") # Supplement .mod $PK: KA = EXP(MU_1 + ETA(1)) * (WT/70)**(-0.25); omitted from paper text and Table 2 footnote
    cov_wt_cl <- fixed(0.75);  label("Allometric body weight exponent on CL/F (unitless)") # Methods and Supplement .mod $PK: CL = EXP(MU_2 + ETA(2)) * (WT/70)**0.75
    cov_wt_vc <- fixed(1);     label("Allometric body weight exponent on V/F (unitless)") # Methods and Supplement .mod $PK: V = EXP(MU_3 + ETA(3)) * (WT/70)

    # Inter-individual variability (variance on log scale; ETA on Ka and V fixed to 0 in .mod)
    etalcl ~ 0.142705 # Supplement .mod $OMEGA(2) = 0.142705; Table 2 reports 38% CV (36.8% RSE) via sqrt(0.142705)*100 = 37.8%

    # Residual error (combined proportional and additive; $ERROR: Y = IPRED * (1 + EPS(2)) + EPS(1))
    propSd <- sqrt(0.13229);  label("Proportional residual error (fraction)") # Supplement .mod $SIGMA(2) = 0.13229 variance, SD = 0.3637; Table 2 reports 36% CV (23.2% RSE)
    addSd  <- sqrt(0.145513); label("Additive residual error (mg/L)") # Supplement .mod $SIGMA(1) = 0.145513 variance, $ERROR ADD = SQRT(SIGMA(1,1)) = 0.3815 mg/L; Table 2 prints 0.15 (variance rounded to 2 d.p.)
  })

  model({
    ka <- exp(lka) * (WT / 70)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Concentration: dose in mg, volume in L -> mg/L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
