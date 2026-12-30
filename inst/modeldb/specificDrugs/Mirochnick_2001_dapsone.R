Mirochnick_2001_dapsone <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral dapsone in children with HIV infection receiving Pneumocystis carinii pneumonia prophylaxis (PACTG 179), with CL/F and V/F scaled linearly by body weight and CL/F increased in children taking rifabutin, in Black children and in children younger than 2 years."
  reference <- "Mirochnick M, Cooper E, Capparelli E, McIntosh K, Lindsey J, Xu J, Jacobus D, Mofenson L, Bonagura VR, Nachman S, Yogev R, Sullivan JL, Spector SA. Population pharmacokinetics of dapsone in children with human immunodeficiency virus infection. Clin Pharmacol Ther. 2001;70(1):24-32. doi:10.1067/mcp.2001.115891"
  vignette <- "Mirochnick_2001_dapsone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear (exponent 1) scaling of both CL/F and V/F: the population values are per kg (Table III, 'with scaling of CL/F and V/F for weight'). Cohort median 12.9 kg, range 4.4-37.4 kg (Table I).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only through the derived indicator AGE < 2 years, which increases CL/F by theta6 = 38.0% (Table III). The paper fitted age both as a linear and as a categorical covariate and retained the categorical form (<2 vs >=2 years) as the better fit (Results). Cohort median 3.0 years, range 0.17-12.0 years (Table I).",
      source_name = "age (<2 years old or >=2 years old)"
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White or Hispanic children; the paper pooled these two groups as the reference, Table II 'Ethnicity (white/Hispanic versus black)')",
      notes = "1 = Black child: CL/F increased by theta5 = 38.6% (Table III). 37% of the cohort (Table I).",
      source_name = "Ethnicity (black)"
    ),
    CONMED_RIFABUTIN = list(
      description = "Concomitant rifabutin indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifabutin)",
      notes = "1 = child taking rifabutin: CL/F increased by theta4 = 49.6% (Table III). Rifabutin had no effect on V/F; the paper attributes the effect to induction of hepatic rather than gut metabolism (Discussion). 12% of the cohort (Table I); children on rifabutin were allowed from a 29 November 1993 protocol amendment.",
      source_name = "Rifabutin use"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dapsone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dapsone", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    n_observations = 412L,
    age_range = "0.17-12.0 years",
    age_median = "3.0 years",
    weight_range = "4.4-37.4 kg",
    weight_median = "12.9 kg",
    height_median = "89.7 cm (range 53.3-145.8)",
    bsa_median = "0.56 m^2 (range 0.26-1.20)",
    sex_female_pct = 43,
    race_ethnicity = c(White = 40, Black = 37, Hispanic = 23),
    disease_state = "HIV-infected children intolerant of sulfamethoxazole-trimethoprim receiving dapsone for Pneumocystis carinii pneumonia (PCP) prophylaxis",
    dose_range = "Oral dapsone (liquid or tablets) 1 mg/kg once daily (initial daily arm), 2 mg/kg once daily (daily arm from 29 November 1993), or 4 mg/kg once weekly",
    co_medication = "Rifabutin in 7 children (12%)",
    acetylator_phenotype = "Fast 35 (58%), slow 15 (25%), not determined 10 (17%); acetylation ratio was not a significant covariate (Table II)",
    regions = "United States (20 PACTG centres)",
    notes = "PACTG protocol 179, an open-label randomised phase I/II trial of daily vs weekly dapsone (enrolment July 1992 - September 1996). 412 serum dapsone concentrations after 175 study doses: intensive sampling (pre-dose and 1, 2, 4, 6, 8, 24, 48 h, plus 96 h on the weekly arm) after 31 doses and single samples after 144 doses. Demographics from Table I."
  )

  ini({
    # Structural parameters, Table III (scaled per kg of body weight).
    # Reference child: RACE_BLACK = 0, CONMED_RIFABUTIN = 0, AGE >= 2 years.
    lcl <- log(0.0283)
    label("Apparent oral clearance CL/F per kg, reference child (L/h/kg)") # Table III theta2 = 0.0283 L/kg/h (%SEM 12.8)
    lvc <- log(1.40)
    label("Apparent oral volume of distribution V/F per kg (L/kg)") # Table III theta1 = 1.40 L/kg (%SEM 8.1)
    lka <- log(2.66)
    label("First-order absorption rate constant (1/h)") # Table III theta3 = 2.66 /h (%SEM 20.2)

    # Covariate effects on CL/F, Table III (printed as % increase; entered as fractions).
    cov_conmed_rifabutin_cl <- 0.496
    label("Fractional increase in CL/F with concomitant rifabutin (unitless)") # Table III theta4 = 49.6% (%SEM 83.3)
    cov_race_black_cl <- 0.386
    label("Fractional increase in CL/F in Black children (unitless)") # Table III theta5 = 38.6% (%SEM 65.3)
    cov_age_lt2_cl <- 0.380
    label("Fractional increase in CL/F in children younger than 2 years (unitless)") # Table III theta6 = 38.0% (%SEM 48.2)

    # IIV: 'constant coefficient of variation' model (Results); Table III %CV
    # read as 100 * omega, so omega^2 = (CV/100)^2. No IIV on Ka (dropped).
    etalcl ~ 0.243049 # Table III CL/F IIV 49.3 %CV -> 0.493^2
    etalvc ~ 0.088804 # Table III V/F IIV 29.8 %CV -> 0.298^2

    # Residual error: combined additive + proportional (Results; Table III).
    propSd <- 0.243
    label("Proportional residual error (fraction)") # Table III proportional 24.3 %CV
    addSd <- 0.162
    label("Additive residual error (ug/mL)") # Table III additive 0.162 ug/mL
  })

  model({
    # Covariate multipliers on CL/F; the paper prints each theta as an
    # 'increase in CL/F' but not the combining equation (see vignette).
    age_lt2 <- (AGE < 2)
    cov_cl <- (1 + cov_conmed_rifabutin_cl * CONMED_RIFABUTIN) *
      (1 + cov_race_black_cl * RACE_BLACK) *
      (1 + cov_age_lt2_cl * age_lt2)

    cl <- exp(lcl + etalcl) * WT * cov_cl
    vc <- exp(lvc + etalvc) * WT
    ka <- exp(lka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: Cc in mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
