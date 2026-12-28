Chen_2020_sodiumOxybate <- function() {
  description <- paste(
    "Two-compartment population PK model for oral sodium oxybate (the sodium",
    "salt of gamma-hydroxybutyrate) in children, adolescents and adults",
    "(Chen 2020), pooling paediatric patients with narcolepsy with cataplexy",
    "and adult healthy volunteers and patients with narcolepsy. First-order",
    "absorption whose rate constant is 68% lower in the fed state,",
    "Michaelis-Menten elimination from the central compartment, and",
    "first-order distribution to a peripheral compartment parameterised by",
    "rate constants. Body weight scales the central volume and Vmax",
    "allometrically (reference 70 kg); paediatric and child age categories",
    "shift the central volume; night-time dosing lowers Vmax by 17.7%.",
    "Inter-individual variability on Vmax, Km, Vc and ka, and inter-occasion",
    "variability on Vmax and Km over two occasions.",
    sep = " "
  )
  reference <- paste(
    "Chen C, Rosen CL, Ruoff C, Boyce LH, Parvataneni R, Zomorodi K,",
    "Brantley S, Sale M, Plazzi G.",
    "Population and Noncompartmental Pharmacokinetics of Sodium Oxybate",
    "Support Weight-Based Dosing in Children and Adolescents With Narcolepsy",
    "With Cataplexy. Clin Transl Sci. 2020;13(5):932-940.",
    "doi:10.1111/cts.12780.",
    "Parameter estimates from Supplementary Table S4; covariate structure from",
    "the Results ('Development of compartmental model') and the Discussion.",
    sep = " "
  )
  vignette <- "Chen_2020_sodiumOxybate"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power on the central volume (exponent 0.650) and on Vmax",
        "(exponent 0.633), Table S4. The paper does not print the reference",
        "weight; 70 kg is used (the pooled-cohort median is 72.1 kg, Table S3,",
        "so the choice moves Vc and Vmax by under 2%). Pooled range 31.0-129 kg.",
        sep = " "
      ),
      source_name = "WT"
    ),
    FED = list(
      description = "Fed-state indicator for the dose record",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Per-dose. ka is multiplied by (1 + cov_fed_ka * FED) with",
        "cov_fed_ka = -0.681 (Table S4 'Food effect on Ka'), i.e. a 68% lower ka",
        "when fed, which the Discussion quotes as 'a reduction of ~70% in Ka'.",
        "In the paediatric study the first nightly dose (> 2 h after a light",
        "dinner) was coded fed and the second nightly dose (4 h later) fasted",
        "(Methods, 'PopPK modeling').",
        sep = " "
      ),
      source_name = "prandial status"
    ),
    DOSETIME_EVENING = list(
      description = "Night-time (pm) dosing regimen indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (daytime, am dosing)",
      notes = paste(
        "The paper's 'diurnal factor (i.e., time of dosing)', categories am",
        "and pm (Table S3). It is a per-study regimen attribute, not a",
        "clock-time window: the 119 'am dosing' participants are exactly the",
        "two daytime-dosing healthy-volunteer studies (n = 60 and n = 59,",
        "Table S2) and the 55 'pm dosing' participants are the three",
        "night-time studies (29 paediatric + 13 healthy + 13 narcolepsy).",
        "Both nightly doses of a bedtime regimen therefore carry",
        "DOSETIME_EVENING = 1, the second one included although it falls",
        "after midnight. Vmax is multiplied by (1 + cov_dosetime_evening_vmax *",
        "DOSETIME_EVENING), cov_dosetime_evening_vmax = -0.177 (Table S4",
        "'Diurnal effect on Vmax'). The paper names neither the reference",
        "category nor the functional form; the orientation (pm lowers Vmax)",
        "is the one that reproduces the paediatric night-time NCA of Table 2,",
        "which the validation vignette demonstrates against the opposite",
        "orientation. The linear form follows the food effect, the other",
        "'effect on' row of Table S4, whose form the Discussion confirms.",
        sep = " "
      ),
      source_name = "diurnal factor"
    ),
    CHILD = list(
      description = "Child age-category indicator (7-11 years)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adolescent or adult)",
      notes = paste(
        "Age 7-11 years (Table S3). The paper's 'pediatric age category",
        "(7-17 y)' indicator equals CHILD + ADOLESCENT and its 'child age",
        "category (7-11 y)' indicator equals CHILD. Vc is multiplied by",
        "exp(0.201 * (CHILD + ADOLESCENT) - 0.328 * CHILD): +22% for",
        "adolescents and -12% for children relative to adults, as the Results",
        "state; the exponential form is the one that reproduces both quoted",
        "percentages.",
        sep = " "
      ),
      source_name = "age category"
    ),
    ADOLESCENT = list(
      description = "Adolescent age-category indicator (12-17 years)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (child or adult)",
      notes = paste(
        "Age 12-17 years (Table S3). Paired with CHILD; both 0 is the adult",
        "(>= 18 years) reference. See CHILD for the Vc effect.",
        sep = " "
      ),
      source_name = "age category"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on Vmax and Km",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Two occasions (the paper's 'visit 1' and 'visit 2', Figure S2: PK",
        "night 1 and night 2 of the paediatric study, the first and second",
        "period of the adult studies); the eight eta shrinkages the Results",
        "list are four IIV terms plus two IOV terms on each of two occasions.",
        "An OCC value other than 1 or 2 receives no IOV.",
        sep = " "
      ),
      source_name = "visit"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age (continuous)",
      units = "years",
      type = "continuous",
      notes = "Tested but not retained; only the age categories were (Discussion). Pooled median 27.0 (8-52) years (Table S3)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Tested but not retained. Pooled median 1.87 (1.08-2.52) m^2 (Table S3)."
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      notes = "Tested but not retained. Pooled median 53.3 (26.8-78.1) kg (Table S3)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested but not retained. Pooled median 24.5 (16.7-43.6) kg/m^2 (Table S3)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested but not retained. 74 of 174 (42.5%) female (Table S3)."
    ),
    RACE = list(
      description = "Race",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested but not retained. 96.0% White (Table S3)."
    ),
    DIS_NARCOLEPSY = list(
      description = "Narcolepsy (vs healthy) indicator",
      units = "(binary)",
      type = "binary",
      notes = "Disease status tested but not retained ('disease state did not affect SXB PKs', Discussion). 42 of 174 with narcolepsy (Table S3)."
    ),
    BA_METHOD = list(
      description = "Bioanalytical method",
      units = "(categorical)",
      type = "categorical",
      notes = "Four bioanalytical methods tested as a covariate but not retained (Table S3)."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "sodium oxybate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sodium oxybate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sodium oxybate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 174L,
    n_studies = 5L,
    age_range = "7-52 years (median 27.0)",
    weight_range = "31.0-129 kg (median 72.1)",
    sex_female_pct = 42.5,
    race_ethnicity = c(White = 96.0, Black = 2.9, NHPI = 0.6, Other = 0.6),
    disease_state = paste(
      "29 children and adolescents (7-16 years) with narcolepsy with",
      "cataplexy, 13 adults with narcolepsy, 132 healthy adults"
    ),
    dose_range = paste(
      "Oral solution, 1-4.5 g per dose: twice nightly 4 h apart (paediatric",
      "1-4.5 g; healthy 2.25 and 4.5 g), twice daytime 4 h apart (healthy",
      "3 g fasted; healthy 4.5 g fasted or fed), or 4.5 g at bedtime",
      "(narcolepsy, single dose and after 8 weeks)"
    ),
    regions = "Paediatric study at 30 sites in 5 countries (NCT02221869); adult studies not specified",
    notes = paste(
      "Demographics from Table S3 (pooled N = 174) and Table 1 (paediatric",
      "PK subset: 11 children 7-11 y, median 43.0 kg; 18 adolescents",
      "12-17 y, median 65.1 kg). 3,775 observations (333 paediatric). One",
      "paediatric participant was excluded for unusual concentrations. LC-MS/MS",
      "assay, LLOQ 1.0 ug/mL. NONMEM 7.3.",
      sep = " "
    )
  )

  ini({
    lka <- log(4.12); label("First-order absorption rate constant, fasted (1/h)") # Table S4 'Ka (h-1) 4.12'; bootstrap median 4.08 (3.57, 4.76)
    lvc <- log(29.5); label("Central volume of distribution, 70-kg adult (L)") # Table S4 'VC (L) 29.5'; bootstrap median 29.4 (28.35, 30.51)
    lvmax <- log(1508); label("Maximum elimination rate Vmax, 70-kg adult, daytime dosing (mg/h)") # Table S4 'Vmax (mg/h) 1508'; bootstrap median 1503 (1357, 1699)
    lkm <- log(22.0); label("Michaelis-Menten constant Km (ug/mL)") # Table S4 'Km (mg/L) 22.0'; bootstrap median 22.0 (17.74, 26.78)
    lk12 <- log(0.0968); label("Central-to-peripheral rate constant K23 (1/h)") # Table S4 'K23 (h-1) 0.0968'; bootstrap median 0.0969 (0.0655, 0.1407)
    lk21 <- log(0.536); label("Peripheral-to-central rate constant K32 (1/h)") # Table S4 'K32 (h-1) 0.536'; bootstrap median 0.536 (0.449, 0.633)
    lfdepot <- fixed(log(1)); label("Oral bioavailability F (fraction)") # Table S4 'F (NA) 1.00 (Fixed)'

    cov_fed_ka <- -0.681; label("Fractional change in ka in the fed state (unitless)") # Table S4 'Food effect on Ka (NA) -0.681'; bootstrap median -0.682 (-0.741, -0.61)
    cov_wt_vc <- 0.650; label("Allometric exponent of body weight on Vc (unitless)") # Table S4 'Allometric scaling exponent on VC 0.650'; bootstrap median 0.649
    cov_wt_vmax <- 0.633; label("Allometric exponent of body weight on Vmax (unitless)") # Table S4 'Allometric scaling exponent on Vmax 0.633'; bootstrap median 0.619
    cov_dosetime_evening_vmax <- -0.177; label("Fractional change in Vmax with night-time dosing (unitless)") # Table S4 'Diurnal effect on Vmax -0.177'; bootstrap median -0.177 (-0.2438, -0.1106)
    cov_pediatric_vc <- 0.201; label("Log-scale shift in Vc for the paediatric (7-17 y) category (unitless)") # Table S4 'Pediatric age category (7-17 y) on VC 0.201'; bootstrap median 0.193 (0.0897, 0.3213)
    cov_child_vc <- -0.328; label("Additional log-scale shift in Vc for the child (7-11 y) category (unitless)") # Table S4 'Child age category (7-11 y) on VC -0.328'; bootstrap median -0.318 (-0.518, -0.124)

    etalvmax ~ 0.133437 # log(1 + 0.377^2); Table S4 IIV on Vmax 37.7%
    etalkm ~ 0.158067 # log(1 + 0.414^2); Table S4 IIV on Km 41.4%
    etalvc ~ 0.013829 # log(1 + 0.118^2); Table S4 IIV on VC 11.8%
    etalka ~ 0.200783 # log(1 + 0.472^2); Table S4 IIV on Ka 47.2%

    etaiov_vmax_1 ~ 0.010351 # log(1 + 0.102^2); Table S4 IOV on Vmax 10.2%
    etaiov_vmax_2 ~ fixed(0.010351)
    etaiov_km_1 ~ 0.058297 # log(1 + 0.245^2); Table S4 IOV on Km 24.5%
    etaiov_km_2 ~ fixed(0.058297)

    propSd <- fixed(0); label("Proportional residual error; not reported by the source (fraction)") # Results report epsilon shrinkage 4.42% but no residual-error magnitude
  })

  model({
    wtRef <- 70 # kg; reference weight not printed in the source (see WT notes)

    iov_vmax <- (OCC == 1) * etaiov_vmax_1 + (OCC == 2) * etaiov_vmax_2
    iov_km <- (OCC == 1) * etaiov_km_1 + (OCC == 2) * etaiov_km_2

    ka <- exp(lka + etalka) * (1 + cov_fed_ka * FED)
    vc <- exp(lvc + etalvc) * (WT / wtRef)^cov_wt_vc *
      exp(cov_pediatric_vc * (CHILD + ADOLESCENT) + cov_child_vc * CHILD)
    vmax <- exp(lvmax + etalvmax + iov_vmax) * (WT / wtRef)^cov_wt_vmax *
      (1 + cov_dosetime_evening_vmax * DOSETIME_EVENING)
    km <- exp(lkm + etalkm + iov_km)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    fdepot <- exp(lfdepot)

    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    Cc ~ prop(propSd)
  })
}
