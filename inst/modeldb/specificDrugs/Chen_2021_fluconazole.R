Chen_2021_fluconazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral and intravenous fluconazole",
    "in obese (BMI >= 35 kg/m^2) and non-obese (18.5 <= BMI < 30 kg/m^2)",
    "adults from a semi-simultaneous oral (400 mg capsule) and IV (400 mg",
    "over 20 min, 2 h later) study design (Chen 2021, PAGE 29 Abstr 9834 and",
    "poster). Oral absorption uses three sequential transit compartments",
    "sharing transfer/absorption rate constant ka (depot -> transit1 ->",
    "transit2 -> central) with logit-transformed bioavailability F (87.5%).",
    "Total body weight scales clearance (CL_70kg = 0.908 L/h, exponent 0.390)",
    "and volume of distribution (V_70kg = 38.5 L for females, exponent 0.567),",
    "with males having 26.9% higher volume than females of the same weight.",
    "IIV is included on F (logit-scale variance 1.25), ka (variance 0.192,",
    "46.0% CV), and V (variance 0.0053, 7.30% CV); IIV on CL and residual",
    "error were not reported in the abstract or poster and are encoded as",
    "fixed(0)."
  )
  reference <- paste(
    "Chen L, van Rhee KP, Wasmann RE, Krekels EHJ, Wiezer MJ, van Dongen EPA,",
    "Verweij PE, Bruggemann RJM, Knibbe CAJ. Pharmacokinetics of fluconazole",
    "in obese and non-obese adults upon a semi-simultaneous oral and IV study",
    "design. PAGE 29 (2021) Abstr 9834 [www.page-meeting.org/?abstract=9834]."
  )
  vignette <- "Chen_2021_fluconazole"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "fluconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "fluconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "fluconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "fluconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline total body weight (TBW). Centered at 70 kg in",
        "power functions on CL ((WT / 70)^0.390) and V ((WT / 70)^0.567).",
        "Study cohort: non-obese median 77.2 kg (range 61.0-93.5 kg), obese",
        "median 148 kg (range 106-173 kg) (Abstract Methods)."
      ),
      source_name = "TBW"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female; source reports V_female as reference and applies 1 + theta_sex to males via 1 - SEXF)",
      notes = paste(
        "Poster Table 1 writes V_female = V_70kg * (TBW / 70)^theta_TBW,V and",
        "V_male = V_70kg * (TBW / 70)^theta_TBW,V * (1 + theta_sex), with",
        "V_70kg = 38.5 L for a 70 kg female and theta_sex = 0.269 (males have",
        "26.9% higher V than females of the same TBW). To preserve the canonical",
        "SEXF coding (1 = female, 0 = male) alongside the verbatim published",
        "V_70kg and theta_sex values, the multiplier is applied as",
        "(1 + cov_sexf_vc * (1 - SEXF)). Study cohort: 48% female (12 of 25)."
      ),
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_observations = 421L,
    age_range = "18-65 years",
    weight_range = "61.0-173 kg (non-obese median 77.2 kg, range 61.0-93.5 kg; obese median 148 kg, range 106-173 kg)",
    sex_female_pct = 48,
    race_ethnicity = c(Caucasian = 100),
    disease_state = paste(
      "Obese adults scheduled for laparoscopic gastric bypass or sleeve",
      "gastrectomy bariatric surgery (n = 17, BMI >= 35 kg/m^2) and",
      "non-obese healthy adults (n = 8, 18.5 <= BMI < 30 kg/m^2); all with",
      "normal renal function"
    ),
    dose_range = paste(
      "Semi-simultaneous single 400 mg oral capsule followed 2 h later by",
      "400 mg IV infusion over 20 min (in 200 mL); poster Figure 5 also",
      "simulates 400 mg oral loading dose followed by 200 mg oral daily",
      "maintenance"
    ),
    regions = "Netherlands (St. Antonius Hospital, Nieuwegein; Leiden University; Radboudumc)",
    renal_function = "Normal renal function (no renal dysfunction)",
    notes = paste(
      "421 plasma fluconazole concentrations from 25 Caucasian adults (12",
      "female, 48%) with dense 48 h sampling (8 samples after oral dose,",
      "10 samples after IV dose; Poster Figure 1). Note: Poster Methods prints",
      "Obese (n=16), whereas Abstract Methods, Poster Figure 2 caption",
      "(n=17 obese, n=8 non-obese), Poster Figure 4 (25 numbered individuals),",
      "and 48% female (12/25) confirm n = 25 (17 obese, 8 non-obese).",
      "Screened covariates not retained in the final model included lean body",
      "weight (similar OFV drop to TBW + sex on V: 42.3 vs 43.2, but TBW + sex",
      "was preferred for clinical ease), age, and liver/kidney function",
      "indices (Abstract Methods & Results)."
    )
  )

  ini({
    # Structural PK parameters -- Chen 2021 PAGE 29 Abstr 9834 Results and
    # Poster Table 1 (NONMEM v7.3.0 final parameter estimates).
    logitfdepot <- log(0.875 / (1 - 0.875)); label("Logit of oral bioavailability F (unitless)")            # Abstract Results 'F 87.5% (CI 74.3%-100%)'; Poster Methods 'Logit transformation on F'; Poster Table 1 'F (%) 87.5 (7.7)'
    lka         <- log(2.69);                label("Absorption and transit rate constant ka (1/h)")         # Abstract Results 'ka 2.69 (CI 2.14-3.24) h^-1'; Poster Table 1 'ka (h^-1) 2.69 (10.5)' and footnote 'ka absorption rate constant or transfer rate constant'
    lcl         <- log(0.908);               label("Typical clearance at 70 kg TBW (L/h)")                  # Abstract Results 'clearance 0.908 (CI 0.855-0.961) L/h for a 70 kg subject'; Poster Table 1 'CL_70kg (L/h) 0.908 (3.0)'
    lvc         <- log(38.5);                label("Typical volume of distribution for a 70 kg female (L)") # Abstract Results 'V_d 38.5 (CI 36.6-40.4) L for a 70 kg female subject'; Poster Table 1 'V_70kg (L) 38.5 (2.5)'

    # Covariate effects -- Abstract Results and Poster Table 1.
    cov_wt_cl   <- 0.390; label("Allometric power exponent of TBW on CL (unitless)")                                       # Abstract Results 'exponent of 0.390 (CI 0.234-0.546)'; Poster Table 1 'theta_TBW,CL 0.39 (20.4)'
    cov_wt_vc   <- 0.567; label("Allometric power exponent of TBW on V (unitless)")                                        # Abstract Results 'exponent of 0.567 (CI 0.449-0.685)'; Poster Table 1 'theta_TBW,V 0.567 (10.6)'
    cov_sexf_vc <- 0.269; label("Fractional increase in V for males relative to females, applied to 1 - SEXF (unitless)")  # Abstract Results 'male subjects were found to have 26.9% (CI 15.8%-38.0%) higher V_d'; Poster Table 1 'theta_sex 0.269 (21.0)'

    # Inter-individual variability (IIV) -- Poster Table 1 'Inter-individual
    # variability in variance (RSE%) [shrinkage]' and Abstract Results.
    # Poster Table 1 reports NONMEM variances directly:
    #   F (logit scale): 1.25 -> 95% DI 43.9%-98.4%
    #   ka (log scale):  0.192 -> CV = sqrt(exp(0.192) - 1) = 46.0%
    #   V (log scale):   0.0053 -> CV = sqrt(exp(0.0053) - 1) = 7.29% (abstract: 7.30%)
    # IIV on CL is not reported in either the abstract or poster and is set to
    # zero rather than a class-typical placeholder (see vignette Errata).
    etalogitfdepot ~ 1.25     # Poster Table 1 variance 'F 1.25 (51.3) [22.9%]'; Abstract Results '95% distribution interval 43.9-98.4%'
    etalka         ~ 0.192    # Poster Table 1 variance 'ka 0.192 (14.0) [1.1%]'; Abstract Results 'IIV on ka 46.0%'
    etalcl         ~ fixed(0) # Not reported in Abstract or Poster Table 1; zero variance, see vignette Errata
    etalvc         ~ 0.0053   # Poster Table 1 variance 'V 0.0053 (47.5) [24.1%]'; Abstract Results 'IIV on V_d 7.30%'

    # Residual error -- not reported in either the PAGE 29 abstract or poster.
    # Encoded as zero rather than a placeholder (see vignette Errata).
    propSd <- fixed(0); label("Proportional residual error; not reported in abstract or poster (fraction)") # Not reported in Abstract or Poster Table 1; see vignette Errata
  })

  model({
    # 1. Individual parameters (Poster Table 1 equations; logit-normal F,
    # log-normal ka, CL, V). Female (SEXF = 1) is the reference for V; male
    # subjects (SEXF = 0) carry (1 + cov_sexf_vc) via (1 - SEXF).
    fdepot <- expit(logitfdepot + etalogitfdepot)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc     <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (1 + cov_sexf_vc * (1 - SEXF))

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system -- one-compartment disposition with three sequential
    # absorption transit compartments sharing rate constant ka
    # (Poster Figure 3: Dose,F -> Transit 1 -ka-> Transit 2 -ka-> Transit 3 -ka-> V -> CL).
    # Oral doses enter depot (= Transit 1) with bioavailability fdepot;
    # IV doses enter central (= V) directly with default F = 1.
    d/dt(depot)    <- -ka * depot
    d/dt(transit1) <-  ka * depot    - ka * transit1
    d/dt(transit2) <-  ka * transit1 - ka * transit2
    d/dt(central)  <-  ka * transit2 - kel * central

    # 4. Bioavailability on oral depot compartment
    f(depot) <- fdepot

    # 5. Observation and residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
