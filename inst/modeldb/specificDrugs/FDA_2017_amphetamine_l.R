FDA_2017_amphetamine_l <- function() {
  description <- paste(
    "One-compartment population PK model for l-amphetamine after oral",
    "Mydayis (SHP465 / SPD465; triple-bead extended-release mixed amphetamine",
    "salts) in healthy adults and children and adolescents aged 6-17 years",
    "with ADHD, fitted by the sponsor (Shire) in NONMEM 7.3 (Run 308) and",
    "reported in the FDA Office of Clinical Pharmacology review of NDA 022063",
    "(Table 4.3.3). Each dose is split between two parallel depots: a fraction",
    "frel enters depot by a zero-order input of duration d1 (lengthened when",
    "dosed with food) and the remainder enters depot2 over d2; each depot",
    "empties into central by its own first-order rate, with a separately",
    "estimated depot2 rate in study SPD465-110. CL/F and V/F scale",
    "allometrically with body weight (fixed exponents 0.75 and 1, 70 kg",
    "reference) and carry female-sex multipliers near 1. Dose records carry",
    "the l-amphetamine share of the capsule strength in mg of mixed salts",
    "(0.25 x capsule mg), the basis implied by the review's own NCA (see the",
    "vignette). Sibling model FDA_2017_amphetamine_d.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology (OCP). Office of Clinical",
    "Pharmacology Review (Pediatric Clinical Pharmacology Review), NDA 022063",
    "ORIG-1 (Class 2 resubmission, submitted 2016-12-20), Mydayis (mixed salts",
    "of a single-entity amphetamine product, SHP465) extended-release capsules",
    "12.5, 25, 37.5 and 50 mg; Shire. OCP review team K. A. Kumi, M.",
    "Bewernitz, K. Krudys and H. Zhu; final signatory M. Mehta (Reference ID",
    "4109794). Decision date 2017-06-20. Section 4.3 'Population PK and/or PD",
    "Analyses', Table 4.3.3 (PDF p. 46), citing the sponsor's population PK",
    "report shr0301.pdf p. 60. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/150_22063%20mixed%20salts%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_amphetamine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(
      analyte = "l-amphetamine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "l-amphetamine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "l-amphetamine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on CL/F, (WT/70)^0.75, and on V/F, (WT/70)^1, with both exponents fixed (Table 4.3.3 rows 'CL/F(theta1) (WT/70)^0.75' and 'V/F(theta2) (WT/70)^1').",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Multiplicative female-sex factors on CL/F (1.01) and V/F (0.939), Table 4.3.3 'CLeff_FEMALE (theta10)' and 'Veff_FEMALE (theta11)'. The sponsor judged sex not clinically relevant, but both factors are estimated in the printed final model and are kept.",
      source_name = "FEMALE"
    ),
    FED = list(
      description = "Fed vs fasted at the dose, 1 = fed, 0 = fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Selects the zero-order input duration into depot: D1 = 0.280 h fasted, D1_FED = 10.4 h fed. The only fed doses in the pooled data were the standard high-fat meal arm of study SPD465-105 (50 mg), so the fed value is calibrated on a high-fat meal; the review describes it as 'the presence of food' and FED is used for that general sense. Set per dose record.",
      source_name = "FED"
    ),
    STUDY_SPD465_110 = list(
      description = "Subject enrolled in study SPD465-110 (1) vs any other pooled study (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (studies SPD465-103, -105, -107 and SHP465-111)",
      notes = "Selects Ka3_110 = 11.4 1/h in place of Ka3 = 1.63 1/h for the depot2 -> central absorption rate (Table 4.3.3 theta8 vs theta4). Set to 0 for simulation of a new population.",
      source_name = "STUDY (110)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 102L,
    n_studies = 5L,
    n_observations = 2918L,
    age_range = "6/7-17 years (pediatric, SHP465-111) and 18-55 years (adult healthy volunteers)",
    weight_range = "pediatric mean (SD) 48.8 (15.5) kg: children 37.0 (7.6) kg, adolescents 59.9 (12.7) kg; adult weights not tabulated in the review",
    sex_female_pct = NA_real_,
    race_ethnicity = "Pediatric study SHP465-111: 13 Caucasian, 13 Black, 2 other; adult race not tabulated in the review",
    disease_state = "Healthy adult volunteers (74) and pediatric patients with ADHD (28)",
    dose_range = "Single or once-daily oral Mydayis 12.5, 25, 37.5, 50 or 75 mg mixed amphetamine salts (fasted except the high-fat-meal arm of SPD465-105)",
    regions = "United States",
    notes = paste(
      "Pooled studies (Table 4.3.1): SPD465-103 (20 adults, 37.5 mg single dose",
      "vs Adderall XR + IR), SPD465-105 (16 adults, 50 mg fasted / high-fat",
      "meal / sprinkled), SPD465-107 (20 adults, 12.5 mg; terminated early),",
      "SPD465-110 (18 adults, 12.5-75 mg once-daily escalation; subject 98",
      "excluded), SHP465-111 (28 children and adolescents, 12.5 or 25 mg single",
      "dose). 2918 l-amphetamine concentrations, 2764 above the 0.1 ng/mL LLOQ.",
      "Pediatric sex split 16 male / 12 female; adult sex split not tabulated.",
      sep = " "
    )
  )

  ini({
    # Structural parameters: FDA review Table 4.3.3 (PDF p. 46), sponsor Run 308.
    lcl <- log(23.7); label("Apparent clearance CL/F at 70 kg in males (L/h)") # Table 4.3.3 'CL/F(theta1)' = 23.7 L/h (95% CI 21.6, 26.0)
    lvc <- log(483); label("Apparent volume V/F at 70 kg in males (L)") # Table 4.3.3 'V/F(theta2)' = 483 L (95% CI 463, 504)
    lka <- log(0.506); label("First-order absorption rate constant out of depot, Ka1 (1/h)") # Table 4.3.3 'Ka1(theta3)' = 0.506 1/h (95% CI 0.377, 0.677)
    lka_depot2 <- log(1.63); label("First-order absorption rate constant out of depot2, Ka3, studies other than SPD465-110 (1/h)") # Table 4.3.3 'Ka3(theta4)' = 1.63 1/h (95% CI 0.806, 3.31)
    lka_depot2_spd465_110 <- log(11.4); label("First-order absorption rate constant out of depot2 in study SPD465-110, Ka3_110 (1/h)") # Table 4.3.3 'Ka3_110(theta8)' = 11.4 1/h (95% CI 0.501, 260)
    ld1_fasted <- log(0.280); label("Zero-order input duration into depot, fasted dose, D1 (h)") # Table 4.3.3 'D1(theta5)' = 0.280 h (95% CI 0.0682, 1.15)
    ld1_fed <- log(10.4); label("Zero-order input duration into depot, dose with food, D1_FED (h)") # Table 4.3.3 'D1_FED(theta9)' = 10.4 h (95% CI 4.44, 24.4)
    ld2 <- log(7.40); label("Zero-order input duration into depot2, D3 (h)") # Table 4.3.3 'D3(theta6)' = 7.40 h (95% CI 6.84, 8.01)
    logitfrel <- qlogis(0.450); label("Fraction of the dose entering depot, F1; depot2 receives 1 - F1 = F3 (unitless)") # Table 4.3.3 'F1(theta7)' = 0.450 (95% CI 0.395, 0.505); 'F3' = 0.550 = 1 - F1

    # Covariate effects: Table 4.3.3.
    cov_wt_cl <- fixed(0.75); label("Allometric body-weight exponent on CL/F (unitless)") # Table 4.3.3 'CL/F(theta1) (WT/70)^0.75', no estimate or CI (fixed)
    cov_wt_vc <- fixed(1); label("Allometric body-weight exponent on V/F (unitless)") # Table 4.3.3 'V/F(theta2) (WT/70)^1', no estimate or CI (fixed)
    cov_sexf_cl <- 1.01; label("Multiplier on CL/F in females (unitless)") # Table 4.3.3 'CLeff_FEMALE(theta10)' = 1.01 (95% CI 0.903, 1.13)
    cov_sexf_vc <- 0.939; label("Multiplier on V/F in females (unitless)") # Table 4.3.3 'Veff_FEMALE(theta11)' = 0.939 (95% CI 0.873, 1.01)

    # Interindividual variability: Table 4.3.3 4 x 4 OMEGA block on CL/F,
    # V/F, Ka1, Ka3 and a separate diagonal OMEGA on D1 (the table prints no
    # D1 covariances for this isomer); variances, %CV printed as
    # 100 * sqrt(omega).
    etalcl + etalvc + etalka + etalka_depot2 ~ c(
      0.0463,
      0.0104, 0.0117,
      -0.0138, -0.00351, 0.150,
      0.0547, -0.0514, 0.0628, 1.75
    ) # Table 4.3.3 OMEGA 1.1 = 0.0463 (CV 21.5%), 2.1 = 0.0104 (r 0.447), 2.2 = 0.0117 (CV 10.8%), 3.1 = -0.0138, 3.2 = -0.00351, 3.3 = 0.150 (CV 38.8%), 4.1 = 0.0547, 4.2 = -0.0514, 4.3 = 0.0628, 4.4 = 1.75 (CV 132%)
    etald1 ~ 0.380 # Table 4.3.3 OMEGA 5.5 D1 = 0.380 (CV 61.6%)

    # Residual error: Table 4.3.3 (variances).
    propSd <- 0.159060; label("Proportional residual error SD (fraction)") # Table 4.3.3 'sigma 1.1 prop' variance 0.0253 (CV 15.9%); sqrt(0.0253) = 0.1591
    addSd <- 0.241039; label("Additive residual error SD (ng/mL)") # Table 4.3.3 'sigma 2.2 add' variance 0.0581 (SD = 0.241); sqrt(0.0581) = 0.2410
  })

  model({
    # Individual disposition parameters: 70 kg male reference.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * cov_sexf_cl^SEXF
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * cov_sexf_vc^SEXF

    # Absorption. Ka3 takes the study-110 value in that study and D1 the fed
    # value for a dose taken with food; each shares the eta of its parameter
    # (the review prints one OMEGA each for Ka3 and D1).
    ka <- exp(lka + etalka)
    ka_depot2 <- exp((1 - STUDY_SPD465_110) * lka_depot2 + STUDY_SPD465_110 * lka_depot2_spd465_110 + etalka_depot2)
    d1 <- exp((1 - FED) * ld1_fasted + FED * ld1_fed + etald1)
    d2 <- exp(ld2)
    frel <- expit(logitfrel)

    kel <- cl / vc

    # Each dose is given twice, once into depot and once into depot2, both with
    # rate = -2 so that dur() sets the zero-order input duration; f() splits
    # the dose F1 : F3 = frel : (1 - frel).
    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central

    f(depot) <- frel
    f(depot2) <- 1 - frel
    dur(depot) <- d1
    dur(depot2) <- d2

    # central in mg, vc in L: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
