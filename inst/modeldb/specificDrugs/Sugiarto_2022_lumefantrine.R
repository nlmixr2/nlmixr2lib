Sugiarto_2022_lumefantrine <- function() {
  description <- paste(
    "Two-compartment population PK model for oral lumefantrine (given as",
    "six-dose artemether-lumefantrine over 3 days) in 38 Tanzanian children",
    "aged 5-10 years with haemoglobin AA (normal), AS (sickle cell trait), or",
    "SS (sickle cell disease) genotypes (Sugiarto 2022). First-order",
    "absorption into a two-compartment disposition model with linear",
    "elimination and a priori allometric body-weight scaling (exponent 0.75",
    "on clearances, 1 on volumes, centred at 70 kg). Relative bioavailability",
    "is fixed to 1 and carries both inter-individual variability and",
    "six-occasion inter-occasion variability; clearance also carries",
    "inter-individual variability. Simultaneous venous plasma (Cc) and dried",
    "blood spot (Cb) predictions linked by an estimated DBS:plasma ratio of",
    "0.233 with separate log-scale residual errors. Sickle cell genotype had",
    "no significant effect on lumefantrine disposition.",
    sep = " "
  )
  reference <- paste(
    "Sugiarto SR, Bwire GM, Moore BR, Page-Sharp M, Manning L, Batty KT,",
    "Minzi OMS, Ngasala B, Davis TME, Makani J, Salman S. The effect of",
    "sickle cell genotype on the pharmacokinetic properties of",
    "artemether-lumefantrine in Tanzanian children. Int J Parasitol Drugs",
    "Drug Resist. 2022;19:31-39. doi:10.1016/j.ijpddr.2022.05.002.",
    "PMID: 35617818. PMCID: PMC9133758.",
    sep = " "
  )
  vignette <- "Sugiarto_2022_lumefantrine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lumefantrine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed at enrolment. Allometric scaling was employed a priori",
        "with fixed exponents of 0.75 on clearance terms (CL/F, Q/F) and 1",
        "on volume terms (Vc/F, Vp/F), centred at 70 kg (Methods 'Population",
        "pharmacokinetic analysis' and Table 2 units). Cohort mean 21.2 kg,",
        "SD 5.4 kg, range 13.6-42.4 kg across all 38 children (Table 1).",
        sep = " "
      ),
      source_name = "Weight"
    ),
    OCC = list(
      description = "Dosing-occasion index for inter-occasion variability on relative bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = "0 (no inter-occasion variability)",
      notes = paste(
        "Integer dose-occasion index (1 to 6) corresponding to the six oral",
        "artemether-lumefantrine doses given at 0, 12, 24, 36, 48 and 60 h",
        "(Methods 'Clinical methods' and 'Population pharmacokinetic",
        "analysis': 'Inter-occasion variability (IOV) was also assessed for",
        "bioavailability of the multiple doses, with a median value set at",
        "1'). Decomposed inside model() into binary indicators oc1 to oc6",
        "multiplexing six shared-variance IOV etas (NONMEM $OMEGA BLOCK(1)",
        "SAME equivalent). Set OCC = 1..6 on each dose record and carry",
        "forward onto observations in that interval (locf). Set OCC = 1 for",
        "a single-occasion draw, or OCC = 0 to omit IOV.",
        sep = " "
      ),
      source_name = "Occasion"
    )
  )

  # Covariates screened in NONMEM (Methods 'Population pharmacokinetic
  # analysis') but not retained at P < 0.01 (Results 'Pharmacokinetic
  # modelling'). Documented here for provenance without triggering unused-
  # covariate warnings.
  covariatesDataExcluded <- list(
    SICKLE_GENOTYPE = list(
      description = "Haemoglobin sickle cell genotype (AA normal, AS sickle cell trait, SS sickle cell disease)",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Principal covariate of interest (AA n = 12, AS n = 14, SS n = 12;",
        "Table 1). Tested on all lumefantrine PK parameters and NOT",
        "retained at P < 0.01 (Results: 'There was no significant effect of",
        "SC genotype on any of the pharmacokinetic parameters when this",
        "covariate was examined within the population pharmacokinetic",
        "model'). A non-significant trend toward higher median AUC0-inf from",
        "AA (421,246 ug*h/L) to AS (582,751 ug*h/L) and SS (688,784 ug*h/L)",
        "had P > 0.1 (Table 3). Also had no significant influence on the",
        "DBS:plasma concentration ratio (Methods).",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in NONMEM (Methods 'gender') and not retained at P < 0.01.",
        "19/38 children (50.0%) were female (Table 1 reports Male 19 [50.0%]:",
        "AA 5/12, AS 7/14, SS 7/12).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in NONMEM and not retained at P < 0.01. Cohort mean 7.2",
        "years, SD 1.7 years, range 4.75-10 years (Table 1).",
        sep = " "
      )
    ),
    HGB = list(
      description = "Haemoglobin concentration at enrolment",
      units = "g/dL",
      type = "continuous",
      notes = paste(
        "Screened in NONMEM on PK parameters and on the DBS:plasma ratio",
        "and not retained at P < 0.01. Cohort mean 10.7 g/dL, SD 2.2 g/dL,",
        "range 6.3-14.1 g/dL; SS group significantly lower (mean 8.0, SD",
        "0.9, range 6.3-9.6 g/dL) than AA (11.6 g/dL) and AS (12.3 g/dL)",
        "(Table 1, P < 0.001).",
        sep = " "
      )
    ),
    MUAC = list(
      description = "Mid-upper arm circumference at enrolment",
      units = "cm",
      type = "continuous",
      notes = paste(
        "Screened in NONMEM (Methods 'mean upper arm circumference') and",
        "not retained at P < 0.01. Table 1 reports MUAC in cm: cohort mean",
        "17.0 cm, SD 1.8 cm, range 14.0-22.7 cm; SS group lower (mean 16.3",
        "cm) than AS (mean 17.9 cm, P = 0.045 Bonferroni-adjusted).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    n_observations = paste(
      "260 lumefantrine concentrations analysed: 38 venous plasma (0 BLQ)",
      "and 222 dried blood spot (226 collected, 4 [<2%] below the 2.5 ug/L",
      "DBS LLOQ censored; Abstract and Results Section 3.2)",
      sep = " "
    ),
    age_range = "4.75-10 years (mean 7.2, SD 1.7 years; Table 1)",
    weight_range = "13.6-42.4 kg (mean 21.2, SD 5.4 kg; Table 1)",
    height_range = "97.4-145.9 cm (mean 117.6, SD 11.4 cm; Table 1)",
    bmi_range = "12-19.9 kg/m^2 (mean 15.1, SD 1.6 kg/m^2; Table 1)",
    muac_range = "14.0-22.7 cm (mean 17.0, SD 1.8 cm; Table 1)",
    haemoglobin_range = "6.3-14.1 g/dL (mean 10.7, SD 2.2 g/dL; AA 11.6, AS 12.3, SS 8.0 g/dL; Table 1)",
    sex_female_pct = 50.0,
    disease_state = paste(
      "Outpatient Tanzanian children aged 5-10 years without acute malaria",
      "or symptomatic anaemia (Hb >= 60 g/L), stratified by haemoglobin",
      "genotype: AA (normal, n = 12), AS (sickle cell trait, n = 14), and",
      "SS (sickle cell disease, n = 12). One child in the SS group had",
      "asymptomatic low-density P. falciparum parasitaemia (80/uL) at",
      "enrolment (Table 1 and Results Section 3.1).",
      sep = " "
    ),
    dose_range = paste(
      "Six oral doses of artemether-lumefantrine (Coartem, Novartis Pharma,",
      "20/120 mg tablets) at 1.7 mg/kg artemether and 10 mg/kg lumefantrine",
      "rounded to the nearest whole tablet, given at 0, 12, 24, 36, 48 and",
      "60 h with at least 50 mL cow's milk (~2 g fat) (Methods 'Clinical",
      "methods').",
      sep = " "
    ),
    regions = "Tanzania (Muhimbili University of Health and Allied Sciences, Dar es Salaam)",
    notes = paste(
      "Forty children recruited between July and November 2017; two",
      "withdrew on Day 2 after baseline sampling only, leaving 38 children",
      "in the PK analysis (Table 1). Each child contributed six sparse",
      "fingerprick DBS samples randomly selected from 4, 8, 12, 24, 36, 40,",
      "48, 60, 64, 68, 72 h and Days 4, 5, 7, 14 and 28, plus one parallel",
      "venous plasma sample at a randomly selected time point (Methods",
      "'Clinical methods'). Lumefantrine assayed by LC-MS/MS (LLOQ 2.0 ug/L",
      "plasma, 2.5 ug/L DBS). Analysed in NONMEM v7.2.0 (ADVAN4, FOCE+INTER)",
      "on natural-log-transformed concentrations with 1000-sample PsN",
      "bootstrap. Artemether/DHA had insufficient data for formal popPK",
      "modelling (NPC/VPC performed against Salman 2011) and desbutyl-",
      "lumefantrine was not modelled due to poor DBS-plasma correlation.",
      sep = " "
    )
  )

  ini({
    # ---- Structural disposition and absorption parameters -----------------
    # Sugiarto 2022 Table 2 ('Mean' column; final NONMEM estimates).
    # Clearances and volumes are apparent (X/F) and standardised to 70 kg.
    # Time unit is hours throughout the paper (dosing schedule, sampling,
    # Table 2 CL/Q units, Table 3 half-lives); ka is in 1/h.
    lcl <- log(6.68); label("Apparent elimination clearance CL/F at 70 kg (L/h)") # Table 2 'CL/F (liters/h/70 kg)' 6.68 (RSE 14%, bootstrap 6.65 [5.13-8.76])
    lvc <- log(354); label("Apparent central volume of distribution Vc/F at 70 kg (L)") # Table 2 'VC/F (liters/70 kg)' 354 (RSE 18%, bootstrap 345 [238-492])
    lq  <- log(1.53); label("Apparent inter-compartmental clearance Q/F at 70 kg (L/h)") # Table 2 'Q/F (liters/h/70 kg)' 1.53 (RSE 22%, bootstrap 1.53 [1.03-2.57])
    lvp <- log(490); label("Apparent peripheral volume of distribution Vp/F at 70 kg (L)") # Table 2 'VP/F (liters/70 kg)' 490 (RSE 19%, bootstrap 487 [337-734])
    lka <- log(0.392); label("First-order absorption rate constant ka (1/h)") # Table 2 'ka' 0.392 (RSE 18%, bootstrap 0.387 [0.225-0.636])

    # Relative bioavailability anchored at 1 (Methods: 'with a median value
    # set at 1') to carry IIV and 6-dose IOV.
    lfdepot <- fixed(log(1)); label("Relative oral bioavailability F (fraction)") # Methods 'Population pharmacokinetic analysis': median F set at 1

    # Estimated DBS:plasma concentration ratio converting venous plasma
    # predictions to dried blood spot concentrations (Cb = bpr * Cc).
    # Consistent with the independent linear regression slope (0.231; 1/4.33).
    bpr <- 0.233; label("Dried-blood-spot to venous-plasma concentration ratio (unitless)") # Table 2 'Ratio (DBS:plasma)' 0.233 (RSE 9%, bootstrap 0.229 [0.193-0.277])

    # ---- Allometric scaling exponents (fixed a priori; Methods) -----------
    cov_wt_cl <- fixed(0.75); label("Allometric body-weight exponent on CL/F and Q/F (unitless)") # Methods: 'exponential of ... 3/4 for clearance (CL) terms (Anderson and Holford, 2009)'
    cov_wt_vc <- fixed(1); label("Allometric body-weight exponent on Vc/F and Vp/F (unitless)") # Methods: 'exponential of 1 for volume (V)'

    # ---- Inter-individual variability -------------------------------------
    # Table 2 footnote: 'Variability parameters are presented as
    # 100% x sqrt(variability estimate)', so the NONMEM variance is
    # omega^2 = (reported / 100)^2.
    etalcl     ~ 0.058564 # Table 2 'IIV in CL/F' 24.2 [shrinkage 29%] (RSE 22%, bootstrap 23.2 [9.5-35.3]); omega^2 = 0.242^2
    etalfdepot ~ 0.455625 # Table 2 'IIV in F' 67.5 [shrinkage 13%] (RSE 15%, bootstrap 65.0 [42.1-84.9]); omega^2 = 0.675^2

    # ---- Inter-occasion variability on F (6 doses) ------------------------
    # One shared variance across the six doses (NONMEM $OMEGA BLOCK(1) SAME
    # equivalent): occasion 1 carries the estimated variance and occasions
    # 2 to 6 are fixed to the same value.
    etaiov_fdepot_1 ~ 0.466489        # Table 2 'IOV in F' 68.3 (RSE 22%, bootstrap 68.3 [27.4-94.2]); omega^2 = 0.683^2
    etaiov_fdepot_2 ~ fixed(0.466489) # SAME-equivalent: equal to occasion-1 IOV variance
    etaiov_fdepot_3 ~ fixed(0.466489) # SAME-equivalent: equal to occasion-1 IOV variance
    etaiov_fdepot_4 ~ fixed(0.466489) # SAME-equivalent: equal to occasion-1 IOV variance
    etaiov_fdepot_5 ~ fixed(0.466489) # SAME-equivalent: equal to occasion-1 IOV variance
    etaiov_fdepot_6 ~ fixed(0.466489) # SAME-equivalent: equal to occasion-1 IOV variance

    # ---- Residual unexplained variability ---------------------------------
    # Methods: 'Residual variability (RV) was estimated as additive error for
    # the log-transformed data with separate terms for plasma and DBS data.'
    # Per Table 2 footnote (100% x sqrt(sigma^2)), the log-scale SD is
    # reported / 100, encoded directly with lnorm() in nlmixr2.
    expSd    <- 0.418; label("Log-scale residual SD, venous plasma (unitless)")   # Table 2 'RV (plasma)' 41.8 [shrinkage 18%] (RSE 16%, bootstrap 39.8 [24.5-53.3])
    expSd_Cb <- 0.490; label("Log-scale residual SD, dried blood spot (unitless)") # Table 2 'RV (DBS)' 49.0 [shrinkage 18%] (RSE 11%, bootstrap 48.2 [38.4-59.7])
  })

  model({
    # 1. Occasion indicators for the six-dose artemether-lumefantrine course.
    #    Pass OCC = 1..6 per dose; OCC = 0 sets all indicators to 0 (no IOV).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_fdepot <- oc1 * etaiov_fdepot_1 +
      oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 +
      oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 +
      oc6 * etaiov_fdepot_6

    # 2. Individual PK parameters with a priori allometric scaling at 70 kg.
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc     <- exp(lvc)          * (WT / 70)^cov_wt_vc
    q      <- exp(lq)           * (WT / 70)^cov_wt_cl
    vp     <- exp(lvp)          * (WT / 70)^cov_wt_vc
    fdepot <- exp(lfdepot + etalfdepot + iov_fdepot)

    # 3. Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment ODE system with first-order absorption (ADVAN4).
    #    Doses and compartment amounts are in mg; volumes are in L.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Relative bioavailability applied to the depot compartment.
    f(depot) <- fdepot

    # 6. Venous plasma (Cc) and dried blood spot (Cb) concentrations in ug/L
    #    (= ng/mL): amount (mg) / volume (L) = mg/L, times 1000 -> ug/L.
    Cc <- central / vc * 1000
    Cb <- Cc * bpr

    Cc ~ lnorm(expSd)
    Cb ~ lnorm(expSd_Cb)
  })
}
