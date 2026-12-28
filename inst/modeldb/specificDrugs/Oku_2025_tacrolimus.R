Oku_2025_tacrolimus <- function() {
  description <- paste(
    "One-compartment population PK model for continuous intravenous tacrolimus",
    "in patients undergoing allogeneic hematopoietic stem cell transplantation",
    "(HSCT), parameterized by volume of distribution (Vd) and elimination rate",
    "constant (Ke) with power-model effects of hemoglobin and total-body weight",
    "on Vd, exponential interindividual variability on Vd and Ke, and additive",
    "whole-blood residual error.",
    sep = " "
  )
  reference <- paste(
    "Oku H, Yoshida S, Hotta T, Muroi H, Fukushima K, Irie K, Hirano T,",
    "Shimomura Y, Ishikawa T, Ikesue H, Muroi N, Hashida T, Sugioka N.",
    "Effect of Hematopoietic Stem Cell Transplantation Regimen on Tacrolimus",
    "Pharmacokinetics. Curr Ther Res Clin Exp. 2025;102:100775.",
    "doi:10.1016/j.curtheres.2024.100775. PMID: 39901938; PMCID: PMC11788801.",
    sep = " "
  )
  vignette <- "Oku_2025_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    HGB = list(
      description = "Blood hemoglobin concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters Vd via the power model (HGB / 8.6)^cov_hgb_vc (Table 4, Methods Eq. 3), centered on the cohort median of 8.6 g/dL (IQR 8.1-9.1, range 6.9-12.5 g/dL; Table 1). Reflects red blood cell (RBC) binding capacity of tacrolimus; varies longitudinally during HSCT conditioning, transfusion, and engraftment and may be supplied as time-varying.",
      source_name = "Hb"
    ),
    WT = list(
      description = "Total-body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters Vd via the power model (WT / 54.5)^cov_wt_vc (Table 4, Methods Eq. 3), centered on the cohort median of 54.5 kg (range 34.5-146.8 kg; Table 1).",
      source_name = "TBW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      notes = "Screened as a continuous power covariate in univariate analysis and not retained (Methods; Table 1 median 51 years, range 16-72 years)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a categorical covariate in univariate analysis and not retained (Methods; Table 1: 53 male, 38 female)."
    ),
    HCT_COND_RIC = list(
      description = "Reduced-intensity conditioning regimen indicator (0 = myeloablative conditioning [MAC], 1 = reduced-intensity conditioning [RIC])",
      units = "(binary)",
      type = "binary",
      notes = "Screened in univariate analysis (Table 2: Condition on Vd delta OFV = -9.18, theta = 0.81, P < 0.01; Condition on Ke delta OFV = -3.47, NS) and forward addition (Table 3: Model #9 delta OFV = -8.00), but eliminated on backward elimination at P < 0.001 (Table 3 Model #12 delta OFV = +7.98). Post-hoc etaVd differed slightly between MAC and RIC (median difference 0.04, MAC/RIC ratio 1.04; Figure 2B), judged not clinically significant."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 91L,
    n_studies = 1L,
    n_observations = 1658L,
    age_range = "16-72 years",
    age_median = "51 years",
    weight_range = "34.5-146.8 kg",
    weight_median = "54.5 kg",
    sex_female_pct = 41.8,
    hemoglobin_median_range = "8.6 (6.9-12.5) g/dL, IQR 8.1-9.1 g/dL (initial post-transplant, Table 1)",
    donor_source = "Cord blood transplantation (CBT) n = 56 (61.5%), bone marrow transplantation (BMT) n = 22 (24.2%), peripheral blood stem cell transplantation (PBSCT) n = 13 (14.3%) (Table 1)",
    conditioning_regimen = "Myeloablative conditioning (MAC) n = 58 (64%), reduced-intensity conditioning (RIC) n = 33 (36%) (Table 1)",
    engraftment = "Achieved in 80/91 (88%); median 20 days (range 11-100): CBT 22 d, BMT 17 d, PBSCT 15 d (Table 1)",
    disease_state = "Patients undergoing allogeneic hematopoietic stem cell transplantation (HSCT): AML 35 (38%), malignant lymphoma 25 (27%), ALL 15 (16%), aplastic anemia 5 (5.5%), MDS 4 (4.4%), MRD 3 (3.3%), CML 2 (2.2%), AMLL 1 (1.1%), MPAL 1 (1.1%) (Supplementary Table 1)",
    dose_range = "Continuous intravenous infusion initiated at 0.02 mg/kg/day 1 day before HSCT and adjusted by therapeutic drug monitoring to maintain whole-blood concentrations of 10-20 ng/mL",
    co_medication = "GVHD prophylaxis: methotrexate 64 (70%), mycophenolate mofetil 27 (30%); azole antifungals: fluconazole 66 (73%), itraconazole 19 (21%), voriconazole 4 (4.4%), none 2 (2.2%) (Supplementary Table 1); antimicrobial/antiviral prophylaxis and RBC transfusions per guidelines",
    renal_function = "Normal in all patients; initial serum creatinine median 0.54 mg/dL (range 0.26-1.17 mg/dL; Table 1)",
    hepatic_function = "Normal in all patients; initial AST median 19 IU/L (range 7-136), ALT median 20 IU/L (range 4-266), albumin median 3.5 g/dL (range 0.4-4.8 g/dL) (Table 1)",
    assay = "Whole-blood tacrolimus measured by chemiluminescent immunoassay on ARCHITECT i1000 SR analyzer (Abbott Japan), detection limit 2 ng/mL; observed median 13.2 ng/mL (range 2.8-29.9 ng/mL)",
    regions = "Japan (Kobe City Medical Center General Hospital and Institute of Biomedical Research and Innovation Hospital, Kobe, Hyogo; February 2011 - February 2019)",
    notes = "Baseline demographics from Table 1 and Supplementary Table 1. Data from the 56 CBT patients were previously analyzed in a prior publication (Oku 2025 ref 8). Donor source, conditioning regimen, age, sex, onset of engraftment, concomitant immunosuppressants, and azole antifungals were screened and excluded during stepwise covariate selection (Tables 2-3; Phoenix NLME v8.3 FOCE-ELS)."
  )

  ini({
    # Structural parameters (Table 4 final model estimates, Phoenix NLME v8.3 FOCE-ELS).
    # Parameterized as Vd (lvc) and Ke (lkel) with independent random effects,
    # matching the source paper without reparameterizing to CL + Vc.
    lvc <- log(100.4); label("Central volume of distribution at Hb 8.6 g/dL and TBW 54.5 kg (L)") # Table 4, theta1 = 100.4 L (RSE 6.1%, bootstrap median 96.3 [83.2, 111.7])
    lkel <- log(0.027); label("First-order elimination rate constant (1/h)") # Table 4, theta4 = 0.027 1/h (RSE 6.5%, bootstrap median 0.027 [0.023, 0.032])

    # Covariate effects on Vd (Methods Eq. 3; Table 4)
    cov_hgb_vc <- -1.10; label("Power exponent of hemoglobin on Vd (unitless)") # Table 4, theta2 = -1.10 (RSE 7.2%, bootstrap median -1.10 [-1.28, -0.93])
    cov_wt_vc <- 0.57; label("Power exponent of total-body weight on Vd (unitless)") # Table 4, theta3 = 0.57 (RSE 11.1%, bootstrap median 0.56 [0.30, 0.90])

    # Interindividual variability (Methods Eq. 1 exponential model; Table 4 CV% converted via omega^2 = log(CV^2 + 1))
    etalvc ~ 0.026861 # Table 4, IIV 'Vd (%)' = 16.5% (RSE 18.1%, bootstrap median 16.1 [3.64, 29.8]); omega^2 = log(0.165^2 + 1)
    etalkel ~ 0.059220 # Table 4, IIV 'Ke (%)' = 24.7% (RSE 22.6%, bootstrap median 24.8 [17.1, 39.6]); omega^2 = log(0.247^2 + 1)

    # Residual variability (Methods Eq. 2 additive error model; Table 4)
    addSd <- 3.11; label("Additive residual error SD (ng/mL)") # Table 4, sigma = 3.11 ng/mL (RSE 5.1%, bootstrap median 3.09 [2.77, 3.42])
  })

  model({
    # 1. Individual PK parameters (Methods Eq. 1 & Eq. 3; Table 4)
    vc <- exp(lvc + etalvc) * (HGB / 8.6)^cov_hgb_vc * (WT / 54.5)^cov_wt_vc
    kel <- exp(lkel + etalkel)

    # 2. ODE system (one-compartment IV disposition with first-order elimination)
    d/dt(central) <- -kel * central

    # 3. Observation and residual error (Methods Eq. 2; Table 4)
    # Dose in mg and vc in L yield mg/L; multiply by 1000 for whole-blood ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd)
  })
}
