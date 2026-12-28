Bury_2019_vancomycin <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for vancomycin in adult hospitalized",
    "patients with hematological malignancy, solid tumor, or non-cancer illness (Bury 2019).",
    "Clearance scales linearly with Cockcroft-Gault creatinine clearance centered at",
    "104 mL/min and increases by 27.7% in patients with neutropenia; intercompartmental",
    "clearance and central and peripheral volumes scale allometrically with fat-free mass",
    "centered at 57.2 kg (exponents 0.75 on Q and 1 on V1 and V2). Exponential",
    "inter-individual variability on CL, V1, and V2, with combined additive and proportional",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Bury D, ter Heine R, van de Garde EMW, Nijziel MR, Grouls RJ, Deenen MJ.",
    "The effect of neutropenia on the clinical pharmacokinetics of vancomycin in adults.",
    "Eur J Clin Pharmacol. 2019;75(7):921-928. doi:10.1007/s00228-019-02657-6. PMID 30877327.",
    "Structural equations and final parameter estimates from Electronic Supplementary Material",
    "(228_2019_2657_MOESM1_ESM.pdf, pp. 2-4, Supplementary Table I).",
    sep = " "
  )
  vignette <- "Bury_2019_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column CLCR (Supplement p. 2). Calculated by the Cockcroft-Gault formula in raw",
        "mL/min (not BSA-normalized). Time-varying during vancomycin therapy (Methods p. 923: all",
        "available serum creatinine values during treatment were extracted). Centered at 104 mL/min",
        "(Supplement p. 2; Results Simulation study p. 924: normal kidney function of 104 mL/min).",
        "Table 1 reports baseline ln(CLCR) median 4.53 (IQR 0.69), corresponding to median",
        "92.8 mL/min; Supplementary Fig 1E spans approximately 10-340 mL/min.",
        sep = " "
      ),
      source_name = "CLCR"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian formula)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column FFM (Supplement pp. 2-3). Derived from sex, height, and total body weight",
        "per Janmahasatian et al. 2005 (cited via Anderson & Holford 2017 [23]). Allometric",
        "reference is 57.2 kg, corresponding to a typical 70 kg, 1.80 m male (Methods p. 923;",
        "Supplementary Table I footnote). Scales Q with exponent 0.75 and V1, V2 with exponent 1.",
        "Supplementary Fig 1F spans approximately 32-94 kg.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    DIS_NEUTROPENIA = list(
      description = "Neutropenia status indicator (1 = neutropenia present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-neutropenic)",
      notes = paste(
        "Source column NEUTROPENIA (Supplement p. 2). Presence of neutropenia (1) defined as",
        "ANC < 1.5 cells/nL, or WBC <= 0.10 cells/nL when WBC was too low for a differential",
        "count (10 patients); absence (0) defined as ANC >= 1.5 cells/nL, or WBC > 4 cells/nL",
        "plus no clinical suspicion of neutropenia when no differential count was available",
        "(Methods p. 923; Results p. 924). 31 of 116 patients (26.7%) were neutropenic (29 with",
        "hematological malignancy). Enters CL multiplicatively as",
        "cov_dis_neutropenia_cl^DIS_NEUTROPENIA (1.277-fold higher CL, +27.7%, p = 0.00157); tested",
        "on total volume of distribution and not retained (p = 0.704).",
        sep = " "
      ),
      source_name = "NEUTROPENIA"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Evaluated for allometric scaling of distribution volumes (starting from Staatz 2005) and",
        "normal fat mass; rejected in favor of fat-free mass (FFM), which reduced AIC by > 10",
        "points (Results p. 924). Total body weight still enters implicitly via Cockcroft-Gault",
        "CRCL and Janmahasatian FFM.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 1L,
    n_concentrations = 742L,
    age_range = "Adult (>= 18 years by inclusion criteria); mean +/- SD 61.4 +/- 13.4 years",
    weight_range = "Not reported directly; BMI median 25.5 kg/m^2 (IQR 5.9); FFM ~32-94 kg (Supplementary Fig 1F)",
    sex_female_pct = 42.2,
    race_ethnicity = "Not reported (Dutch single-center retrospective cohort)",
    disease_state = paste(
      "Hospitalized adults treated with IV vancomycin for >= 2 days for bacteriologically",
      "documented or suspected gram-positive infection across three matched cohorts:",
      "hematological malignancy (n = 39; AML 23, HL/NHL 8, ALL 2, other 6; 80% on chemotherapy),",
      "solid tumor (n = 39; GI 28, urogenital 7, breast 3, CNS 1; 33% on chemotherapy), and",
      "non-cancer patients (n = 38). 31 patients (26.7%) were neutropenic (29 with hematological",
      "malignancy). Patients on dialysis or receiving only a single dose were excluded.",
      sep = " "
    ),
    renal_function = paste(
      "Baseline ln(Cockcroft-Gault CrCl, mL/min) median 4.53 (IQR 0.69), corresponding to median",
      "92.8 mL/min (Table 1); Supplementary Fig 1E spans ~10-340 mL/min.",
      sep = " "
    ),
    dose_range = paste(
      "Routine IV vancomycin therapy for >= 2 days (intermittent or continuous infusion;",
      "simulation reference regimen 1800 mg/day continuous or 600 mg q8h, and 2250 mg/day or",
      "750 mg q8h in neutropenic patients).",
      sep = " "
    ),
    regions = "The Netherlands (Catharina Hospital Eindhoven, 2010-2016; Santeon Farmadatabase).",
    notes = paste(
      "Baseline demographics from Table 1 and Table 2 (p. 925). Cohorts matched on age, sex, and",
      "year of treatment. Albumin median 31.0 g/L (IQR 10.0), CRP median 150 mg/L (IQR 134),",
      "WBC median 8.4 cells/nL (IQR 13.5), ANC median 4.2 cells/nL (IQR 9.9, excluding 10",
      "patients with WBC <= 0.1 cells/nL). 742 paired plasma vancomycin concentrations assayed",
      "by Emit 2000 immunoassay (calibration range 0-50 mg/L).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Supplement Table I, Final model column, p. 4)
    lcl <- log(3.22); label("Typical clearance for non-neutropenic patient with CRCL = 104 mL/min (L/h)") # Supplement Table I Final model: theta1 = 3.22 L/h (95% CI 2.97-3.48)
    lq <- log(4.03); label("Intercompartmental clearance at FFM = 57.2 kg (L/h)") # Supplement Table I Final model: theta4 = 4.03 L/h (95% CI 2.81-5.22)
    lvc <- log(45.8); label("Central volume of distribution at FFM = 57.2 kg (L)") # Supplement Table I Final model: theta5 = 45.8 L (95% CI 40.8-51.1)
    lvp <- log(51.7); label("Peripheral volume of distribution at FFM = 57.2 kg (L)") # Supplement Table I Final model: theta6 = 51.7 L (95% CI 37.2-66.2)

    # Covariate effects on CL (Supplement p. 2 and Table I, Final model column)
    cov_crcl_cl <- 0.00834; label("Linear slope of (CRCL - 104 mL/min) on CL (1/(mL/min))") # Supplement Table I Final model: theta2 = 0.00834 (95% CI 0.00738-0.00928)
    cov_dis_neutropenia_cl <- 1.277; label("Multiplicative fold change in CL with neutropenia (unitless)") # Supplement Table I Final model: theta3 = 1.277 (95% CI 1.102-1.462); +27.7% CL

    # Theory-based allometric exponents on FFM/57.2 (Supplement pp. 2-3)
    cov_ffm_q <- fixed(0.75); label("Allometric exponent of FFM on Q (unitless)") # Supplement p. 2: Q = theta4 * (FFM / 57.2)^0.75
    cov_ffm_vc_vp <- fixed(1); label("Allometric exponent of FFM on V1 and V2 (unitless)") # Supplement p. 3: V1 = theta5 * (FFM / 57.2), V2 = theta6 * (FFM / 57.2)

    # Inter-individual variability (Supplement Table I, Final model column; exponential error)
    # Log-normal variance: omega^2 = log(CV^2 + 1).
    etalcl ~ log(0.310^2 + 1) # Supplement Table I Final model: IIV CL = 31.0% (shrinkage 8.7%, 95% CI 25.1-35.5%); omega^2 = 0.09176
    etalvc ~ log(0.352^2 + 1) # Supplement Table I Final model: IIV V1 = 35.2% (shrinkage 26.1%, 95% CI 25.0-43.8%); omega^2 = 0.11681
    etalvp ~ log(0.978^2 + 1) # Supplement Table I Final model: IIV V2 = 97.8% (shrinkage 32.5%, 95% CI 60.9-124%); omega^2 = 0.67115

    # Combined additive + proportional residual variability (Supplement Table I, Final model column)
    addSd <- 2.07; label("Additive residual error SD (mg/L)") # Supplement Table I Final model: Additive = 2.07 mg/L (shrinkage 19.4%, 95% CI 1.70-2.44)
    propSd <- 0.167; label("Proportional residual error (fraction)") # Supplement Table I Final model: Proportional = 16.7% (shrinkage 13.1%, 95% CI 14.7-18.4%)
  })

  model({
    # Individual PK parameters (Supplement pp. 2-3).
    # Note: Supplement p. 2 prints '+' instead of '*' after theta1 in the CL equation;
    # the multiplicative form matches the prose definition of theta1, the +27.7% CL
    # increase for theta3 = 1.277, and Figure 2a steady-state levels (23.3 / 18.2 / 22.8 mg/L).
    cl <- exp(lcl + etalcl) * (1 + cov_crcl_cl * (CRCL - 104)) * cov_dis_neutropenia_cl^DIS_NEUTROPENIA
    q <- exp(lq) * (FFM / 57.2)^cov_ffm_q
    vc <- exp(lvc + etalvc) * (FFM / 57.2)^cov_ffm_vc_vp
    vp <- exp(lvp + etalvp) * (FFM / 57.2)^cov_ffm_vc_vp

    # Micro-rate constants (Supplement p. 2: k10 = CL/V1, k12 = Q/V1, k21 = Q/V2)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV ODE system (doses administered into central in mg)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation and combined residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
