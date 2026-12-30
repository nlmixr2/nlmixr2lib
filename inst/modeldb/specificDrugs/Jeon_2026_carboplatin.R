Jeon_2026_carboplatin <- function() {
  description <- "Meta-analytic pooled typical-value two-compartment PK model for carboplatin in adult cancer patients with preserved renal function (CrCL >= 55 mL/min), integrating three published 2-compartment popPK models (Ekhart 2006, Huitema 2000, Ekhart 2009; n = 428 pooled) by random-effects meta-analysis of their typical values (Jeon 2026). CL, V1, k12 and k21 have no covariates, no between-subject variability and no residual error; the paper applied it deterministically to predict AUC0-24 after a 3-h infusion of Calvert-formula doses in breast cancer patients."
  reference <- "Jeon J, Jeon J, Dang HT, Choi EH, Kang SY, Yun HY, Chae JW, Kim JH, Lee S. Calvert Formula Modification for Optimized Carboplatin Dosing in Breast Cancer with Preserved Renal Function. Pharmaceutics. 2026;18(4):398. doi:10.3390/pharmaceutics18040398"
  vignette <- "Jeon_2026_carboplatin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "carboplatin", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "carboplatin", units = "mg", specimen = "plasma", verified = FALSE)
  )

  # The integrated model carries no covariate effects (Methods 2.1: 'Covariate
  # effects were not incorporated'). Renal function (CrCL, eGFR) and BSA enter
  # the paper only through the Calvert-formula DOSE, never through the PK.
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 428L,
    n_studies = 3L,
    age_range = "Adults (inclusion criterion (c) of the systematic review); per-study ages not tabulated in the paper.",
    weight_range = "Not reported for the pooled source studies.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported for the pooled source studies (all three were conducted in the Netherlands).",
    disease_state = "Adults with breast, non-small cell lung, ovarian or germ cell cancer receiving carboplatin-containing (mostly cyclophosphamide-thiotepa-carboplatin, CTC) chemotherapy (Table S1).",
    dose_range = "Source studies: conventional and high-dose carboplatin. Application: Calvert-formula doses for target AUC 5 or 6 mg.min/mL given as a single 3-h IV infusion (Methods 2.3).",
    regions = "Source PK studies: Netherlands. Application cohorts: Republic of Korea (Jeonbuk National University Hospital, n = 60) and Portugal (ULSAAve, n = 94 after exclusions).",
    renal_function = "CrCL (Cockcroft-Gault) 55-451 mL/min across the source studies (Results 3.1, Table S1); the application cohort was restricted to CrCL >= 55 mL/min.",
    notes = "Pooled N is 178 (Ekhart 2006) + 10 (Huitema 2000) + 240 (Ekhart 2009) per Table S1; the two Ekhart cohorts come from the same Amsterdam programme and may overlap. k12 and k21 are pooled from the two Ekhart studies only (Huitema 2000 reported V2 and Q, Table 1). The application cohort (n = 154 breast cancer patients with CrCL >= 55 mL/min; Tables S2-S3) was used only to compute doses; no carboplatin concentrations were measured or fitted."
  )

  ini({
    # Random-effects meta-analysis estimates (Table 1, 'Meta-Analysis' column,
    # 'Estimate [95% CI]'); the same values in minute units are in Results 3.1.
    lcl <- log(7.91); label("Clearance CL (L/h)") # Table 1 CL 7.91 [7.07-8.84] L/h; Results 3.1 '131.8 mL/min (= 7.91 L/h)'
    lvc <- log(15.39); label("Central volume of distribution V1 (L)") # Table 1 V1 15.39 [14.37-16.48] L
    lk12 <- log(0.12); label("Central-to-peripheral rate constant k12 (1/h)") # Table 1 K12 0.12 [0.09-0.15] /h; Results 3.1 '0.002 min-1 (=0.12 h-1)'
    lk21 <- log(0.18); label("Peripheral-to-central rate constant k21 (1/h)") # Table 1 K21 0.18 [0.14-0.24] /h; Results 3.1 '0.003 min-1 (=0.18 h-1)'

    # No residual error: the paper simulated typical values only (Methods 2.3,
    # 'Simulations were based on typical values of parameters only').
    propSd <- fixed(0); label("Proportional residual error; none reported, typical-value simulation (fraction)") # Methods 2.3 (no residual error)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, V1 in L -> mg/L. AUC in mg*h/L converts to the paper's
    # mg*min/mL by multiplying by 60/1000.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
