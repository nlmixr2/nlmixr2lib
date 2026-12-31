Clark_2026_avb001 <- function() {
  description <- paste(
    "Semi-mechanistic pharmacokinetic model of human interleukin-2 (IL-2)",
    "secreted in situ by AVB-001, alginate-encapsulated allogeneic retinal",
    "pigment epithelial cells engineered for constitutive IL-2 expression,",
    "after a single intraperitoneal implantation in women with",
    "platinum-resistant high-grade serous ovarian carcinoma (Clark 2026,",
    "Supplementary Text Eqs. S1 and S4-S7, Table S7). The implanted capsules",
    "(capsule, dosed as a capsule count) are lost first-order; each living",
    "capsule secretes IL-2 at a constant rate into the peritoneal cavity",
    "(depot_ip, IL-2 mass), from which IL-2 transfers first-order to the",
    "central (serum) compartment and is cleared first-order. Body weight",
    "scales the central volume (exponent 1) and the elimination rate",
    "constant (exponent -0.15). Only the capsule loss rate carries IIV."
  )
  reference <- paste(
    "Clark HD, Aghlara-Fotovat S, et al. First-In-Human Trial of",
    "Encapsulated Cells Constitutively Expressing Localized IL2 in Patients",
    "with High-Grade Serous Ovarian Carcinoma. Clin Cancer Res.",
    "2026;32(15):3228-3242.",
    "doi:10.1158/1078-0432.CCR-25-4142",
    sep = " "
  )
  vignette <- "Clark_2026_avb001"
  units <- list(time = "day", dosing = "capsules", concentration = "pg/mL")
  dosing <- "capsule"

  compartmentData <- list(
    capsule = list(
      analyte = "AVB-001 IL-2-producing capsules",
      units = "capsules",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_ip = list(analyte = "IL-2", units = "pg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "IL-2", units = "pg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalised to the median body weight of all patients, 66.6 kg",
        "(Supplementary Table S5 'BW_median'). Scales the central volume",
        "linearly (Eq. S7) and the elimination rate constant with exponent",
        "-0.15 (Eq. S6)."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "47-75 years (median 68)",
    weight_median = "66.6 kg (Supplementary Table S5; range not reported)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 100),
    ethnicity = "Hispanic 7.1%, non-Hispanic 92.9%",
    disease_state = paste(
      "Platinum-resistant or refractory high-grade serous adenocarcinoma of",
      "the ovary (78.6%), fallopian tube (14.2%) or primary peritoneum",
      "(7.1%); median 2 prior lines of therapy"
    ),
    dose_range = paste(
      "Single intraperitoneal laparoscopic implantation of AVB-001 at 0.6,",
      "1.2, 2.4 or 3.6 ug hIL-2/kg/day (dose levels 1-4; 3, 3, 5 and 3",
      "patients); 6-50 mL of capsule suspension"
    ),
    regions = "United States (NCT05538624, multicentre phase I)",
    notes = paste(
      "Demographics from Table 1. Serum IL-2 sampled at baseline and 12,",
      "24, 72, 168, 336, 504 and 648 h after implantation. Fitted with",
      "nlmixr2 (SAEM) in R 4.4.2."
    )
  )

  ini({
    lkdecay <- log(0.67)
    label("First-order capsule decay (loss) rate constant lambda (1/day)") # Supplementary Table S7, lambda = 0.67 days^-1
    lka_ip <- log(2.1)
    label("First-order IL-2 transfer rate constant from the peritoneal cavity to blood kBP (1/day)") # Supplementary Table S7, k_BP = 2.1 days^-1
    lkel <- log(7.4)
    label("Systemic IL-2 elimination rate constant at the median 66.6 kg body weight kclear,0 (1/day)") # Supplementary Table S7, k_clear,0 = 7.4 days^-1
    lvc <- log(5500)
    label("Central (serum) volume at the median 66.6 kg body weight VB,0 (mL)") # Supplementary Table S7, V_B,0 = 5,500 (units misprinted as days^-1; mL per Tables S5 and S6)
    kpro <- fixed(15424)
    label("IL-2 production rate per capsule kprod (pg/day)") # Supplementary Table S5 'Set by individual patient data' (per-patient values not printed); typical value = Supplementary Table S4 'hIL-2 Production/Capsule' average 15424 pg/capsule/day; units pg/day per capsule per Table S5
    cov_wt_kel <- fixed(-0.15)
    label("Allometric exponent of body weight on the elimination rate constant (unitless)") # Supplementary Text Eq. S6, fixed from the literature (Germovsek 2021)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on the central volume (unitless)") # Supplementary Text Eq. S7, fixed from the literature (Germovsek 2021)

    etalkdecay ~ 0.1094 # Supplementary Table S7, lambda BSV 34% -> log(0.34^2 + 1)

    propSd <- fixed(0)
    label("Proportional residual error (fraction)") # Methods 'Mathematical modeling of AVB-001 PK': proportional error; magnitude not reported
  })

  model({
    kdecay <- exp(lkdecay + etalkdecay)
    ka_ip <- exp(lka_ip)
    # Eqs. S6-S7: body weight normalised to the 66.6 kg cohort median.
    kel <- exp(lkel) * (WT / 66.6)^cov_wt_kel
    vc <- exp(lvc) * (WT / 66.6)^cov_wt_vc

    # Eq. S1: capsule count, initial condition N0 supplied as a dose of
    # capsules into `capsule` at implantation.
    d/dt(capsule) <- -kdecay * capsule
    # Eq. S4: IL-2 mass in the peritoneal cavity (pg).
    d/dt(depot_ip) <- kpro * capsule - ka_ip * depot_ip
    # Eq. S5 multiplied by the time-invariant VB: IL-2 mass in serum (pg).
    d/dt(central) <- ka_ip * depot_ip - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
