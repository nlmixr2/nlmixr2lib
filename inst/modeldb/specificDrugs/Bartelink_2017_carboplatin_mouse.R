Bartelink_2017_carboplatin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, beige SCID, triple-negative breast cancer xenografts).",
    "One-compartment intravenous plasma PK of carboplatin in TNBC-xenograft-",
    "bearing mice (Bartelink 2017). Carboplatin 60 mg/kg was given as an IV",
    "bolus on two days; the short half-life (0.35 h) yields plasma",
    "concentrations falling to below the limit of detection by 5 h. No",
    "veliparib-carboplatin plasma interaction was found (clearance and volume",
    "unchanged by the 0, 20 or 60 mg/kg veliparib dose)."
  )
  reference <- paste(
    "Bartelink IH, Prideaux B, Krings G, Wilmes L, Lee PRE, Bo P, Hwang B,",
    "Koch A, Zijp T, Jones L, van 't Veer L, Wolf D, Iagaru A, Dartois V,",
    "Glynne-Jones R, Joe BN, Esserman LJ, Benz CC, Hylton NM. Heterogeneous",
    "drug penetrance of veliparib and carboplatin measured in triple negative",
    "breast tumors. Breast Cancer Res. 2017;19(1):107.",
    "doi:10.1186/s13058-017-0896-4 (PMID 28893315; PMCID PMC5594551).",
    "Parameters from Additional file 1, Table S1b."
  )
  vignette <- "Bartelink_2017_veliparib_carboplatin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "carboplatin",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (beige DF SCID, human TNBC xenografts)",
    n_subjects = 15L,
    n_studies = 1L,
    disease_state = paste(
      "Bilateral mammary-fat-pad xenografts of MDA-MB-231, HCC70 or MDA-MB-436",
      "human triple-negative breast cancer cells."
    ),
    dose_range = paste(
      "Carboplatin 60 mg/kg as an IV bolus on day 1 and day 2; plasma sampled",
      "on day 2 at 0.6 and 5 h after the dose in 15 mice."
    ),
    regions = "Preclinical (UCSF, USA)",
    notes = paste(
      "Carboplatin quantified in plasma by LC-MS. NONMEM VII FOCEI. Median",
      "2-day AUC 4.2 mg.h/L (RSE 1.3%). Concentrations in the xenograft tumour",
      "were below the limit of detection 24 h after dosing."
    )
  )

  ini({
    lcl <- log(0.0342)
    label("Clearance (L/h)") # Table S1b: CL 34.2 mL/h = 0.0342 L/h (RSE 9%)
    lvc <- log(0.0175)
    label("Central volume of distribution (L)") # Table S1b: Vd 17.5 mL = 0.0175 L (RSE 12%); t1/2 = 0.35 h = log(2)*Vd/CL

    etalcl ~ 0.003593 # Table S1b: IIV on CL 6% CV (RSE 30%, shrinkage 33%); log(0.06^2+1)

    propSd <- 0.41
    label("Proportional residual error (fraction)") # Table S1b: proportional residual error plasma 41% (RSE 22%, shrinkage 9%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    kel <- cl / vc

    Cc <- central / vc
    d/dt(central) <- -kel * central
    Cc ~ prop(propSd)
  })
}
