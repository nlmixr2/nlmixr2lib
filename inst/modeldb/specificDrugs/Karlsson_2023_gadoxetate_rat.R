Karlsson_2023_gadoxetate_rat <- function() {
  description <- paste(
    "Preclinical (rat). Extended Patlak dynamic contrast-enhanced MRI",
    "pharmacokinetic model of hepatic gadoxetate disposition coupled with",
    "sigmoidal Hill dose-response inhibition by a hepatotoxic chemokine",
    "antagonist (CKA) in male Han Wistar rats (n = 30, CKA 0-2000 mg/kg",
    "given 30 min prior to imaging). Hepatic uptake rate (ki) and biliary",
    "excretion rate (kef) decrease sigmoidally with CKA dose (Equation 1,",
    "Table 1A), while the measured spleen extracellular gadoxetate",
    "concentration (CONC_GADOXETATE_SPLEEN_ECF_MM) drives intracellular",
    "hepatocyte accumulation (int_liver) via linear interpolation matching",
    "the published piecewise-linear exponential convolution (ratConvRat.m).",
    "Deterministic typical-value model: the authors fitted additive",
    "inter-animal random effects (p_i, p_ef) with MATLAB nlmefitsa but did",
    "not publish the random-effect variance matrix or residual error SD.",
    sep = " "
  )
  reference <- paste(
    "Karlsson M, Simonsson C, Dahlstrom N, Cedersund G, Lundberg P.",
    "Mathematical models for biomarker calculation of drug-induced liver",
    "injury in humans and experimental models based on gadoxetate enhanced",
    "magnetic resonance imaging. PLoS One. 2023;18(1):e0279168.",
    "doi:10.1371/journal.pone.0279168. PMID: 36608050. PMCID: PMC9821424.",
    "Published MATLAB code and fitted results: Zenodo archive",
    "doi:10.5281/zenodo.6671138 (CODE/Ulloa/sim and cost/ratConvRat.m,",
    "CODE/Common Code/expConvolution.m, Results/AZ Rat/ulloa/NLME-IC50/param_cost.mat).",
    "Rat DCE-MRI dataset and Patlak structure from Ulloa JL et al.",
    "Magn Reson Med. 2013;69(6):1619-1628, doi:10.1002/mrm.24391.",
    sep = " "
  )
  vignette <- "Karlsson_2023_gadoxetate"

  paper_specific_parameters <- c("f_extracellular_liver")

  units <- list(
    time = "s",
    dosing = "n/a (no dosing event; spleen extracellular gadoxetate concentration is a forcing function and CKA perpetrator dose is the covariate DOSE_CKA_MGKG in mg/kg)",
    concentration = "mmol/L"
  )

  covariateData <- list(
    DOSE_CKA_MGKG = list(
      description = paste(
        "Administered dose of the hepatotoxic chemokine antagonist (CKA,",
        "1-(4-chloro-3-trifluoromethyl-benzyl)-5-hydroxy-1-H-indole-2-carboxylic acid)",
        "given 30 min before gadoxetate DCE-MRI",
        sep = " "
      ),
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested at 0, 20, 50, 200, and 2000 mg/kg in male Han Wistar rats",
        "(Materials and Methods 'Rats' and Figure 5). Drives sigmoidal",
        "inhibition of both hepatic uptake rate (ki) and biliary excretion",
        "rate (kef) in Equation 1.",
        sep = " "
      ),
      source_name = "dose_j"
    ),
    CONC_GADOXETATE_SPLEEN_ECF_MM = list(
      description = "Measured spleen extracellular gadoxetate concentration (DCE-MRI input forcing function)",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor declared linear() so rxode2",
        "interpolates linearly between acquisition times, reproducing the",
        "piecewise-linear exponential convolution expConvolution.m. In rat",
        "imaging (ratConvRat.m), the supplied spleen series is already the",
        "extracellular concentration Ces (unlike the human ratConv.m model,",
        "which divides total spleen concentration by Ves = 0.30).",
        sep = " "
      ),
      source_name = "Cs (Ces in ratConvRat.m)"
    )
  )

  compartmentData <- list(
    int_liver = list(
      analyte = "gadoxetate",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Han Wistar)",
    n_subjects = 30L,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "healthy (chemokine antagonist-induced biliary transporter inhibition)",
    dose_range = "CKA 0, 20, 50, 200, or 2000 mg/kg 30 min before gadoxetate DCE-MRI (n = 6 rats per group)",
    notes = paste(
      "30 male Han Wistar rats imaged on a 4.7 T MR scanner every 1 min for",
      "60 min (previously described in Ulloa et al. 2013 [ref 12]); relaxivity",
      "5.9 s^-1 mM^-1 in liver and spleen. Materials and Methods ('Rats')",
      "states 'six different doses' while listing 5 levels (0, 20, 50, 200,",
      "2000 mg/kg); Figure 5 and Zenodo AZData.mat confirm 5 groups of 6 rats.",
      "Body weight and age are not tabulated in Karlsson 2023.",
      sep = " "
    )
  )

  ini({
    # Sigmoidal Hill dose-response fixed effects for hepatic uptake rate ki
    # (Equation 1 and Table 1A; MATLAB nlmefitsa fit on 30 rats).
    lkin_liver_max <- log(3.2e-2)
    label("Maximum uninhibited hepatic gadoxetate uptake rate constant max_i (1/s)") # Table 1A, row ki, Max = 3.2x10^-2 s^-1 (Zenodo DRki[1] = 0.03242)
    lkin_liver_min <- log(1.4e-3)
    label("Minimum maximally inhibited hepatic gadoxetate uptake rate constant min_i (1/s)") # Table 1A, row ki, Min = 1.4x10^-3 s^-1 (Zenodo DRki[2] = 0.001398)
    lic50_uptake <- log(33.7)
    label("CKA dose producing half-maximal inhibition of hepatic uptake rate IC50_i (mg/kg)") # Table 1A, row ki, IC50 = 33.7 mg/kg (Zenodo DRki[3] = 33.72)
    hill_uptake <- -3.9
    label("Hill coefficient of CKA dose-response on hepatic uptake rate Hill_i (unitless)") # Table 1A, row ki, Hill-Coefficient = -3.9 (Zenodo DRki[4] = -3.999)

    # Sigmoidal Hill dose-response fixed effects for biliary excretion rate kef
    # (Equation 1 and Table 1A; MATLAB nlmefitsa fit on 30 rats).
    lkbile_max <- log(3.5e-3)
    label("Maximum uninhibited hepatocyte-to-bile gadoxetate excretion rate constant max_ef (1/s)") # Table 1A, row kef, Max = 3.5x10^-3 s^-1 (Zenodo DRkef[1] = 0.003549)
    lkbile_min <- log(6.1e-5)
    label("Minimum maximally inhibited hepatocyte-to-bile gadoxetate excretion rate constant min_ef (1/s)") # Table 1A, row kef, Min = 6.1x10^-5 s^-1 (Zenodo DRkef[2] = 6.102e-5)
    lic50_bile <- log(32.4)
    label("CKA dose producing half-maximal inhibition of biliary excretion rate IC50_ef (mg/kg)") # Table 1A, row kef, IC50 = 32.4 mg/kg (Zenodo DRkef[3] = 32.45)
    hill_bile <- -3.9
    label("Hill coefficient of CKA dose-response on biliary excretion rate Hill_ef (unitless)") # Table 1A, row kef, Hill-Coefficient = -3.9 (Zenodo DRkef[4] = -3.957)

    # Literature physiological constant from the authors' published Patlak code.
    f_extracellular_liver <- fixed(0.23)
    label("Extracellular volume fraction of the liver Vel from literature (fraction)") # Zenodo 10.5281/zenodo.6671138 CODE/Ulloa/sim and cost/ratConvRat.m: Vel = 0.23
  })

  model({
    # Spleen extracellular gadoxetate concentration, linearly interpolated to
    # match the piecewise-linear exponential convolution of expConvolution.m.
    linear(CONC_GADOXETATE_SPLEEN_ECF_MM)

    # Equation 1: sigmoidal Hill dose-response for hepatic uptake (ki) and
    # biliary excretion (kef). Because hill_uptake and hill_bile are negative
    # (-3.9), (IC50 / dose)^Hill = (dose / IC50)^(-Hill), which evaluates
    # cleanly at DOSE_CKA_MGKG = 0 without division by zero.
    kin_liver_max <- exp(lkin_liver_max)
    kin_liver_min <- exp(lkin_liver_min)
    ic50_uptake <- exp(lic50_uptake)
    kin_liver <- kin_liver_min +
      (kin_liver_max - kin_liver_min) /
        (1 + (DOSE_CKA_MGKG / ic50_uptake)^(-hill_uptake))

    kbile_max <- exp(lkbile_max)
    kbile_min <- exp(lkbile_min)
    ic50_bile <- exp(lic50_bile)
    kbile <- kbile_min +
      (kbile_max - kbile_min) /
        (1 + (DOSE_CKA_MGKG / ic50_bile)^(-hill_bile))

    # Patlak hepatocyte concentration ODE equivalent to ratConvRat.m
    # (Chep = ki * expConvolution(kef, time, Ces), with Ces = Cs).
    c_es <- CONC_GADOXETATE_SPLEEN_ECF_MM
    d/dt(int_liver) <- kin_liver * c_es - kbile * int_liver

    # Total liver gadoxetate concentration (mmol/L), ratConvRat.m 'Liver' output.
    C_liver <- f_extracellular_liver * c_es + (1 - f_extracellular_liver) * int_liver
  })
}
