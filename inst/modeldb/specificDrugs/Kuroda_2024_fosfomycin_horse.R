Kuroda_2024_fosfomycin_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Three-compartment population PK model for the",
    "phosphonic-acid antibacterial fosfomycin (FOM) in healthy Thoroughbred horses,",
    "fitted by nonlinear mixed-effects modelling (Phoenix WinNonlin/NLME 6.4, QRPEM",
    "engine) to plasma data from nine horses given a single 20 mg/kg IV bolus.",
    "Disposition is a central compartment (V1) with elimination clearance CL,",
    "connected to a slowly equilibrating peripheral compartment (V2, distribution",
    "clearance CL2) and a rapidly equilibrating peripheral compartment (V3,",
    "distribution clearance CL3). Every structural parameter is reported per",
    "kilogram of body weight in Kuroda 2024 Table 2 (L/kg, L/kg/hr), so the model",
    "scales each linearly with WT (exponent 1 fixed); doses are given in mg and",
    "concentrations come out in ug/mL. Between-subject variability is exponential",
    "on all six parameters with the full variance-covariance matrix of Table 1;",
    "the residual model is combined proportional plus additive. Plasma protein",
    "binding was negligible (median 1.5%) and the paper set the free fraction to 1,",
    "so Cc is also the free concentration used for the fAUC0-24/MIC > 24 target.",
    "Age, sex and body weight (as an additional effect) were screened and none was",
    "retained.",
    sep = " "
  )
  reference <- paste(
    "Kuroda T, Minamijima Y, Niwa H, Mita H, Tamura N, Fukuda K, Toutain P-L,",
    "Ohta M. (2024). Pharmacokinetics/pharmacodynamics cut-off determination for",
    "fosfomycin using Monte Carlo simulation in healthy horses.",
    "Journal of Veterinary Medical Science 86(4):413-420.",
    "doi:10.1292/jvms.23-0476.",
    sep = " "
  )
  vignette <- "Kuroda_2024_fosfomycin_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )
  dosing <- "central"

  # What each ODE state holds: Kuroda 2024 Methods ('Pharmacokinetic data
  # analysis') names the central (V1) and two peripheral (V2, V3) volumes.
  compartmentData <- list(
    central = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Kuroda 2024 Table 2 reports every structural volume and",
        "clearance per kilogram (L/kg, L/kg/hr), so WT enters as a linear multiplier (exponent 1) on cl,",
        "vc, q, vp, q2 and vp2 rather than as an estimated allometric term. This per-kilogram",
        "normalization IS the base model, not a covariate effect: the stepwise Phoenix covariate search",
        "tested body weight as an ADDITIONAL effect and rejected it (Results: 'None of the tested",
        "covariates (age, sex, or body weight) were significant in this model'). Study horses weighed",
        "416-557 kg.",
        sep = " "
      ),
      source_name = "BW (body weight; Kuroda 2024 Materials and Methods)"
    )
  )

  # Screened by the stepwise BIC covariate search (Methods) but not retained;
  # no effect size is reported. Body weight is absent here because it is
  # referenced in model() as the per-kilogram scaler.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as a candidate covariate on every structural parameter (Methods, stepwise Phoenix search) but not retained; no effect size is reported. Horses were 2-8 years old."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "categorical",
      notes = "Screened as a candidate covariate (Methods, 'sex') but not retained; no effect size is reported. The cohort was four stallions and five mares."
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "2-8 years",
    weight_range = "416-557 kg",
    sex_female_pct = 55.6,
    disease_state = "healthy",
    dose_range = paste(
      "Single 20 mg/kg fosfomycin (FOSMICIN injection, Meiji Seika Pharma) dissolved in 50 mL sterile",
      "saline and given into the right jugular vein as a short bolus infusion (< 30 s).",
      sep = " "
    ),
    sampling = paste(
      "Pre-dose and 5, 10, 20, 30, 45 min and 1, 2, 3, 4, 6, 8, 12 and 21 h after administration from",
      "the left jugular vein (16G catheter), heparinized tubes. LC-MS assay (Nexera X2 / QTRAP4500,",
      "ZIC-HILIC column, rac-fosfomycin-D5 internal standard), calibrated over 0.1-300 ug/mL; lower",
      "limit of quantitation 0.1 ug/mL. All concentrations were above the limit of quantitation up to",
      "the last (21 h) sample.",
      sep = " "
    ),
    regions = "Japan (Equine Research Institute, Japan Racing Association)",
    notes = paste(
      "Plasma protein binding by ultrafiltration at 1, 3 and 5 h was a median 1.5% (range -3.9 to 4.6%),",
      "so the paper fixed the free fraction to 1. Monte Carlo simulation of 5,000 horses with the",
      "PK/PD target fAUC0-24/MIC > 24 gave a 90% probability-of-target-attainment cutoff of MIC <= 16",
      "mg/L for 20 mg/kg q12h IV (Fig. 5). All eta shrinkage values were < 0.3. Ethics protocol 21-5",
      "(Animal Care and Use Committee, Equine Research Institute, Japan Racing Association).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Structural disposition parameters -- Kuroda 2024 Table 2
    # =====================================================================
    # Table 2 reports the bootstrap MEDIAN typical value of each primary
    # parameter per kilogram of body weight; WT (exponent 1) rescales them in
    # model(). Naming map (Kuroda 2024 -> nlmixr2lib canonical):
    #   V (V1) -> vc, V2 -> vp, V3 -> vp2, CL -> cl,
    #   CL2 -> q  (V1 <-> V2; the slowly equilibrating compartment, k21 = 0.31 1/h)
    #   CL3 -> q2 (V1 <-> V3; the rapidly equilibrating compartment, k31 = 3.7 1/h)
    # These typical values reproduce the Table 2 secondary parameters:
    # half-lives 0.099 / 1.036 / 3.214 h vs printed 0.099 / 1.029 / 3.191 h,
    # Vss 0.194 L/kg (printed 0.194), MRT 2.771 h (printed 2.768).
    lvc <- log(0.08); label("Weight-normalized central volume of distribution V1 (L/kg)") # Table 2: tvV = 0.08 L/kg (CV% 9; 2.5-97.5% 0.066-0.094)
    lvp <- log(0.055); label("Weight-normalized slowly equilibrating peripheral volume V2 (L/kg)") # Table 2: tvV2 = 0.055 L/kg (CV% 9.8; 2.5-97.5% 0.044-0.066)
    lvp2 <- log(0.059); label("Weight-normalized rapidly equilibrating peripheral volume V3 (L/kg)") # Table 2: tvV3 = 0.059 L/kg (CV% 13.2; 2.5-97.5% 0.044-0.074)
    lcl <- log(0.07); label("Weight-normalized plasma clearance CL (L/kg/h)") # Table 2: tvCL = 0.07 L/kg/hr (CV% 7.4; 2.5-97.5% 0.06-0.08); Discussion repeats 0.070 L/kg/hr = 1.17 mL/kg/min
    lq <- log(0.017); label("Weight-normalized distribution clearance to peripheral1 CL2 (L/kg/h)") # Table 2: tvCL2 = 0.017 L/kg/hr (CV% 28.1; 2.5-97.5% 0.008-0.027)
    lq2 <- log(0.22); label("Weight-normalized distribution clearance to peripheral2 CL3 (L/kg/h)") # Table 2: tvCL3 = 0.22 L/kg/hr (CV% 29.6; 2.5-97.5% 0.09-0.35)

    # =====================================================================
    # Between-subject variability -- Kuroda 2024 Table 1 (full OMEGA)
    # =====================================================================
    # theta_i = theta_tv * exp(eta_i) (Eqn. 1); BSV% = 100 * sqrt(exp(omega^2) - 1)
    # (Eqn. 2). Table 1 prints the variance-covariance matrix with row/column
    # labels nV, nV2, nV3, nCl, nCl2, nCl3, but its diagonal converts by Eqn. 2
    # to 17.2, 15.9, 55.8, 49.7, 10.2, 23.1% -- while Table 2's BSV% column
    # assigns 17.2 to V, 10.2 to V2, 23.1 to V3, 15.9 to CL, 55.8 to CL2 and
    # 49.7 to CL3, and the Discussion states the BSV of plasma clearance is
    # 15.9%. The CL assignment is independently confirmed by Fig. 5: with a
    # CL BSV of 15.9% the q24h regimen gives PTA ~3% at MIC 16 (printed ~3%);
    # with 49.7% it would give ~25%. Table 1's matrix is therefore read in the
    # Table 2 order (V, CL, CL2, CL3, V2, V3) and the block below lists the
    # etas in that order, with every Table 1 entry in its printed position.
    # Table 1 is printed to four decimals and as printed has a smallest
    # eigenvalue of -2.1e-6 (not positive definite), so the off-diagonals are
    # scaled by 0.99 (smallest eigenvalue then 2.0e-4); the variances, i.e.
    # the published BSV%, are kept exactly.
    etalvc + etalcl + etalq + etalq2 + etalvp + etalvp2 ~ c(
      0.0292,
      0.99 * 0.0049, 0.0249,
      0.99 * -0.0139, 0.99 * 0.0592, 0.2708,
      0.99 * -0.0515, 0.99 * 0.0222, 0.99 * 0.1256, 0.2206,
      0.99 * -0.0099, 0.99 * 0.0089, 0.99 * 0.042, 0.99 * 0.0228, 0.0103,
      0.99 * -0.0159, 0.99 * -0.0006, 0.99 * -0.0257, 0.99 * 0.0727, 0.99 * -0.0035, 0.052
    )

    # =====================================================================
    # Residual unexplained variability -- Kuroda 2024 Table 2, Eqn. 4
    # =====================================================================
    # C(t) = f(theta, Time) * (1 + eps1) + eps2. Methods: the multiplicative
    # sigma is reported as a coefficient of variation and the additive sigma
    # as a standard deviation 'with the same units as plasma concentration
    # (ug/mL)'. Table 2 labels stdev0 'ug/L'; the Methods unit is used (the
    # LOQ is 0.1 ug/mL, and 0.249 ug/L would be immaterial).
    propSd <- 0.048; label("Proportional residual error (fraction)") # Table 2: tvCMultStdev (residual, proportional) = 0.048 scalar (CV% 18.5; 2.5-97.5% 0.03-0.066)
    addSd <- 0.249; label("Additive residual error (ug/mL)") # Table 2: stdev0 (residual, additive) = 0.249 (CV% 19.5; 2.5-97.5% 0.153-0.346); units per Methods (ug/mL)
  })
  model({
    # 1. Individual parameters, per-kilogram typical values times WT.
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    vp2 <- exp(lvp2 + etalvp2) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT
    q2 <- exp(lq2 + etalq2) * WT

    # 2. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment disposition; the < 30 s IV dose is a bolus into
    #    central.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Observation: total plasma fosfomycin in mg/L = ug/mL. With the free
    #    fraction set to 1 by the paper, this is also the free concentration.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
