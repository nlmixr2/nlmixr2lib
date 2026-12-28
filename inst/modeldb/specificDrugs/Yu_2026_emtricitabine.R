Yu_2026_emtricitabine <- function() {
  description <- paste(
    "Plasma emtricitabine (FTC) three-compartment first-order-absorption popPK",
    "model with a biophase compartment for intracellular emtricitabine",
    "triphosphate (FTC-TP) in peripheral blood mononuclear cells (PBMCs), fitted",
    "to plasma FTC and PBMC FTC-TP from healthy non-pregnant women without HIV",
    "taking oral FTC 200 mg (CONRAD 137). PBMC FTC-TP is formed by saturable",
    "Michaelis-Menten kinetics driven by the plasma FTC concentration (the",
    "formation flux does not deplete plasma) and eliminated first order. For the",
    "pregnancy simulations the apparent clearance CL/F is raised by a fixed 18%",
    "in the second and third trimesters (taken from Valade 2014) and returns to",
    "the non-pregnant value after delivery. Doses and states are in umol, plasma",
    "concentrations and the PBMC state in umol/L. This is the FTC PK layer that",
    "Yu 2026 combined with the PBMC tenofovir diphosphate model",
    "Yu_2026_tenofovir to predict oral PrEP efficacy across pregnancy.",
    sep = " "
  )
  reference <- paste(
    "Yu Y, Brooks KM, Doncel GF, Best BM, Marzinke MA, Mirochnick M, Anderson PL,",
    "Myer L, Celum C, Heffron R, Coleman J, Joseph Davey DL, Zhang L, von Kleist M,",
    "Hendrix CW, Momper JD, Bies R, Scott RK. Predicting Oral HIV Pre-Exposure",
    "Prophylaxis Efficacy in Cisgender Women Across Pregnancy and Postpartum.",
    "J Clin Pharmacol. 2026;66(9):e70278. doi:10.1002/jcph.70278.",
    "Structure and parameters from the Supporting Information (FTC population PK",
    "model ODEs and Table S1); trimester effect on CL/F from Valade E et al.",
    "Br J Clin Pharmacol. 2014;78(6):1378-1386. doi:10.1111/bcp.12457.",
    sep = " "
  )
  vignette <- "Yu_2026_emtricitabine"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")
  dosing <- "depot"

  covariateData <- list(
    EGA = list(
      description = "Estimated gestational age of the mother",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to switch on the fixed 18% second- and third-trimester increase",
        "in FTC CL/F; the model has no continuous EGA effect. Yu 2026 does not",
        "print trimester cut-offs, so the standard obstetric boundary is used:",
        "the increase applies for EGA >= 14 weeks (second trimester onward), the",
        "same boundary as the sibling model Yu_2026_tenofovir_pregnancy_tfv. Set",
        "EGA = 0 for non-pregnant and for postpartum women (Yu 2026 assumes CL/F",
        "returns to its non-pregnant value after delivery). No first-trimester",
        "effect was assumed; a record with 0 < EGA < 14 is scored as non-pregnant.",
        sep = " "
      ),
      source_name = "pregnancy trimester (second and third trimester)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "emtricitabine", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "emtricitabine", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "emtricitabine", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "emtricitabine", units = "umol", specimen = "plasma", verified = TRUE),
    pbmc_ftctp = list(
      analyte = "emtricitabine triphosphate",
      units = "umol/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy non-pregnant cisgender women without HIV (CONRAD 137 study) taking",
      "oral FTC 200 mg as F/TAF (FTC 200 mg / TAF 25 mg) or F/TDF (FTC 200 mg /",
      "TDF 300 mg).",
      sep = " "
    ),
    dose_range = "FTC 200 mg orally (modelled as 808.9 umol, MW 247.24 g/mol)",
    regions = "USA",
    notes = paste(
      "Yu 2026 does not state how many CONRAD 137 participants contributed to the",
      "FTC fit, nor their age, weight or race. The pregnancy and postpartum",
      "predictions are not fitted to pregnancy FTC data: they apply the Valade",
      "2014 trimester effect (+18% CL/F in the second and third trimesters) to",
      "this non-pregnant model.",
      sep = " "
    )
  )

  ini({
    # Plasma FTC disposition. Supporting Information Table S1; all parameters
    # apparent (divided by the unknown oral bioavailability).
    lcl  <- log(16.7); label("Apparent clearance CL/F of plasma FTC (L/h)")                              # Table S1 (CL/F = 16.7 L/h, RSE 11%)
    lvc  <- log(62.2); label("Apparent central volume of distribution V2/F of plasma FTC (L)")           # Table S1 (V2/F = 62.2 L, RSE 16%)
    lka  <- log(1.24); label("First-order absorption rate constant of FTC (1/h)")                        # Table S1 (KA = 1.24 /h, RSE 21%)
    lq   <- log(4.58); label("Apparent intercompartmental clearance Q1/F, central-peripheral1 (L/h)")    # Table S1 (Q1/F = 4.58 L/h, RSE 56%)
    lvp  <- log(18.1); label("Apparent first peripheral volume of distribution V3/F (L)")                # Table S1 (V3/F = 18.1 L, RSE 33%)
    lq2  <- log(2.63); label("Apparent intercompartmental clearance Q2/F, central-peripheral2 (L/h)")    # Table S1 (Q2/F = 2.63 L/h, RSE 13%)
    lvp2 <- log(80.8); label("Apparent second peripheral volume of distribution V4/F (L)")               # Table S1 (V4/F = 80.8 L, RSE 4%)

    # PBMC FTC-TP biophase: saturable formation driven by plasma FTC
    # concentration, first-order loss.
    lvmax_pbmc <- log(5.54);  label("Maximum formation rate Vmax of PBMC FTC-TP (umol/L/h)")             # Table S1 (Vmax = 5.54 umol/L/h, RSE 6%)
    lkm_pbmc   <- log(0.273); label("Plasma FTC concentration at half-maximal FTC-TP formation Km (umol/L)") # Table S1 (km = 0.273 umol/L, RSE 13%)
    lkeff_pbmc <- log(0.356); label("First-order elimination rate constant kel-PBMC of PBMC FTC-TP (1/h)")  # Table S1 (kel-PBMC = 0.356 /h, RSE 8%)

    # Pregnancy: Yu 2026 Methods (Pharmacokinetics of TDF, TAF, and FTC) assumes
    # CL/F increases by 18% in the second and third trimesters, from Valade 2014,
    # and returns to the non-pregnant value after delivery. Held constant, not
    # estimated in Yu 2026.
    cov_preg_cl <- fixed(0.18); label("Fractional increase in FTC CL/F in the second and third trimesters (unitless)") # Methods: 'FTC apparent clearance increases by 18% during the second and the third trimester'

    # Between-subject variability. Table S1 reports BSV as %CV of an
    # exponential model; omega^2 = log(CV^2 + 1).
    etalcl        ~ 0.0980709 # CV 32.1%: log(0.321^2 + 1) (Table S1, BSV on CL/F, RSE 10%)
    etalvc        ~ 0.0443699 # CV 21.3%: log(0.213^2 + 1) (Table S1, BSV on V2/F, RSE 25%)
    etalka        ~ 0.1456710 # CV 39.6%: log(0.396^2 + 1) (Table S1, BSV on KA, RSE 24%)
    etalvmax_pbmc ~ 0.0498144 # CV 22.6%: log(0.226^2 + 1) (Table S1, BSV on Vmax, RSE 23%)
    etalkm_pbmc   ~ 0.2550460 # CV 53.9%: log(0.539^2 + 1) (Table S1, BSV on km, RSE 18%)
    etalkeff_pbmc ~ 0.0723914 # CV 27.4%: log(0.274^2 + 1) (Table S1, BSV on kel-PBMC, RSE 20%)

    # Residual error (proportional for both analytes).
    propSd             <- 0.399; label("Proportional residual error, plasma FTC (fraction)")     # Table S1 (PROP (FTC) = 39.9%, RSE 3%)
    propSd_Cpbmc_ftctp <- 0.380; label("Proportional residual error, PBMC FTC-TP (fraction)")    # Table S1 (PROP (FTC-TP) = 38.0%, RSE 3%)
  })

  model({
    # 1. Pregnancy state: second or third trimester (EGA >= 14 weeks).
    preg23 <- 0
    if (EGA >= 14) preg23 <- 1

    # 2. Individual parameters
    cl <- exp(lcl + etalcl) * (1 + cov_preg_cl * preg23)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)
    vmax_pbmc <- exp(lvmax_pbmc + etalvmax_pbmc)
    km_pbmc <- exp(lkm_pbmc + etalkm_pbmc)
    keff_pbmc <- exp(lkeff_pbmc + etalkeff_pbmc)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. ODE system (Supporting Information, FTC population PK model ODEs).
    #    X1 = depot, X2 = central, X3 = peripheral1, X4 = peripheral2,
    #    C_PBMC = pbmc_ftctp (a concentration state). The Michaelis-Menten
    #    formation of FTC-TP is not subtracted from the central amount, as in
    #    the printed dX2/dt.
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(pbmc_ftctp) <- vmax_pbmc * Cc / (km_pbmc + Cc) - keff_pbmc * pbmc_ftctp

    # 5. Observation and error
    Cpbmc_ftctp <- pbmc_ftctp
    Cc ~ prop(propSd)
    Cpbmc_ftctp ~ prop(propSd_Cpbmc_ftctp)
  })
}
