Gayrard_2019_bisphenolA_pig <- function() {
  description <- "Preclinical (piglet). Semi-physiological (semi-mechanistic) toxicokinetic model for bisphenol A (BPA) and its glucuronide (BPAG) in pigs (Gayrard 2019; five crossover intravenous/oral experiments in 27 Large White piglets). Nine compartments: an oral gut lumen that partitions the dose into three competing first-order routes -- unabsorbed faecal loss, direct portal absorption to a liver link compartment, and enterocyte gut-wall glucuronidation -- feeding a two-compartment BPA disposition (plasma central plus a peripheral tissue) exchanging bilaterally with the liver, where a hepatic first-pass step converts BPA to BPAG; BPAG itself has a two-compartment disposition, and both BPA and BPAG are renally excreted into tracked urine states. The structure separates absorption from bioavailability and the gut-wall from the hepatic first-pass effect, yielding a very low BPA oral bioavailability (~0.5%)."
  reference <- "Gayrard V, Lacroix MZ, Grandin FC, Collet SH, Mila H, Viguie C, Gely CA, Rabozzi B, Bouchard M, Leandri R, Toutain PL, Picard-Hagen N. Oral Systemic Bioavailability of Bisphenol A and Bisphenol S in Pigs. Environ Health Perspect. 2019;127(7):77005. doi:10.1289/EHP4599"
  vignette <- "Gayrard_2019_bisphenols_pig"
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")
  # IV BPA doses the plasma central compartment; oral BPA doses the gut lumen.
  # The registry auto-detects `central`; `gut_lumen` is declared so it is not
  # lost. No bioavailability term is needed -- the gut-lumen exit rate
  # constants set the absorbed, glucuronidated and unabsorbed fractions.
  dosing <- c("central", "gut_lumen")

  compartmentData <- list(
    gut_lumen = list(analyte = "bisphenol A", units = "umol/kg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "bisphenol A", units = "umol/kg", specimen = "tissue", verified = TRUE),
    enterocyte = list(analyte = "bisphenol A glucuronide", units = "umol/kg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "bisphenol A", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bisphenol A", units = "umol/kg", specimen = "tissue", verified = TRUE),
    central_bpag = list(analyte = "bisphenol A glucuronide", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_bpag = list(
      analyte = "bisphenol A glucuronide",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(analyte = "bisphenol A", units = "umol/kg", specimen = "urine", verified = TRUE),
    urine_bpag = list(analyte = "bisphenol A glucuronide", units = "umol/kg", specimen = "urine", verified = TRUE)
  )

  # Every rate constant below is a gut/liver/plasma/tissue transfer specific to
  # this semi-physiological structure and is declared paper-specific; the
  # spelled-out k_<from>_<to> form follows the registered compartment-transfer
  # naming convention.
  paper_specific_parameters <- c(
    "lk_gut_lumen_liver",
    "lk_gut_lumen_feces",
    "lk_gut_lumen_enterocyte",
    "lk_enterocyte_central_bpag",
    "lk_liver_central",
    "lk_central_liver",
    "lk_liver_central_bpag",
    "lk_central_peripheral1",
    "lk_peripheral1_central",
    "lk_central_bpag_peripheral1_bpag",
    "lk_peripheral1_bpag_central_bpag",
    "lk_central_urine",
    "lk_central_bpag_urine_bpag"
  )

  population <- list(
    species = "pig (Large White piglet)",
    n_subjects = 27,
    age_range = "28-42 days",
    weight_range = "8.75-27.82 kg",
    sex_female_pct = 59.3,
    disease_state = "healthy piglets (toxicokinetic model animal)",
    dose_range = "BPA 21.9 umol/kg IV and 438 umol/kg oral (Exp. 1-2); cocktail 20 umol/kg IV and 200 umol/kg oral (Exp. 5)",
    regions = "France",
    notes = "27 Large White piglets (11 males, 16 females) from three farms in southern France, body weight 8.75-27.82 kg, age 28-42 d. BPA data pooled across five intravenous/oral crossover experiments (Gayrard 2019 Table 1). Plasma BPA and BPAG and cumulative urinary BPA and BPAG amounts were fitted simultaneously by nonlinear mixed-effects modelling in Phoenix NLME 8.0; molar concentrations. Urinary BPA after oral BPA dosing was excluded from the fit because post-sampling hydrolysis of the very large urinary BPAG pool would bias the trace BPA signal. Demographics from Gayrard 2019 Methods (Animals, Experimental Design)."
  )

  ini({
    # -----------------------------------------------------------------
    # Central-compartment volumes (per kg body weight). Gayrard 2019
    # Table S3 (primary parameters, 9-compartment model; bootstrap means).
    lvc <- log(1.03)
    label("BPA central volume of distribution (L/kg)") # Table S3: tvVBPA = 1.03 L/kg
    lvc_bpag <- log(0.107)
    label("BPAG central volume of distribution (L/kg)") # Table S3: tvVBPAG = 0.107 L/kg

    # -----------------------------------------------------------------
    # Gut-lumen (oral) disposition of the dose into three competing
    # first-order routes (Gayrard 2019 Figure 1; Table S3).
    lk_gut_lumen_liver <- log(0.365)
    label("Gut lumen to liver (portal absorption) rate constant K12 (1/h)") # Table S3: tvK12 = 0.365 1/h
    lk_gut_lumen_enterocyte <- log(0.349)
    label("Gut lumen to enterocyte (gut-wall glucuronidation) rate constant K110 (1/h)") # Table S3: tvK110 = 0.349 1/h
    lk_gut_lumen_feces <- log(0.223)
    label("Gut lumen unabsorbed (faecal) loss rate constant K10 (1/h)") # Table S3: tvK10 = 0.223 1/h
    lk_enterocyte_central_bpag <- log(0.207)
    label("Enterocyte to BPAG central (gut-wall-formed BPAG absorption) rate constant K105 (1/h)") # Table S3: tvK105 = 0.207 1/h

    # -----------------------------------------------------------------
    # Liver link compartment <-> BPA plasma, and hepatic first-pass
    # glucuronidation to BPAG (Gayrard 2019 Figure 1; Table S3).
    lk_liver_central <- log(1.53)
    label("Liver to BPA central rate constant K23 (1/h)") # Table S3: tvK23 = 1.53 1/h
    lk_central_liver <- log(3.72)
    label("BPA central to liver rate constant K32 (1/h)") # Table S3: tvK32 = 3.72 1/h
    lk_liver_central_bpag <- log(137.08)
    label("Liver to BPAG central (hepatic first-pass glucuronidation) rate constant K25 (1/h)") # Table S3: tvK25 = 137.08 1/h

    # -----------------------------------------------------------------
    # BPA peripheral distribution (Gayrard 2019 Table S3).
    lk_central_peripheral1 <- log(5.90)
    label("BPA central to peripheral rate constant K34 (1/h)") # Table S3: tvK34 = 5.90 1/h
    lk_peripheral1_central <- log(3.89)
    label("BPA peripheral to central rate constant K43 (1/h)") # Table S3: tvK43 = 3.89 1/h

    # -----------------------------------------------------------------
    # BPAG peripheral distribution (Gayrard 2019 Table S3).
    lk_central_bpag_peripheral1_bpag <- log(1.45)
    label("BPAG central to peripheral rate constant K56 (1/h)") # Table S3: tvK56 = 1.45 1/h
    lk_peripheral1_bpag_central_bpag <- log(0.015)
    label("BPAG peripheral to central rate constant K65 (1/h)") # Table S3: tvK65 = 0.015 1/h

    # -----------------------------------------------------------------
    # Renal (urinary) elimination (Gayrard 2019 Table S3).
    lk_central_urine <- log(0.0026)
    label("BPA central to urine (renal) rate constant K30 (1/h)") # Table S3: tvK30 = 0.0026 1/h
    lk_central_bpag_urine_bpag <- log(2.750)
    label("BPAG central to urine (renal) rate constant K50 (1/h)") # Table S3: tvK50 = 2.750 1/h

    # -----------------------------------------------------------------
    # Between-subject variability (Gayrard 2019 Table S5: diagonal
    # variance-covariance matrix, shrinkage < 30%). Values are the
    # reported omega-squared (variance on the log scale).
    etalvc ~ 0.117 # Table S5: 'nVBPA' omega = 0.117 (BSV 35% CV)
    etalvc_bpag ~ 0.883 # Table S5: 'nVBPAG' omega = 0.883 (BSV 119% CV)
    etalk_gut_lumen_liver ~ 0.325 # Table S5: 'nK12' omega = 0.325 (BSV 62% CV)
    etalk_liver_central ~ 0.034 # Table S5: 'nK23' omega = 0.034 (BSV 19% CV)
    etalk_liver_central_bpag ~ 1.14 # Table S5: 'nK25' omega = 1.14 (BSV 146% CV)
    etalk_central_urine ~ 1.42 # Table S5: 'nK30' omega = 1.42 (BSV 177% CV)
    etalk_central_bpag_urine_bpag ~ 1.67 # Table S5: 'nK50' omega = 1.67 (BSV 207% CV)

    # -----------------------------------------------------------------
    # Residual unexplained variability: combined proportional + additive
    # for each of the four outputs (Gayrard 2019 Methods residual model
    # Cobs = Cpred*(1+eps1) + eps2; Table S3 multiplicative SD as CV and
    # additive stdev).
    propSd <- 0.410
    label("BPA plasma proportional residual SD (fraction)") # Table S3: tvCMultStdevBPA Plasma = 0.410
    addSd <- 0.0093
    label("BPA plasma additive residual SD (umol/L)") # Table S3: stdev0 (BPA plasma) = 0.0093 umol/L
    propSd_bpag <- 0.459
    label("BPAG plasma proportional residual SD (fraction)") # Table S3: tvCMultStdevBPAG Plasma = 0.459
    addSd_bpag <- 0.0002
    label("BPAG plasma additive residual SD (umol/L)") # Table S3: stdev1 (BPAG plasma) = 0.0002 umol/L
    propSd_Aurine <- 0.484
    label("BPA urine amount proportional residual SD (fraction)") # Table S3: tvCMultStdevBPA URINE = 0.484
    addSd_Aurine <- 0.00005
    label("BPA urine amount additive residual SD (umol/kg)") # Table S3: stdev2 (urine BPA) = 0.00005 umol/kg
    propSd_Aurine_bpag <- 0.295
    label("BPAG urine amount proportional residual SD (fraction)") # Table S3: tvCMultStdevBPAG URINE = 0.295
    addSd_Aurine_bpag <- 0.9679
    label("BPAG urine amount additive residual SD (umol/kg)") # Table S3: stdev3 (urine BPAG) = 0.9679 umol/kg
  })

  model({
    # 1. Individual parameters. BSV (exponential) is applied only to the
    #    seven parameters Gayrard 2019 retained (shrinkage < 30%, Table S5).
    vc <- exp(lvc + etalvc)
    vc_bpag <- exp(lvc_bpag + etalvc_bpag)

    k_gut_lumen_liver <- exp(lk_gut_lumen_liver + etalk_gut_lumen_liver)
    k_gut_lumen_enterocyte <- exp(lk_gut_lumen_enterocyte)
    k_gut_lumen_feces <- exp(lk_gut_lumen_feces)
    k_enterocyte_central_bpag <- exp(lk_enterocyte_central_bpag)

    k_liver_central <- exp(lk_liver_central + etalk_liver_central)
    k_central_liver <- exp(lk_central_liver)
    k_liver_central_bpag <- exp(lk_liver_central_bpag + etalk_liver_central_bpag)

    k_central_peripheral1 <- exp(lk_central_peripheral1)
    k_peripheral1_central <- exp(lk_peripheral1_central)

    k_central_bpag_peripheral1_bpag <- exp(lk_central_bpag_peripheral1_bpag)
    k_peripheral1_bpag_central_bpag <- exp(lk_peripheral1_bpag_central_bpag)

    k_central_urine <- exp(lk_central_urine + etalk_central_urine)
    k_central_bpag_urine_bpag <- exp(lk_central_bpag_urine_bpag + etalk_central_bpag_urine_bpag)

    # 2. ODE system (Gayrard 2019 Figure 1). Oral dose enters gut_lumen;
    #    IV dose enters central. Masses are per kg body weight.
    d/dt(gut_lumen) <- -(k_gut_lumen_liver + k_gut_lumen_enterocyte + k_gut_lumen_feces) * gut_lumen
    d/dt(liver) <- k_gut_lumen_liver * gut_lumen + k_central_liver * central -
      (k_liver_central + k_liver_central_bpag) * liver
    d/dt(enterocyte) <- k_gut_lumen_enterocyte * gut_lumen - k_enterocyte_central_bpag * enterocyte
    d/dt(central) <- k_liver_central * liver + k_peripheral1_central * peripheral1 -
      (k_central_liver + k_central_peripheral1 + k_central_urine) * central
    d/dt(peripheral1) <- k_central_peripheral1 * central - k_peripheral1_central * peripheral1
    d/dt(central_bpag) <- k_liver_central_bpag * liver + k_enterocyte_central_bpag * enterocyte +
      k_peripheral1_bpag_central_bpag * peripheral1_bpag -
      (k_central_bpag_peripheral1_bpag + k_central_bpag_urine_bpag) * central_bpag
    d/dt(peripheral1_bpag) <- k_central_bpag_peripheral1_bpag * central_bpag -
      k_peripheral1_bpag_central_bpag * peripheral1_bpag
    d/dt(urine) <- k_central_urine * central
    d/dt(urine_bpag) <- k_central_bpag_urine_bpag * central_bpag

    # 3. Observations: plasma concentrations (amount/volume) and cumulative
    #    urinary amounts, each with a combined proportional + additive error.
    Cc <- central / vc
    Cc_bpag <- central_bpag / vc_bpag
    Aurine <- urine
    Aurine_bpag <- urine_bpag

    Cc ~ add(addSd) + prop(propSd)
    Cc_bpag ~ add(addSd_bpag) + prop(propSd_bpag)
    Aurine ~ add(addSd_Aurine) + prop(propSd_Aurine)
    Aurine_bpag ~ add(addSd_Aurine_bpag) + prop(propSd_Aurine_bpag)
  })
}
