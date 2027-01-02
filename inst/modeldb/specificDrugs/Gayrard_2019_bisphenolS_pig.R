Gayrard_2019_bisphenolS_pig <- function() {
  description <- "Preclinical (piglet). Semi-physiological (semi-mechanistic) toxicokinetic model for bisphenol S (BPS) and its glucuronide (BPSG) in pigs (Gayrard 2019; five crossover intravenous/oral experiments in 27 Large White piglets). Nine compartments with the same structure as the companion BPA model: an oral gut lumen partitioning the dose into unabsorbed faecal loss, direct portal absorption, and a (for BPS, negligible) enterocyte gut-wall glucuronidation route; a two-compartment BPS disposition exchanging bilaterally with a liver link compartment where a hepatic first-pass step forms BPSG; a two-compartment BPSG disposition; and renal excretion of BPS and BPSG into tracked urine states. Near-total BPS absorption with no gut-wall and only moderate (~41%) hepatic first-pass glucuronidation gives a much higher oral bioavailability (~57%) than BPA. BPSG can also be dosed intravenously (Exp. 3)."
  reference <- "Gayrard V, Lacroix MZ, Grandin FC, Collet SH, Mila H, Viguie C, Gely CA, Rabozzi B, Bouchard M, Leandri R, Toutain PL, Picard-Hagen N. Oral Systemic Bioavailability of Bisphenol A and Bisphenol S in Pigs. Environ Health Perspect. 2019;127(7):77005. doi:10.1289/EHP4599"
  vignette <- "Gayrard_2019_bisphenols_pig"
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")
  # IV BPS doses the plasma central compartment; oral BPS doses the gut lumen;
  # BPSG was also given directly IV (Exp. 3), dosing the BPSG central
  # compartment. The gut-lumen exit rate constants set the absorbed,
  # glucuronidated and unabsorbed fractions, so no bioavailability term is used.
  dosing <- c("central", "gut_lumen", "central_bpsg")

  compartmentData <- list(
    gut_lumen = list(analyte = "bisphenol S", units = "umol/kg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "bisphenol S", units = "umol/kg", specimen = "tissue", verified = TRUE),
    enterocyte = list(analyte = "bisphenol S glucuronide", units = "umol/kg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "bisphenol S", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bisphenol S", units = "umol/kg", specimen = "tissue", verified = TRUE),
    central_bpsg = list(analyte = "bisphenol S glucuronide", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_bpsg = list(
      analyte = "bisphenol S glucuronide",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(analyte = "bisphenol S", units = "umol/kg", specimen = "urine", verified = TRUE),
    urine_bpsg = list(analyte = "bisphenol S glucuronide", units = "umol/kg", specimen = "urine", verified = TRUE)
  )

  # Every rate constant below is a gut/liver/plasma/tissue transfer specific to
  # this semi-physiological structure and is declared paper-specific; the
  # spelled-out k_<from>_<to> form follows the registered compartment-transfer
  # naming convention.
  paper_specific_parameters <- c(
    "lk_gut_lumen_liver",
    "lk_gut_lumen_feces",
    "lk_gut_lumen_enterocyte",
    "lk_enterocyte_central_bpsg",
    "lk_liver_central",
    "lk_central_liver",
    "lk_liver_central_bpsg",
    "lk_central_peripheral1",
    "lk_peripheral1_central",
    "lk_central_bpsg_peripheral1_bpsg",
    "lk_peripheral1_bpsg_central_bpsg",
    "lk_central_urine",
    "lk_central_bpsg_urine_bpsg"
  )

  population <- list(
    species = "pig (Large White piglet)",
    n_subjects = 27,
    age_range = "28-42 days",
    weight_range = "8.75-27.82 kg",
    sex_female_pct = 59.3,
    disease_state = "healthy piglets (toxicokinetic model animal)",
    dose_range = "BPS 20 umol/kg IV and 40 umol/kg oral (Exp. 4); BPSG 2.23 umol/kg IV (Exp. 3); cocktail 20 umol/kg IV and 200 umol/kg oral (Exp. 5)",
    regions = "France",
    notes = "27 Large White piglets (11 males, 16 females) from three farms in southern France, body weight 8.75-27.82 kg, age 28-42 d. BPS and BPSG data pooled across the intravenous/oral crossover experiments (Gayrard 2019 Table 1), including a direct intravenous BPSG administration (Exp. 3) used to anchor BPSG disposition. Plasma BPS and BPSG and cumulative urinary BPS and BPSG amounts were fitted simultaneously by nonlinear mixed-effects modelling in Phoenix NLME 8.0; molar concentrations. Demographics from Gayrard 2019 Methods (Animals, Experimental Design)."
  )

  ini({
    # -----------------------------------------------------------------
    # Central-compartment volumes (per kg body weight). Gayrard 2019
    # Table S4 (primary parameters, 9-compartment model; bootstrap means).
    lvc <- log(0.301)
    label("BPS central volume of distribution (L/kg)") # Table S4: tvVBPS = 0.301 L/kg
    lvc_bpsg <- log(0.135)
    label("BPSG central volume of distribution (L/kg)") # Table S4: tvVBPSG = 0.135 L/kg

    # -----------------------------------------------------------------
    # Gut-lumen (oral) disposition of the dose into three competing
    # first-order routes (Gayrard 2019 Figure 1; Table S4).
    lk_gut_lumen_liver <- log(2.042)
    label("Gut lumen to liver (portal absorption) rate constant K12 (1/h)") # Table S4: tvK12 = 2.042 1/h
    # BPS gut-wall glucuronidation is negligible. Table S4 rounds tvK110 to
    # 0.000 1/h, which log() cannot take; the value is recovered from the
    # reported secondary parameter Fgutwall = K110/(K12+K110+K10) = 0.00015
    # (Table 5), giving K110 = 0.00015*(2.042+0.018)/(1-0.00015) = 0.000309 1/h.
    lk_gut_lumen_enterocyte <- log(0.000309)
    label("Gut lumen to enterocyte (gut-wall glucuronidation) rate constant K110 (1/h)") # Table S4 tvK110 ~ 0; recovered from Table 5 Fgutwall = 0.00015
    lk_gut_lumen_feces <- log(0.018)
    label("Gut lumen unabsorbed (faecal) loss rate constant K10 (1/h)") # Table S4: tvK10 = 0.018 1/h
    lk_enterocyte_central_bpsg <- log(0.534)
    label("Enterocyte to BPSG central (gut-wall-formed BPSG absorption) rate constant K105 (1/h)") # Table S4: tvK105 = 0.534 1/h

    # -----------------------------------------------------------------
    # Liver link compartment <-> BPS plasma, and hepatic first-pass
    # glucuronidation to BPSG (Gayrard 2019 Figure 1; Table S4).
    lk_liver_central <- log(84.0)
    label("Liver to BPS central rate constant K23 (1/h)") # Table S4: tvK23 = 84.0 1/h
    lk_central_liver <- log(7.119)
    label("BPS central to liver rate constant K32 (1/h)") # Table S4: tvK32 = 7.119 1/h
    lk_liver_central_bpsg <- log(66.6)
    label("Liver to BPSG central (hepatic first-pass glucuronidation) rate constant K25 (1/h)") # Table S4: tvK25 = 66.6 1/h

    # -----------------------------------------------------------------
    # BPS peripheral distribution (Gayrard 2019 Table S4).
    lk_central_peripheral1 <- log(0.270)
    label("BPS central to peripheral rate constant K34 (1/h)") # Table S4: tvK34 = 0.270 1/h
    lk_peripheral1_central <- log(0.519)
    label("BPS peripheral to central rate constant K43 (1/h)") # Table S4: tvK43 = 0.519 1/h

    # -----------------------------------------------------------------
    # BPSG peripheral distribution (Gayrard 2019 Table S4).
    lk_central_bpsg_peripheral1_bpsg <- log(0.730)
    label("BPSG central to peripheral rate constant K56 (1/h)") # Table S4: tvK56 = 0.730 1/h
    lk_peripheral1_bpsg_central_bpsg <- log(0.006)
    label("BPSG peripheral to central rate constant K65 (1/h)") # Table S4: tvK65 = 0.006 1/h

    # -----------------------------------------------------------------
    # Renal (urinary) elimination (Gayrard 2019 Table S4).
    lk_central_urine <- log(0.001)
    label("BPS central to urine (renal) rate constant K30 (1/h)") # Table S4: tvK30 = 0.001 1/h
    lk_central_bpsg_urine_bpsg <- log(1.818)
    label("BPSG central to urine (renal) rate constant K50 (1/h)") # Table S4: tvK50 = 1.818 1/h

    # -----------------------------------------------------------------
    # Between-subject variability (Gayrard 2019 Table S6: diagonal
    # variance-covariance matrix, shrinkage < 30%). Values are the
    # reported omega-squared (variance on the log scale).
    etalvc ~ 0.202 # Table S6: 'nVBPS' omega = 0.202 (BSV 47.30% CV)
    etalvc_bpsg ~ 0.214 # Table S6: 'nVBPSG' omega = 0.214 (BSV 48.91% CV)
    etalk_gut_lumen_liver ~ 1.985 # Table S6: 'nK12' omega = 1.985 (BSV 250.61% CV)
    etalk_liver_central ~ 0.345 # Table S6: 'nK23' omega = 0.345 (BSV 64.16% CV)
    etalk_liver_central_bpsg ~ 0.362 # Table S6: 'nK25' omega = 0.362 (BSV 66.04% CV)
    etalk_central_urine ~ 0.707 # Table S6: 'nK30' omega = 0.707 (BSV 101.34% CV)
    etalk_central_bpsg_urine_bpsg ~ 0.212 # Table S6: 'nK50' omega = 0.212 (BSV 48.65% CV)

    # -----------------------------------------------------------------
    # Residual unexplained variability: combined proportional + additive
    # for each of the four outputs (Gayrard 2019 Methods residual model
    # Cobs = Cpred*(1+eps1) + eps2; Table S4 multiplicative SD as CV and
    # additive stdev). The BPS urine additive term is reported as exactly
    # zero and is encoded fixed(0).
    propSd <- 0.460
    label("BPS plasma proportional residual SD (fraction)") # Table S4: tvCMultStdevBPS = 0.460
    addSd <- 0.035
    label("BPS plasma additive residual SD (umol/L)") # Table S4: stdev0 (BPS plasma) = 0.035 umol/L
    propSd_bpsg <- 0.386
    label("BPSG plasma proportional residual SD (fraction)") # Table S4: tvCMultStdevBPSG = 0.386
    addSd_bpsg <- 0.223
    label("BPSG plasma additive residual SD (umol/L)") # Table S4: stdev1 (BPSG plasma) = 0.223 umol/L
    propSd_Aurine <- 0.738
    label("BPS urine amount proportional residual SD (fraction)") # Table S4: tvCMultStdevBPSURINE = 0.738
    addSd_Aurine <- fixed(0)
    label("BPS urine amount additive residual SD (umol/kg)") # Table S4: stdev2 (urine BPS) = 0.0000 umol/kg
    propSd_Aurine_bpsg <- 0.399
    label("BPSG urine amount proportional residual SD (fraction)") # Table S4: tvCMultStdevBPSGURINE = 0.399
    addSd_Aurine_bpsg <- 0.0062
    label("BPSG urine amount additive residual SD (umol/kg)") # Table S4: stdev3 (urine BPSG) = 0.0062 umol/kg
  })

  model({
    # 1. Individual parameters. BSV (exponential) is applied only to the
    #    seven parameters Gayrard 2019 retained (shrinkage < 30%, Table S6).
    vc <- exp(lvc + etalvc)
    vc_bpsg <- exp(lvc_bpsg + etalvc_bpsg)

    k_gut_lumen_liver <- exp(lk_gut_lumen_liver + etalk_gut_lumen_liver)
    k_gut_lumen_enterocyte <- exp(lk_gut_lumen_enterocyte)
    k_gut_lumen_feces <- exp(lk_gut_lumen_feces)
    k_enterocyte_central_bpsg <- exp(lk_enterocyte_central_bpsg)

    k_liver_central <- exp(lk_liver_central + etalk_liver_central)
    k_central_liver <- exp(lk_central_liver)
    k_liver_central_bpsg <- exp(lk_liver_central_bpsg + etalk_liver_central_bpsg)

    k_central_peripheral1 <- exp(lk_central_peripheral1)
    k_peripheral1_central <- exp(lk_peripheral1_central)

    k_central_bpsg_peripheral1_bpsg <- exp(lk_central_bpsg_peripheral1_bpsg)
    k_peripheral1_bpsg_central_bpsg <- exp(lk_peripheral1_bpsg_central_bpsg)

    k_central_urine <- exp(lk_central_urine + etalk_central_urine)
    k_central_bpsg_urine_bpsg <- exp(lk_central_bpsg_urine_bpsg + etalk_central_bpsg_urine_bpsg)

    # 2. ODE system (Gayrard 2019 Figure 1). Oral dose enters gut_lumen;
    #    IV BPS enters central; IV BPSG enters central_bpsg. Masses are per kg.
    d/dt(gut_lumen) <- -(k_gut_lumen_liver + k_gut_lumen_enterocyte + k_gut_lumen_feces) * gut_lumen
    d/dt(liver) <- k_gut_lumen_liver * gut_lumen + k_central_liver * central -
      (k_liver_central + k_liver_central_bpsg) * liver
    d/dt(enterocyte) <- k_gut_lumen_enterocyte * gut_lumen - k_enterocyte_central_bpsg * enterocyte
    d/dt(central) <- k_liver_central * liver + k_peripheral1_central * peripheral1 -
      (k_central_liver + k_central_peripheral1 + k_central_urine) * central
    d/dt(peripheral1) <- k_central_peripheral1 * central - k_peripheral1_central * peripheral1
    d/dt(central_bpsg) <- k_liver_central_bpsg * liver + k_enterocyte_central_bpsg * enterocyte +
      k_peripheral1_bpsg_central_bpsg * peripheral1_bpsg -
      (k_central_bpsg_peripheral1_bpsg + k_central_bpsg_urine_bpsg) * central_bpsg
    d/dt(peripheral1_bpsg) <- k_central_bpsg_peripheral1_bpsg * central_bpsg -
      k_peripheral1_bpsg_central_bpsg * peripheral1_bpsg
    d/dt(urine) <- k_central_urine * central
    d/dt(urine_bpsg) <- k_central_bpsg_urine_bpsg * central_bpsg

    # 3. Observations: plasma concentrations (amount/volume) and cumulative
    #    urinary amounts, each with a combined proportional + additive error.
    Cc <- central / vc
    Cc_bpsg <- central_bpsg / vc_bpsg
    Aurine <- urine
    Aurine_bpsg <- urine_bpsg

    Cc ~ add(addSd) + prop(propSd)
    Cc_bpsg ~ add(addSd_bpsg) + prop(propSd_bpsg)
    Aurine ~ add(addSd_Aurine) + prop(propSd_Aurine)
    Aurine_bpsg ~ add(addSd_Aurine_bpsg) + prop(propSd_Aurine_bpsg)
  })
}
