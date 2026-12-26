Dean_2025_pfos_human <- function() {
  description <- paste(
    "Three-compartment (+ gut absorption) toxicokinetic model with saturable",
    "Michaelis-Menten renal tubular reabsorption for perfluorooctanesulfonic",
    "acid (PFOS) in adult humans aged >=20 years (Dean et al. 2025, Toxicol",
    "Sci; adapted from Wambaugh et al. 2013 and Andersen et al. 2006).",
    "Scaled from the cynomolgus monkey model (Dean_2025_pfos_cyno) using",
    "human body weight (70 kg) and cardiac output (12.5 L/h/kg^0.74), with",
    "Tmc optimized to match the human PFOS half-life of 3.4 years (Li et al.",
    "2018). Validated against NHANES 1999-2017 biomonitoring data and EPA",
    "PODHED estimates. Deterministic typical-value model (no IIV or residual",
    "error reported)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 1 (human, PFOS); ODE",
    "structure from Supplementary Section S1 (R/mrgsolve code) and Figure 1."
  )
  vignette <- "Dean_2025_pfas"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  paper_specific_compartments <- "filtrate"

  compartmentData <- list(
    depot       = list(analyte = "PFOS", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PFOS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PFOS", units = "mg", specimen = "tissue", verified = TRUE),
    filtrate    = list(analyte = "PFOS", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Human adult body weight (kg). Table 1 uses a reference human body",
        "weight of 70 kg (Loccisano et al. 2011). Scales central volume",
        "(Vc = VCC * WT), filtrate volume (Vfil = VfilC * WT), maximum",
        "reabsorption rate (Tm = Tmc * WT), and filtrate flow",
        "(Qfil = QfilC * QCC * WT^0.74)."
      ),
      source_name        = "BW"
    )
  )

  population <- list(
    species       = "human",
    n_subjects    = 0L,
    n_studies     = 0L,
    age_range     = "21-79 years (validation scope; model excludes gestation and lactation)",
    weight_median = "70 kg (Table 1 reference adult)",
    disease_state = "general US adult population (NHANES biomonitoring validation)",
    dose_range    = "environmental dietary/water intake; NHANES reverse-dosimetry peak 14.9 ng/kg/day (1990) to 0.24 ng/kg/day (2017); PODHED range 1.43e-6 to 4.43e-3 mg/kg/day (Table 2)",
    regions       = "United States (NHANES 1999-2000, 2003-2004, 2017-2018 validation)",
    notes         = paste(
      "No individual human kinetic profiles were fitted directly. Physiological",
      "scaling (BW = 70 kg, QCC = 12.5 L/h/kg^0.74) was applied to the",
      "cynomolgus monkey fit (Dean_2025_pfos_cyno) and Tmc was optimized to",
      "match the 3.4-year human elimination half-life (Li et al. 2018).",
      "Validated against adult NHANES 1999-2017 serum PFOS concentrations",
      "(MSLE = 0.07, Figure 3) and EPA 2024 PODHEDs (Table 2)."
    )
  )

  ini({
    # Human-calibrated chemical-specific parameter (Table 1 PFOS human)
    lvmax_reab <- log(1.07) ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 1, PFOS human 'Tmc' = 1.07 (optimized to T1/2 = 3.4 years, Li et al. 2018)

    # Chemical-specific parameters carried from cynomolgus monkey fit / literature (Table 1 PFOS)
    lvc      <- fixed(log(0.24))  ; label("Central volume of distribution per kg body weight, from nonhuman primate fit (L/kg)")  # Table 1, PFOS carried from nonhuman primate 'VCC' = 0.24
    lkm_reab <- fixed(log(0.004)) ; label("Renal tubular reabsorption Michaelis constant, from nonhuman primate fit (mg/L)")      # Table 1, PFOS human 'Kt' = 0.004 (carried from nonhuman primate)
    lfdepot  <- fixed(log(0.9))   ; label("Oral bioavailability from gut (fraction)")                                             # Table 1, PFOS human 'bioAv' = 0.9 (US EPA 2024a, 2024b)
    lka      <- fixed(log(132))   ; label("Absorption rate constant from gut to central compartment (1/h)")                       # Table 1, PFOS carried from nonhuman primate 'ka' = 132 (Wambaugh et al. 2013)
    lk12     <- fixed(log(3.3))   ; label("Transfer rate constant from central to deep compartment (1/h)")                        # Table 1, PFOS carried from nonhuman primate 'k12' = 3.3 (Andersen et al. 2006)
    lk21     <- fixed(log(3.4))   ; label("Transfer rate constant from deep to central compartment (1/h)")                        # Table 1, PFOS carried from nonhuman primate 'k21' = 3.4 (Andersen et al. 2006)
    fu       <- fixed(0.0045)     ; label("Free fraction of PFOS in serum (unitless)")                                            # Table 1, PFOS 'Free' = 4.50E-03 (Smeltz et al. 2023)

    # Human physiological parameter (Table 1 PFOS human)
    qc       <- fixed(12.5)       ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                                       # Table 1, PFOS human 'QCC' = 12.5 (Loccisano et al. 2011)
  })

  model({
    # 1. Fixed physiological fractions (Table 1 and Section S1)
    qfilc <- 0.15    # Table 1, 'QfilC' = 0.15 (Wambaugh et al. 2013)
    vfilc <- 4.0e-4  # Table 1, 'VfilC' = 4.00E-04 L/kg (Loccisano et al. 2011)

    # 2. Individual parameters scaled by body weight (Section S1 $MAIN)
    ka        <- exp(lka)
    k12       <- exp(lk12)
    k21       <- exp(lk21)
    vc        <- exp(lvc) * WT                  # L
    vt        <- (k12 / k21) * vc               # L
    qd        <- k12 * vc                       # L/h
    vfil      <- vfilc * WT                     # L
    vmax_reab <- exp(lvmax_reab) * WT           # mg/h
    km_reab   <- exp(lkm_reab)                  # mg/L
    qfil      <- qfilc * qc * WT^0.74           # L/h

    # 3. Amount-based ODE system (exact algebraic equivalent of Section S1 $ODE
    #    where central = vc * CPrim, peripheral1 = vt * CDeep, filtrate = vfil * Cfil)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <- ka * depot -
                         qd * fu * (central / vc) -
                         qfil * fu * (central / vc) +
                         vmax_reab * (filtrate / vfil) / (km_reab + filtrate / vfil) +
                         qd * (peripheral1 / vt)
    d/dt(peripheral1) <- qd * fu * (central / vc) - qd * (peripheral1 / vt)
    d/dt(filtrate)    <- qfil * fu * (central / vc) -
                         vmax_reab * (filtrate / vfil) / (km_reab + filtrate / vfil) -
                         qfil * (filtrate / vfil)

    # 4. Bioavailability (Section S1 $MAIN: F_AGut = bioAv)
    f(depot) <- exp(lfdepot)

    # 5. Observations (mg/L; Section S1 $TABLE)
    Cc        <- central / vc
    Cfiltrate <- filtrate / vfil
  })
}
