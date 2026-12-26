Dean_2025_pfoa_human <- function() {
  description <- paste(
    "Three-compartment (+ gut absorption) toxicokinetic model with saturable",
    "Michaelis-Menten renal tubular reabsorption for perfluorooctanoic acid",
    "(PFOA) in adult humans aged >=20 years (Dean et al. 2025, Toxicol Sci;",
    "adapted from Wambaugh et al. 2013 and Andersen et al. 2006). Scaled",
    "from the cynomolgus monkey model (Dean_2025_pfoa_cyno) using human",
    "body weight (70 kg), cardiac output (12.5 L/h/kg^0.74), oral",
    "bioavailability 0.9, Kt = 0.008 mg/L (refitted to monkeys at bioAv =",
    "0.9, Table 1 footnote b), and Tmc optimized to match the human PFOA",
    "half-life of 2.7 years (Li et al. 2018). Validated against NHANES",
    "1999-2017 biomonitoring data and EPA PODHED estimates. Deterministic",
    "typical-value model (no IIV or residual error reported)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 1 (human, PFOA) and footnote",
    "b; ODE structure from Supplementary Section S1 (R/mrgsolve code) and",
    "Figure 1."
  )
  vignette <- "Dean_2025_pfas"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  paper_specific_compartments <- "filtrate"

  compartmentData <- list(
    depot       = list(analyte = "PFOA", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PFOA", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PFOA", units = "mg", specimen = "tissue", verified = TRUE),
    filtrate    = list(analyte = "PFOA", units = "mg", specimen = "urine", verified = TRUE)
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
    dose_range    = "environmental dietary/water intake; NHANES reverse-dosimetry 0.45 ng/kg/day (1990), 1.1 ng/kg/day (1998), 0.13 ng/kg/day (2017); PODHED range 4.15e-7 to 2.10e-2 mg/kg/day (Table 2)",
    regions       = "United States (NHANES 1999-2000, 2003-2004, 2017-2018 validation)",
    notes         = paste(
      "No individual human kinetic profiles were fitted directly. Physiological",
      "scaling (BW = 70 kg, QCC = 12.5 L/h/kg^0.74) was applied to the",
      "cynomolgus monkey fit (Dean_2025_pfoa_cyno) with bioAv set to 0.9 and",
      "Kt set to 0.008 mg/L (refitted in monkeys at 90% bioavailability, Table",
      "1 footnote b), and Tmc was optimized to match the 2.7-year human",
      "elimination half-life (Li et al. 2018). Validated against adult NHANES",
      "1999-2017 serum PFOA concentrations (MSLE = 0.03, Figure 4) and EPA",
      "2024 PODHEDs (Table 2)."
    )
  )

  ini({
    # Human-calibrated chemical-specific parameter (Table 1 PFOA human)
    lvmax_reab <- log(0.54) ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 1, PFOA human 'Tmc' = 0.54 (optimized to T1/2 = 2.7 years, Li et al. 2018)

    # Chemical-specific parameters carried from cynomolgus monkey fit / literature (Table 1 PFOA)
    lvc      <- fixed(log(0.23))  ; label("Central volume of distribution per kg body weight, from nonhuman primate fit (L/kg)")  # Table 1, PFOA carried from nonhuman primate 'VCC' = 0.23
    lkm_reab <- fixed(log(0.008)) ; label("Renal tubular reabsorption Michaelis constant, from nonhuman primate refit (mg/L)")    # Table 1 & footnote b, PFOA human 'Kt' = 0.008 (nonhuman primate refit at bioAv = 0.9)
    lfdepot  <- fixed(log(0.9))   ; label("Oral bioavailability from gut (fraction)")                                             # Table 1, PFOA human 'bioAv' = 0.9 (US EPA 2024a, 2024b)
    lka      <- fixed(log(230))   ; label("Absorption rate constant from gut to central compartment (1/h)")                       # Table 1, PFOA carried from nonhuman primate 'ka' = 230 (Wambaugh et al. 2013)
    lk12     <- fixed(log(3.3))   ; label("Transfer rate constant from central to deep compartment (1/h)")                        # Table 1, PFOA carried from nonhuman primate 'k12' = 3.3 (Andersen et al. 2006)
    lk21     <- fixed(log(3.4))   ; label("Transfer rate constant from deep to central compartment (1/h)")                        # Table 1, PFOA carried from nonhuman primate 'k21' = 3.4 (Andersen et al. 2006)
    fu       <- fixed(0.0012)     ; label("Free fraction of PFOA in serum (unitless)")                                            # Table 1, PFOA 'Free' = 1.20E-3 (Smeltz et al. 2023)

    # Human physiological parameter (Table 1 PFOA human)
    qc       <- fixed(12.5)       ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                                       # Table 1, PFOA human 'QCC' = 12.5 (Loccisano et al. 2011)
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
