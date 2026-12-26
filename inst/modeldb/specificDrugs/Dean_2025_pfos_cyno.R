Dean_2025_pfos_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Three-compartment (+ gut absorption)",
    "toxicokinetic model with saturable Michaelis-Menten renal tubular",
    "reabsorption for perfluorooctanesulfonic acid (PFOS) in cynomolgus",
    "monkeys (Dean et al. 2025, Toxicol Sci; adapted from Wambaugh et al.",
    "2013 and Andersen et al. 2006). Fitted via MCMC to repeated oral and",
    "single IV monkey datasets (Seacat et al. 2002; Chang et al. 2012).",
    "Deterministic typical-value model (no IIV or residual error reported;",
    "parameter uncertainty reported as MCMC 95% credible intervals)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 1 (nonhuman primate, PFOS);",
    "ODE structure from Supplementary Section S1 (R/mrgsolve code) and",
    "Figure 1."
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
        "Animal body weight (kg). Table 1 reports an average BW of 5 kg across",
        "the cynomolgus monkey PFOS datasets (footnote a notes the authors'",
        "fitting code used individual or group mean weights from Seacat et al.",
        "2002 and Chang et al. 2012). Scales central volume (Vc = VCC * WT),",
        "filtrate volume (Vfil = VfilC * WT), maximum reabsorption rate",
        "(Tm = Tmc * WT), and filtrate flow (Qfil = QfilC * QCC * WT^0.74)."
      ),
      source_name        = "BW"
    )
  )

  population <- list(
    species       = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects    = NA_integer_,
    n_studies     = 2L,
    weight_median = "5 kg (average across specimens, Table 1)",
    disease_state = "healthy cynomolgus monkeys",
    dose_range    = "0.03, 0.15, and 0.75 mg/kg/day daily oral for 26 weeks (Seacat et al. 2002); 2 mg/kg single IV bolus (Chang et al. 2012; n = 6 monkeys in Figure S2)",
    notes         = paste(
      "Fitted to raw PFOS oral and IV cynomolgus monkey data obtained from",
      "3M (Seacat et al. 2002; Chang et al. 2012; Chang 2020a, 2020b). Total",
      "animal count across both studies is not tabulated in Dean et al.",
      "(2025); Figure S2 shows 6 individual monkeys in the IV study. Model",
      "achieved MSLE = 0.07 with 98% of predictions within a factor of 2 of",
      "observed serum levels (Results, Animal models; Figure 2a)."
    )
  )

  ini({
    # Estimated chemical-specific parameters (MCMC mean, Table 1 PFOS nonhuman primate)
    lvc        <- log(0.24)  ; label("Central volume of distribution per kg body weight (L/kg)")             # Table 1, PFOS nonhuman primate 'VCC' = 0.24 (95% CI 0.24, 0.25)
    lvmax_reab <- log(2.5)   ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 1, PFOS nonhuman primate 'Tmc' = 2.5 (95% CI 2.31, 2.80)
    lkm_reab   <- log(0.004) ; label("Renal tubular reabsorption Michaelis constant (mg/L)")                 # Table 1, PFOS nonhuman primate 'Kt' = 0.004 (95% CI 0.003, 0.004)

    # Literature-sourced / assumed chemical-specific parameters (Table 1 PFOS nonhuman primate)
    lfdepot <- fixed(log(0.9))  ; label("Oral bioavailability from gut (fraction)")                         # Table 1, PFOS nonhuman primate 'bioAv' = 0.9 (US EPA 2024a)
    lka     <- fixed(log(132))  ; label("Absorption rate constant from gut to central compartment (1/h)")   # Table 1, PFOS nonhuman primate 'ka' = 132 (Wambaugh et al. 2013)
    lk12    <- fixed(log(3.3))  ; label("Transfer rate constant from central to deep compartment (1/h)")    # Table 1, PFOS nonhuman primate 'k12' = 3.3 (Andersen et al. 2006)
    lk21    <- fixed(log(3.4))  ; label("Transfer rate constant from deep to central compartment (1/h)")    # Table 1, PFOS nonhuman primate 'k21' = 3.4 (Andersen et al. 2006)
    fu      <- fixed(0.0045)    ; label("Free fraction of PFOS in serum (unitless)")                        # Table 1, PFOS nonhuman primate 'Free' = 4.50E-03 (Smeltz et al. 2023)

    # Physiological parameter (Table 1 PFOS nonhuman primate)
    qc      <- fixed(19.8)      ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                   # Table 1, PFOS nonhuman primate 'QCC' = 19.8 (Wambaugh et al. 2013)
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
