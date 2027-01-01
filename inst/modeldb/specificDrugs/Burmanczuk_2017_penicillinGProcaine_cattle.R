Burmanczuk_2017_penicillinGProcaine_cattle <- function() {
  description <- paste(
    "Veterinary (cattle, dairy cow). Two-compartment intramammary",
    "pharmacokinetic model for penicillin G procaine (PEN) in lactating Polish",
    "Black-White dairy cows with clinical mastitis (SCC >= 400,000 cells/mL)",
    "after a single 200,000 IU (200 mg = 200,000 ug) intramammary dose",
    "(Albadry Plus) (Burmanczuk 2017). The central compartment represents milk",
    "in the teat canal and teat sinuses, and peripheral1 represents udder",
    "tissues. Each cow was fitted individually in Phoenix WinNonlin 6.4 to the",
    "biexponential two-compartment equation (Eq. 1) and Table 1 reports",
    "arithmetic means and SDs of the individual parameter estimates; the",
    "packaged typical values are the Table 1 means of V1 (vc), k10 (kel),",
    "k12, and k21. Table 1 also tabulates V2 (= V1 * k21/k12) and k20",
    "(= k10 * k21/k12), which are algebraically inconsistent with Eq. 1 as",
    "ODE terms (including k20 eliminates the terminal phase) and are omitted.",
    "Doses are supplied in ug (200,000 IU procaine penicillin G = 200 mg =",
    "200,000 ug at 1,000 IU/mg) and vc is in kg of milk, so Cc = central / vc",
    "is in ug/kg (= ng/g, matching Figure 1B and the EU MRL of 4 ug/kg). No",
    "population random effects or residual-error magnitude were estimated by",
    "the two-stage analysis, so no etas are carried and propSd is fixed at 0",
    "for typical-value simulation. Companion amoxicillin model:",
    "Burmanczuk_2017_amoxicillin_cattle.",
    sep = " "
  )
  reference <- paste(
    "Burmanczuk A, Grabowski T, Gbylik-Sikorska M, Gajda A, Kowalski C.",
    "Withdrawal of Amoxicillin and Penicillin G Procaine from Milk after",
    "Intramammary Administration in Dairy Cows with Mastitis.",
    "J Vet Res. 2017;61(1):37-43.",
    "doi:10.1515/jvetres-2017-0005. PMID: 29978053. PMCID: PMC5894414.",
    sep = " "
  )
  vignette <- "Burmanczuk_2017_amoxicillin_penicillinGProcaine_cattle"

  # Dose is administered in ug (200,000 IU procaine penicillin G = 200 mg =
  # 200,000 ug at 1,000 IU/mg potency) into the milk (central) compartment
  # whose distribution volume V1 is reported in kg of milk (Table 1).
  # central / vc therefore yields concentration in ug/kg (= ng/g), matching
  # Figure 1B (y-axis ng/g), the LC-MS/MS LOQ (2 ug/kg), the EU MRL
  # (4 ug/kg), and Table 1 (where the mu prefix in ug/kg was dropped in the
  # JATS XML typesetting).
  units <- list(time = "h", dosing = "ug", concentration = "ug/kg")

  compartmentData <- list(
    central = list(
      analyte = "penicillin G procaine",
      units = "ug",
      specimen = "milk",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "penicillin G procaine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cattle (Bos taurus, Polish Black-White lactating dairy cows)",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "4-10 years",
    weight_range = "approx. 650 kg each",
    sex_female_pct = 100,
    disease_state = paste(
      "Clinical mastitis during lactation (1.5 months post-calving to",
      "pre-drying period; somatic cell count >= 400,000 cells/mL verified",
      "with DRAMINSKI Mastitis Detector 4 x 4Q; average milk yield",
      "25-30 L/24 h)",
      sep = " "
    ),
    dose_range = paste(
      "Single 200,000 IU (200 mg = 200,000 ug; printed '200,000 IU/mg')",
      "intramammary dose of penicillin G procaine in 5 mL aqueous solution",
      "(Albadry Plus, Zoetis, Poland)",
      sep = " "
    ),
    regions = "Poland (dairy farms in Lublin Province)",
    notes = paste(
      "Study conducted March-September on 17 cows overall (n = 8 AMX;",
      "PEN group reported as n = 7 in Methods and plotted as 7 points per",
      "time point in Figure 1B, versus n = 9 in Abstract). Milk samples",
      "(10 mL) for PEN were collected at 2, 4, 6, 8, 10, 24, 36, 48, and 72 h",
      "(Table 1 tlast = 72.0 h and Figure 1B; Methods text transposes the",
      "60 h and 72 h schedules between AMX and PEN and misprints",
      "'intramuscular' for 'intramammary' in several prose sentences).",
      "Assayed by LC-MS/MS (LOD 1 ug/kg, LOQ 2 ug/kg, CCa 4 ug/kg, CCb",
      "6 ug/kg, recovery 93.2-95.5%, within-laboratory CV 9.2-15.8%).",
      "Individual cows were fitted in Phoenix WinNonlin 6.4.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition -- Burmanczuk 2017 Table 1, 'Penicillin G procaine' column
    # (arithmetic mean +/- SD of individual Phoenix WinNonlin 6.4
    # two-compartment fits). Using the four verbatim micro-constants (V1, k10,
    # k12, k21) in the standard two-compartment ODE reproduces Table 1 macro
    # rate constants kd = 0.857 1/h (0.8562 1/h) and kel = 0.061 1/h
    # (0.0609 1/h), terminal half-life 11.61 h (11.39 h), C(60h) 4.96 ug/kg
    # (4.73 ug/kg), C(69h) 2.87 ug/kg (2.73 ug/kg), and Clast at 72 h
    # 2.35 ug/kg (2.28 ug/kg). Table 1 CL (0.467) is the SHAM non-compartmental
    # Dose/AUC0-inf and Table 1 V2 (8.368 kg) and k20 (44.81 1/h) are post-hoc
    # ratios outside the fitted Eq. 1 biexponential model; see vignette
    # Assumptions.
    # ------------------------------------------------------------------------
    lvc <- log(0.212)
    label("Milk (central) compartment volume V1 (kg)") # Burmanczuk 2017 Table 1, PEN row 'V1' = 0.212 +/- 0.102 kg
    lkel <- log(0.854)
    label("Elimination rate constant from milk compartment k10 (1/h)") # Burmanczuk 2017 Table 1, PEN row 'k10' = 0.854 +/- 0.117 1/h
    lk12 <- log(0.002)
    label("Transfer rate constant from milk to udder tissue k12 (1/h)") # Burmanczuk 2017 Table 1, PEN row 'k12' = 0.002 +/- 0.001 1/h
    lk21 <- log(0.061)
    label("Transfer rate constant from udder tissue to milk k21 (1/h)") # Burmanczuk 2017 Table 1, PEN row 'k21' = 0.061 +/- 0.008 1/h

    # ------------------------------------------------------------------------
    # Residual error -- not published. Table 1 reports only arithmetic mean
    # and SD of per-cow estimates (no population OMEGA or SIGMA), so no etas
    # are carried and the proportional residual SD is held at zero.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error SD; not published (fraction)") # Burmanczuk 2017 reports no residual variance
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Standard two-compartment model matching Eq. 1 (Cp = A*exp(-kd*t) +
    # B*exp(-kel*t)): central = milk in teat canal and sinuses (receives
    # intramammary bolus dose), peripheral1 = udder tissues.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in ug divided by milk compartment volume in kg gives ug/kg (= ng/g).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
