denHollander_2025_alternariolMonomethylEther_pig <- function() {
  description <- paste(
    "Preclinical (pig). One-compartment intravenous toxicokinetic model for",
    "alternariol monomethyl ether (AME) in clinically healthy 4-week-old",
    "piglets (Seghers Hybrid, n = 6, single 2 mg/kg b.w. IV bolus in a",
    "two-way IV/PO crossover; den Hollander 2025). Jugular plasma profiles",
    "after IV dosing were fitted individually per piglet in Phoenix 8.1 and",
    "summarised as arithmetic mean +/- SD (Table 2: CL = 16.8 L/h/kg,",
    "Vd = 5.15 L/kg); oral data were analysed non-compartmentally only",
    "(F = 9%). Clearance and distribution volume are expressed per kg body",
    "weight (L/h/kg, L/kg), so dosing is in ug/kg (2 mg/kg = 2000 ug/kg)",
    "and central/vc returns plasma concentration in ng/mL (= ug/L). No",
    "between-animal random-effects or residual-error model was estimated;",
    "propSd is fixed at 0. Companion AOH model:",
    "modellib('denHollander_2025_alternariol_pig').",
    sep = " "
  )
  reference <- paste(
    "den Hollander D, De Baere S, Holvoet C, Devreese M, Antonissen G,",
    "Martens A, Demeyere K, Audenaert K, Meyer E, Croubels S.",
    "Absolute oral bioavailability, quantitative toxicokinetics and",
    "metabolite profiling of alternariol and alternariol monomethyl ether",
    "in pigs. Arch Toxicol. 2025;99(7):2801-2817.",
    "doi:10.1007/s00204-025-04050-y.",
    sep = " "
  )
  vignette <- "denHollander_2025_alternariol_ame_pig"

  # Table 2 reports CL in L/(h*kg), Vd in L/kg, and C0 in ng/mL (= ug/L).
  # Dosing in ug/kg (2 mg/kg = 2000 ug/kg) gives central / vc directly in
  # ug/L = ng/mL with no unit conversion factor.
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "alternariol monomethyl ether",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "pig (Seghers Hybrid piglet)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "4 weeks at arrival (5-day acclimatization, catheter surgery, dosing 2 days post-surgery)",
    weight_range = "Mean +/- SD 7.3 +/- 1.4 kg at arrival across all 16 piglets (8 per trial; 6 active + 2 spare)",
    sex_female_pct = 50,
    disease_state = "Clinically healthy 4-week-old piglets",
    dose_range = "Single 2 mg/kg b.w. (2000 ug/kg) IV bolus via central venous catheter (two-way IV/PO crossover, 72 h washout)",
    regions = "Belgium (Ghent University; Seghers Hybrid piglets from RA-SE Genetics, Lokeren)",
    co_medication = "Ceftiofur (Excenel flow) and meloxicam (Metacam) daily for 2 days post-surgery prior to mycotoxin administration",
    notes = paste(
      "Methods ('Animal experiments', 'Toxicokinetic modeling') and Table 2:",
      "six piglets (3 male, 3 female) received single 2 mg/kg AME IV and PO",
      "in a two-way crossover (72 h washout), fasted 12 h pre-dose to 4 h",
      "post-dose. Jugular plasma (n = 6) and portal plasma (3 females) were",
      "sampled at 0, 5, 15, 30, 60, 90, 120 min and 3, 4, 6, 8, 12, 24, 36,",
      "48 h and assayed by UPLC-MS/MS (plasma LOQ 1.0 ng/mL, LOD 0.01 ng/mL,",
      "Table S1). Commercial feed for the AME trial contained 80.8 ug/kg DON",
      "(below EC guidance level; no AOH/AME detected, LOD 2.0 ug/kg).",
      "Oral AME data were analysed non-compartmentally only (AUC0-inf",
      "9.43 +/- 7.34 ng*h/mL, F 9 +/- 11%, Cmax 2.83 +/- 2.85 ng/mL,",
      "tmax 1.1 +/- 1.2 h). Urinary fraction excreted unchanged after IV",
      "dosing was fe = 9.74 +/- 6.24% (n = 3 males), with ~15.8% relative",
      "O-demethylation to AOH observed in urine. Companion AOH trial",
      "modelled in denHollander_2025_alternariol_pig.",
      sep = " "
    )
  )

  ini({
    # One-compartment intravenous disposition for alternariol monomethyl
    # ether (AME). Table 2 reports arithmetic means +/- SD of individual
    # Phoenix 8.1 fits across n = 6 piglets (2 mg/kg = 2000 ug/kg IV bolus):
    #   CL = 16.8 +/- 7.05 L/(h*kg), Vd = 5.15 +/- 2.71 L/kg,
    #   C0 = 487.8 +/- 266.9 ng/mL, ke = 3.61 +/- 1.31 1/h,
    #   t1/2el = 0.21 +/- 0.08 h, NCA AUC0-inf = 132.8 +/- 44.3 ng*h/mL.
    # Ratio-of-means check: CL / Vd = 3.262 1/h (t1/2 = 0.212 h vs 0.21 h),
    # Dose / Vd = 388.3 ng/mL (vs mean C0 487.8), Dose / CL = 119.0 ng*h/mL
    # (vs mean NCA AUC0-inf 132.8).
    lcl <- log(16.8); label("Total body clearance (L/h/kg)")  # Table 2, AME IV row 'CL' = 16.8 +/- 7.05 L/(h*kg)
    lvc <- log(5.15); label("Volume of distribution (L/kg)")  # Table 2, AME IV row 'Vd' = 5.15 +/- 2.71 L/kg

    # Residual error: Phoenix 8.1 individual fits reported as mean +/- SD only;
    # no residual error structure or magnitude was published.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)")  # Not reported in den Hollander 2025
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # State in ug/kg and vc in L/kg give central / vc in ug/L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
