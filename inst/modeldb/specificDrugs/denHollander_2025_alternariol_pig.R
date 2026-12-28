denHollander_2025_alternariol_pig <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous toxicokinetic model for",
    "alternariol (AOH) in clinically healthy 4-week-old piglets (Seghers",
    "Hybrid, n = 6, single 2 mg/kg b.w. IV bolus in a two-way IV/PO",
    "crossover; den Hollander 2025). Jugular plasma profiles after IV dosing",
    "were fitted individually per piglet in Phoenix 8.1 and summarised as",
    "arithmetic mean +/- SD (Table 2); oral data were analysed",
    "non-compartmentally only (F = 15%). Clearance and distribution volumes",
    "are expressed per kg body weight (L/h/kg, L/kg), so dosing is in ug/kg",
    "(2 mg/kg = 2000 ug/kg) and central/vc returns plasma concentration in",
    "ng/mL (= ug/L). Central volume Vc = 2.2146 L/kg is derived from",
    "Dose / C0 (2000 / 903.1) and peripheral volume Vp = 2.7554 L/kg from",
    "Vd(ss) - Vc (4.97 - 2.2146). Intercompartmental clearance Q was not",
    "reported in the article or supplement; Q = 3.60 L/h/kg was recovered",
    "by the maintainers by fitting the two-compartment IV bolus curve to the",
    "digitised Figure 2a mean jugular profile over 0.083-2.0 h (all >= 6.3",
    "ng/mL, well above the 1.0 ng/mL LOQ; excluding the LOQ-approaching",
    "3-4 h tail) with CL, Vc and Vp anchored to Table 2. No between-animal",
    "random-effects or residual-error model was estimated; propSd is fixed",
    "at 0. Companion AME model:",
    "modellib('denHollander_2025_alternariolMonomethylEther_pig').",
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
      analyte = "alternariol",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "alternariol",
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
      "six piglets (3 male, 3 female) received single 2 mg/kg AOH IV and PO",
      "in a two-way crossover (72 h washout), fasted 12 h pre-dose to 4 h",
      "post-dose. Jugular plasma (n = 6) and portal plasma (3 females) were",
      "sampled at 0, 5, 15, 30, 60, 90, 120 min and 3, 4, 6, 8, 12, 24, 36,",
      "48 h and assayed by UPLC-MS/MS (plasma LOQ 1.0 ng/mL, LOD 0.02 ng/mL,",
      "Table S1). Commercial feed contained 139.0 ug/kg DON and 18.3 ug/kg",
      "ZEN (below EC guidance levels; no AOH/AME detected, LOD 2.0 ug/kg).",
      "Oral AOH data were analysed non-compartmentally only (AUC0-inf",
      "19.1 +/- 17.7 ng*h/mL, F 15 +/- 13%, Cmax 4.02 +/- 4.06 ng/mL,",
      "tmax 2.2 +/- 2.5 h). Urinary fraction excreted unchanged after IV",
      "dosing was fe = 3.79 +/- 1.44% (n = 3 males). Companion AME trial",
      "modelled in denHollander_2025_alternariolMonomethylEther_pig.",
      sep = " "
    )
  )

  ini({
    # Two-compartment intravenous disposition for alternariol (AOH).
    # Table 2 reports arithmetic means +/- SD of individual Phoenix 8.1 fits
    # across n = 6 piglets (2 mg/kg = 2000 ug/kg IV bolus):
    #   CL = 12.9 +/- 4.83 L/(h*kg), Vd (Vss) = 4.97 +/- 3.30 L/kg,
    #   C0 = 903.1 +/- 515.7 ng/mL, ke = 5.07 +/- 2.19 1/h,
    #   t1/2el = 0.16 +/- 0.06 h, NCA AUC0-inf = 125.6 +/- 8.3 ng*h/mL.
    # Central and peripheral volumes derived from Table 2 means:
    #   vc = Dose / C0 = 2000 / 903.1 = 2.2146 L/kg
    #   vp = Vd(ss) - vc = 4.97 - 2.2146 = 2.7554 L/kg
    # Intercompartmental clearance Q is not reported in the paper or supplement;
    # Q = 3.60 L/(h*kg) was recovered by log-scale nonlinear least squares on
    # the digitised Figure 2a mean jugular IV curve over 0.083-2.0 h (6 points,
    # 521.6 down to 6.31 ng/mL, all >= 6x LOQ; excluding the LOQ-approaching
    # 3-4 h tail) with CL, vc and vp anchored to Table 2.
    lcl <- log(12.9); label("Total body clearance (L/h/kg)")  # Table 2, AOH IV row 'CL' = 12.9 +/- 4.83 L/(h*kg)
    lvc <- log(2.2146); label("Central volume of distribution, derived as Dose/C0 (L/kg)")  # Derived from Table 2 AOH IV: 2000 ug/kg / C0 903.1 ng/mL = 2.2146 L/kg
    lvp <- log(2.7554); label("Peripheral volume of distribution, derived as Vd - Vc (L/kg)")  # Derived from Table 2 AOH IV: Vd(ss) 4.97 - Vc 2.2146 = 2.7554 L/kg
    # maintainer-recovered from Figure 2a (digitised IV jugularis mean profile,
    # 0.083-2.0 h, log-scale fit; CL, Vc, Vp anchored to Table 2)
    lq <- log(3.60); label("Intercompartmental clearance; figure-derived (L/h/kg)")  # Maintainer-recovered from Fig 2a IV jugularis mean profile (0.083-2.0 h)

    # Residual error: Phoenix 8.1 individual fits reported as mean +/- SD only;
    # no residual error structure or magnitude was published.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)")  # Not reported in den Hollander 2025
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # State in ug/kg and vc in L/kg give central / vc in ug/L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
