Bermejo_2020_ibuprofen <- function() {
  description <- paste(
    "Mechanistic oral absorption model (InVivo_GISPlus, Phoenix WinNonlin 8)",
    "for an 800 mg immediate-release ibuprofen tablet in fasted healthy",
    "adults. Solid drug empties from the stomach first-order until the first",
    "post-dose migrating-motor-complex phase III contraction (time",
    "T_MMC_PHASE3), after which the emptying rate is multiplied by 100. In",
    "the duodenum and jejunum solid drug dissolves at a rate proportional to",
    "the remaining solid amount and to the pH-dependent solubility",
    "S = S0 * (1 + 10^(pH - pKa)), driven by the time-varying luminal pH",
    "(PH_DUODENUM, PH_JEJUNUM); undissolved particles transit duodenum ->",
    "jejunum -> distal gut, and dissolved drug is absorbed first-order into a",
    "one-compartment plasma disposition. Outputs are the dissolved duodenal",
    "and jejunal concentrations and the plasma concentration.",
    "Average-subject parameter set (Table 3)."
  )
  reference <- paste(
    "Bermejo M, Hens B, Dickens J, Mudie D, Paixao P, Tsume Y, Shedden K,",
    "Amidon GL (2020). A Mechanistic Physiologically-Based Biopharmaceutics",
    "Modeling (PBBM) Approach to Assess the In Vivo Performance of an Orally",
    "Administered Drug Product: From IVIVC to IVIVP. Pharmaceutics 12(1):74.",
    "doi:10.3390/pharmaceutics12010074.",
    "Model equations: Supplemental Information (InVivo_GISPlus, Equations",
    "1-13), Zenodo record 3562430. Plasma disposition and study data:",
    "Bermejo M, Paixao P, Hens B, et al. (2018). The Impact of",
    "Gastrointestinal Motility and Luminal pH on the Oral Absorption of",
    "Ibuprofen in Humans - Part 1: Fasted State Conditions. Mol Pharm",
    "15(12):5454-5467. doi:10.1021/acs.molpharmaceut.8b00515."
  )
  vignette <- "Bermejo_2020_ibuprofen"
  dosing <- "stomach_undissolved"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Each luminal segment carries a solid (undissolved) and, in the
  # intestine, a dissolved pool; no canonical GI compartment resolves the
  # two. Naming follows Zhang_2022_dexketoprofen_pbpk.
  paper_specific_compartments <- c(
    "stomach_undissolved",
    "duodenum_undissolved",
    "jejunum_undissolved",
    "duodenum_dissolved",
    "jejunum_dissolved"
  )
  paper_specific_parameters <- c(
    "lkdiss_sink",
    "sol_int"
  )

  compartmentData <- list(
    stomach_undissolved = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    duodenum_undissolved = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    jejunum_undissolved = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    duodenum_dissolved = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    jejunum_dissolved = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    PH_DUODENUM = list(
      description = "Duodenal luminal pH (measured in the aspirate at each sampling time)",
      units = "pH units",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Sets the duodenal solubility",
        "S0 * (1 + 10^(PH_DUODENUM - pKa)) (Supplement Eq 12). The study",
        "measured it at 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6 and",
        "7 h. Each value is measured in fluid aspirated at its sampling",
        "time and so describes the interval leading up to it; the",
        "validation vignette solves with covsInterpolation = 'nocb'."
      ),
      source_name = "pHduod_ti"
    ),
    PH_JEJUNUM = list(
      description = "Jejunal luminal pH (measured in the aspirate at each sampling time)",
      units = "pH units",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Sets the jejunal solubility",
        "S0 * (1 + 10^(PH_JEJUNUM - pKa)) (Supplement Eq 13). Same sampling",
        "grid as PH_DUODENUM."
      ),
      source_name = "pHjeju_ti"
    ),
    T_MMC_PHASE3 = list(
      description = "Time from dose to the first post-dose migrating-motor-complex phase III contraction",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject, from antroduodenal manometry. Gastric emptying",
        "switches from Kempt to 100 * Kempt at this time (Supplement Eqs",
        "2-3). Cohort mean 2.04 h (Methods 2.3.1)."
      ),
      source_name = "TMMC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "18-55 years (eligibility)",
    sex_female_pct = 100 * 4 / 13,
    disease_state = "Healthy volunteers, fasted.",
    dose_range = "Single oral 800 mg ibuprofen immediate-release tablet with 250 mL water.",
    regions = "United States (University of Michigan).",
    notes = paste(
      "13 volunteers (9 men, 4 women; Bermejo 2018 Part 1), 7 of whom took",
      "part twice, giving 20 fasted study visits with a multi-lumen GI tube",
      "aspirating stomach, duodenum and jejunum at 0-7 h and plasma sampling",
      "to 28 h. Not a population fit: the model was fitted separately to",
      "each visit (Table 3) and to the average profiles ('Average Subject'",
      "row of Table 3, the values packaged here). Per-visit kel and V3 were",
      "fixed to the non-compartmental estimates; the average-subject values",
      "used here are the cohort means of those estimates (Bermejo 2018",
      "Table 1)."
    )
  )

  ini({
    # Gastric emptying and intestinal transit (Table 3, 'Average Subject' row)
    lkst <- log(0.45); label("First-order gastric emptying rate constant of solid drug before the phase III contraction, Kempt (1/h)") # Table 3 Average Subject KEMPT 0.45 1/h
    lkt_duodenum <- log(0.47); label("Transit rate constant of solid drug from duodenum to jejunum, K_TD (1/h)") # Table 3 Average Subject K_TD 0.47 1/h
    lkt_jejunum <- log(0.079); label("Transit rate constant of solid drug from jejunum to distal segments, K_TJ (1/h)") # Table 3 Average Subject K_TJ 7.9e-2 1/h

    # pH-dependent dissolution (Supplement Eqs 4-7, 12-13)
    lkdiss_sink <- log(9.34e-4); label("Intestinal dissolution rate constant, K_Diss (mL/(ug*h))") # Table 3 Average Subject K_Diss 9.34e-4 mL/(ug*h)
    sol_int <- fixed(68); label("Intrinsic (un-ionised) solubility of ibuprofen, Cs0 (ug/mL)") # Supplement text below Eq 11: 'intrinsic solubility value Cs0 (68 ug/mL)'
    pka <- fixed(4.54); label("Acidic pKa of ibuprofen (unitless)") # Table 1 'pKa (acidic) 4.54' (ADMET Predictor 9.0); the WinNonlin pKa is not printed separately

    # Luminal fluid volumes (Table 3, 'Average Subject' row)
    lv_duodenum <- log(136.53); label("Average duodenal fluid volume, V1 (mL)") # Table 3 Average Subject V1 136.53 mL
    lv_jejunum <- log(56.89); label("Average jejunal fluid volume, V2 (mL)") # Table 3 Average Subject V2 56.89 mL

    # Absorption and plasma disposition (fixed, Methods 2.2)
    lka <- fixed(log(12)); label("First-order absorption rate constant of dissolved drug, Ka (1/h)") # Methods 2.2 'absorption rate coefficient was fixed to a high value of 12 h-1'
    lkel <- fixed(log(0.25)); label("Plasma elimination rate constant, Kel (1/h)") # Methods 2.2 Kel fixed to NCA value; average subject = Bermejo 2018 Table 1 mean terminal slope 0.25 1/h
    lvc <- fixed(log(14.4)); label("Plasma distribution volume, V3 (L)") # Methods 2.2 V3 fixed to NCA value; average subject = Bermejo 2018 Table 1 mean Vz/F 14.4 L

    # No residual-error model is reported: the models were fitted to
    # individual and mean profiles by least squares in WinNonlin.
    propSd <- fixed(0); label("Proportional residual error on plasma concentration, not reported (fraction)")
    propSd_Cduodenum <- fixed(0); label("Proportional residual error on duodenal concentration, not reported (fraction)")
    propSd_Cjejunum <- fixed(0); label("Proportional residual error on jejunal concentration, not reported (fraction)")
  })

  model({
    kst <- exp(lkst)
    kt_duodenum <- exp(lkt_duodenum)
    kt_jejunum <- exp(lkt_jejunum)
    kdiss_sink <- exp(lkdiss_sink)
    v_duodenum <- exp(lv_duodenum)
    v_jejunum <- exp(lv_jejunum)
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # Supplement Eqs 2-3: the phase III 'house-keeper' wave empties the
    # remaining stomach content 100 times faster.
    kst_eff <- kst
    if (t >= T_MMC_PHASE3) {
      kst_eff <- 100 * kst
    }

    # Supplement Eqs 12-13: Cs0 * (1 + 10^-pKa / 10^-pH) for a weak acid
    sol_duodenum <- sol_int * (1 + 10^(PH_DUODENUM - pka))
    sol_jejunum <- sol_int * (1 + 10^(PH_JEJUNUM - pka))

    # K_Diss (mL/(ug*h)) times solubility (ug/mL) is a first-order rate (1/h)
    diss_duodenum <- kdiss_sink * sol_duodenum * duodenum_undissolved
    diss_jejunum <- kdiss_sink * sol_jejunum * jejunum_undissolved

    # Supplement Eqs 1, 4-8. No dissolution or absorption in the stomach.
    d/dt(stomach_undissolved) <- -kst_eff * stomach_undissolved
    d/dt(duodenum_undissolved) <- kst_eff * stomach_undissolved - diss_duodenum - kt_duodenum * duodenum_undissolved
    d/dt(jejunum_undissolved) <- kt_duodenum * duodenum_undissolved - diss_jejunum - kt_jejunum * jejunum_undissolved
    d/dt(duodenum_dissolved) <- diss_duodenum - ka * duodenum_dissolved
    d/dt(jejunum_dissolved) <- diss_jejunum - ka * jejunum_dissolved
    d/dt(central) <- ka * duodenum_dissolved + ka * jejunum_dissolved - kel * central

    # Supplement Eqs 9-11. Amounts in mg; luminal volumes in mL (x 1000 ->
    # ug/mL); V3 in L (mg/L = ug/mL).
    Cduodenum <- 1000 * duodenum_dissolved / v_duodenum
    Cjejunum <- 1000 * jejunum_dissolved / v_jejunum
    Cc <- central / vc

    Cc ~ prop(propSd)
    Cduodenum ~ prop(propSd_Cduodenum)
    Cjejunum ~ prop(propSd_Cjejunum)
  })
}
