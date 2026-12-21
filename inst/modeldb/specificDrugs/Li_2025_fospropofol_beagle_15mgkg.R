Li_2025_fospropofol_beagle_15mgkg <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment pharmacokinetic model with a",
    "first-order blood-to-lung equilibration delay (Ke0lung) coupled via an",
    "effect compartment (Ke0) to a four-parameter inhibitory sigmoid Emax",
    "model for bispectral index (BIS), linking intravenous fospropofol",
    "disodium (15 mg/kg, low-dose DBL-fospro group) to exhaled propofol",
    "concentration (Cbreath, ppbv) and BIS in six ventilated male beagles",
    "(Li 2025, Supplemental Table S2 and Figure 5b). Doses are total mg of",
    "fospropofol disodium infused into central; apparent volumes (mg/ppbv)",
    "and clearances (mg/(min*ppbv)) map mg dose directly to exhaled-air ppbv",
    "without explicitly modeling prodrug-to-propofol conversion. CL2 is",
    "implemented as inter-compartmental clearance Q (Phoenix WinNonlin",
    "two-compartment clearance parameterization), although Figure 5a draws",
    "CL2 as an exit arrow from the peripheral compartment. Deterministic",
    "typical-value model: parameters were estimated in Phoenix WinNonlin",
    "from mean profiles with no inter-individual variability and no",
    "residual-error magnitude reported. Note: the printed DBL-fospro PK",
    "estimates in Supplemental Table S2 are kept verbatim; they over-predict",
    "Table S1 Cmax and Figure 5b peak Cbreath by ~46-83% at typical beagle",
    "weights (10-14 kg) and differ from the SD/CV% ratios printed beside",
    "them (see the vignette Assumptions and deviations). Companion dose-arm",
    "models are Li_2025_fospropofol_beagle_30mgkg (DBM-fospro) and",
    "Li_2025_fospropofol_beagle_60mgkg (DBH-fospro)."
  )
  reference <- paste(
    "Li X, Chang P, Liu X, Kang Y, Zhao Z, Duan Y, Zhang W.",
    "Developing a PK-PD model for propofol in exhaled air and the BIS",
    "following fospropofol disodium in beagles.",
    "BMC Vet Res. 2025;21:124.",
    "doi:10.1186/s12917-025-04570-w.",
    "PMID: 40022117. PMCID: PMC11869703.",
    sep = " "
  )
  vignette <- "Li_2025_fospropofol_beagle"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ppbv (exhaled propofol, Cbreath); unitless (BIS)"
  )

  compartmentData <- list(
    central = list(analyte = "propofol", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "propofol", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "propofol", units = "ppbv", specimen = "not applicable", verified = TRUE),
    effect = list(analyte = "propofol", units = "ppbv", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "1-1.5 years",
    weight_range = "10-14 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male beagles under mechanical ventilation following Zoletil 50 (5 mg/kg IV) induction",
    dose_range = "15 mg/kg (DBL-fospro), 30 mg/kg (DBM-fospro), and 60 mg/kg (DBH-fospro) IV infusion of fospropofol disodium (50 mg/mL) at 720 mL/h (600 mg/min) in a 3-way crossover with 7-day washout; this model carries the 15 mg/kg (DBL-fospro) fit",
    regions = "China (West China Hospital, Sichuan University, Chengdu)",
    notes = "Six male beagles (Table 1 reports baseline ALT, AST, CK-MB, CREA, LDH, TG, UREA, all within normal limits). Exhaled propofol (Ce-pro-f, ppbv) was measured online every 20 s by VUV-TOF MS at m/z 177.6 (LOD 0.04 ppbv, LLOQ 0.12 ppbv) and BIS was recorded every 20 s from infusion start until awakening (mean anesthesia duration 26.67 +/- 7.55 min in DBL-fospro)."
  )

  ini({
    # Two-compartment PK + blood-to-lung first-order equilibration delay
    # Supplemental Table S2, DBL-fospro group (15 mg/kg), Phoenix WinNonlin fit.
    # Units of V1/V2 are mg/ppbv and CL1/CL2 are mg/(min*ppbv), written with
    # 1e-3 ppm (= ppbv) in the label unit slot to satisfy the unit grammar.
    lke0_lung <- log(0.21)
    label("Blood-to-lung equilibration rate constant Ke0lung (1/min)") # Supplemental Table S2, DBL-fospro: Ke0lung = 0.21 +/- 0.02 1/min (CV 7.67%)

    lvc <- log(14.49)
    label("Apparent central volume V1; source units mg/ppbv (mg/(1e-3 ppm))") # Supplemental Table S2, DBL-fospro: V1 = 14.49 +/- 1.47 mg/ppbv (CV 4.94%)

    lvp <- log(28.22)
    label("Apparent peripheral volume V2; source units mg/ppbv (mg/(1e-3 ppm))") # Supplemental Table S2, DBL-fospro: V2 = 28.22 +/- 7.73 mg/ppbv (CV 12.17%)

    lcl <- log(1.11)
    label("Central clearance CL1; source units mg/(min*ppbv) (mg/(min*1e-3 ppm))") # Supplemental Table S2, DBL-fospro: CL1 = 1.11 +/- 0.04 mg/(min*ppbv) (CV 2.37%)

    lq <- log(0.73)
    label("Inter-compartmental clearance CL2; source units mg/(min*ppbv) (mg/(min*1e-3 ppm))") # Supplemental Table S2, DBL-fospro: CL2 = 0.73 +/- 0.16 mg/(min*ppbv) (CV 9.22%)

    # Indirect-link effect compartment + four-parameter inhibitory sigmoid Emax PD
    # Supplemental Table S2, DBL-fospro group (15 mg/kg); Methods inhibitory sigmoid Emax equation.
    lke0 <- log(1.31)
    label("Effect-compartment equilibration rate constant Ke0 (1/min)") # Supplemental Table S2, DBL-fospro: Ke0 = 1.31 +/- 0.33 1/min (CV 24.88%)

    lec50 <- log(1.10)
    label("Half-maximal inhibitory exhaled propofol concentration IC50; source units ppbv (1e-3 ppm)") # Supplemental Table S2, DBL-fospro: IC50 = 1.10 +/- 0.06 ppbv (CV 5.75%)

    hill <- 7.96
    label("Hill steepness coefficient gamma (unitless)") # Supplemental Table S2, DBL-fospro: gamma = 7.96 +/- 1.71 (CV 21.41%); natural scale in WinNonlin

    le0 <- log(86.30)
    label("Baseline bispectral index E0 (unitless)") # Supplemental Table S2, DBL-fospro: E0 = 86.30 +/- 1.36 (CV 1.58%)

    limax <- log(17.14)
    label("Maximum inhibiting BIS effect Imax (unitless)") # Supplemental Table S2, DBL-fospro: Imax = 17.14 +/- 1.39 (CV 8.10%)
  })

  model({
    # 1. Structural PK and PD parameters (deterministic; no IIV reported)
    ke0_lung <- exp(lke0_lung)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    ke0 <- exp(lke0)
    ec50 <- exp(lec50)
    e0 <- exp(le0)
    imax <- exp(limax)

    # 2. Micro-constants (Phoenix WinNonlin 2-compartment clearance parameterization)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment PK ODEs (central amount in mg; virtual central conc in ppbv)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # 4. First-order blood-to-lung equilibration delay (Kreuer 2014 time-delay form;
    #    Li 2025 Discussion and Figure 5a). Lung state is exhaled propofol Ce-pro-f (ppbv).
    d/dt(lung) <- ke0_lung * (Cc - lung)
    Cbreath <- lung

    # 5. Indirect effect compartment driven by exhaled propofol concentration
    #    (Li 2025 Methods and Results: 'BIS values exhibited an even greater delay
    #    relative to Ce-pro-f. To account for this, an indirect connection model was
    #    applied'). Guard against tiny negative ODE undershoot before fractional powers.
    d/dt(effect) <- ke0 * (Cbreath - effect)
    effect_pos <- max(effect, 0)

    # 6. Four-parameter inhibitory sigmoid Emax model for BIS (Methods Eq. 2)
    BIS <- e0 - imax * effect_pos^hill / (ec50^hill + effect_pos^hill)

    # No residual-error model: Phoenix WinNonlin naive-pooled fit; no residual SD reported.
  })
}
