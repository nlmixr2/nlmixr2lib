Li_2025_fospropofol_beagle_30mgkg <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment pharmacokinetic model with a",
    "first-order blood-to-lung equilibration delay (Ke0lung) coupled via an",
    "effect compartment (Ke0) to a three-parameter full-inhibition sigmoid",
    "Emax model (Imax = E0) for bispectral index (BIS), linking intravenous",
    "fospropofol disodium (30 mg/kg, medium-dose DBM-fospro group) to",
    "exhaled propofol concentration (Cbreath, ppbv) and BIS in six",
    "ventilated male beagles (Li 2025, Supplemental Table S2 and Figure 5c).",
    "Doses are total mg of fospropofol disodium infused into central;",
    "apparent volumes (mg/ppbv) and clearances (mg/(min*ppbv)) map mg dose",
    "directly to exhaled-air ppbv without explicitly modeling",
    "prodrug-to-propofol conversion. CL2 is implemented as inter-compartmental",
    "clearance Q (Phoenix WinNonlin two-compartment clearance",
    "parameterization), although Figure 5a draws CL2 as an exit arrow from",
    "the peripheral compartment. Supplemental Table S2 lists Imax as NA for",
    "DBM-fospro, corresponding to Phoenix WinNonlin's three-parameter",
    "inhibitory sigmoid Emax model (Imax = E0, BIS -> 0 as Ce -> Inf),",
    "which reproduces Figure 5c closely. Deterministic typical-value model:",
    "parameters were estimated in Phoenix WinNonlin from mean profiles with",
    "no inter-individual variability and no residual-error magnitude",
    "reported. Companion dose-arm models are",
    "Li_2025_fospropofol_beagle_15mgkg (DBL-fospro) and",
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
    dose_range = "15 mg/kg (DBL-fospro), 30 mg/kg (DBM-fospro), and 60 mg/kg (DBH-fospro) IV infusion of fospropofol disodium (50 mg/mL) at 720 mL/h (600 mg/min) in a 3-way crossover with 7-day washout; this model carries the 30 mg/kg (DBM-fospro) fit",
    regions = "China (West China Hospital, Sichuan University, Chengdu)",
    notes = "Six male beagles (Table 1 reports baseline ALT, AST, CK-MB, CREA, LDH, TG, UREA, all within normal limits). Exhaled propofol (Ce-pro-f, ppbv) was measured online every 20 s by VUV-TOF MS at m/z 177.6 (LOD 0.04 ppbv, LLOQ 0.12 ppbv) and BIS was recorded every 20 s from infusion start until awakening (mean anesthesia duration 46.67 +/- 7.57 min in DBM-fospro)."
  )

  ini({
    # Two-compartment PK + blood-to-lung first-order equilibration delay
    # Supplemental Table S2, DBM-fospro group (30 mg/kg), Phoenix WinNonlin fit.
    lke0_lung <- log(0.22)
    label("Blood-to-lung equilibration rate constant Ke0lung (1/min)") # Supplemental Table S2, DBM-fospro: Ke0lung = 0.22 +/- 0.05 1/min (CV 22.76%)

    lvc <- log(11.97)
    label("Apparent central volume V1; source units mg/ppbv (mg/(1e-3 ppm))") # Supplemental Table S2, DBM-fospro: V1 = 11.97 +/- 2.68 mg/ppbv (CV 22.42%)

    lvp <- log(38.56)
    label("Apparent peripheral volume V2; source units mg/ppbv (mg/(1e-3 ppm))") # Supplemental Table S2, DBM-fospro: V2 = 38.56 +/- 11.59 mg/ppbv (CV 31.22%)

    lcl <- log(0.91)
    label("Central clearance CL1; source units mg/(min*ppbv) (mg/(min*1e-3 ppm))") # Supplemental Table S2, DBM-fospro: CL1 = 0.91 +/- 0.26 mg/(min*ppbv) (CV 14.70%)

    lq <- log(1.48)
    label("Inter-compartmental clearance CL2; source units mg/(min*ppbv) (mg/(min*1e-3 ppm))") # Supplemental Table S2, DBM-fospro: CL2 = 1.48 +/- 0.22 mg/(min*ppbv) (CV 14.70%)

    # Indirect-link effect compartment + three-parameter inhibitory sigmoid Emax PD
    # Supplemental Table S2, DBM-fospro group (30 mg/kg): Imax = NA (full inhibition,
    # Imax = E0, Phoenix WinNonlin Model 108), verified numerically against Figure 5c.
    lke0 <- log(0.11)
    label("Effect-compartment equilibration rate constant Ke0 (1/min)") # Supplemental Table S2, DBM-fospro: Ke0 = 0.11 +/- 0.02 1/min (CV 14.70%)

    lec50 <- log(38.74)
    label("Half-maximal inhibitory exhaled propofol concentration IC50; source units ppbv (1e-3 ppm)") # Supplemental Table S2, DBM-fospro: IC50 = 38.74 +/- 9.31 ppbv (CV 24.04%)

    hill <- 0.74
    label("Hill steepness coefficient gamma (unitless)") # Supplemental Table S2, DBM-fospro: gamma = 0.74 +/- 0.12 (CV 16.77%); natural scale in WinNonlin

    le0 <- log(80.00)
    label("Baseline bispectral index E0 (unitless)") # Supplemental Table S2, DBM-fospro: E0 = 80.00 +/- 2.02 (CV 2.52%)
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

    # 5. Indirect effect compartment driven by exhaled propofol concentration.
    #    Guard against tiny negative ODE undershoot before raising to hill = 0.74.
    d/dt(effect) <- ke0 * (Cbreath - effect)
    effect_pos <- max(effect, 0)

    # 6. Three-parameter full-inhibition sigmoid Emax model for BIS (Imax = E0;
    #    Supplemental Table S2 reports Imax = NA for DBM-fospro).
    BIS <- e0 * (1 - effect_pos^hill / (ec50^hill + effect_pos^hill))

    # No residual-error model: Phoenix WinNonlin naive-pooled fit; no residual SD reported.
  })
}
