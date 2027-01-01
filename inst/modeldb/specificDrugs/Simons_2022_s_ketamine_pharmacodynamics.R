Simons_2022_s_ketamine_pharmacodynamics <- function() {
  description <- paste(
    "Effect-compartment sigmoid-Emax PK-PD model of four pharmacodynamic",
    "endpoints after a sublingual or buccal S-ketamine oral thin film (50 or",
    "100 mg) in healthy adult volunteers (Simons 2022, Part 2): electrical",
    "pain numerical rating score (NRS, 0-10), heat pain NRS (0-10), pressure",
    "pain threshold (N) and Bowdle drug-high visual analog score (VAS,",
    "0-10 cm). The three noxious endpoints use an inhibitory sigmoid Emax",
    "(NRS0 * (1 + (Ce/C50)^gamma)^-1 for the two NRS assays, and",
    "P0 * (1 + (Ce/C50)^gamma) for the pressure threshold); drug high uses a",
    "stimulatory sigmoid Emax (Emax * Ce^gamma / (C50^gamma + Ce^gamma),",
    "Emax fixed at 10 cm). The S-ketamine plasma concentration driving every",
    "endpoint is the oral-mucosal route of the Simons_2022_s_ketamine Part 1",
    "population PK model (three-compartment disposition fed by a zero-order",
    "mucosal input of duration D1 drained first order by KA1, bioavailability",
    "F1 = 26.3%); the swallowed route and the S-norketamine /",
    "S-hydroxynorketamine chains of Part 1 are omitted because they never",
    "reach the systemic S-ketamine pool and the final model found no",
    "metabolite contribution to any endpoint. Electrical pain and drug high",
    "have an effect compartment (equilibration half-lives t1/2ke0 3.4 and",
    "5.4 min); heat and pressure pain were instantaneous (t1/2ke0 not",
    "different from zero) and are driven directly by plasma. Inter-occasion",
    "variability is on the three baselines (set OCC = 1 or 2 per visit); the",
    "mucosal-absorption inter-occasion terms are carried from Part 1. The",
    "single film dose record goes into `depot` with rate = -2; S-ketamine",
    "concentrations are in nmol/mL."
  )
  reference <- paste(
    "Simons P, Olofsen E, van Velzen M, van Lemmen M, Mooren R, Niesters M,",
    "van der Schrier R, Dahan A, Martini C.",
    "S-Ketamine Oral Thin Film-Part 2: Population Pharmacodynamics of",
    "S-ketamine, S-norketamine and S-hydroxynorketamine.",
    "Front Pain Res. 2022;3:946487. doi:10.3389/fpain.2022.946487.",
    "S-ketamine plasma PK (oral-mucosal route) adapted from Simons 2022 Part 1",
    "(Front Pain Res 2022;3:946486, doi:10.3389/fpain.2022.946486);",
    "see modellib('Simons_2022_s_ketamine').",
    sep = " "
  )
  vignette <- "Simons_2022_s_ketamine_pharmacodynamics"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "nmol/mL",
    elecpainnrs = "NRS (0-10)",
    heatpainnrs = "NRS (0-10)",
    pressurepain = "N",
    drughighvas = "VAS (0-10 cm)"
  )
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight (kg).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of the S-ketamine plasma PK, referenced to 70 kg, carried from Simons 2022 Part 1 (standard fixed exponents 0.75 on clearances, 1 on volumes; Part 1 did not print them).",
      source_name = "WT"
    ),
    OCC = list(
      description = "Study occasion (visit) index for inter-occasion variability: 1 or 2.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Simons 2022 is a two-visit crossover (one 50 mg film visit, one 100 mg film visit, in random order, at least 7 days apart); the occasion is the visit, not the dose. Inter-occasion variability is applied to the three PD baselines (Part 2 Table 1) and to the mucosal F1, D1 and KA1 (carried from Part 1). Set OCC = 1 or 2 per visit; a value outside 1-2 switches every IOV term off.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "S-ketamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "S-ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "S-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "S-ketamine", units = "mg", specimen = "tissue", verified = TRUE),
    effect1 = list(analyte = "S-ketamine", units = "nmol/mL", specimen = "not applicable", verified = TRUE),
    effect2 = list(analyte = "S-ketamine", units = "nmol/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "19-32 years",
    age_mean = "24 years",
    weight_range = "53-93 kg",
    weight_mean = "73 kg",
    bmi_mean = "23 kg/m^2 (range 19-27)",
    sex_female_pct = 50,
    disease_state = "Healthy volunteers.",
    dose_range = "S-ketamine oral thin film 50 mg (one film) and 100 mg (two films) on separate visits in random order, placed sublingually (n = 15) or buccally (n = 5) and held for 10 min without swallowing.",
    regions = "Netherlands (Leiden University Medical Center).",
    n_observations = "Electrical, heat and pressure pain at t = 0, 10, 20, 30, 40, 60, 80, 100, 120, 150, 180, 240, 300 and 360 min after film placement; the Bowdle drug-high VAS at 30-min intervals to 360 min, on each visit.",
    notes = "Demographics from Simons 2022 Part 2 Results (equal sex split 10/10). 19 of 20 subjects completed both visits. Sublingual and buccal placement were pooled because no PD difference was observed. Electrical pain was a 20 Hz transcutaneous current train, heat pain a contact-heat probe, each titrated to an NRS of 8 at baseline; pressure pain was an algometer threshold in N; drug high was the Bowdle-questionnaire 'drug high' factor on a 0-10 cm VAS."
  )

  ini({
    # --- S-ketamine plasma PK: oral-mucosal route of Simons 2022 Part 1 Table 4 ---
    lfdepot <- log(0.263); label("Oral-mucosal bioavailability of the film dose, F1 (fraction)") # Part 1 Table 4: F1 = 26.3%, SEE 1.2
    ld1 <- log(13.1); label("Duration of zero-order mucosal input, D1 (min)") # Part 1 Table 4: D1 = 13.1 min, SEE 1.0
    lka <- log(0.04); label("Mucosal absorption rate constant, KA1 (1/min)") # Part 1 Table 4: KA1 = 0.04 1/min, SEE 0.002
    lvc <- log(11.6); label("S-ketamine central volume VK1 at 70 kg (L)") # Part 1 Table 4: VK1 = 11.6 L, SEE 0.9
    lvp <- log(39.0); label("S-ketamine first peripheral volume VK2 at 70 kg (L)") # Part 1 Table 4: VK2 = 39.0 L, SEE 2.9
    lvp2 <- log(174); label("S-ketamine second peripheral volume VK3 at 70 kg (L)") # Part 1 Table 4: VK3 = 174 L, SEE 11
    lcl <- log(1.48); label("S-ketamine clearance into metabolism CLK1 at 70 kg (L/min)") # Part 1 Table 4: CLK1 = 1.48 L/min, SEE 0.06
    lq <- log(2.43); label("S-ketamine intercompartmental clearance CLK2 at 70 kg (L/min)") # Part 1 Table 4: CLK2 = 2.43 L/min, SEE 0.24
    lq2 <- log(1.21); label("S-ketamine intercompartmental clearance CLK3 at 70 kg (L/min)") # Part 1 Table 4: CLK3 = 1.21 L/min, SEE 0.08
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of (WT/70) on all clearances (unitless)") # Part 1: not printed; standard allometric value (vignette Assumptions)
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of (WT/70) on all volumes (unitless)") # Part 1: not printed; standard allometric value (vignette Assumptions)

    # --- Electrical pain NRS, Part 2 Table 1 (inhibitory sigmoid Emax, effect compartment) ---
    lrbase_elec <- log(7.2); label("Baseline electrical-pain NRS, NRS0 (unitless)") # Part 2 Table 1 electrical pain: Baseline NRS = 7.2, SEE 0.2
    lec50_elec <- log(1.3); label("Electrical-pain effect-site S-ketamine C50 (nmol/mL)") # Part 2 Table 1 electrical pain: C50 = 1.3, SEE 0.2
    lke0_elec <- log(log(2) / 3.4); label("Electrical-pain effect-compartment rate constant, ke0 = ln(2)/t1/2ke0 (1/min)") # Part 2 Table 1 electrical pain: t1/2ke0 = 3.4 min, SEE 0.4
    hill_elec <- fixed(1); label("Electrical-pain sigmoidicity coefficient gamma (unitless)") # Part 2 Table 1 electrical pain: gamma = 1 (FIX)
    addSd_elecpainnrs <- 0.75; label("Additive residual SD on electrical-pain NRS (unitless)") # Part 2 Table 1 electrical pain: sigma = 0.75, SEE 0.07 (an SD; header reads 'sigma' not 'sigma^2')

    # --- Heat pain NRS, Part 2 Table 1 (inhibitory sigmoid Emax, instantaneous) ---
    lrbase_heat <- log(7.9); label("Baseline heat-pain NRS, NRS0 (unitless)") # Part 2 Table 1 heat pain: Baseline NRS = 7.9, SEE 0.2
    lec50_heat <- log(1.2); label("Heat-pain S-ketamine C50 (nmol/mL)") # Part 2 Table 1 heat pain: C50 = 1.2, SEE 0.32
    hill_heat <- fixed(1); label("Heat-pain sigmoidicity coefficient gamma (unitless)") # Part 2 Table 1 heat pain: gamma = 1 (FIX)
    addSd_heatpainnrs <- 0.66; label("Additive residual SD on heat-pain NRS (unitless)") # Part 2 Table 1 heat pain: sigma = 0.66, SEE 0.08 (an SD)

    # --- Pressure pain threshold, Part 2 Table 1 (threshold-amplifying sigmoid Emax, instantaneous) ---
    lrbase_pres <- log(56); label("Baseline pressure-pain threshold, P0 (N)") # Part 2 Table 1 pressure pain: Baseline = 56 N, SEE 5
    lec50_pres <- log(1.7); label("Pressure-pain S-ketamine C50 (nmol/mL)") # Part 2 Table 1 pressure pain: C50 = 1.7, SEE 0.29
    hill_pres <- fixed(1); label("Pressure-pain sigmoidicity coefficient gamma (unitless)") # Part 2 Table 1 pressure pain: gamma = 1 (FIX)
    addSd_pressurepain <- 9.26; label("Additive residual SD on pressure-pain threshold (N)") # Part 2 Table 1 pressure pain: sigma = 9.26 N, SEE 1.18 (an SD)

    # --- Drug-high VAS, Part 2 Table 1 (stimulatory sigmoid Emax, effect compartment) ---
    lemax_high <- fixed(log(10)); label("Maximal drug-high effect on the 0-10 cm VAS, Emax (cm)") # Part 2 Methods: Emax = maximum possible drug high = 10 cm (fixed)
    lec50_high <- log(0.31); label("Drug-high effect-site S-ketamine C50 (nmol/mL)") # Part 2 Table 1 drug high: C50 = 0.31, SEE 0.03
    lke0_high <- log(log(2) / 5.4); label("Drug-high effect-compartment rate constant, ke0 = ln(2)/t1/2ke0 (1/min)") # Part 2 Table 1 drug high: t1/2ke0 = 5.4 min, SEE 0.2
    hill_high <- 2.8; label("Drug-high sigmoidicity coefficient gamma (unitless)") # Part 2 Table 1 drug high: gamma = 2.8, SEE 0.3
    addSd_drughighvas <- 0.89; label("Additive residual SD on the drug-high VAS (cm)") # Part 2 Table 1 drug high: sigma = 0.89, SEE 0.10 (an SD)

    # --- S-ketamine PK inter-subject variability, omega^2 (Part 1 Table 4) ---
    etalvc ~ 0.057 # Part 1 Table 4 VK1 omega^2 = 0.057, SEE 0.019
    etalcl ~ 0.029 # Part 1 Table 4 CLK1 omega^2 = 0.029, SEE 0.012
    etalq2 ~ 0.026 # Part 1 Table 4 CLK3 omega^2 = 0.026, SEE 0.014

    # --- Pharmacodynamic inter-subject variability, omega^2 (Part 2 Table 1) ---
    etalec50_elec ~ 1.01 # Part 2 Table 1 electrical pain C50 omega^2 = 1.01, SEE 0.32
    etalke0_elec ~ 1.13 # Part 2 Table 1 electrical pain t1/2ke0 omega^2 = 1.13, SEE 0.81
    etalec50_heat ~ 0.57 # Part 2 Table 1 heat pain C50 omega^2 = 0.57, SEE 0.27
    etahill_heat ~ 0.57 # Part 2 Table 1 heat pain gamma omega^2 = 0.57, SEE 0.31 (typical gamma fixed to 1, IIV estimated)
    etalrbase_pres ~ 0.09 # Part 2 Table 1 pressure pain Baseline omega^2 = 0.09, SEE 0.03
    etalec50_pres ~ 0.27 # Part 2 Table 1 pressure pain C50 omega^2 = 0.27, SEE 0.11
    etalec50_high ~ 0.16 # Part 2 Table 1 drug high C50 omega^2 = 0.16, SEE 0.08
    etalke0_high ~ 1.1 # Part 2 Table 1 drug high t1/2ke0 omega^2 = 1.1, SEE 0.69
    etahill_high ~ 0.15 # Part 2 Table 1 drug high gamma omega^2 = 0.15, SEE 0.05

    # --- Inter-occasion variability, nu^2, two occasions ---
    etaiov_fdepot_1 ~ 0.060 # Part 1 Table 4 F1 nu^2 = 0.060, SEE 0.019
    etaiov_fdepot_2 ~ fixed(0.060) # same variance on occasion 2
    etaiov_d1_1 ~ 0.154 # Part 1 Table 4 D1 nu^2 = 0.154, SEE 0.033
    etaiov_d1_2 ~ fixed(0.154) # same variance on occasion 2
    etaiov_ka_1 ~ 0.062 # Part 1 Table 4 KA1 nu^2 = 0.062, SEE 0.014
    etaiov_ka_2 ~ fixed(0.062) # same variance on occasion 2
    etaiov_rbase_elec_1 ~ 0.025 # Part 2 Table 1 electrical pain Baseline nu^2 = 0.025, SEE 0.010
    etaiov_rbase_elec_2 ~ fixed(0.025) # same variance on occasion 2
    etaiov_rbase_heat_1 ~ 0.011 # Part 2 Table 1 heat pain Baseline nu^2 = 0.011, SEE 0.006
    etaiov_rbase_heat_2 ~ fixed(0.011) # same variance on occasion 2
    etaiov_rbase_pres_1 ~ 0.03 # Part 2 Table 1 pressure pain Baseline nu^2 = 0.03, SEE 0.01
    etaiov_rbase_pres_2 ~ fixed(0.03) # same variance on occasion 2
  })

  model({
    # S-ketamine free-base molecular weight (g/mol); central is carried in mg,
    # so 1000 * mg/L / (g/mol) = umol/L = nmol/mL.
    mw_ketamine <- 237.73

    # Occasion indicators for inter-occasion variability
    oc1 <- OCC == 1
    oc2 <- OCC == 2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_d1 <- oc1 * etaiov_d1_1 + oc2 * etaiov_d1_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_rbase_elec <- oc1 * etaiov_rbase_elec_1 + oc2 * etaiov_rbase_elec_2
    iov_rbase_heat <- oc1 * etaiov_rbase_heat_1 + oc2 * etaiov_rbase_heat_2
    iov_rbase_pres <- oc1 * etaiov_rbase_pres_1 + oc2 * etaiov_rbase_pres_2

    # Allometric multipliers (reference 70 kg)
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v <- (WT / 70)^cov_wt_vc_vp

    # S-ketamine plasma PK (oral-mucosal route only)
    fdepot <- exp(lfdepot + iov_fdepot)
    d1 <- exp(ld1 + iov_d1)
    ka <- exp(lka + iov_ka)
    vc <- exp(lvc + etalvc) * wt_v
    vp <- exp(lvp) * wt_v
    vp2 <- exp(lvp2) * wt_v
    cl <- exp(lcl + etalcl) * wt_cl
    q <- exp(lq) * wt_cl
    q2 <- exp(lq2 + etalq2) * wt_cl

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Pharmacodynamic individual parameters
    ke0_elec <- exp(lke0_elec + etalke0_elec)
    ke0_high <- exp(lke0_high + etalke0_high)
    rbase_elec <- exp(lrbase_elec + iov_rbase_elec)
    rbase_heat <- exp(lrbase_heat + iov_rbase_heat)
    rbase_pres <- exp(lrbase_pres + etalrbase_pres + iov_rbase_pres)
    ec50_elec <- exp(lec50_elec + etalec50_elec)
    ec50_heat <- exp(lec50_heat + etalec50_heat)
    ec50_pres <- exp(lec50_pres + etalec50_pres)
    ec50_high <- exp(lec50_high + etalec50_high)
    emax_high <- exp(lemax_high)
    # Typical gamma fixed to 1 for heat pain; log-normal IIV estimated on it.
    hill_heat_i <- hill_heat * exp(etahill_heat)
    hill_high_i <- hill_high * exp(etahill_high)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- fdepot
    dur(depot) <- d1

    # S-ketamine plasma concentration (nmol/mL)
    Cc <- 1000 * central / vc / mw_ketamine

    # Effect-site S-ketamine concentrations (nmol/mL); hysteresis via ke0.
    # Electrical pain and drug high had an effect compartment; heat and
    # pressure pain were instantaneous (effect site = plasma).
    d/dt(effect1) <- ke0_elec * (Cc - effect1)
    d/dt(effect2) <- ke0_high * (Cc - effect2)

    # Inhibitory sigmoid Emax: NRS0 * (1 + (Ce/C50)^gamma)^-1 (Part 2 Methods)
    elecpainnrs <- rbase_elec * (1 + (effect1 / ec50_elec)^hill_elec)^(-1)
    heatpainnrs <- rbase_heat * (1 + (Cc / ec50_heat)^hill_heat_i)^(-1)
    # Pressure threshold: P0 * (1 + (Ce/C50)^gamma) (Part 2 Methods)
    pressurepain <- rbase_pres * (1 + (Cc / ec50_pres)^hill_pres)
    # Stimulatory sigmoid Emax (Part 2 Methods)
    drughighvas <- emax_high * (effect2^hill_high_i) / (ec50_high^hill_high_i + effect2^hill_high_i)

    elecpainnrs ~ add(addSd_elecpainnrs)
    heatpainnrs ~ add(addSd_heatpainnrs)
    pressurepain ~ add(addSd_pressurepain)
    drughighvas ~ add(addSd_drughighvas)
  })
}
