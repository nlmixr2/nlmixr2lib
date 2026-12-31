Ernest_2022_bamlanivimab_etesevimab <- function() {
  description <- paste(
    "Joint population PK, SARS-CoV-2 viral-dynamic, and longitudinal",
    "ordered-categorical symptom model for bamlanivimab monotherapy and",
    "bamlanivimab plus etesevimab combination therapy in outpatients with",
    "mild-to-moderate COVID-19 (BLAZE-1 phase II trial, Ernest 2022). Each",
    "antibody follows an independent two-compartment linear PK model with",
    "body-weight allometry (70 kg reference, carried fixed from Chigutsa 2021).",
    "Free virus, uninfected target cells, and productively infected cells",
    "follow a target-cell-limited model (time 0 at symptom onset) where both",
    "antibodies increase viral clearance via additive Hill (gamma = 4) Emax",
    "terms with etesevimab EC50 fixed to 3 times bamlanivimab EC50 (fixed",
    "viral-dynamic estimates from the published NONMEM code). Eight daily",
    "self-rated COVID-19 symptoms (body aches and pain, chills, cough,",
    "fatigue, feeling feverish, headache, shortness of breath, and sore",
    "throat; 0 = none to 3 = severe) are modelled simultaneously via",
    "cumulative-logit proportional/partial-proportional-odds equations driven",
    "by baseline viral load (centered at 64 x 10^6 copies/mL), time or",
    "log(1 + time) since symptom onset, and reduction in log10 viral load",
    "from baseline.",
    sep = " "
  )
  reference <- paste(
    "Ernest CS II, Chien JY, Patel DR, Chigutsa E.",
    "PK/PD modeling links accelerated resolution of COVID-19-related clinical",
    "symptoms to SARS-CoV-2 viral load reduction in patients following",
    "treatment with Bamlanivimab alone or Bamlanivimab and Etesevimab",
    "together.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(6):721-730.",
    "doi:10.1002/psp4.12784.",
    "Symptom parameters are Table 1; fixed viral-dynamic parameters and",
    "structure are from the Supplementary NONMEM code.",
    "PK structure and parameters are carried from Chigutsa et al. (2021)",
    "Clin Pharmacol Ther. 2021;110(5):1302-1310 (doi:10.1002/cpt.2420,",
    "Table S2); see modellib('Chigutsa_2021_bamlanivimab_etesevimab').",
    sep = " "
  )
  vignette <- "Ernest_2022_bamlanivimab_etesevimab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = paste(
      "ug/mL (= mg/L) for the serum antibody concentrations Cc",
      "(bamlanivimab) and Cc_ete (etesevimab); log10 viral load for",
      "log10_viral_load"
    ),
    outcome = paste(
      "ordered categorical self-rated daily symptom severity score",
      "(0 = none/absent, 1 = mild, 2 = moderate, 3 = severe; rxode2",
      "category = score + 1) across 8 COVID-19 symptoms"
    )
  )
  dosing <- c("central", "central_ete")

  compartmentData <- list(
    central = list(
      analyte = "bamlanivimab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bamlanivimab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_ete = list(
      analyte = "etesevimab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_ete = list(
      analyte = "etesevimab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus (measured by RT-PCR on nasopharyngeal swabs)",
      units = "1e6 copies/mL (log10(virus * 1e6) is the modelled log10 viral load)",
      specimen = "not applicable",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected target cells (ACE2-expressing type II pneumocytes)",
      units = "1e6 cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected target cells",
      units = "1e6 cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power on the PK parameters of both antibodies with a",
        "70 kg reference carried from Chigutsa 2021 (Supplementary Table S2",
        "footnotes a and b): CL and Q scale as (WT/70)^0.81, V1 and V2 as",
        "(WT/70)^1. Ernest 2022 used individual post hoc PK parameters as",
        "data inputs; the Chigutsa 2021 PK equations are reproduced inline",
        "so the full dosing-to-symptom cascade is self-contained."
      ),
      source_name = "WTE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 571L,
    n_studies = 1L,
    disease_state = paste(
      "Outpatients with mild-to-moderate COVID-19 (BLAZE-1 phase II,",
      "NCT04427501) randomized within 3 days of the first positive",
      "SARS-CoV-2 test sample collection."
    ),
    dose_range = paste(
      "Single IV dose: placebo (N = 152), bamlanivimab 700 mg (N = 101),",
      "2800 mg (N = 107), or 7000 mg (N = 100), or combination 2800 mg",
      "bamlanivimab + 2800 mg etesevimab (N = 111)."
    ),
    n_observations = "120,862 daily symptom scores across 8 symptoms from 571 participants (Table S1).",
    notes = paste(
      "Baseline demographics (age, weight, sex, race) are not tabulated in",
      "Ernest 2022; the BLAZE-1 phase II cohort is a subset of the BLAZE-1",
      "and BLAZE-4 population summarised in Chigutsa 2021 Table S1 (median",
      "age 50 years, range 12-94; median weight 87.8 kg, range 41.4-220;",
      "52.4% female). Eight prospectively selected daily symptoms (past 24 h):",
      "body aches and pain (BAP), chills (Chill), cough, fatigue, feeling",
      "feverish (FFEV), headache (HA), shortness of breath (SOB), and sore",
      "throat (STHRT)."
    )
  )

  ini({
    # ---- Bamlanivimab PK (upstream, Chigutsa 2021 Table S2; post hoc in Ernest 2022) ----
    lcl <- fixed(log(0.231)); label("Bamlanivimab clearance CL at 70 kg, from Chigutsa 2021 (L/day)")                 # Upstream Chigutsa 2021 Table S2: CL = 0.231 L/d
    lvc <- fixed(log(2.68));  label("Bamlanivimab central volume V1 at 70 kg, from Chigutsa 2021 (L)")                # Upstream Chigutsa 2021 Table S2: V1 = 2.68 L
    lq  <- fixed(log(0.281)); label("Bamlanivimab intercompartmental clearance Q at 70 kg, from Chigutsa 2021 (L/day)") # Upstream Chigutsa 2021 Table S2: Q = 0.281 L/d
    lvp <- fixed(log(2.68));  label("Bamlanivimab peripheral volume V2 at 70 kg, from Chigutsa 2021 (L)")             # Upstream Chigutsa 2021 Table S2: V2 = 2.68 L
    cov_wt_cl_q  <- fixed(0.81); label("Allometric exponent of body weight on bamlanivimab CL and Q, from Chigutsa 2021 (unitless)")   # Upstream Chigutsa 2021 Table S2 footnote a: 0.81
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight on bamlanivimab V1 and V2, from Chigutsa 2021 (unitless)") # Upstream Chigutsa 2021 Table S2 footnote b: 1.00

    # ---- Etesevimab PK (upstream, Chigutsa 2021 Table S2; post hoc in Ernest 2022) ----
    lcl_ete <- fixed(log(0.111)); label("Etesevimab clearance CL at 70 kg, from Chigutsa 2021 (L/day)")                 # Upstream Chigutsa 2021 Table S2: CL = 0.111 L/d
    lvc_ete <- fixed(log(2.45));  label("Etesevimab central volume V1 at 70 kg, from Chigutsa 2021 (L)")                # Upstream Chigutsa 2021 Table S2: V1 = 2.45 L
    lq_ete  <- fixed(log(0.308)); label("Etesevimab intercompartmental clearance Q at 70 kg, from Chigutsa 2021 (L/day)") # Upstream Chigutsa 2021 Table S2: Q = 0.308 L/d
    lvp_ete <- fixed(log(2.18));  label("Etesevimab peripheral volume V2 at 70 kg, from Chigutsa 2021 (L)")             # Upstream Chigutsa 2021 Table S2: V2 = 2.18 L
    cov_wt_cl_q_ete  <- fixed(0.81); label("Allometric exponent of body weight on etesevimab CL and Q, from Chigutsa 2021 (unitless)")   # Upstream Chigutsa 2021 Table S2 footnote a: 0.81
    cov_wt_vc_vp_ete <- fixed(1);    label("Allometric exponent of body weight on etesevimab V1 and V2, from Chigutsa 2021 (unitless)") # Upstream Chigutsa 2021 Table S2 footnote b: 1.00

    # ---- Viral dynamics (Ernest 2022 Supplement 1 NONMEM code, $THETA 1-9 and $PK) ----
    ltarget0 <- fixed(log(400));       label("Uninfected target-cell pool at symptom onset (1e6 cells)")                          # Supplement 1 NONMEM code: THETA(1) = 400 FIX
    lvirus0  <- fixed(log(86.693));    label("Viral load at symptom onset, BASEVL (1e6 copies/mL)")                               # Supplement 1 NONMEM code: THETA(2) = 86.693 FIX
    lkinfect    <- fixed(log(3.63194e-7)); label("Infection rate constant beta ((1e6*copies/mL)^-1*day^-1)")                         # Supplement 1 NONMEM code: THETA(3) = 3.63194E-07 FIX
    lprod_virus       <- fixed(log(0.103235));  label("Virus production rate PV (day^-1)")                                                 # Supplement 1 NONMEM code: THETA(4) = 0.103235 FIX
    lkel_virus       <- fixed(log(1.50492));   label("Virus elimination rate CV (day^-1)")                                                # Supplement 1 NONMEM code: THETA(5) = 1.50492 FIX
    lkdeath_infected   <- fixed(log(0.254381));  label("Death rate of infected cells DI (day^-1)")                                          # Supplement 1 NONMEM code: THETA(6) = 0.254381 FIX
    lemax    <- fixed(log(0.683367));  label("Maximum antibody-driven increase in virus elimination rate Emax (day^-1)")          # Supplement 1 NONMEM code: THETA(8) = 0.683367 FIX
    lec50    <- fixed(log(0.459295));  label("Bamlanivimab EC50 on virus elimination (ug/mL)")                                    # Supplement 1 NONMEM code: THETA(9) = 0.459295 FIX
    hill     <- fixed(4);              label("Hill coefficient of antibody-driven viral elimination (unitless)")                  # Supplement 1 NONMEM code $PK: HILL = 4
    ec50_ratio_ete <- fixed(3);        label("Etesevimab EC50 as a multiple of bamlanivimab EC50 (unitless)")                     # Supplement 1 NONMEM code $DES: (EC50*3)

    # ---- Ordered-categorical symptom parameters (Ernest 2022 Table 1 and Supplement 1 NONMEM code) ----
    # Source logits model cumulative P(Y >= m): E1 = B1 + g1, E2 = B1 - B2 + g2,
    # E3 = B1 - B2 - B3 + g3. Rewritten in canonical cumulative-downwards form
    # logit P(Y <= m) = -E_{m+1}, so logite0 = -B1, logitstep1 = B2, logitstep2 = B3,
    # and covariate slopes keep the paper's sign and are subtracted in model().

    # Body aches and pain (BAP)
    logite0_bodyache     <- -0.675; label("Baseline cumulative logit of P(bodyache_severity <= 0), minus B1 (unitless)")          # Table 1 BAP: BL=1 = 0.675 (%RSE 45.93)
    logitstep1_bodyache  <-  2.04;  label("Increment from P(bodyache_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")     # Table 1 BAP: BL=2 = 2.04 (%RSE 9.36)
    logitstep2_bodyache  <-  1.95;  label("Increment from P(bodyache_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")     # Table 1 BAP: BL=3 = 1.95 (%RSE 5.44)
    cov_logtime_bodyache   <- -0.732; label("Slope of log(1 + time) on bodyache_severity P(Y >= m) logits (unitless)")              # Table 1 BAP: Time = -0.732 (%RSE 49.73), footnote b: log(time+1)
    cov_virus0_bodyache    <-  0.098; label("Slope of baseline viral load (BASEVL - 64) on bodyache_severity logits ((1e6*copies/mL)^-1)") # Table 1 BAP: BVL = 0.098 (%RSE 6.39), footnote d
    cov_vlcfb_ge1_bodyache <- -0.580; label("Slope of log10 viral load reduction on bodyache_severity P(Y >= 1) logit (unitless)")  # Table 1 BAP: dVL on Ytj=1 = -0.580 (%RSE 23.62); NONMEM THETA(50)
    cov_vlcfb_ge2_bodyache <- -0.513; label("Slope of log10 viral load reduction on bodyache_severity P(Y >= 2, >= 3) logits (unitless)") # Table 1 BAP: dVL on Ytj=2 = -0.513 (%RSE 25.93); NONMEM THETA(58) on EBAP2 and EBAP3

    # Chills (Chill)
    logite0_chills     <-  1.62;  label("Baseline cumulative logit of P(chills_severity <= 0), minus B1 (unitless)")              # Table 1 Chill: BL=1 = -1.62 (%RSE 22.41)
    logitstep1_chills  <-  2.57;  label("Increment from P(chills_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")         # Table 1 Chill: BL=2 = 2.57 (%RSE 10.35)
    logitstep2_chills  <-  1.74;  label("Increment from P(chills_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")         # Table 1 Chill: BL=3 = 1.74 (%RSE 10.11)
    cov_time_chills      <- -0.182; label("Slope of linear time on chills_severity P(Y >= m) logits (day^-1)")                      # Table 1 Chill: Time = -0.182 (%RSE 14.18), footnote c: time
    cov_virus0_chills    <-  0.071; label("Slope of baseline viral load (BASEVL - 64) on chills_severity logits ((1e6*copies/mL)^-1)") # Table 1 Chill: BVL = 0.071 (%RSE 10.07), footnote d
    cov_vlcfb_ge1_chills <- -0.244; label("Slope of log10 viral load reduction on chills_severity P(Y >= 1) logit (unitless)")      # Table 1 Chill: dVL on Ytj=1 = -0.244 (%RSE 18.28); NONMEM THETA(51)

    # Cough
    logite0_cough     <- -1.68;  label("Baseline cumulative logit of P(cough_severity <= 0), minus B1 (unitless)")                # Table 1 Cough: BL=1 = 1.68 (%RSE 16.67)
    logitstep1_cough  <-  3.48;  label("Increment from P(cough_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")           # Table 1 Cough: BL=2 = 3.48 (%RSE 7.64)
    logitstep2_cough  <-  2.10;  label("Increment from P(cough_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")           # Table 1 Cough: BL=3 = 2.10 (%RSE 14.71)
    cov_logtime_cough   <- -2.12;  label("Slope of log(1 + time) on cough_severity P(Y >= m) logits (unitless)")                    # Table 1 Cough: Time = -2.12 (%RSE 5.14), footnote b: log(time+1)
    cov_virus0_cough    <-  0.107; label("Slope of baseline viral load (BASEVL - 64) on cough_severity logits ((1e6*copies/mL)^-1)") # Table 1 Cough: BVL = 0.107 (%RSE 6.79), footnote d
    cov_vlcfb_ge2_cough <-  0.093; label("Slope of log10 viral load reduction on cough_severity P(Y >= 2) logit (unitless)")        # Table 1 Cough: dVL on Ytj=2 = 0.093 (%RSE 48.76); NONMEM THETA(57)

    # Fatigue
    logite0_fatigue     <- -0.844; label("Baseline cumulative logit of P(fatigue_severity <= 0), minus B1 (unitless)")            # Table 1 Fatigue: BL=1 = 0.844 (%RSE 42.42)
    logitstep1_fatigue  <-  3.03;  label("Increment from P(fatigue_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")       # Table 1 Fatigue: BL=2 = 3.03 (%RSE 9.01)
    logitstep2_fatigue  <-  4.83;  label("Increment from P(fatigue_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")       # Table 1 Fatigue: BL=3 = 4.83 (%RSE 8.76)
    cov_time_fatigue      <- -0.092; label("Slope of linear time on fatigue_severity P(Y >= m) logits (day^-1)")                    # Table 1 Fatigue: Time = -0.092 (%RSE 16.67), footnote c: time
    cov_virus0_fatigue    <-  0.121; label("Slope of baseline viral load (BASEVL - 64) on fatigue_severity logits ((1e6*copies/mL)^-1)") # Table 1 Fatigue: BVL = 0.121 (%RSE 8.76), footnote d
    cov_vlcfb_ge1_fatigue <- -0.598; label("Slope of log10 viral load reduction on fatigue_severity P(Y >= 1) logit (unitless)")    # Table 1 Fatigue: dVL on Ytj=1 = -0.598 (%RSE 14.82); NONMEM THETA(52)
    cov_vlcfb_ge2_fatigue <- -0.459; label("Slope of log10 viral load reduction on fatigue_severity P(Y >= 2) logit (unitless)")    # Table 1 Fatigue: dVL on Ytj=2 = -0.459 (%RSE 14.81); NONMEM THETA(59)

    # Feeling feverish (FFEV)
    logite0_feverish     <- -1.42;  label("Baseline cumulative logit of P(feverish_severity <= 0), minus B1 (unitless)")          # Table 1 FFEV: BL=1 = 1.42 (%RSE 20.70)
    logitstep1_feverish  <-  2.93;  label("Increment from P(feverish_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")     # Table 1 FFEV: BL=2 = 2.93 (%RSE 8.94)
    logitstep2_feverish  <-  2.24;  label("Increment from P(feverish_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")     # Table 1 FFEV: BL=3 = 2.24 (%RSE 8.62)
    cov_logtime_feverish   <- -2.00;  label("Slope of log(1 + time) on feverish_severity P(Y >= m) logits (unitless)")              # Table 1 FFEV: Time = -2.00 (%RSE 8.15), footnote b: log(time+1)
    cov_virus0_feverish    <-  0.074; label("Slope of baseline viral load (BASEVL - 64) on feverish_severity logits ((1e6*copies/mL)^-1)") # Table 1 FFEV: BVL = 0.074 (%RSE 7.49), footnote d
    cov_vlcfb_ge1_feverish <- -0.272; label("Slope of log10 viral load reduction on feverish_severity P(Y >= 1) logit (unitless)")  # Table 1 FFEV: dVL on Ytj=1 = -0.272 (%RSE 18.57); NONMEM THETA(53)

    # Headache (HA)
    logite0_headache     <- -0.533; label("Baseline cumulative logit of P(headache_severity <= 0), minus B1 (unitless)")          # Table 1 HA: BL=1 = 0.533 (%RSE 46.53)
    logitstep1_headache  <-  2.17;  label("Increment from P(headache_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")     # Table 1 HA: BL=2 = 2.17 (%RSE 8.89)
    logitstep2_headache  <-  3.07;  label("Increment from P(headache_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")     # Table 1 HA: BL=3 = 3.07 (%RSE 14.30)
    cov_logtime_headache   <- -0.895; label("Slope of log(1 + time) on headache_severity P(Y >= m) logits (unitless)")              # Table 1 HA: Time = -0.895 (%RSE 23.02), footnote b: log(time+1)
    cov_virus0_headache    <-  0.080; label("Slope of baseline viral load (BASEVL - 64) on headache_severity logits ((1e6*copies/mL)^-1)") # Table 1 HA: BVL = 0.080 (%RSE 7.23), footnote d
    cov_vlcfb_ge1_headache <- -0.348; label("Slope of log10 viral load reduction on headache_severity P(Y >= 1) logit (unitless)")  # Table 1 HA: dVL on Ytj=1 = -0.348 (%RSE 23.74); NONMEM THETA(54)
    cov_vlcfb_ge2_headache <- -0.238; label("Slope of log10 viral load reduction on headache_severity P(Y >= 2) logit (unitless)")  # Table 1 HA: dVL on Ytj=2 = -0.238 (%RSE 30.29); NONMEM THETA(60)

    # Shortness of breath (SOB)
    logite0_dyspnea     <-  1.39;  label("Baseline cumulative logit of P(dyspnea_severity <= 0), minus B1 (unitless)")            # Table 1 SOB: BL=1 = -1.39 (%RSE 29.21)
    logitstep1_dyspnea  <-  3.19;  label("Increment from P(dyspnea_severity <= 0) to <= 1 cumulative logit, B2 (unitless)")       # Table 1 SOB: BL=2 = 3.19 (%RSE 14.80)
    logitstep2_dyspnea  <-  2.45;  label("Increment from P(dyspnea_severity <= 1) to <= 2 cumulative logit, B3 (unitless)")       # Table 1 SOB: BL=3 = 2.45 (%RSE 8.20)
    cov_logtime_dyspnea   <- -1.23;  label("Slope of log(1 + time) on dyspnea_severity P(Y >= m) logits (unitless)")                # Table 1 SOB: Time = -1.23 (%RSE 18.62), footnote b: log(time+1)
    cov_virus0_dyspnea    <-  0.120; label("Slope of baseline viral load (BASEVL - 64) on dyspnea_severity logits ((1e6*copies/mL)^-1)") # Table 1 SOB: BVL = 0.120 (%RSE 11.58), footnote d
    cov_vlcfb_ge1_dyspnea <- -0.180; label("Slope of log10 viral load reduction on dyspnea_severity P(Y >= 1) logit (unitless)")    # Table 1 SOB: dVL on Ytj=1 = -0.180 (%RSE 47.11); NONMEM THETA(55)

    # Sore throat (STHRT)
    logite0_sorethroat     <-  1.77;  label("Baseline cumulative logit of P(sorethroat_severity <= 0), minus B1 (unitless)")      # Table 1 STHRT: BL=1 = -1.77 (%RSE 19.60)
    logitstep1_sorethroat  <-  3.08;  label("Increment from P(sorethroat_severity <= 0) to <= 1 cumulative logit, B2 (unitless)") # Table 1 STHRT: BL=2 = 3.08 (%RSE 14.97)
    logitstep2_sorethroat  <-  2.36;  label("Increment from P(sorethroat_severity <= 1) to <= 2 cumulative logit, B3 (unitless)") # Table 1 STHRT: BL=3 = 2.36 (%RSE 10.00)
    cov_time_sorethroat      <- -0.081; label("Slope of linear time on sorethroat_severity P(Y >= m) logits (day^-1)")              # Table 1 STHRT: Time = -0.081 (%RSE 21.29), footnote c: time
    cov_virus0_sorethroat    <-  0.066; label("Slope of baseline viral load (BASEVL - 64) on sorethroat_severity logits ((1e6*copies/mL)^-1)") # Table 1 STHRT: BVL = 0.066 (%RSE 9.54), footnote d
    cov_vlcfb_ge1_sorethroat <- -0.210; label("Slope of log10 viral load reduction on sorethroat_severity P(Y >= 1) logit (unitless)") # Table 1 STHRT: dVL on Ytj=1 = -0.210 (%RSE 36.29); NONMEM THETA(56)

    # ---- Interindividual variability ----
    # Upstream PK IIV from Chigutsa 2021 Table S2 (log(1 + CV^2)), held constant.
    etalcl ~ fixed(0.0611)     # Upstream Chigutsa 2021 Table S2: bamlanivimab CL IIV 25.1% -> log(1 + 0.251^2)
    etalvc ~ fixed(0.0802)     # Upstream Chigutsa 2021 Table S2: bamlanivimab V1 IIV 28.9% -> log(1 + 0.289^2)
    etalcl_ete ~ fixed(0.0776) # Upstream Chigutsa 2021 Table S2: etesevimab CL IIV 28.4% -> log(1 + 0.284^2)
    etalvc_ete ~ fixed(0.0901) # Upstream Chigutsa 2021 Table S2: etesevimab V1 IIV 30.7% -> log(1 + 0.307^2)

    # Viral-dynamic IIV from Ernest 2022 Supplement 1 NONMEM code ($OMEGA, all FIX).
    # Target-cell pool ETA(1) is 0 FIX and omitted; symptom sub-model has no IIV.
    etalvirus0 ~ fixed(0.0225) # Supplement 1 NONMEM code: OMEGA BLOCK(1) FIX 0.0225 (PPV_VIRAL LOAD UPON INFECTION)
    # Supplement 1 NONMEM code: OMEGA BLOCK(3) FIX (PPV_BETA, PPV_PV, PPV_CLEARANCE)
    etalkinfect + etalprod_virus + etalkel_virus ~ fixed(c(
      4.36082,
      0.666808, 0.102553,
      0.505048, 0.0929574, 0.514235
    ))
    etalkdeath_infected ~ fixed(0.0225)  # Supplement 1 NONMEM code: OMEGA 0.0225 FIX (PPV_DEATH)
    etalemax  ~ fixed(0.0225)  # Supplement 1 NONMEM code: OMEGA 0.0225 FIX (PPV_EMAX)
    etalec50  ~ fixed(0.0225)  # Supplement 1 NONMEM code: OMEGA 0.0225 FIX (PPV_EC50)

    # ---- Residual error ----
    propSd     <- fixed(0.190);    label("Proportional residual error, bamlanivimab, from Chigutsa 2021 (fraction)") # Upstream Chigutsa 2021 Table S2: 19.0%
    propSd_ete <- fixed(0.183);    label("Proportional residual error, etesevimab, from Chigutsa 2021 (fraction)")   # Upstream Chigutsa 2021 Table S2: 18.3%
    addSd_log10_viral_load <- fixed(0.874108); label("Additive residual error on log10 viral load (unitless)")       # Supplement 1 NONMEM code: THETA(7) = 0.874108 FIX; $ERROR Y = IPRED + THETA(7)*ERR(1), SIGMA 1 FIX
  })

  model({
    # ---- Bamlanivimab PK (Chigutsa 2021 Table S2) ----
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q  <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- Etesevimab PK (Chigutsa 2021 Table S2) ----
    cl_ete <- exp(lcl_ete + etalcl_ete) * (WT / 70)^cov_wt_cl_q_ete
    vc_ete <- exp(lvc_ete + etalvc_ete) * (WT / 70)^cov_wt_vc_vp_ete
    q_ete  <- exp(lq_ete) * (WT / 70)^cov_wt_cl_q_ete
    vp_ete <- exp(lvp_ete) * (WT / 70)^cov_wt_vc_vp_ete

    kel_ete <- cl_ete / vc_ete
    k12_ete <- q_ete / vc_ete
    k21_ete <- q_ete / vp_ete

    # ---- Viral-dynamic parameters (Ernest 2022 Supplement 1 $PK) ----
    target0  <- exp(ltarget0)
    virus0   <- exp(lvirus0 + etalvirus0)
    kinfect     <- exp(lkinfect + etalkinfect)
    prod_virus        <- exp(lprod_virus + etalprod_virus)
    kel_virus        <- exp(lkel_virus + etalkel_virus)
    kdeath_infected    <- exp(lkdeath_infected + etalkdeath_infected)
    emax     <- exp(lemax + etalemax)
    ec50     <- exp(lec50 + etalec50)
    ec50_ete <- ec50 * ec50_ratio_ete

    # Serum concentrations (mg / L = ug/mL)
    Cc     <- central / vc
    Cc_ete <- central_ete / vc_ete

    cc_pos     <- 0
    if (Cc > 0) cc_pos <- Cc
    cc_ete_pos <- 0
    if (Cc_ete > 0) cc_ete_pos <- Cc_ete

    # Supplement 1 $DES: Hill = 4, etesevimab EC50 = 3 * bamlanivimab EC50
    eff     <- emax * cc_pos^hill / (ec50^hill + cc_pos^hill)
    eff_ete <- emax * cc_ete_pos^hill / (ec50_ete^hill + cc_ete_pos^hill)

    d/dt(central)         <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1)     <-  k12 * central - k21 * peripheral1
    d/dt(central_ete)     <- -kel_ete * central_ete - k12_ete * central_ete + k21_ete * peripheral1_ete
    d/dt(peripheral1_ete) <-  k12_ete * central_ete - k21_ete * peripheral1_ete

    # Target-cell-limited viral dynamics (Supplement 1 $DES)
    d/dt(virus)    <- prod_virus * infected - kel_virus * virus - eff * virus - eff_ete * virus
    d/dt(target)   <- -kinfect * target * virus
    d/dt(infected) <- kinfect * target * virus - kdeath_infected * infected

    # Time 0 is the onset of symptoms; infected cells start at zero.
    virus(0)    <- virus0
    target(0)   <- target0
    infected(0) <- 0

    # Viral load observation and change from baseline (Supplement 1 $ERROR)
    vl_linear <- virus * 1e6
    log10_viral_load <- 0.00001
    if (vl_linear > 1) log10_viral_load <- log10(vl_linear)

    vl_nonneg <- log10_viral_load
    if (vl_nonneg < 0) vl_nonneg <- 0
    vlcfb <- log10(virus0 * 1e6) - vl_nonneg

    # ---- Ordered-categorical symptom probabilities (Table 1; Supplement 1 $ERROR) ----
    # Cumulative logits logit P(Y <= k) = -E_{k+1} for k = 0, 1, 2.
    bvl_c <- virus0 - 64
    log1t <- log(1 + t)

    # 1. Body aches and pain (BAP): log(1+t); dVL on Y>=1 (THETA 50) and on Y>=2, Y>=3 (THETA 58)
    lp_bodyache_base <- logite0_bodyache - cov_virus0_bodyache * bvl_c - cov_logtime_bodyache * log1t
    prob_bodyache_severity_le0 <- expit(lp_bodyache_base - cov_vlcfb_ge1_bodyache * vlcfb)
    prob_bodyache_severity_le1 <- expit(lp_bodyache_base + logitstep1_bodyache - cov_vlcfb_ge2_bodyache * vlcfb)
    prob_bodyache_severity_le2 <- expit(lp_bodyache_base + logitstep1_bodyache + logitstep2_bodyache - cov_vlcfb_ge2_bodyache * vlcfb)
    prob_bodyache_severity0 <- prob_bodyache_severity_le0
    prob_bodyache_severity1 <- prob_bodyache_severity_le1 - prob_bodyache_severity_le0
    prob_bodyache_severity2 <- prob_bodyache_severity_le2 - prob_bodyache_severity_le1
    prob_bodyache_severity3 <- 1 - prob_bodyache_severity_le2

    # 2. Chills (Chill): linear t; dVL on Y>=1 (THETA 51)
    lp_chills_base <- logite0_chills - cov_virus0_chills * bvl_c - cov_time_chills * t
    prob_chills_severity_le0 <- expit(lp_chills_base - cov_vlcfb_ge1_chills * vlcfb)
    prob_chills_severity_le1 <- expit(lp_chills_base + logitstep1_chills)
    prob_chills_severity_le2 <- expit(lp_chills_base + logitstep1_chills + logitstep2_chills)
    prob_chills_severity0 <- prob_chills_severity_le0
    prob_chills_severity1 <- prob_chills_severity_le1 - prob_chills_severity_le0
    prob_chills_severity2 <- prob_chills_severity_le2 - prob_chills_severity_le1
    prob_chills_severity3 <- 1 - prob_chills_severity_le2

    # 3. Cough: log(1+t); dVL on Y>=2 only (THETA 57)
    lp_cough_base <- logite0_cough - cov_virus0_cough * bvl_c - cov_logtime_cough * log1t
    prob_cough_severity_le0 <- expit(lp_cough_base)
    prob_cough_severity_le1 <- expit(lp_cough_base + logitstep1_cough - cov_vlcfb_ge2_cough * vlcfb)
    prob_cough_severity_le2 <- expit(lp_cough_base + logitstep1_cough + logitstep2_cough)
    prob_cough_severity0 <- prob_cough_severity_le0
    prob_cough_severity1 <- prob_cough_severity_le1 - prob_cough_severity_le0
    prob_cough_severity2 <- prob_cough_severity_le2 - prob_cough_severity_le1
    prob_cough_severity3 <- 1 - prob_cough_severity_le2

    # 4. Fatigue: linear t; dVL on Y>=1 (THETA 52) and Y>=2 (THETA 59)
    lp_fatigue_base <- logite0_fatigue - cov_virus0_fatigue * bvl_c - cov_time_fatigue * t
    prob_fatigue_severity_le0 <- expit(lp_fatigue_base - cov_vlcfb_ge1_fatigue * vlcfb)
    prob_fatigue_severity_le1 <- expit(lp_fatigue_base + logitstep1_fatigue - cov_vlcfb_ge2_fatigue * vlcfb)
    prob_fatigue_severity_le2 <- expit(lp_fatigue_base + logitstep1_fatigue + logitstep2_fatigue)
    prob_fatigue_severity0 <- prob_fatigue_severity_le0
    prob_fatigue_severity1 <- prob_fatigue_severity_le1 - prob_fatigue_severity_le0
    prob_fatigue_severity2 <- prob_fatigue_severity_le2 - prob_fatigue_severity_le1
    prob_fatigue_severity3 <- 1 - prob_fatigue_severity_le2

    # 5. Feeling feverish (FFEV): log(1+t); dVL on Y>=1 (THETA 53)
    lp_feverish_base <- logite0_feverish - cov_virus0_feverish * bvl_c - cov_logtime_feverish * log1t
    prob_feverish_severity_le0 <- expit(lp_feverish_base - cov_vlcfb_ge1_feverish * vlcfb)
    prob_feverish_severity_le1 <- expit(lp_feverish_base + logitstep1_feverish)
    prob_feverish_severity_le2 <- expit(lp_feverish_base + logitstep1_feverish + logitstep2_feverish)
    prob_feverish_severity0 <- prob_feverish_severity_le0
    prob_feverish_severity1 <- prob_feverish_severity_le1 - prob_feverish_severity_le0
    prob_feverish_severity2 <- prob_feverish_severity_le2 - prob_feverish_severity_le1
    prob_feverish_severity3 <- 1 - prob_feverish_severity_le2

    # 6. Headache (HA): log(1+t); dVL on Y>=1 (THETA 54) and Y>=2 (THETA 60)
    lp_headache_base <- logite0_headache - cov_virus0_headache * bvl_c - cov_logtime_headache * log1t
    prob_headache_severity_le0 <- expit(lp_headache_base - cov_vlcfb_ge1_headache * vlcfb)
    prob_headache_severity_le1 <- expit(lp_headache_base + logitstep1_headache - cov_vlcfb_ge2_headache * vlcfb)
    prob_headache_severity_le2 <- expit(lp_headache_base + logitstep1_headache + logitstep2_headache)
    prob_headache_severity0 <- prob_headache_severity_le0
    prob_headache_severity1 <- prob_headache_severity_le1 - prob_headache_severity_le0
    prob_headache_severity2 <- prob_headache_severity_le2 - prob_headache_severity_le1
    prob_headache_severity3 <- 1 - prob_headache_severity_le2

    # 7. Shortness of breath (SOB): log(1+t); dVL on Y>=1 (THETA 55)
    lp_dyspnea_base <- logite0_dyspnea - cov_virus0_dyspnea * bvl_c - cov_logtime_dyspnea * log1t
    prob_dyspnea_severity_le0 <- expit(lp_dyspnea_base - cov_vlcfb_ge1_dyspnea * vlcfb)
    prob_dyspnea_severity_le1 <- expit(lp_dyspnea_base + logitstep1_dyspnea)
    prob_dyspnea_severity_le2 <- expit(lp_dyspnea_base + logitstep1_dyspnea + logitstep2_dyspnea)
    prob_dyspnea_severity0 <- prob_dyspnea_severity_le0
    prob_dyspnea_severity1 <- prob_dyspnea_severity_le1 - prob_dyspnea_severity_le0
    prob_dyspnea_severity2 <- prob_dyspnea_severity_le2 - prob_dyspnea_severity_le1
    prob_dyspnea_severity3 <- 1 - prob_dyspnea_severity_le2

    # 8. Sore throat (STHRT): linear t; dVL on Y>=1 (THETA 56)
    lp_sorethroat_base <- logite0_sorethroat - cov_virus0_sorethroat * bvl_c - cov_time_sorethroat * t
    prob_sorethroat_severity_le0 <- expit(lp_sorethroat_base - cov_vlcfb_ge1_sorethroat * vlcfb)
    prob_sorethroat_severity_le1 <- expit(lp_sorethroat_base + logitstep1_sorethroat)
    prob_sorethroat_severity_le2 <- expit(lp_sorethroat_base + logitstep1_sorethroat + logitstep2_sorethroat)
    prob_sorethroat_severity0 <- prob_sorethroat_severity_le0
    prob_sorethroat_severity1 <- prob_sorethroat_severity_le1 - prob_sorethroat_severity_le0
    prob_sorethroat_severity2 <- prob_sorethroat_severity_le2 - prob_sorethroat_severity_le1
    prob_sorethroat_severity3 <- 1 - prob_sorethroat_severity_le2

    # ---- Observation and error models ----
    Cc ~ prop(propSd)
    Cc_ete ~ prop(propSd_ete)
    log10_viral_load ~ add(addSd_log10_viral_load)

    # rxode2 ordinal endpoints: category 1 = score 0 (none), 2 = mild, 3 = moderate, 4 = severe
    bodyache_severity   ~ c(prob_bodyache_severity0, prob_bodyache_severity1, prob_bodyache_severity2)
    chills_severity     ~ c(prob_chills_severity0, prob_chills_severity1, prob_chills_severity2)
    cough_severity      ~ c(prob_cough_severity0, prob_cough_severity1, prob_cough_severity2)
    fatigue_severity    ~ c(prob_fatigue_severity0, prob_fatigue_severity1, prob_fatigue_severity2)
    feverish_severity   ~ c(prob_feverish_severity0, prob_feverish_severity1, prob_feverish_severity2)
    headache_severity   ~ c(prob_headache_severity0, prob_headache_severity1, prob_headache_severity2)
    dyspnea_severity    ~ c(prob_dyspnea_severity0, prob_dyspnea_severity1, prob_dyspnea_severity2)
    sorethroat_severity ~ c(prob_sorethroat_severity0, prob_sorethroat_severity1, prob_sorethroat_severity2)
  })
}
