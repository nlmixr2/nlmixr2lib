GonzalezAlvarez_2024_valsartan <- function() {
  description <- paste(
    "PBBM (physiologically based biopharmaceutic model) for oral valsartan",
    "from three 320 mg valsartan / 25 mg hydrochlorothiazide fixed-dose",
    "tablets (reference Co-Diovan Forte and two generic candidates) in",
    "fasted healthy adults (Gonzalez-Alvarez 2024). Undissolved and",
    "dissolved drug in the stomach, duodenum and jejunum move by",
    "volume-driven gastric emptying and secretion flows, dissolve by a",
    "Wang-Flanagan-type term, precipitate in the stomach, and dissolved",
    "drug is absorbed from duodenum and jejunum (rate 2*DF/R*Peff) into a",
    "two-compartment disposition model. Deterministic: no IIV and no",
    "residual error. Encoded as printed in the supplement and Tables 5 and",
    "7; as printed it under-predicts the paper's own Table 8 exposures",
    "about 6- to 11-fold (see the vignette), so it is not suitable for",
    "prediction until the source discrepancy is resolved."
  )
  reference <- paste(
    "Gonzalez-Alvarez I, Ruiz-Picazo A, Selles-Talavera R, Figueroa-Campos A,",
    "Merino V, Bermejo M, Gonzalez-Alvarez M.",
    "In Vivo Predictive Dissolution and Biopharmaceutic-Based In Silico Model",
    "to Explain Bioequivalence Results of Valsartan, a Biopharmaceutics",
    "Classification System Class IV Drug.",
    "Pharmaceutics. 2024;16(3):390. doi:10.3390/pharmaceutics16030390"
  )
  vignette <- "GonzalezAlvarez_2024_valsartan"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/mL"
  )

  covariateData <- list(
    FORM_VALSARTAN_LOW = list(
      description = "1 = generic candidate 'VALS_BE/HCTZ_Low' 320/25 mg tablet (37 mg sorbitol), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Co-Diovan Forte reference tablet when both FORM_VALSARTAN_* indicators are 0)",
      notes = "Selects the VALS_BE/HCTZ_Low column of Table 7 (Peff, gastric emptying half-life, tcut, kpre_s, Zs, Zd, Zj).",
      source_name = "VALS_BE/HCTZ_Low"
    ),
    FORM_VALSARTAN_SUPRA = list(
      description = "1 = generic candidate 'VALS_Supra/HCTZ_BE' 320/25 mg tablet (18.5 mg sorbitol), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Co-Diovan Forte reference tablet when both FORM_VALSARTAN_* indicators are 0)",
      notes = "Selects the VALS_Supra/HCTZ_BE column of Table 7 (Peff, gastric emptying half-life, tcut, kpre_s, Zs, Zd, Zj).",
      source_name = "VALS_Supra/HCTZ_BE"
    )
  )

  dosing <- "stomach_undissolved"

  # Undissolved (solid) drug in each luminal segment; the dissolved drug
  # in the same segment is the registered `stomach` / `duodenum` /
  # `jejunum` state.
  paper_specific_compartments <- c(
    "stomach_undissolved",
    "duodenum_undissolved",
    "jejunum_undissolved"
  )
  paper_specific_parameters <- c(
    "cend_stomach",
    "dflat",
    "f_systemic_available",
    "lkprecip_stomach",
    "lkpre_low",
    "lkpre_supra",
    "lcoef_dissolution_duodenum",
    "lzd_low",
    "lzd_supra",
    "lcoef_dissolution_jejunum",
    "lzj_low",
    "lzj_supra",
    "lcoef_dissolution_stomach",
    "lzs_low",
    "lzs_supra",
    "radius",
    "sol_intestine",
    "sol_stomach",
    "time_stop_gastric_emptying",
    "time_absorption_window",
    "tcut_low",
    "tcut_supra"
  )

  compartmentData <- list(
    stomach_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    stomach = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "administration site", verified = TRUE),
    duodenum_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    duodenum = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "administration site", verified = TRUE),
    jejunum_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    jejunum = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "valsartan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "valsartan", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 90L,
    n_studies = 2L,
    disease_state = "Healthy volunteers (bioequivalence studies, fasting)",
    dose_range = "Single oral 320 mg valsartan / 25 mg hydrochlorothiazide fixed-dose tablet",
    regions = "Not reported",
    notes = paste(
      "Section 2.2: two single-dose, randomised, open-label, two-period,",
      "two-sequence crossover bioequivalence studies of 48 subjects each,",
      "completed by 44 (Co-Diovan Forte vs VALS_BE/HCTZ_Low, 48 h sampling)",
      "and 46 (Co-Diovan Forte vs VALS_Supra/HCTZ_BE, 72 h sampling).",
      "The PBBM was fitted to the mean plasma profiles (Figure 4); no",
      "demographics are reported. The dissolution inputs come from the",
      "gastrointestinal simulator (GIS) experiments modelled in",
      "GonzalezAlvarez_2024_valsartan_gis, and Peff from rat in situ",
      "perfusion scaled to human (x4)."
    )
  )

  ini({
    # Table 5 disposition, fitted to the Co-Diovan Forte plasma profile;
    # rate constants printed in 1/h and converted to 1/min in model().
    lvc <- log(25120.7); label("Apparent central volume Vc/Fsys (mL)") # Table 5 Vc/Fsys = 25,120.7 mL
    lkel <- log(0.26753); label("Elimination rate constant k10 (1/h)") # Table 5 k10 = 0.26753 1/h
    lk12 <- log(0.06743); label("Central-to-peripheral rate constant k12 (1/h)") # Table 5 k12 = 0.06743 1/h
    lk21 <- log(0.05925); label("Peripheral-to-central rate constant k21 (1/h)") # Table 5 k21 = 0.05925 1/h
    f_systemic_available <- fixed(0.39); label("Systemic availability of absorbed valsartan Fsys (fraction)") # Table 7 Fsys = 0.39 (all three products)

    # Fixed gastrointestinal physiology (supplement 'Definition of terms';
    # Table 3 GIS volumes and secretion rates; Table 7 kt and R).
    lkt_jejunum <- fixed(log(0.0056)); label("Transit rate constant from jejunum to distal segments kt (1/min)") # Table 7 kt = 0.0056 1/min; supplement 'kt ... 0.0056 min-1'
    radius <- fixed(1.5); label("Intestinal radius R (cm)") # Table 7 R = 1.5 cm; supplement 'R= intestinal radious; 1.5 cm'
    dflat <- fixed(2); label("Degree of flatness DF (unitless)") # supplement 'DF=degree of flatness; 2'
    v_stomach0 <- fixed(300); label("Initial stomach volume Vs,0 (mL)") # Table 3 Vs '300 to 5' mL; Table 2 50 mL SGF + 250 mL water
    v_duodenum <- fixed(50); label("Duodenal volume Vd (mL)") # Table 3 Vd = 50 mL
    q_stomach_duodenum_secretion <- fixed(1); label("Gastric and duodenal secretion flow ksec,s = ksec,d (mL/min)") # Table 3 ksec_s = ksec_d = 1 mL/min; supplement 0.001 L/min
    time_stop_gastric_emptying <- fixed(45); label("Time after which gastric emptying and secretion stop (min)") # supplement '(if t > 45 min, t = 45)' and '(if t > 45 min, ksec = 0)'
    sol_stomach <- fixed(0.08); label("Valsartan solubility in the stomach, pH 2.0 Cs(s) (mg/mL)") # Table 3 Cs at pH 2.0 = 0.08 mg/mL
    sol_intestine <- fixed(9.21); label("Valsartan solubility in duodenum and jejunum, pH 6.8 Cs(d) = Cs(j) (mg/mL)") # Table 3 Cs at pH 6.8 = 9.21 mg/mL (pH assignment assumed; see vignette)
    cend_stomach <- fixed(0.08); label("Final dissolved concentration in the stomach Cend(s) (mg/mL)") # not printed; set to Cs(s) at pH 2.0, Table 3 (see vignette)

    # Table 7 product-specific inputs. Peff: rat in situ ka scaled to
    # human; GE half-life and tcut from human transit literature.
    lpeff <- fixed(log(41.6e-4)); label("Effective permeability Peff, Co-Diovan Forte (cm/min)") # Table 7 CoDiovan Peff = 41.6 x 10^-4 cm/min
    lpeff_low <- fixed(log(47.0e-4)); label("Effective permeability Peff, VALS_BE/HCTZ_Low (cm/min)") # Table 7 VALS_BE/HCTZ_Low Peff = 47.0 x 10^-4 cm/min
    lpeff_supra <- fixed(log(59.5e-4)); label("Effective permeability Peff, VALS_Supra/HCTZ_BE (cm/min)") # Table 7 VALS_Supra/HCTZ_BE Peff = 59.5 x 10^-4 cm/min
    thalf_ge <- fixed(13); label("Gastric emptying half-life t1/2G, Co-Diovan Forte (min)") # Table 7 CoDiovan t1/2 G = 13 min
    thalf_ge_low <- fixed(15); label("Gastric emptying half-life t1/2G, VALS_BE/HCTZ_Low (min)") # Table 7 VALS_BE/HCTZ_Low t1/2 G = 15 min
    thalf_ge_supra <- fixed(13); label("Gastric emptying half-life t1/2G, VALS_Supra/HCTZ_BE (min)") # Table 7 VALS_Supra/HCTZ_BE t1/2 G = 13 min
    time_absorption_window <- fixed(600); label("Absorption-window transit time tcut, Co-Diovan Forte (min)") # Table 7 CoDiovan tcut = 600 min
    tcut_low <- fixed(360); label("Absorption-window transit time tcut, VALS_BE/HCTZ_Low (min)") # Table 7 VALS_BE/HCTZ_Low tcut = 360 min
    tcut_supra <- fixed(600); label("Absorption-window transit time tcut, VALS_Supra/HCTZ_BE (min)") # Table 7 VALS_Supra/HCTZ_BE tcut = 600 min

    # Table 7 in vivo dissolution and precipitation coefficients: the GIS
    # values of Table 4 times a common scaling factor (kpre x0.2, Zs and
    # Zd x4, Zj x10).
    lkprecip_stomach <- fixed(log(3.98e-4)); label("Stomach precipitation rate constant kpre_s, Co-Diovan Forte (1/min)") # Table 7 CoDiovan kpre_s = 3.98 x 10^-4 1/min
    lkpre_low <- fixed(log(4.82e-4)); label("Stomach precipitation rate constant kpre_s, VALS_BE/HCTZ_Low (1/min)") # Table 7 VALS_BE/HCTZ_Low kpre_s = 4.82 x 10^-4 1/min
    lkpre_supra <- fixed(log(1.18e-7)); label("Stomach precipitation rate constant kpre_s, VALS_Supra/HCTZ_BE (1/min)") # Table 7 VALS_Supra/HCTZ_BE kpre_s = 1.18 x 10^-7 1/min
    lcoef_dissolution_stomach <- fixed(log(9.68e-5)); label("Stomach dissolution coefficient Zs, Co-Diovan Forte (mL/mg/min)") # Table 7 CoDiovan Zs = 9.68 x 10^-5 mL/mg/min
    lzs_low <- fixed(log(1.30e-4)); label("Stomach dissolution coefficient Zs, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 7 VALS_BE/HCTZ_Low Zs = 1.30 x 10^-4 mL/mg/min
    lzs_supra <- fixed(log(1.15)); label("Stomach dissolution coefficient Zs, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 7 VALS_Supra/HCTZ_BE Zs = 1.15 mL/mg/min
    lcoef_dissolution_duodenum <- fixed(log(9.40e-4)); label("Duodenal dissolution coefficient Zd, Co-Diovan Forte (mL/mg/min)") # Table 7 CoDiovan Zd = 9.40 x 10^-4 mL/mg/min
    lzd_low <- fixed(log(7.76e-4)); label("Duodenal dissolution coefficient Zd, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 7 VALS_BE/HCTZ_Low Zd = 7.76 x 10^-4 mL/mg/min
    lzd_supra <- fixed(log(1.15e-3)); label("Duodenal dissolution coefficient Zd, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 7 VALS_Supra/HCTZ_BE Zd = 1.15 x 10^-3 mL/mg/min
    lcoef_dissolution_jejunum <- fixed(log(4.20e-9)); label("Jejunal dissolution coefficient Zj, Co-Diovan Forte (mL/mg/min)") # Table 7 CoDiovan Zj = 4.20 x 10^-9 mL/mg/min
    lzj_low <- fixed(log(3.75e-8)); label("Jejunal dissolution coefficient Zj, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 7 VALS_BE/HCTZ_Low Zj = 3.75 x 10^-8 mL/mg/min
    lzj_supra <- fixed(log(2.30e-12)); label("Jejunal dissolution coefficient Zj, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 7 VALS_Supra/HCTZ_BE Zj = 2.30 x 10^-12 mL/mg/min
  })

  model({
    # Product selection; Co-Diovan Forte when both indicators are 0.
    form_ref <- 1 - FORM_VALSARTAN_LOW - FORM_VALSARTAN_SUPRA
    peff <- form_ref * exp(lpeff) + FORM_VALSARTAN_LOW * exp(lpeff_low) + FORM_VALSARTAN_SUPRA * exp(lpeff_supra)
    tge <- form_ref * thalf_ge + FORM_VALSARTAN_LOW * thalf_ge_low + FORM_VALSARTAN_SUPRA * thalf_ge_supra
    tcut_f <- form_ref * time_absorption_window + FORM_VALSARTAN_LOW * tcut_low + FORM_VALSARTAN_SUPRA * tcut_supra
    kprecip_stomach <- form_ref * exp(lkprecip_stomach) + FORM_VALSARTAN_LOW * exp(lkpre_low) + FORM_VALSARTAN_SUPRA * exp(lkpre_supra)
    coef_dissolution_stomach <- form_ref * exp(lcoef_dissolution_stomach) + FORM_VALSARTAN_LOW * exp(lzs_low) + FORM_VALSARTAN_SUPRA * exp(lzs_supra)
    coef_dissolution_duodenum <- form_ref * exp(lcoef_dissolution_duodenum) + FORM_VALSARTAN_LOW * exp(lzd_low) + FORM_VALSARTAN_SUPRA * exp(lzd_supra)
    coef_dissolution_jejunum <- form_ref * exp(lcoef_dissolution_jejunum) + FORM_VALSARTAN_LOW * exp(lzj_low) + FORM_VALSARTAN_SUPRA * exp(lzj_supra)

    # Disposition (Table 5, 1/h -> 1/min). The central volume is
    # Vc = (Vc/Fsys) * Fsys, so that Cp = Xcen / Vc with Fsys applied to the
    # absorption flux (supplement, 'Drug in the central compartment').
    vc <- exp(lvc) * f_systemic_available
    kel <- exp(lkel) / 60
    k12 <- exp(lk12) / 60
    k21 <- exp(lk21) / 60
    kt <- exp(lkt_jejunum)

    # Volumes and flows (supplement): time frozen at tcap for the gastric
    # volume, and emptying and secretion stop after tcap.
    kge <- log(2) / tge
    tc <- t
    if (t > time_stop_gastric_emptying) tc <- time_stop_gastric_emptying
    v_stomach <- v_stomach0 * exp(-kge * tc)
    dv_stomach <- -kge * v_stomach
    ksec_t <- q_stomach_duodenum_secretion
    if (t > time_stop_gastric_emptying) {
      dv_stomach <- 0
      ksec_t <- 0
    }
    v_jejunum <- v_stomach0 * (1 - exp(-kge * tc)) + 2 * q_stomach_duodenum_secretion * tc
    q_stomach <- -dv_stomach + ksec_t
    q_duodenum <- -dv_stomach + ksec_t + ksec_t

    # Absorption rate constant 2*DF/R*Peff (1/min), switched off after tcut.
    kabs <- 2 * dflat / radius * peff
    if (t > tcut_f) kabs <- 0

    # Dissolution: Z * (Xd + Xud)^(1/3) * Xud^(2/3) * (Cs - Xd/V).
    xus <- max(stomach_undissolved, 0)
    xud <- max(duodenum_undissolved, 0)
    xuj <- max(jejunum_undissolved, 0)
    cjej <- 0
    if (v_jejunum > 0) cjej <- jejunum / v_jejunum
    diss_s <- coef_dissolution_stomach * (stomach + xus)^(1 / 3) * xus^(2 / 3) * (sol_stomach - stomach / v_stomach)
    diss_d <- coef_dissolution_duodenum * (duodenum + xud)^(1 / 3) * xud^(2 / 3) * (sol_intestine - duodenum / v_duodenum)
    diss_j <- coef_dissolution_jejunum * (jejunum + xuj)^(1 / 3) * xuj^(2 / 3) * (sol_intestine - cjej)
    prec_s <- kprecip_stomach * (stomach - cend_stomach * v_stomach)

    d/dt(stomach_undissolved) <- -diss_s - q_stomach * stomach_undissolved / v_stomach + prec_s
    d/dt(stomach) <- diss_s - q_stomach * stomach / v_stomach - prec_s
    d/dt(duodenum_undissolved) <- -diss_d + q_stomach * stomach_undissolved / v_stomach -
      q_duodenum * duodenum_undissolved / v_duodenum
    d/dt(duodenum) <- diss_d + q_stomach * stomach / v_stomach -
      q_duodenum * duodenum / v_duodenum - kabs * duodenum
    d/dt(jejunum_undissolved) <- -diss_j + q_duodenum * duodenum_undissolved / v_duodenum -
      kt * jejunum_undissolved
    d/dt(jejunum) <- diss_j + q_duodenum * duodenum / v_duodenum - kabs * jejunum - kt * jejunum
    d/dt(central) <- kabs * (duodenum + jejunum) * f_systemic_available - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
  })
}
