GonzalezAlvarez_2024_valsartan_gis <- function() {
  description <- paste(
    "In vitro (gastrointestinal simulator, GIS, fasted state). Mass-transport",
    "model of valsartan dissolution, stomach precipitation and transit",
    "through the three GIS chambers (stomach, duodenum, jejunum) for three",
    "320 mg valsartan / 25 mg hydrochlorothiazide fixed-dose tablets",
    "(reference Co-Diovan Forte and two generic candidates;",
    "Gonzalez-Alvarez 2024, supplement and Tables 3-4). The stomach empties",
    "first-order (t1/2 8 min) with 1 mL/min secretion into stomach and",
    "duodenum until 45 min; the jejunum is the final accumulating receiver.",
    "Outputs are the dissolved amounts per chamber. Deterministic. Encoded",
    "as printed; as printed it does not reproduce the paper's Figure 3 fits",
    "(see the vignette). Its Table 4 coefficients, scaled, are the in vivo",
    "inputs of GonzalezAlvarez_2024_valsartan."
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
    concentration = "not applicable (in vitro); dissolved amount per chamber in mg"
  )

  covariateData <- list(
    FORM_VALSARTAN_LOW = list(
      description = "1 = generic candidate 'VALS_BE/HCTZ_Low' 320/25 mg tablet (37 mg sorbitol), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Co-Diovan Forte reference tablet when both FORM_VALSARTAN_* indicators are 0)",
      notes = "Selects the VALS_BE/HCTZ_Low column of Table 4 (kpre_s, Zs, Zd, Zj).",
      source_name = "VALS_BE/HCTZ_Low"
    ),
    FORM_VALSARTAN_SUPRA = list(
      description = "1 = generic candidate 'VALS_Supra/HCTZ_BE' 320/25 mg tablet (18.5 mg sorbitol), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Co-Diovan Forte reference tablet when both FORM_VALSARTAN_* indicators are 0)",
      notes = "Selects the VALS_Supra/HCTZ_BE column of Table 4 (kpre_s, Zs, Zd, Zj).",
      source_name = "VALS_Supra/HCTZ_BE"
    )
  )

  dosing <- "stomach_undissolved"

  # Undissolved (solid) drug in each GIS chamber; the dissolved drug in the
  # same chamber is the registered `stomach` / `duodenum` / `jejunum` state.
  paper_specific_compartments <- c(
    "stomach_undissolved",
    "duodenum_undissolved",
    "jejunum_undissolved"
  )
  paper_specific_parameters <- c(
    "cend_stomach",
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
    "sol_intestine",
    "sol_stomach",
    "time_stop_gastric_emptying"
  )

  compartmentData <- list(
    stomach_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    stomach = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "not applicable", verified = TRUE),
    duodenum_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    duodenum = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "not applicable", verified = TRUE),
    jejunum_undissolved = list(
      analyte = "valsartan (undissolved)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    jejunum = list(analyte = "valsartan (dissolved)", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "in vitro (gastrointestinal simulator, fasted-state media)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Not applicable (in vitro dissolution)",
    dose_range = "One 320 mg valsartan / 25 mg hydrochlorothiazide tablet per run; four tablets per product (Section 3.1)",
    notes = paste(
      "Section 2.3 and Table 2: stomach 50 mL simulated gastric fluid pH 2.0",
      "+ 250 mL water with 1 mL/min SGF secretion; duodenum 50 mL phosphate",
      "buffer pH 6.8 with 1 mL/min buffer secretion, volume held constant;",
      "jejunum empty at the start and accumulating. Gastric emptying first",
      "order with a half-life of 8 min. 37 C, discontinuous paddle stirring.",
      "Fitted in Phoenix WinNonlin 8 by simplex (Section 2.6)."
    )
  )

  ini({
    # Table 3 GIS conditions and the supplement's volume equations.
    thalf_ge <- fixed(8); label("Gastric emptying half-life t1/2G in the GIS (min)") # Table 3 t1/2 G = 8 min; Section 2.3 'gastric half-life of 8 min'
    v_stomach0 <- fixed(300); label("Initial stomach volume Vs,0 (mL)") # Table 3 Vs '300 to 5' mL; Table 2 50 mL SGF + 250 mL water
    v_duodenum <- fixed(50); label("Duodenal volume Vd (mL)") # Table 3 Vd = 50 mL
    q_stomach_duodenum_secretion <- fixed(1); label("Gastric and duodenal secretion flow ksec,s = ksec,d (mL/min)") # Table 3 ksec_s = ksec_d = 1 mL/min; supplement 0.001 L/min
    time_stop_gastric_emptying <- fixed(45); label("Time after which gastric emptying and secretion stop (min)") # supplement '(if t > 45 min, t = 45)' and '(if t > 45 min, ksec = 0)'
    sol_stomach <- fixed(0.08); label("Valsartan solubility in the stomach, pH 2.0 Cs(s) (mg/mL)") # Table 3 Cs at pH 2.0 = 0.08 mg/mL
    sol_intestine <- fixed(9.21); label("Valsartan solubility in duodenum and jejunum, pH 6.8 Cs(d) = Cs(j) (mg/mL)") # Table 3 Cs at pH 6.8 = 9.21 mg/mL; Table 2 duodenal buffer pH 6.8
    cend_stomach <- fixed(0.08); label("Final dissolved concentration in the stomach Cend(s) (mg/mL)") # not printed; set to Cs(s) at pH 2.0, Table 3 (see vignette)

    # Table 4 fitted coefficients, one column per product.
    lkprecip_stomach <- log(1.99e-3); label("Stomach precipitation rate constant kpre_s, Co-Diovan Forte (1/min)") # Table 4 CoDiovan kpre_s = 1.99 x 10^-3 1/min
    lkpre_low <- log(2.41e-3); label("Stomach precipitation rate constant kpre_s, VALS_BE/HCTZ_Low (1/min)") # Table 4 VALS_BE/HCTZ_Low kpre_s = 2.41 x 10^-3 1/min
    lkpre_supra <- log(5.92e-7); label("Stomach precipitation rate constant kpre_s, VALS_Supra/HCTZ_BE (1/min)") # Table 4 VALS_Supra/HCTZ_BE kpre_s = 5.92 x 10^-7 1/min
    lcoef_dissolution_stomach <- log(2.42e-5); label("Stomach dissolution coefficient Zs, Co-Diovan Forte (mL/mg/min)") # Table 4 CoDiovan Zs = 2.42 x 10^-5 mL/mg/min
    lzs_low <- log(3.26e-5); label("Stomach dissolution coefficient Zs, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 4 VALS_BE/HCTZ_Low Zs = 3.26 x 10^-5 mL/mg/min
    lzs_supra <- log(2.87e-1); label("Stomach dissolution coefficient Zs, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 4 VALS_Supra/HCTZ_BE Zs = 2.87 x 10^-1 mL/mg/min
    lcoef_dissolution_duodenum <- log(2.35e-4); label("Duodenal dissolution coefficient Zd, Co-Diovan Forte (mL/mg/min)") # Table 4 CoDiovan Zd = 2.35 x 10^-4 mL/mg/min
    lzd_low <- log(1.94e-4); label("Duodenal dissolution coefficient Zd, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 4 VALS_BE/HCTZ_Low Zd = 1.94 x 10^-4 mL/mg/min
    lzd_supra <- log(2.87e-4); label("Duodenal dissolution coefficient Zd, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 4 VALS_Supra/HCTZ_BE Zd = 2.87 x 10^-4 mL/mg/min
    lcoef_dissolution_jejunum <- log(4.20e-10); label("Jejunal dissolution coefficient Zj, Co-Diovan Forte (mL/mg/min)") # Table 4 CoDiovan Zj = 4.20 x 10^-10 mL/mg/min
    lzj_low <- log(3.75e-9); label("Jejunal dissolution coefficient Zj, VALS_BE/HCTZ_Low (mL/mg/min)") # Table 4 VALS_BE/HCTZ_Low Zj = 3.75 x 10^-9 mL/mg/min
    lzj_supra <- log(2.30e-13); label("Jejunal dissolution coefficient Zj, VALS_Supra/HCTZ_BE (mL/mg/min)") # Table 4 VALS_Supra/HCTZ_BE Zj = 2.30 x 10^-13 mL/mg/min
  })

  model({
    # Product selection; Co-Diovan Forte when both indicators are 0.
    form_ref <- 1 - FORM_VALSARTAN_LOW - FORM_VALSARTAN_SUPRA
    kprecip_stomach <- form_ref * exp(lkprecip_stomach) + FORM_VALSARTAN_LOW * exp(lkpre_low) + FORM_VALSARTAN_SUPRA * exp(lkpre_supra)
    coef_dissolution_stomach <- form_ref * exp(lcoef_dissolution_stomach) + FORM_VALSARTAN_LOW * exp(lzs_low) + FORM_VALSARTAN_SUPRA * exp(lzs_supra)
    coef_dissolution_duodenum <- form_ref * exp(lcoef_dissolution_duodenum) + FORM_VALSARTAN_LOW * exp(lzd_low) + FORM_VALSARTAN_SUPRA * exp(lzd_supra)
    coef_dissolution_jejunum <- form_ref * exp(lcoef_dissolution_jejunum) + FORM_VALSARTAN_LOW * exp(lzj_low) + FORM_VALSARTAN_SUPRA * exp(lzj_supra)

    # Volumes and flows (supplement): time frozen at tcap for the gastric
    # and jejunal volumes; emptying and secretion stop after tcap.
    kge <- log(2) / thalf_ge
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

    # Dissolution: Z * (Xd + Xud)^(1/3) * Xud^(2/3) * (Cs - Xd/V).
    xus <- max(stomach_undissolved, 0)
    xud <- max(duodenum_undissolved, 0)
    xuj <- max(jejunum_undissolved, 0)
    cjej <- 0
    if (v_jejunum > 0) cjej <- jejunum / v_jejunum
    diss_s <- coef_dissolution_stomach * (stomach + xus)^(1 / 3) * xus^(2 / 3) * (sol_stomach - stomach / v_stomach)
    diss_d <- coef_dissolution_duodenum * (duodenum + xud)^(1 / 3) * xud^(2 / 3) * (sol_intestine - duodenum / v_duodenum)
    diss_j <- coef_dissolution_jejunum * (jejunum + xuj)^(1 / 3) * xuj^(2 / 3) * (sol_intestine - cjej)
    # Precipitation leaves the dissolved pool (mass-conserving sign of the
    # in vivo equations; the GIS dissolved-stomach equation prints '+').
    prec_s <- kprecip_stomach * (stomach - cend_stomach * v_stomach)

    d/dt(stomach_undissolved) <- -diss_s - q_stomach * stomach_undissolved / v_stomach + prec_s
    d/dt(stomach) <- diss_s - q_stomach * stomach / v_stomach - prec_s
    d/dt(duodenum_undissolved) <- -diss_d + q_stomach * stomach_undissolved / v_stomach -
      q_duodenum * duodenum_undissolved / v_duodenum
    d/dt(duodenum) <- diss_d + q_stomach * stomach / v_stomach - q_duodenum * duodenum / v_duodenum
    d/dt(jejunum_undissolved) <- -diss_j + q_duodenum * duodenum_undissolved / v_duodenum
    d/dt(jejunum) <- diss_j + q_duodenum * duodenum / v_duodenum
  })
}
