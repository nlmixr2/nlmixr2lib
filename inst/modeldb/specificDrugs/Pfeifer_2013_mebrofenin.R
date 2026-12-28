Pfeifer_2013_mebrofenin <- function() {
  description <- paste(
    "Semi-PBPK (blood, five-unit dispersion-model liver, extrahepatic tissue,",
    "bile). 99mTc-mebrofenin after a 2.5 mCi IV bolus in healthy adults.",
    "Transporter-mediated sinusoidal uptake and efflux and canalicular",
    "biliary excretion (unbound blood fraction 0.03 applied to every",
    "transport step), with a slowly perfused extrahepatic tissue reached by",
    "permeability-limited uptake and efflux. Typical values are the authors'",
    "fit to the mean control-group data; the fits to subject 8 (control) and",
    "subject 17 (2 x 300 mg ritonavir) are in the file comments and the",
    "vignette. Volumes and flows scale with body weight. Deterministic: the",
    "fits were per subject or to mean data, with no IIV."
  )
  reference <- paste(
    "Pfeifer ND, Goss SL, Swift B, Ghibellini G, Ivanovic M, Heizer WD,",
    "Gangarosa LM, Brouwer KLR. Effect of ritonavir on 99mtechnetium-mebrofenin",
    "disposition in humans: a semi-PBPK modeling and in vitro approach to",
    "predict transporter-mediated DDIs. CPT Pharmacometrics Syst Pharmacol.",
    "2013;2:e20. doi:10.1038/psp.2012.21 (PMC3600725).",
    "Differential equations, Table S2 physiology and the Phoenix model code",
    "are in the paper's Supplementary Material (psp201221x2, x6, x7)."
  )
  vignette <- "Pfeifer_2013_mebrofenin"
  # The five liver units of the dispersion model each have a vascular
  # (sinusoidal inlet) space and a tissue space (Figure 2a 'Liver inlet<n>'
  # and 'Liver<n>'); the extrahepatic tissue has a vascular space (Figure 2a
  # 'Tissue blood') ahead of the registered lumped `other` tissue state.
  paper_specific_compartments <- c(
    "liver_vascular1",
    "liver_vascular2",
    "liver_vascular3",
    "liver_vascular4",
    "liver_vascular5",
    "liver_tissue1",
    "liver_tissue2",
    "liver_tissue3",
    "liver_tissue4",
    "liver_tissue5",
    "other_vascular"
  )
  # Doses and amounts are decay-corrected 99mTc activity in nCi
  # (2.5 mCi = 2.5e6 nCi); blood concentration in nCi/mL.
  units <- list(time = "min", dosing = "nCi", concentration = "nCi/mL")
  dosing <- "central"
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Every volume and blood flow of Table S2 is per kg and is multiplied",
        "by WT, exactly as the Phoenix code multiplies by BW. The transport",
        "clearances of Table 2 are absolute (L/min) and do not scale with WT.",
        "Subjects 8 and 17 weighed 81.9 and 76.9 kg (Table S1); the weight",
        "used for the mean-control fit is not stated."
      ),
      source_name = "BW"
    )
  )
  compartmentData <- list(
    central = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_vascular1 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_vascular2 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_vascular3 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_vascular4 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_vascular5 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    liver_tissue1 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    liver_tissue2 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    liver_tissue3 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    liver_tissue4 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    liver_tissue5 = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    other_vascular = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "whole blood", verified = TRUE),
    other = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "tissue", verified = TRUE),
    a_bile = list(analyte = "99mTc-mebrofenin", units = "nCi", specimen = "bile", verified = TRUE)
  )
  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "19-29 years",
    weight_range = "50.6-90.9 kg",
    sex_female_pct = 22.2,
    race_ethnicity = "Caucasian 9, Black 3, Asian 2, Latino 1, other 3 (self-identified; Table S1)",
    disease_state = "healthy volunteers within 20% of ideal body weight",
    dose_range = paste(
      "99mTc-mebrofenin 2.5 mCi IV bolus alone (n = 8), 2 h after 200 mg oral",
      "ritonavir (n = 7), or after 300 mg oral ritonavir at 14 and 2 h before",
      "(n = 3)"
    ),
    regions = "United States (University of North Carolina at Chapel Hill)",
    notes = paste(
      "Blood sampled to 180 min, bile aspirated through an oroenteric tube and",
      "corrected for gallbladder ejection fraction, dynamic liver scintigraphy",
      "at 1-min intervals. The semi-PBPK model was fitted to subjects 8 and 17",
      "(the two with attenuation-corrected liver scintigraphy) and to the mean",
      "control-group data. Demographics from Supplementary Table S1."
    )
  )
  ini({
    # ------------------------------------------------------------------
    # Physiology -- Supplementary Table S2 (per kg body weight; multiplied
    # by WT in model()), identical to the stparm() lines of the Phoenix
    # code (Supplementary Material psp201221x7).
    # ------------------------------------------------------------------
    v_blood <- fixed(75)
    label("Total blood volume per kg body weight (mL/kg)") # Table S2 'Blood (total)' 75; code VB = BW * 75
    v_liver <- fixed(26)
    label("Liver tissue volume per kg body weight (mL/kg)") # Table S2 'Liver' 26; code VL = BW * 26
    v_other <- fixed(400)
    label("Extrahepatic tissue volume per kg body weight (mL/kg)") # Table S2 'Extrahepatic' 400; code VO = BW * 400
    v_liver_vascular <- fixed(7)
    label("Liver vascular space per kg body weight (mL/kg)") # Table S2 'Tissue vascular space: Liver' 7; code VLB = BW * 7
    v_other_vascular <- fixed(0.75)
    label("Extrahepatic vascular space per kg body weight (mL/kg)") # Table S2 'Tissue vascular space: Extrahepatic' 0.75; code VOB = BW * 0.75
    q_liver <- fixed(20)
    label("Hepatic blood flow per kg body weight (mL/min/kg)") # Table S2 'Blood Flow: Liver' 20; code Qh = BW * 20
    q_other <- fixed(55)
    label("Extrahepatic blood flow per kg body weight (mL/min/kg)") # Table S2 'Extrahepatic (remaining cardiac output)' 55; code Qo = BW * 55
    fu <- fixed(0.03)
    label("Unbound fraction of 99mTc-mebrofenin in blood, also used in tissue (fraction)") # Supplementary Material 'fb of 0.03'; 'unbound fraction in all other tissues was assumed to be the same as blood'; code fu = 0.03

    # ------------------------------------------------------------------
    # Transport clearances -- Table 2, 'Mean data (control subjects)'
    # column (L/min). Subject 8 (control): 91 / 1.2 / 3.3 / 9.4 / 6.7;
    # subject 17 (2 x 300 mg ritonavir): 49 / 7.4 / 2.5 / 7.0 / 3.0.
    # Each multiplies the unbound concentration (fu * C) of its donor space.
    # ------------------------------------------------------------------
    lps_liver_uptake <- log(88)
    label("Hepatic sinusoidal uptake clearance, CLuptake,h / PSinf,h (L/min)") # Table 2 'CL uptake,h' mean control 88
    lps_liver_efflux <- log(1.7)
    label("Hepatic sinusoidal efflux clearance, CLefflux,h / PSeff,h (L/min)") # Table 2 'CL efflux,h' mean control 1.7
    lcl_bile <- log(2.2)
    label("Canalicular biliary excretion clearance, CLbiliary (L/min)") # Table 2 'CL biliary' mean control 2.2
    lps_other_uptake <- log(15)
    label("Extrahepatic tissue uptake clearance, CLuptake,o / PSinf,o (L/min)") # Table 2 'CL uptake,o' mean control 15
    lps_other_efflux <- log(2.3)
    label("Extrahepatic tissue efflux clearance, CLefflux,o / PSeff,o (L/min)") # Table 2 'CL efflux,o' mean control 2.3
  })
  model({
    # Physiology scaled to body weight (mL, mL/min)
    vb <- v_blood * WT
    vl <- v_liver * WT
    vo <- v_other * WT
    vlb <- v_liver_vascular * WT
    vob <- v_other_vascular * WT
    qh <- q_liver * WT
    qo <- q_other * WT

    # Transport clearances, Table 2 L/min -> mL/min. Each liver unit carries
    # one fifth of the hepatic clearances and of the liver volumes.
    psinfh <- exp(lps_liver_uptake) * 1000 / 5
    pseffh <- exp(lps_liver_efflux) * 1000 / 5
    clbil <- exp(lcl_bile) * 1000 / 5
    psinfo <- exp(lps_other_uptake) * 1000
    pseffo <- exp(lps_other_efflux) * 1000

    # Concentrations (nCi/mL)
    cb <- central / vb
    clb1 <- liver_vascular1 / (vlb / 5)
    clb2 <- liver_vascular2 / (vlb / 5)
    clb3 <- liver_vascular3 / (vlb / 5)
    clb4 <- liver_vascular4 / (vlb / 5)
    clb5 <- liver_vascular5 / (vlb / 5)
    cl1 <- liver_tissue1 / (vl / 5)
    cl2 <- liver_tissue2 / (vl / 5)
    cl3 <- liver_tissue3 / (vl / 5)
    cl4 <- liver_tissue4 / (vl / 5)
    cl5 <- liver_tissue5 / (vl / 5)
    cob <- other_vascular / vob
    co <- other / vo

    # Supplementary Material ODEs, as coded in the Phoenix model
    # (psp201221x7): hepatic flow passes the five vascular units in series.
    d/dt(central) <- qh * clb5 + qo * cob - cb * (qh + qo)
    d/dt(liver_vascular1) <- qh * cb + pseffh * fu * cl1 - psinfh * fu * clb1 - qh * clb1
    d/dt(liver_vascular2) <- qh * clb1 + pseffh * fu * cl2 - psinfh * fu * clb2 - qh * clb2
    d/dt(liver_vascular3) <- qh * clb2 + pseffh * fu * cl3 - psinfh * fu * clb3 - qh * clb3
    d/dt(liver_vascular4) <- qh * clb3 + pseffh * fu * cl4 - psinfh * fu * clb4 - qh * clb4
    d/dt(liver_vascular5) <- qh * clb4 + pseffh * fu * cl5 - psinfh * fu * clb5 - qh * clb5
    d/dt(liver_tissue1) <- psinfh * fu * clb1 - pseffh * fu * cl1 - clbil * fu * cl1
    d/dt(liver_tissue2) <- psinfh * fu * clb2 - pseffh * fu * cl2 - clbil * fu * cl2
    d/dt(liver_tissue3) <- psinfh * fu * clb3 - pseffh * fu * cl3 - clbil * fu * cl3
    d/dt(liver_tissue4) <- psinfh * fu * clb4 - pseffh * fu * cl4 - clbil * fu * cl4
    d/dt(liver_tissue5) <- psinfh * fu * clb5 - pseffh * fu * cl5 - clbil * fu * cl5
    d/dt(other_vascular) <- qo * cb + pseffo * fu * co - psinfo * fu * cob - qo * cob
    d/dt(other) <- psinfo * fu * cob - pseffo * fu * co
    # The five bile sinks of Figure 2a are summed into one cumulative state.
    d/dt(a_bile) <- clbil * fu * (cl1 + cl2 + cl3 + cl4 + cl5)

    # Observations, as mapped in the Phoenix code: F1 = blood concentration,
    # F2 = whole-liver activity / 1000, F3 = cumulative bile as % of the
    # total activity in the system (the decay-corrected dose).
    Cc <- cb
    Aliver <- (liver_vascular1 + liver_vascular2 + liver_vascular3 + liver_vascular4 + liver_vascular5 +
      liver_tissue1 + liver_tissue2 + liver_tissue3 + liver_tissue4 + liver_tissue5) / 1000
    total_activity <- central + Aliver * 1000 + other_vascular + other + a_bile
    bile_pct <- 0
    if (total_activity > 0) bile_pct <- 100 * a_bile / total_activity
  })
}
