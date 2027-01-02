Busse_2021_piperacillin <- function() {
  description <- "Three-compartment population PK model for intravenous piperacillin (given with tazobactam) in obese (BMI >= 35 kg/m^2) and nonobese adults undergoing abdominal surgery, fitted jointly to total and unbound plasma, subcutaneous adipose-tissue microdialysate and retrodialysate data (Busse 2021). Parameters refer to unbound piperacillin with linear plasma protein binding (fraction unbound 89.9%). Clearance rises linearly with Cockcroft-Gault creatinine clearance on adjusted body weight; the central and deep peripheral volumes and both intercompartmental flows scale allometrically with lean body weight (exponents 1 and 0.75, fixed), and the shallow peripheral volume with a weighted sum of lean body weight (68.4%) and fat mass (31.6%). The interstitial-fluid concentration is a tissue factor times the shallow-peripheral concentration, Cisf = TF * C2; microdialysate concentrations are Cisf times a logit-normally distributed catheter relative recovery RR (obese vs nonobese typical values, inter-individual, inter-catheter and intra-catheter variability), and retrodialysis observes 1 - RR."
  reference <- "Busse D, Simon P, Petroff D, Dorn C, Schmitt L, Bindellini D, Kratzer A, Dietrich A, Zeitlinger M, Huisinga W, Michelet R, Wrigge H, Kloft C. Similar Piperacillin/Tazobactam Target Attainment in Obese versus Nonobese Patients despite Differences in Interstitial Tissue Fluid Pharmacokinetics. Pharmaceutics. 2021;13(9):1380. doi:10.3390/pharmaceutics13091380. PMCID PMC8464843. Parameter estimates from Supplementary Table S2; model structure from Figure 1, Supplementary Table S1 and the Supplementary 'Model Development' equation for V2."
  vignette <- "Busse_2021_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Unbound piperacillin amount in the central compartment V1. The structural parameters of Supplementary Table S2 refer to unbound piperacillin, so central / V1 is the unbound plasma concentration Cu; total plasma Cc = Cu / fu with fu = 89.9%."
    ),
    peripheral1 = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Unbound piperacillin amount in the 'shallow' peripheral compartment V2, linked to the central compartment by Q1 (Figure 1). The microdialysis observations are attributed to it through a tissue factor: Cisf = TF * peripheral1 / V2 (Results 3.2; Figure 1)."
    ),
    peripheral2 = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Unbound piperacillin amount in the 'deep' peripheral compartment V3, linked to the central compartment by Q2 (mammillary model, Figure 1; Supplementary Table S1 step 1)."
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Lean body weight by the Janmahasatian formula (fat-free mass)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Busse 2021 'LBW', computed from total body weight, height and sex with the Janmahasatian et al. 2005 equation (Methods 2.4, reference [40]; Supplementary reference [4]), so it is the register's fat-free mass. Reference 55.6 kg, the overall median stated in the Supplementary Table S2 footnotes (Table 3 prints 55.5 kg, IQR 46.9-71.8; nonobese 45.8, obese 64.7). Scales V1 and V3 with exponent 1 and Q1 and Q2 with exponent 0.75 (fixed), and enters V2 with weight R = 68.4%.",
      source_name = "LBW"
    ),
    FM = list(
      description = "Fat mass, total body weight minus Janmahasatian lean body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Busse 2021 FM = total body weight - LBW (Results 3.2; Table 3 footnote b). Reference 39.3 kg, the overall median (Table 3; Supplementary Table S2 footnote 5); IQR 25.2-63.3 kg (nonobese 25.2, obese 64.2). Enters only V2, with weight 1 - R = 31.6%.",
      source_name = "FM"
    ),
    CRCL = list(
      description = "Creatinine clearance by Cockcroft-Gault using adjusted body weight (raw mL/min, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Busse 2021 CLCRCG_ABW: Cockcroft-Gault creatinine clearance with adjusted body weight as the weight term, in mL/min (not normalised to 1.73 m^2). Reference 110 mL/min, the overall median (Table 3; Supplementary Table S2 footnote 3); cohort range 49.8-173 mL/min. Enters clearance as an additive linear term, 0.583 L/h per 10 mL/min. Selected over Cockcroft-Gault on ideal, lean and total body weight and over BSA-de-indexed MDRD and CKD-EPI eGFR, which fitted equally well (Supplementary Table S1 step 3).",
      source_name = "CLCRCG_ABW"
    ),
    DIS_OBESE = list(
      description = "Obese study-cohort indicator (1 = obese cohort, BMI >= 35 kg/m^2; 0 = nonobese cohort, BMI 18.5-30 kg/m^2)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "15 obese patients (observed BMI 37.5-52.0 kg/m^2) and 15 age- and sex-matched nonobese patients (BMI 20.1-29.3 kg/m^2); BMI 30-34.9 was excluded by design (Methods 2.1; Results 3.1). The indicator acts only on the microdialysis relative recovery (RR 29.1% obese vs 59.9% nonobese, Supplementary Table S2; Figure 1 'OBE'), so plasma and ISF exposure do not depend on it.",
      source_name = "OBE"
    ),
    MD_CATHETER = list(
      description = "Microdialysis catheter identifier within a patient (1 or 2)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Two microdialysis catheters per patient, one in the subcutaneous adipose tissue of each upper arm (Methods 2.1). Consumed by the ini() nesting syntax 'etaiov_logitrr_md ~ 0.400 | MD_CATHETER', which gives each catheter its own relative-recovery random effect (the paper's intercatheter variability). No effect on Cc, Cu or Cisf. rxode2 draws the catheter effect per subject and catheter only when at least one subject has two or more MD_CATHETER levels.",
      source_name = "catheter"
    ),
    MD_SAMPLE = list(
      description = "Microdialysis collection-sample identifier, unique within a patient",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Index of the dialysate or retrodialysate collection sample a record comes from, numbered so that no two samples of one patient share a value (the two catheters' samples of one collection interval are different samples). Consumed by the ini() nesting syntax 'etaiov_logitrr_md_sample ~ 0.837 | MD_SAMPLE', the paper's intracatheter (sample-to-sample) relative-recovery variability. No effect on Cc, Cu or Cisf; plasma records may carry any value.",
      source_name = "(none; derived from the collection interval and catheter)"
    )
  )

  covariatesDataExcluded <- list(
    INTRA_ANESTHESIA = list(
      description = "Under-anaesthesia period indicator (1 = record falls between induction and the end of general anaesthesia)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Supplementary Table S1 step 4 retains 'Presence of anesthesia/surgery on tissue factor' (AIC 3548) and Supplementary Table S2 reports 'TFanesthesia' = 14.7% (RSE 25.0%, SIR 95% CI 10.3-19.0%), but the paper gives no equation, no direction and no anaesthesia window, and Figure 1 omits the term. It is not encoded; TF = 70.1% applies throughout, as in the paper's simulations (steady-state plasma:ISF ratio 1.43 = 1 / 0.70). See the vignette's Assumptions and deviations."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30,
    n_studies = 1,
    age_range = "Adults >= 18 years; nonobese patients age-matched to the obese group (ages not tabulated in this paper)",
    weight_range = "Total body weight median 96.0 kg (IQR 77.0-123); nonobese median 75.0 (67.0-84.0), obese median 122 (109-147). Lean body weight median 55.5 kg (46.9-71.8); fat mass median 39.3 kg (25.2-63.3).",
    sex_female_pct = 60,
    race_ethnicity = "Not reported (single-centre German cohort)",
    disease_state = "Adults undergoing elective abdominal surgery: 15 obese (BMI 37.5-52.0 kg/m^2) and 15 age- and sex-matched nonobese (BMI 20.1-29.3 kg/m^2) patients; no haemodialysis. Arterial hypertension 56.7%, type 2 diabetes 20.0%, steatohepatitis 26.7%, vasopressors 60.0%.",
    renal_function = "Cockcroft-Gault creatinine clearance on adjusted body weight median 110 mL/min (IQR 82.1-130; range 49.8-173); nonobese median 89.8, obese median 131. Serum creatinine median 70.6 umol/L.",
    dose_range = "Single 4 g piperacillin / 0.5 g tazobactam dose as a 30-minute intravenous infusion (weight-independent) as perioperative prophylaxis.",
    regions = "Germany (Leipzig; EudraCT 2012-004383-22)",
    notes = "Plasma sampled pre-dose and at 0.5, 1, 2, 3, 4, 5, 6 and 8 h (total and, after ultrafiltration, unbound); microdialysate collected over 0-0.5, 0.5-1, 1-1.5, 1.5-2, 2-3, 3-4, 4-5, 5-6, 6-7 and 7-8 h from two catheters (both upper arms) with retrodialysis calibration. 1069 of 1128 planned concentrations (237 total plasma, 114 unbound plasma, 557 microdialysate, 161 retrodialysate). Serum albumin median 45.6 g/L. Fitted in NONMEM 7.4.3; precision from sampling importance resampling (Supplementary Table S2)."
  )

  ini({
    # Clearance (Supplementary Table S2). Typical value at CLCRCG_ABW = 110
    # mL/min, with an additive linear renal-function term.
    lcl <- log(16.4); label("Unbound clearance CL at CRCL 110 mL/min (L/h)") # Table S2 'CL for median CLCRCG_ABW of 110 mL/min' = 16.4 L/h (RSE 6.00%)
    cov_crcl_cl <- 0.583; label("Additive change in CL per 10 mL/min of CRCL from 110 mL/min (L/h/(10 mL/min))") # Table S2 'Impact CLCRCG_ABW on CL' = 0.583 L/h per 10 mL/min (RSE 41.0%)

    # Distribution (Supplementary Table S2; mammillary model of Figure 1).
    # Values at LBW 55.6 kg (and FM 39.3 kg for V2).
    lvc <- log(11.8); label("Unbound central volume V1 at LBW 55.6 kg (L)") # Table S2 'V1 for median LBW of 55.6 kg' = 11.8 L (RSE 9.00%)
    lq <- log(6.47); label("Intercompartmental flow Q1, central to shallow peripheral, at LBW 55.6 kg (L/h)") # Table S2 'Q1 for median LBW of 55.6 kg' = 6.47 L/h (RSE 16.0%)
    lvp <- log(3.58); label("Unbound shallow peripheral volume V2 at LBW 55.6 kg and FM 39.3 kg (L)") # Table S2 'V2 for median LBW of 55.6 kg and FM of 39.3 kg' = 3.58 L (RSE 13.0%)
    lq2 <- log(5.80); label("Intercompartmental flow Q2, central to deep peripheral, at LBW 55.6 kg (L/h)") # Table S2 'Q2 for median LBW of 55.6 kg' = 5.80 L/h (RSE 17.0%)
    lvp2 <- log(4.91); label("Unbound deep peripheral volume V3 at LBW 55.6 kg (L)") # Table S2 'V3 for median LBW of 55.6 kg' = 4.91 L (RSE 16.0%)

    # Body-size scaling (Supplementary Table S2 footnotes 4 and 5;
    # Supplementary 'Model Development' equation for V2)
    cov_ffm_vc_vp2 <- fixed(1); label("Allometric exponent of (LBW/55.6) on V1 and V3 (unitless)") # Table S2 footnote 4: exponent 1 for volumes
    cov_ffm_q_q2 <- fixed(0.75); label("Allometric exponent of (LBW/55.6) on Q1 and Q2 (unitless)") # Table S2 footnote 4: exponent 0.75 for flows
    f_ffm_vp <- 0.684; label("Fraction of V2 scaling with lean body weight; 1 - f_ffm_vp scales with fat mass (fraction)") # Table S2 'R' = 68.4% (RSE 41.0%)

    # Linear plasma protein binding (Supplementary Table S2)
    fu <- 0.899; label("Fraction unbound in plasma (fraction)") # Table S2 'Fu' = 89.9% (RSE 1.50%)

    # Interstitial-fluid tissue factor (Supplementary Table S2; Figure 1)
    ratio_isf_peripheral1 <- 0.701; label("Tissue factor TF, ISF concentration / shallow-peripheral concentration (fraction)") # Table S2 'TF' = 70.1% (RSE 6.00%)

    # Microdialysis relative recovery, logit scale (Supplementary Table S2)
    logitrr_md <- logit(0.599); label("Logit of the catheter relative recovery RR, nonobese patients (unitless)") # Table S2 'RRNOBE' = 59.9% (RSE 7.00%)
    logitrr_md_obese <- logit(0.291); label("Logit of the catheter relative recovery RR, obese patients (unitless)") # Table S2 'RROBE' = 29.1% (RSE 9.00%)

    # Inter-individual variability. Supplementary Table S2 reports %CV for
    # the log-normal PK parameters, converted with omega^2 = log(CV^2 + 1).
    etalcl ~ 0.0986537 # Table S2 IIV CL = 32.2 percent CV
    etalvc ~ 0.218361 # Table S2 IIV V1 = 49.4 percent CV
    etalvp ~ 0.255046 # Table S2 IIV V2 = 53.9 percent CV
    etalvp2 ~ 0.0542003 # Table S2 IIV V3 = 23.6 percent CV

    # Relative-recovery variability, reported as variances and applied on
    # the logit scale: between patients, between the two catheters of a
    # patient, and between the collection samples of a catheter.
    etalogitrr_md ~ 0.417 # Table S2 'sigma2 Interindividual RR' = 0.417 (RSE 37.0%)
    etaiov_logitrr_md ~ 0.400 | MD_CATHETER # Table S2 'sigma2 Intercatheter RR' = 0.400 (RSE 30.0%)
    etaiov_logitrr_md_sample ~ 0.837 | MD_SAMPLE # Table S2 'sigma2 Intracatheter RR' = 0.837 (RSE 28.0%)

    # Residual error (Supplementary Table S2). One plasma error model
    # applies to total and unbound plasma; nlmixr2 needs one parameter per
    # output, so the Cu terms carry the same values.
    propSd <- 0.102; label("Proportional residual error, total plasma Cc (fraction)") # Table S2 'proportional, plasma' = 10.2% CV (RSE 11.0%)
    addSd <- 0.115; label("Additive residual error, total plasma Cc (mg/L)") # Table S2 'additive, plasma' = 0.115 mg/L (RSE 26.0%)
    propSd_Cc_unbound <- 0.102; label("Proportional residual error, unbound plasma Cu (fraction)") # Table S2 'proportional, plasma' = 10.2% CV (shared with total plasma)
    addSd_Cc_unbound <- 0.115; label("Additive residual error, unbound plasma Cu (mg/L)") # Table S2 'additive, plasma' = 0.115 mg/L (shared with total plasma)
    propSd_Cmd <- 0.226; label("Proportional residual error, microdialysate Cmd (fraction)") # Table S2 'proportional, micrdialysis' = 22.6% CV (RSE 5.00%)
    propSd_Crd_ratio <- fixed(0.0290); label("Proportional residual error, retrodialysis ratio Crd_ratio (fraction)") # Table S2 'proportional, retrodialysis' = 2.90% CV, footnote 6 'Fixed to interassay variability'
  })

  model({
    # Allometric size factors on lean body weight (Table S2 footnote 4)
    ffm_v <- (FFM / 55.6)^cov_ffm_vc_vp2
    ffm_q <- (FFM / 55.6)^cov_ffm_q_q2

    # Clearance: additive linear renal-function term (Table S2; Results 3.2)
    cl <- (exp(lcl) + cov_crcl_cl * (CRCL - 110) / 10) * exp(etalcl)

    vc <- exp(lvc + etalvc) * ffm_v
    q <- exp(lq) * ffm_q
    # V2 = V2pop * (R * LBW/55.6 + (1 - R) * FM/39.3) * exp(eta)
    # (Supplementary 'Model Development' equation)
    vp <- exp(lvp + etalvp) * (f_ffm_vp * FFM / 55.6 + (1 - f_ffm_vp) * FM / 39.3)
    q2 <- exp(lq2) * ffm_q
    vp2 <- exp(lvp2 + etalvp2) * ffm_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Mammillary three-compartment disposition of unbound piperacillin
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Plasma: unbound concentration, and total via linear binding
    Cc_unbound <- central / vc
    Cc <- Cc_unbound / fu

    # Subcutaneous adipose interstitial fluid: Cisf = TF * C2 (Figure 1)
    Cisf <- ratio_isf_peripheral1 * peripheral1 / vp

    # Catheter relative recovery, logit-normal: obese / nonobese typical
    # value with inter-individual, intercatheter and intracatheter effects
    logitrr_md_ind <- (1 - DIS_OBESE) * logitrr_md + DIS_OBESE * logitrr_md_obese +
      etalogitrr_md + etaiov_logitrr_md + etaiov_logitrr_md_sample
    rr_md <- expit(logitrr_md_ind)

    # Microdialysate concentration. The paper used the integrated dialysate
    # approach (RR times the mean Cisf over the collection interval); here
    # Cisf is evaluated at the observation time, so place each microdialysate
    # record at its collection-interval midpoint.
    Cmd <- rr_md * Cisf

    # Retrodialysis: C_RD / C_RP = 1 - RR
    Crd_ratio <- 1 - rr_md

    Cc ~ add(addSd) + prop(propSd)
    Cc_unbound ~ add(addSd_Cc_unbound) + prop(propSd_Cc_unbound)
    Cmd ~ prop(propSd_Cmd)
    Crd_ratio ~ prop(propSd_Crd_ratio)
  })
}
