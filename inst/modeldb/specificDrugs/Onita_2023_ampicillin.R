Onita_2023_ampicillin <- function() {
  description <- paste(
    "Hybrid plasma-plus-lung PK model for intravenous ampicillin given as",
    "ampicillin/sulbactam (Onita 2023). The plasma layer is a two-compartment",
    "population PK model from adult men undergoing transurethral resection of",
    "the prostate (Onita 2021), carried with every value fixed; clearance scales",
    "with Cockcroft-Gault creatinine clearance as a power term centred on",
    "68.3 mL/min. A lung compartment is fed from the central concentration by",
    "the lung plasma flow (207 L/h, fixed) and drains by the same flow divided",
    "by the lung-to-plasma partition coefficient KPlung (0.881, fixed from the",
    "lung tissue/serum AUC0-3h ratio of Frank 1990), so lung tissue",
    "concentration approaches KPlung x plasma concentration. The lung",
    "compartment does not feed back into the plasma mass balance. Used for a",
    "50% T > MIC probability-of-target-attainment analysis in lung tissue for",
    "pneumonia."
  )
  reference <- paste(
    "Onita T, Ikawa K, Ishihara N, Tamaki H, Yano T, Naora K, Morikawa N.",
    "Pulmonary pharmacokinetic and pharmacodynamic evaluation of",
    "ampicillin/sulbactam regimens for pneumonia caused by various bacteria,",
    "including Acinetobacter baumannii. Antibiotics (Basel). 2023;12(2):303.",
    "doi:10.3390/antibiotics12020303.",
    "All parameter values are from Table 4; the ODE system is the display",
    "equation set in section 4.1 'Pulmonary PK Modeling for Ampicillin and",
    "Sulbactam'. The plasma layer is Onita T et al. J Clin Pharmacol.",
    "2021;61:820-831 (doi:10.1002/jcph.1800).",
    sep = " "
  )
  vignette <- "Onita_2023_ampicillin_sulbactam"
  # Dose in mg and volumes in L, so Cc is in mg/L (= ug/mL). The lung volume is
  # 0.47 kg of tissue with a specific gravity of 1 (section 4.2), so Clung is in
  # mg/kg (= ug/g), the unit the paper uses for lung tissue concentrations.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "ampicillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ampicillin", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "ampicillin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault formula (raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power term (CLcr/68.3)^0.831 on CL (Table 4). 68.3 mL/min is the",
        "centring value printed in Table 4; the plasma-model cohort had a mean",
        "CLcr of 73.3 +/- 21.3 mL/min (1.5 g group) and 68.9 +/- 23.2 mL/min",
        "(3.0 g group) (Table S1). The probability-of-target-attainment",
        "simulations use typical patients with CLcr 30, 60 and 90 mL/min."
      ),
      source_name = "CLcr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    age_range = "mean 71.4 (SD 6.1) and 73.2 (SD 5.2) years in the 1.5 g and 3.0 g groups",
    weight_range = "mean 62.1 (SD 9.0) and 59.7 (SD 10.2) kg in the 1.5 g and 3.0 g groups",
    sex_female_pct = 0,
    disease_state = paste(
      "Plasma layer: men undergoing transurethral resection of the prostate",
      "(Onita 2021). KPlung: 15 patients (12 men, 3 women; mean age 59.5 years,",
      "mean weight 72.5 kg, normal renal and hepatic function) undergoing",
      "thoracic surgery for pneumonectomy (Frank 1990). Lung flow and volume:",
      "healthy-adult physiological reference values."
    ),
    dose_range = "ampicillin/sulbactam 1.5 g or 3.0 g IV (plasma layer); 3 g (ampicillin 2 g) as a 15-minute infusion (lung data)",
    regions = "Japan (plasma layer); Germany (lung tissue data)",
    notes = paste(
      "Demographics are Supplementary Table S1 of Onita 2023. Nothing was",
      "estimated in Onita 2023: the plasma PK parameters and their",
      "interindividual variances come from Onita 2021, KPlung from the mean",
      "lung tissue and serum concentrations of Frank 1990 (Table 1), and the",
      "lung plasma flow and volume from physiological references (Langdon",
      "2007; Brown 1997)."
    )
  )

  ini({
    # ---- Plasma layer (Table 4, footnote a: 'Parameters derived from [19]',
    # i.e. Onita 2021). Section 4.1: 'The fixed-effects parameters ... of
    # ampicillin and sulbactam in blood concentrations, were fixed as follows'.
    # The RSEs printed in Table 4 are those of the upstream fit.
    lcl <- fixed(log(11.03))
    label("Clearance at CLcr 68.3 mL/min (L/h)") # Table 4: thetaCL(L/h) 11.03 (5.1); section 4.1: 'CL = 11.03 and 10.50 (L/h)'
    cov_crcl_cl <- fixed(0.831)
    label("Power exponent on (CLcr / 68.3 mL/min) for CL (unitless)") # Table 4: thetaCLcr on CL 0.831 (14.1); equation 'CL (L/h) = thetaCL x (CLcr/68.3)^thetaCLcr'
    lvc <- fixed(log(7.80))
    label("Central volume of distribution (L)") # Table 4: Vcentral (L) = thetaVcentral 7.80 (5.9)
    lq <- fixed(log(7.07))
    label("Intercompartmental clearance (L/h)") # Table 4: Q (L/h) = thetaQ 7.07 (14.3)
    lvp <- fixed(log(3.98))
    label("Peripheral volume of distribution (L)") # Table 4: Vperipheral (L) = thetaVperipheral 3.98 (12.3)

    # ---- Lung layer (Table 4) ----
    lkp_lung <- fixed(log(0.881))
    label("Lung-to-plasma partition coefficient KPlung (unitless)") # Table 4: KPlung = thetaKPlung 0.881 Fixed (footnote b: lung tissue/serum AUC0-3h ratio, Table 1)
    lq_lung <- fixed(log(207))
    label("Lung plasma flow (L/h)") # Table 4: Qlung(L/h) = thetaQlung 207 Fixed; section 4.1: 360 L/h blood flow x (1 - 0.425) = 207 L/h
    lv_lung <- fixed(log(0.47))
    label("Lung tissue volume (kg)") # Table 4: Vlung(kg) = thetaVlung 0.47 Fixed; section 4.1: 'Vlung = 0.47 (L)'

    # ---- Interindividual variability (Table 4, 'exponential error model',
    # footnote a: derived from Onita 2021). Entries are VARIANCES (footnote:
    # eta 'normally distributed with a mean of zero and variance'). No
    # covariances and no variability on the lung parameters are listed. ----
    etalcl ~ fixed(0.0985) # Table 4: etaCL 0.0985 (26.1)
    etalvc ~ fixed(0.160) # Table 4: etaVcentral 0.160 (21.3)
    etalq ~ fixed(0.588) # Table 4: etaQ 0.588 (44.2)
    etalvp ~ fixed(0.298) # Table 4: etaVperipheral 0.298 (37.2)

    # ---- Residual variability (Table 4, 'additive error model', footnote a:
    # derived from Onita 2021). Read as a variance like the etas (footnote:
    # epsilon 'normally distributed with a mean of zero and variance'), so the
    # SD is sqrt(2.70) = 1.643 mg/L. It belongs to the plasma concentrations
    # the upstream model was fitted to. ----
    addSd <- fixed(1.643)
    label("Additive residual SD, plasma ampicillin Cc (mg/L)") # Table 4: epsilon 2.70 (26.2); sqrt(2.70) = 1.643
  })

  model({
    # Individual parameters (Table 4 parameter equations, exponential IIV).
    cl <- exp(lcl + etalcl) * (CRCL / 68.3)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    kp_lung <- exp(lkp_lung)
    q_lung <- exp(lq_lung)
    v_lung <- exp(lv_lung)

    # Section 4.1 display equations, in amounts (mg); the infusion rate Rinf
    # enters central through the dosing records:
    #   dX(central)/dt    = Rinf - (CL/Vc + Q/Vc) X(central) + Q X(peripheral)/Vp
    #   dX(peripheral)/dt = Q X(central)/Vc - Q X(peripheral)/Vp
    #   dX(lung)/dt       = Qlung X(central)/Vc - Qlung X(lung)/Vlung/KPlung
    # The lung exchange does not appear in the central equation (Discussion:
    # 'the mass balance in the lung compartment was assumed not to affect the
    # mass balance in the central and peripheral compartments'), so the plasma
    # profile is exactly that of the upstream two-compartment model.
    d/dt(central) <- -(cl / vc + q / vc) * central + q * peripheral1 / vp
    d/dt(peripheral1) <- q * central / vc - q * peripheral1 / vp
    d/dt(lung) <- q_lung * central / vc - q_lung * lung / v_lung / kp_lung

    Cc <- central / vc
    Clung <- lung / v_lung

    Cc ~ add(addSd)
  })
}
