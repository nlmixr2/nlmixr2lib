Devasia_2021_lu177dotatate <- function() {
  description <- paste(
    "Biexponential (Bateman) nonlinear mixed-effects model of KIDNEY",
    "time-activity after peptide receptor radionuclide therapy with",
    "177Lu-DOTATATE (lutetium Lu 177 dotatate) in adults with neuroendocrine",
    "tumors, fitted to quantitative SPECT/CT of 20 kidneys in 10 patients",
    "(Devasia 2021 Eq. 3, SAS PROC NLMIXED). Kidney activity is normalized",
    "to the first (~4 h) measurement and rises with a first-order uptake",
    "rate constant ka and falls with the EFFECTIVE (biological plus 177Lu",
    "physical decay) rate constant ke; the third parameter c is the inverse",
    "of the normalized kidney time-integrated activity (TIA = 1/c). Each of",
    "ka, ke and c carries an independent log-normal random effect per",
    "kidney (the two kidneys of a patient are treated as independent). It",
    "was built to share time-activity information across patients so that",
    "a new patient's kidney TIA can be estimated from 1 or 2 SPECT/CT scans.",
    sep = " "
  )
  reference <- paste(
    "Devasia TP, Dewaraja YK, Frey KA, Wong KK, Schipper MJ. A novel",
    "time-activity information-sharing approach using nonlinear mixed models",
    "for patient-specific dosimetry with reduced imaging time points:",
    "application in SPECT/CT after 177Lu-DOTATATE. J Nucl Med.",
    "2021;62(8):1118-1125. doi:10.2967/jnumed.120.256255",
    sep = " "
  )
  vignette <- "Devasia_2021_lu177dotatate"
  units <- list(
    time = "h",
    dosing = "unitless (a unit impulse into depot; the model output is kidney activity normalized to the activity at the first imaging time point, ~4 h)",
    concentration = "unitless (kidney activity normalized to the first imaging time point; not a concentration)"
  )
  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "lutetium Lu 177 dotatate",
      units = "unitless (normalized activity)",
      specimen = "administration site",
      verified = TRUE
    ),
    kidney = list(
      analyte = "lutetium Lu 177 dotatate",
      units = "unitless (normalized activity)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    n_kidneys = 20,
    age_range = "38-71 years",
    sex_female_pct = 40,
    disease_state = "Neuroendocrine tumors treated with standard 177Lu-DOTATATE peptide receptor radionuclide therapy.",
    dose_range = "Intravenous 177Lu-DOTATATE 3.7-7.49 GBq per cycle (9 of 10 patients 7.02-7.49 GBq; patient 10 received 3.7 GBq).",
    renal_function = "Baseline creatinine 0.59-1.66 mg/dL; estimated GFR 32 to >=90 mL/min (Supplemental Table 1).",
    regions = "USA (University of Michigan Medical Center, August 2018 - March 2020)",
    notes = paste(
      "Supplemental Table 1 lists every patient: age, sex, creatinine, eGFR,",
      "injected activity, imaging times, kidney activities and the individual",
      "biexponential fits. Imaging after cycle 1, except patients 3 and 9",
      "(cycle 2). Patients 1 and 9 had two scans and the others four, at",
      "~4 h and then between days 1 and 7 (Siemens Intevo Bold SPECT/CT,",
      "xSPECT Quant). Patient 5 was not analysed in Table 1 (no ~96 h scan).",
      "The two kidneys of a patient are fitted as independent units.",
      sep = " "
    )
  )

  paper_specific_parameters <- c("ltiainv_kidney", "lkuptake_kidney")

  ini({
    # Supplemental Table 2 ('Parameter values used to generate virtual
    # patient time-activity curves') prints the fixed effects on the natural
    # scale as ka_fixed / ke_fixed / c_fixed and the random-effect SDs as
    # sigma_ka / sigma_ke / sigma_c. Eq. 3: ka_i = exp(b1 + b1i),
    # ke_i = exp(b2 + b2i), c_i = exp(b3 + b3i), so the ini() values are
    # log(fixed effect) and the eta variances are sigma^2.
    lkuptake_kidney <- log(0.667); label("First-order kidney uptake rate constant (1/h)") # Supplemental Table 2: ka_fixed = 0.667 h-1 (Eq. 3 'ka (uptake/absorption rate)')
    lkel <- log(0.012); label("Effective kidney clearance rate constant, biological plus physical decay (1/h)") # Supplemental Table 2: ke_fixed = 0.012 h-1 (Eq. 3 'ke (elimination/clearance rate)'; Teff = ln2/ke)
    ltiainv_kidney <- log(0.01062); label("Inverse of the normalized kidney time-integrated activity, c = 1/TIA (1/h)") # Supplemental Table 2 prints c_fixed = 1.062 '(MBq-1 h-1)'; read as 0.01062 h-1 (printed value scaled x100): Supplemental Table 1 individual fits on the same normalized data give c = 0.004-0.018 h-1 (geometric mean 0.0102), and A(4 h) = 1.02 at 0.01062 vs 0.0102 at 1.062

    etalkuptake_kidney ~ 0.56731 # Supplemental Table 2: sigma_ka = 0.7532 -> variance 0.7532^2
    etalkel ~ 0.08597 # Supplemental Table 2: sigma_ke = 0.2932 -> variance 0.2932^2
    etaltiainv_kidney ~ 0.12524 # Supplemental Table 2: sigma_c = 0.3539 -> variance 0.3539^2

    addSd <- fixed(0); label("Additive residual error of the fitted model; not reported by the source (unitless)") # Eq. 3: e ~ N(0, s2_err); s2_err is not printed, held at 0
    propSd <- fixed(0.05); label("Proportional measurement error of the virtual-patient generator (fraction)") # Methods, 'Generating Virtual Patient Kidney Time-Activity': 'Measurement error variance after normalization was set to 5% on average at each time point'
  })
  model({
    kuptake_kidney <- exp(lkuptake_kidney + etalkuptake_kidney)
    kel <- exp(lkel + etalkel)
    tiainv_kidney <- exp(ltiainv_kidney + etaltiainv_kidney)

    # Eq. 3: A(t) = ke*ka / (c*(ka - ke)) * (exp(-ke*t) - exp(-ka*t)).
    # A unit impulse into depot with f(depot) = ke/c reproduces it exactly,
    # and the integral of A over 0..Inf is 1/c, the paper's TIA.
    d/dt(depot) <- -kuptake_kidney * depot
    d/dt(kidney) <- kuptake_kidney * depot - kel * kidney
    f(depot) <- kel / tiainv_kidney

    kidney ~ add(addSd) + prop(propSd)
  })
}
