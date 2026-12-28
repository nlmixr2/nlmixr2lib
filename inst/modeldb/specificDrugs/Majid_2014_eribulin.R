Majid_2014_eribulin <- function() {
  description <- "Three-compartment population PK model for intravenous eribulin with linear elimination from the central compartment in adults with advanced solid tumors and locally advanced or metastatic breast cancer (Majid 2014; pooled phase 1, phase 2 and phase 3 data). Clearance and both intercompartmental clearances scale allometrically with body weight (exponent 0.75) and all three volumes linearly; clearance also rises with serum albumin and falls with alkaline phosphatase and total bilirubin. Exponential IIV on CL, V1, Q2, Q3 and V3; additive residual error on log-transformed concentrations (lognormal). Doses are in mg of eribulin free base."
  reference <- paste(
    "Majid O, Gupta A, Reyderman L, Olivo M, Hussein Z.",
    "Population pharmacometric analyses of eribulin in patients with locally",
    "advanced or metastatic breast cancer previously treated with anthracyclines",
    "and taxanes. J Clin Pharmacol. 2014;54(10):1134-1143. doi:10.1002/jcph.315.",
    "Table 1 as corrected after first online publication (correction notice on page 1).",
    "Covariate reference (median) values WT 68.7 kg, ALB 4.0 g/dL, ALP 132 U/L and",
    "bilirubin 0.5 mg/dL as printed in the reproduction of the Majid 2014 equations in",
    "Kawamura T, Kasai H, Fermanelli V, et al. Cancer Sci. 2018;109(9):2822-2829.",
    "doi:10.1111/cas.13708 (section 2.3).",
    sep = " "
  )
  vignette <- "Majid_2014_eribulin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # Majid 2014 Methods: 'The administered dose of eribulin was converted to the
  # free-base equivalent' (1.4 mg/m^2 eribulin mesylate = 1.23 mg/m^2 free
  # base). The states hold mg of free base; Cc is scaled from mg/L to ng/mL.
  compartmentData <- list(
    central = list(analyte = "eribulin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eribulin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "eribulin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Majid 2014 Table 1: CL, Q2 and Q3 scale as WGT^0.75 and V1, V2 and V3 as WGT, where WGT is the 'median corrected body weight ratio' WT / median. The median (68.7 kg) is not printed in the main paper (it is in Supplemental Table S2); the value is the one printed in Kawamura 2018 section 2.3, which reproduces the Majid 2014 equations.",
      source_name = "WGT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL with exponent 0.946 (Majid 2014 Results; Table 1 'Theta1ALB' = 0.95), centred at the median 4.0 g/dL (Kawamura 2018 section 2.3). The source column is in g/dL; model() converts g/L to g/dL (x 0.1).",
      source_name = "ALB"
    ),
    ALP = list(
      description = "Serum alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL with exponent -0.209 (Majid 2014 Results; Table 1 'Theta1ALP' = -0.21), centred at the median 132 U/L (Kawamura 2018 section 2.3).",
      source_name = "ALP"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL with exponent -0.180 (Majid 2014 Results; Table 1 'Theta1BILI' = -0.18), centred at the median 0.5 mg/dL (Kawamura 2018 section 2.3). The source column BILI is in mg/dL; model() converts umol/L to mg/dL (/ 17.1).",
      source_name = "BILI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 513L,
    n_studies = 9L,
    n_observations = 4093L,
    sex_female_pct = NA_real_,
    disease_state = "Advanced solid tumors (seven phase 1 studies) and locally advanced or metastatic breast cancer previously treated with anthracyclines and taxanes (phase 2 Study 211 and phase 3 Study 301); 384 of 513 patients (74.9%) had breast cancer",
    dose_range = "Eribulin mesylate IV over 2-5 minutes; 1.4 mg/m^2 (1.23 mg/m^2 free base) on days 1 and 8 of a 21-day cycle in Study 301, and the regimens of the phase 1 dose-finding studies (days 1, 8 and 15 where applicable). Doses are modelled as free base.",
    regions = "Multinational",
    notes = "Combined analysis of 4093 plasma concentrations from 513 patients: Study 301 contributed 660 observations from 173 patients (sparse, four samples in cycle 1) and Studies 101, 102, 103, 105, 108, 109, 110 and 211 contributed 3433 observations from 340 patients (Majid 2014 Results). Concentrations below the 0.2 ng/mL LLOQ were excluded. Baseline demographics are tabulated only in Supplemental Table S2; the population median body surface area was 1.74 m^2 (Methods). Age, sex, race, tumor type, ECOG status and creatinine clearance had no significant effect."
  )

  ini({
    # Table 1 (corrected): CL = Theta1CL * WGT^0.75 * ALB^Theta1ALB * ALP^Theta1ALP * BILI^Theta1BILI;
    # V1 = Theta1V1 * WGT; Q2 = Theta1Q2 * WGT^0.75; V2 = Theta1V2 * WGT;
    # Q3 = Theta1Q3 * WGT^0.75; V3 = Theta1V3 * WGT. Each covariate is a ratio
    # to its population median (Methods, 'Continuous covariates were centered at
    # the median').
    lcl <- log(3.11); label("Clearance CL at the median covariates (L/h)")                               # Table 1: Basal clearance Theta1CL = 3.11 L/h (RSE 2.57%)
    lvc <- log(4.06); label("Central volume V1 at the median weight (L)")                                # Table 1: Theta1V1 = 4.06 L (RSE 2.91%)
    lq <- log(2.64); label("Intercompartmental clearance Q2 at the median weight (L/h)")                 # Table 1: Theta1Q2 = 2.64 L/h (RSE 9.13%)
    lvp <- log(2.42); label("First peripheral volume V2 at the median weight (L)")                       # Table 1: Theta1V2 = 2.42 L (RSE 4.71%)
    lq2 <- log(6.60); label("Intercompartmental clearance Q3 at the median weight (L/h)")                # Table 1: Theta1Q3 = 6.60 L/h (RSE 2.59%)
    lvp2 <- log(121); label("Second peripheral volume V3 at the median weight (L)")                      # Table 1: Theta1V3 = 121 L (RSE 2.67%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on CL, Q2 and Q3 (unitless)")          # Table 1 equations: WGT^0.75 on CL, Q2 and Q3 (no estimate or RSE, i.e. fixed)
    cov_alb_cl <- 0.946; label("Power exponent of serum albumin on CL (unitless)")                         # Results: 'albumin concentration (exponent = 0.946)'; Table 1 Theta1ALB = 0.95 (RSE 21.50%)
    cov_alp_cl <- -0.209; label("Power exponent of alkaline phosphatase on CL (unitless)")                  # Results: 'ALP (exponent = -0.209)'; Table 1 Theta1ALP = -0.21 (RSE 17.80%)
    cov_tbili_cl <- -0.180; label("Power exponent of total bilirubin on CL (unitless)")                    # Results: 'bilirubin (exponent = -0.180)'; Table 1 Theta1BILI = -0.18 (RSE 29.30%)

    # Table 1 prints omega^2 to two decimals and the CV to three figures; the
    # printed CV equals sqrt(omega^2) (0.27 -> 52.0%), so the variances are
    # taken as CV^2 to keep the extra precision.
    etalcl ~ 0.2704  # Table 1: omega2 CL = 0.27 (RSE 9.56%), CV 52.0% -> 0.520^2
    etalvc ~ 0.145924  # Table 1: omega2 V1 = 0.15 (RSE 25.70%), CV 38.2% -> 0.382^2
    etalq ~ 0.139129  # Table 1: omega2 Q2 = 0.14 (RSE 36.0%), CV 37.3% -> 0.373^2
    etalq2 ~ 0.254016  # Table 1: omega2 Q3 = 0.25 (RSE 10.90%), CV 50.4% -> 0.504^2
    etalvp2 ~ 0.133956  # Table 1: omega2 V3 = 0.13 (RSE 13.10%), CV 36.6% -> 0.366^2

    expSd <- 0.240; label("Residual SD on the log scale (unitless)")                                     # Table 1: sigma2 prop = 0.06 (RSE 13.30%), CV 24.0% -> SD 0.240; fitted to log-transformed concentrations
  })

  model({
    # Majid 2014 equations use albumin in g/dL and bilirubin in mg/dL.
    alb_gdl <- ALB * 0.1 # g/L -> g/dL
    tbili_mgdl <- TBILI / 17.1 # umol/L -> mg/dL

    # Covariate ratios to the population medians (Kawamura 2018 section 2.3).
    wgt <- WT / 68.7

    cl <- exp(lcl + etalcl) * wgt^cov_wt_cl * (alb_gdl / 4.0)^cov_alb_cl * (ALP / 132)^cov_alp_cl * (tbili_mgdl / 0.5)^cov_tbili_cl
    vc <- exp(lvc + etalvc) * wgt
    q <- exp(lq + etalq) * wgt^cov_wt_cl
    vp <- exp(lvp) * wgt
    q2 <- exp(lq2 + etalq2) * wgt^cov_wt_cl
    vp2 <- exp(lvp2 + etalvp2) * wgt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg / L = ug/mL; x 1000 gives ng/mL (the 0.2 ng/mL LLOQ scale).
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
