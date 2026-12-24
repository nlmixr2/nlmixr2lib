Zhang_2016_tilmicosin <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment first-order-absorption pharmacokinetic",
    "model for tilmicosin in plasma of healthy crossbred (Duroc x Large White x",
    "Landrace) pigs after a single 40 mg/kg oral dose (Zhang 2016). Zhang 2016",
    "fitted each pig individually in WinNonlin 5.2.1 and reports the mean",
    "biexponential coefficients and exponents of the plasma profile (Table 2: A =",
    "2.67 ug/mL, B = 0.09 ug/mL, alpha = 0.11 /h, beta = 0.002 /h). The",
    "absorption rate constant was not printed; it is back-solved from the",
    "reported mean Tmax (3.52 h) and independently reproduces the reported Cmax,",
    "AUC0-24 and MRT. The apparent central volume, clearance, intercompartmental",
    "clearance and peripheral volume are the standard transformation of that",
    "mean triexponential (oral) solution. All volumes and clearances are",
    "apparent (divided by the unknown oral bioavailability) and expressed per kg",
    "body weight. Only means of individual fits were reported, so no",
    "between-animal variability is encoded and the residual SD is fixed at zero:",
    "the model is for typical-value simulation. The pulmonary epithelial lining",
    "fluid profile in the same paper was analysed non-compartmentally and is not",
    "part of the model."
  )
  reference <- paste(
    "Zhang P, Hao H, Li J, Ahmad I, Cheng G, Chen D, Tao Y, Huang L, Wang Y,",
    "Dai M, Liu Z, Yuan Z (2016). The Epidemiologic and Pharmacodynamic Cutoff",
    "Values of Tilmicosin against Haemophilus parasuis. Front Microbiol 7:385.",
    "doi:10.3389/fmicb.2016.00385"
  )
  vignette <- "Zhang_2016_tilmicosin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "tilmicosin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tilmicosin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tilmicosin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (Duroc x Large White x Landrace crossbred)",
    n_subjects = 6,
    n_studies = 1,
    age_range = "10 weeks",
    weight_range = "28-33 kg",
    disease_state = "healthy",
    dose_range = "tilmicosin 40 mg/kg as a single oral dose",
    regions = "China",
    notes = paste(
      "Zhang 2016 Methods (Animals; PK Study Design): fourteen healthy",
      "10-week-old crossbred pigs weighing 28-33 kg from the Huazhong",
      "Agricultural University farm; two were used to develop the HPLC assay",
      "and twelve were randomised into two groups of six that each received",
      "tilmicosin 40 mg/kg orally (a dose chosen to match 400 mg/kg in feed).",
      "Group A (n = 6) supplied the plasma profiles the model is fitted to",
      "(sampled at 0, 0.5, 0.75, 1, 2, 3, 4, 5, 6, 8, 12, 24, 36, 48, 72 and",
      "96 h; the model was fitted from 0 to 72 h because concentrations fell",
      "below the 0.05 ug/mL LOQ afterwards). Group B (n = 6) supplied",
      "bronchoalveolar lavage samples for the epithelial lining fluid, analysed",
      "non-compartmentally. Sex was not reported. No race/ethnicity data apply."
    )
  )

  ini({
    # Two-compartment first-order absorption, no lag. Zhang 2016 Table 2 reports
    # the mean of the six individual WinNonlin plasma fits as the coefficients
    # and exponents of C = A*exp(-alpha*t) + B*exp(-beta*t) - (A + B)*exp(-ka*t):
    # A = 2.67 ug/mL, B = 0.09 ug/mL, alpha = 0.11 /h, beta = 0.002 /h (printed
    # in 'L/h', a unit slip for 1/h). ka is not printed. Setting dC/dt = 0 at the
    # reported mean Tmax = 3.52 h gives ka = 0.6021 /h; the reported Cmax = 1.57
    # ug/mL alone gives 0.6015 /h and the reported AUC0-24 = 20.13 ug*h/mL alone
    # gives 0.611 /h, and the same ka returns MRT0-72 = 16.50 h against the
    # reported MRT of 16.45 h. The four disposition parameters are the standard
    # transformation of that mean solution for the 40 mg/kg dose:
    #   X = A*(ka - alpha) + B*(ka - beta)  (= ka*Dose/(V/F))
    #   vc = ka*Dose/X
    #   k21 = (A*(ka - alpha)*beta + B*(ka - beta)*alpha)/X; k10 = alpha*beta/k21
    #   k12 = alpha + beta - k21 - k10; cl = k10*vc; q = k12*vc; vp = q/k21
    # Solving these back returns A, B, alpha and beta to the printed precision.
    lka <- fixed(log(0.6021)); label("First-order absorption rate constant (1/h)") # back-solved from Table 2 Tmax 3.52 h with Table 2 A, B, alpha, beta
    lcl <- fixed(log(0.61835)); label("Apparent clearance CL/F (L/h/kg)") # derived from Table 2 A, B, alpha, beta and ka; = Dose/AUC0-inf
    lvc <- fixed(log(17.606)); label("Apparent central volume of distribution Vc/F (L/kg)") # derived from Table 2 A, B, alpha, beta and ka
    lq <- fixed(log(1.2433)); label("Apparent intercompartmental clearance Q/F (L/h/kg)") # derived from Table 2 A, B, alpha, beta and ka
    lvp <- fixed(log(198.48)); label("Apparent peripheral volume of distribution Vp/F (L/kg)") # derived from Table 2 A, B, alpha, beta and ka

    addSd <- fixed(0); label("Additive residual SD on tilmicosin plasma concentration; not reported (ug/mL)") # Zhang 2016 reports no residual-error model
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
