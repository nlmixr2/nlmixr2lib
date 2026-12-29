Janson_2020_sulfamidase_rat <- function() {
  description <- "Preclinical (rat). Serum / CSF / brain-interstitial-fluid distribution model for recombinant human sulfamidase (rhSulfamidase) after a single 30 mg/kg IV dose in awake, freely-moving male Sprague Dawley rats (Janson 2020): three-compartment serum disposition, an asymmetric central<->CSF exchange with an added deep-CSF distribution compartment, and a transit-delayed central->brain-interstitial-fluid distribution with direct ISF-to-serum return and an added deep-ISF distribution compartment. Enzyme-replacement candidate for mucopolysaccharidosis IIIA; the unmodified comparator to CM-rhSulfamidase."
  reference <- "Janson J, Andersson G, Bergquist L, Eriksson M, Folgering JHA. Impact of chemical modification of sulfamidase on distribution to brain interstitial fluid and to CSF after an intravenous administration in awake, freely-moving rats. Mol Genet Metab Rep. 2020;22:100554. doi:10.1016/j.ymgmr.2019.100554"
  vignette <- "Janson_2020_sulfamidase_brain_distribution"
  paper_specific_parameters <- c(
    "lk_csf_csfdeep",
    "lk_csfdeep_csf",
    "lk_isf_isfdeep",
    "lk_isfdeep_isf",
    "lvcsfdeep",
    "lvisfdeep"
  )
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  # `csfdeep` and `isfdeep` are the paper's second distribution compartments
  # added for rhSulfamidase (Table 2 V4/CLCSF2 off the CSF compartment, and
  # V5/CLBIF2 off the brain-ISF compartment; Fig. 4 "CSF2" / "Brain
  # interstitial fluid 2"). They hold no observed concentration and do not
  # generalise, so they are declared paper-specific.
  paper_specific_compartments <- c("csfdeep", "isfdeep")

  compartmentData <- list(
    central = list(analyte = "rhSulfamidase", units = "nmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "rhSulfamidase", units = "nmol", specimen = "serum", verified = FALSE),
    peripheral2 = list(analyte = "rhSulfamidase", units = "nmol", specimen = "serum", verified = FALSE),
    csf = list(analyte = "rhSulfamidase", units = "nmol", specimen = "CSF", verified = TRUE),
    csfdeep = list(analyte = "rhSulfamidase", units = "nmol", specimen = "CSF", verified = FALSE),
    transit1 = list(analyte = "rhSulfamidase", units = "nmol", specimen = "brain ISF", verified = FALSE),
    isf = list(analyte = "rhSulfamidase", units = "nmol", specimen = "brain ISF", verified = TRUE),
    isfdeep = list(analyte = "rhSulfamidase", units = "nmol", specimen = "brain ISF", verified = FALSE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 7L,
    weight_range = "308-510 g across three experiments",
    disease_state = "healthy; enzyme-replacement model for MPS IIIA",
    dose_range = "single 30 mg/kg IV (tail vein)",
    notes = "Awake, freely-moving rats; serum, repeated cisterna-magna CSF, and push-pull prefrontal-cortex microdialysis brain ISF sampling to 100 h. Model fit in Phoenix WinNonlin by a population modelling approach; Table 2 rhSulfamidase column. rhSulfamidase required a second distribution compartment on both the CSF and brain-ISF compartments for an adequate fit. No IIV or residual-error magnitudes are reported (values in brackets are %RSE of the estimate), so the model is deterministic (typical-value)."
  )

  ini({
    # ----- Serum (three-compartment) disposition; Table 2 rhSulfamidase.
    # Volumes stored in L/kg and clearances in L/kg/h (printed mL values x1e-3)
    # so that a molar (nmol/kg) dose yields serum concentration in nmol/L.
    lvc <- log(0.021); label("Central (serum) volume of distribution (L/kg)") # Table 2: V 21 mL/kg
    lcl <- log(0.136); label("Clearance from central (L/kg/h)") # Table 2: CL 136 mL/(kg*h)
    lvp <- log(0.013); label("First peripheral (serum compartment 2) volume (L/kg)") # Table 2: V2 13 mL/kg
    lq <- log(0.00025); label("Inter-compartmental clearance central<->peripheral1 (L/kg/h)") # Table 2: CL2 0.25 mL/(kg*h)
    lvp2 <- log(0.001); label("Second peripheral (serum compartment 3) volume (L/kg)") # Table 2: V3 1.0 mL/kg
    lq2 <- log(0.0004); label("Inter-compartmental clearance central<->peripheral2 (L/kg/h)") # Table 2: CL3 0.40 mL/(kg*h)

    # ----- CSF: asymmetric central<->CSF exchange plus a deep-CSF distribution
    # compartment. Directional clearances encoded as the canonical rate-constant
    # pair (= clearance / source-compartment volume).
    lv_csf <- log(0.00056); label("CSF volume of distribution (L/kg)") # Table 2: CSF V 0.56 mL/kg
    lk_central_csf <- log(1.8e-3 / 21); label("Serum-to-CSF transfer rate constant (1/h)") # Table 2: CL to CSF 1.8e-3 mL/(kg*h) / Vc 21 mL/kg
    lk_csf_central <- log(0.43 / 0.56); label("CSF-to-serum transfer rate constant (1/h)") # Table 2: CL from CSF 0.43 mL/(kg*h) / Vcsf 0.56 mL/kg
    lvcsfdeep <- log(0.016); label("Deep-CSF (second distribution) volume (L/kg)") # Table 2: CSF V4 16 mL/kg
    lk_csf_csfdeep <- log(0.59 / 0.56); label("CSF-to-deep-CSF transfer rate constant (1/h)") # Table 2: CLCSF2 0.59 mL/(kg*h) / Vcsf 0.56 mL/kg
    lk_csfdeep_csf <- log(0.59 / 16); label("Deep-CSF-to-CSF transfer rate constant (1/h)") # Table 2: CLCSF2 0.59 mL/(kg*h) / V4 16 mL/kg

    # ----- Brain interstitial fluid via a transit delay (serum -> transit1 ->
    # brain ISF), direct ISF -> serum return, plus a deep-ISF distribution
    # compartment.
    lvisf <- log(0.017); label("Brain interstitial fluid volume of distribution (L/kg)") # Table 2: BIF V 17 mL/kg
    lk_central_transit1 <- log(1.3e-2 / 21); label("Serum-to-transit (brain ISF path) transfer rate constant (1/h)") # Table 2: CL to BIF 1.3e-2 mL/(kg*h) / Vc 21 mL/kg
    lktr <- log(1.2); label("Transit-to-brain-ISF rate constant ktrans (1/h)") # Table 2: ktrans 1.2 1/h
    lk_isf_central <- log(13 / 17); label("Brain-ISF-to-serum transfer rate constant (1/h)") # Table 2: CL from BIF 13 mL/(kg*h) / Vbif 17 mL/kg
    lvisfdeep <- log(0.312); label("Deep-brain-ISF (second distribution) volume (L/kg)") # Table 2: BIF V5 312 mL/kg
    lk_isf_isfdeep <- log(5.1 / 17); label("Brain-ISF-to-deep-ISF transfer rate constant (1/h)") # Table 2: CLBIF2 5.1 mL/(kg*h) / Vbif 17 mL/kg
    lk_isfdeep_isf <- log(5.1 / 312); label("Deep-ISF-to-brain-ISF transfer rate constant (1/h)") # Table 2: CLBIF2 5.1 mL/(kg*h) / V5 312 mL/kg

    # ----- Residual error. Not reported in the source; fixed to zero so the
    # model is a deterministic typical-value reproduction. See vignette "Errata".
    propSd <- fixed(0); label("Proportional residual error on serum rhSulfamidase; ZERO - not reported in source (fraction)")
    propSd_Ccsf <- fixed(0); label("Proportional residual error on CSF rhSulfamidase; ZERO - not reported in source (fraction)")
    propSd_Cisf <- fixed(0); label("Proportional residual error on brain-ISF rhSulfamidase; ZERO - not reported in source (fraction)")
  })

  model({
    # Molecular weight used only to convert the mg dose to nmol (monomer molar
    # basis; dimer unglycosylated MW 110 kDa, monomer ~= 55 kDa).
    mw_da <- 55000

    # Structural parameters.
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)
    v_csf <- exp(lv_csf)
    vcsfdeep <- exp(lvcsfdeep)
    visf <- exp(lvisf)
    visfdeep <- exp(lvisfdeep)
    k_central_csf <- exp(lk_central_csf)
    k_csf_central <- exp(lk_csf_central)
    k_csf_csfdeep <- exp(lk_csf_csfdeep)
    k_csfdeep_csf <- exp(lk_csfdeep_csf)
    k_central_transit1 <- exp(lk_central_transit1)
    ktr <- exp(lktr)
    k_isf_central <- exp(lk_isf_central)
    k_isf_isfdeep <- exp(lk_isf_isfdeep)
    k_isfdeep_isf <- exp(lk_isfdeep_isf)

    # Concentrations (nmol/L).
    Cc <- central / vc
    Cp1 <- peripheral1 / vp
    Cp2 <- peripheral2 / vp2
    Ccsf <- csf / v_csf
    Cisf <- isf / visf

    # Serum three-compartment disposition plus CSF and brain-ISF exchanges.
    d/dt(central) <- -cl * Cc -
      q * Cc + q * Cp1 -
      q2 * Cc + q2 * Cp2 -
      k_central_csf * central + k_csf_central * csf -
      k_central_transit1 * central + k_isf_central * isf
    d/dt(peripheral1) <- q * Cc - q * Cp1
    d/dt(peripheral2) <- q2 * Cc - q2 * Cp2

    # CSF (observed) with a deep-CSF distribution compartment.
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf -
      k_csf_csfdeep * csf + k_csfdeep_csf * csfdeep
    d/dt(csfdeep) <- k_csf_csfdeep * csf - k_csfdeep_csf * csfdeep

    # Brain interstitial fluid (observed) fed through one transit compartment,
    # with a deep-ISF distribution compartment.
    d/dt(transit1) <- k_central_transit1 * central - ktr * transit1
    d/dt(isf) <- ktr * transit1 - k_isf_central * isf -
      k_isf_isfdeep * isf + k_isfdeep_isf * isfdeep
    d/dt(isfdeep) <- k_isf_isfdeep * isf - k_isfdeep_isf * isfdeep

    # Dose enters central; bioavailability converts the mg dose to nmol.
    f(central) <- 1e6 / mw_da

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
    Cisf ~ prop(propSd_Cisf)
  })
}
