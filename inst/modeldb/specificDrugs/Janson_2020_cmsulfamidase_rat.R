Janson_2020_cmsulfamidase_rat <- function() {
  description <- "Preclinical (rat). Serum / CSF / brain-interstitial-fluid distribution model for chemically modified recombinant human sulfamidase (CM-rhSulfamidase) after a single 30 mg/kg IV dose in awake, freely-moving male Sprague Dawley rats (Janson 2020): three-compartment serum disposition, an asymmetric central<->CSF exchange, and a transit-delayed central->brain-interstitial-fluid distribution with direct ISF-to-serum return. Enzyme-replacement candidate for mucopolysaccharidosis IIIA."
  reference <- "Janson J, Andersson G, Bergquist L, Eriksson M, Folgering JHA. Impact of chemical modification of sulfamidase on distribution to brain interstitial fluid and to CSF after an intravenous administration in awake, freely-moving rats. Mol Genet Metab Rep. 2020;22:100554. doi:10.1016/j.ymgmr.2019.100554"
  vignette <- "Janson_2020_sulfamidase_brain_distribution"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  # The brain-interstitial-fluid compartment uses the canonical physiologic
  # name `isf`; the serum->ISF path runs through one `transit1` delay
  # compartment. There are no genuinely paper-specific states in the
  # CM-rhSulfamidase model (the rhSulfamidase sibling model adds deep CSF /
  # ISF distribution compartments).
  compartmentData <- list(
    central = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "serum", verified = FALSE),
    peripheral2 = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "serum", verified = FALSE),
    csf = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "CSF", verified = TRUE),
    transit1 = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "brain ISF", verified = FALSE),
    isf = list(analyte = "CM-rhSulfamidase", units = "nmol", specimen = "brain ISF", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 7L,
    weight_range = "308-510 g across three experiments",
    disease_state = "healthy; enzyme-replacement model for MPS IIIA",
    dose_range = "single 30 mg/kg IV (tail vein)",
    notes = "Awake, freely-moving rats; serum, repeated cisterna-magna CSF, and push-pull prefrontal-cortex microdialysis brain ISF sampling to 100 h. Model fit in Phoenix WinNonlin by a population modelling approach; Table 2 CM-rhSulfamidase column. No IIV or residual-error magnitudes are reported (values in brackets are %RSE of the estimate), so the model is deterministic (typical-value)."
  )

  ini({
    # ----- Serum (three-compartment) disposition; Table 2 CM-rhSulfamidase.
    # Volumes stored in L/kg and clearances in L/kg/h (printed mL values x1e-3)
    # so that a molar (nmol/kg) dose yields serum concentration in nmol/L.
    lvc <- log(0.053); label("Central (serum) volume of distribution (L/kg)") # Table 2: V 53 mL/kg
    lcl <- log(0.011); label("Clearance from central (L/kg/h)") # Table 2: CL 11 mL/(kg*h)
    lvp <- log(0.027); label("First peripheral (serum compartment 2) volume (L/kg)") # Table 2: V2 27 mL/kg
    lq <- log(0.0076); label("Inter-compartmental clearance central<->peripheral1 (L/kg/h)") # Table 2: CL2 7.6 mL/(kg*h)
    lvp2 <- log(0.027); label("Second peripheral (serum compartment 3) volume (L/kg)") # Table 2: V3 27 mL/kg
    lq2 <- log(0.0012); label("Inter-compartmental clearance central<->peripheral2 (L/kg/h)") # Table 2: CL3 1.2 mL/(kg*h)

    # ----- CSF: asymmetric central<->CSF exchange. The paper fits directional
    # clearances CL_C_CSF (serum->CSF) and CL_CSF_C (CSF->serum); encoded here
    # as the canonical directional rate-constant pair k_central_csf / k_csf_central
    # (= clearance / source-compartment volume), the register's encoding for an
    # asymmetric plasma<->CSF partition.
    lv_csf <- log(0.001); label("CSF volume of distribution (L/kg)") # Table 2: CSF V 1.0 mL/kg
    lk_central_csf <- log(1.2e-3 / 53); label("Serum-to-CSF transfer rate constant (1/h)") # Table 2: CL to CSF 1.2e-3 mL/(kg*h) / Vc 53 mL/kg
    lk_csf_central <- log(0.36 / 1.0); label("CSF-to-serum transfer rate constant (1/h)") # Table 2: CL from CSF 0.36 mL/(kg*h) / Vcsf 1.0 mL/kg

    # ----- Brain interstitial fluid via a transit delay: serum -> transit1
    # (CL_C_BIF) -> brain ISF (ktrans), with direct ISF -> serum return
    # (CL_BIF_C). Transfer clearances encoded as rate constants as above.
    lvisf <- log(0.00018); label("Brain interstitial fluid volume of distribution (L/kg)") # Table 2: BIF V 0.18 mL/kg
    lk_central_transit1 <- log(2.1e-3 / 53); label("Serum-to-transit (brain ISF path) transfer rate constant (1/h)") # Table 2: CL to BIF 2.1e-3 mL/(kg*h) / Vc 53 mL/kg
    lktr <- log(0.15); label("Transit-to-brain-ISF rate constant ktrans (1/h)") # Table 2: ktrans 0.15 1/h
    lk_isf_central <- log(0.42 / 0.18); label("Brain-ISF-to-serum transfer rate constant (1/h)") # Table 2: CL from BIF 0.42 mL/(kg*h) / Vbif 0.18 mL/kg

    # ----- Residual error. Not reported in the source (Table 2 lists only
    # structural estimates and their %RSE); fixed to zero so the model is a
    # deterministic typical-value reproduction. See vignette "Errata".
    propSd <- fixed(0); label("Proportional residual error on serum CM-rhSulfamidase; ZERO - not reported in source (fraction)")
    propSd_Ccsf <- fixed(0); label("Proportional residual error on CSF CM-rhSulfamidase; ZERO - not reported in source (fraction)")
    propSd_Cisf <- fixed(0); label("Proportional residual error on brain-ISF CM-rhSulfamidase; ZERO - not reported in source (fraction)")
  })

  model({
    # Molecular weight used only to convert the mg dose to nmol: the serum
    # concentrations are reported on a monomer molar basis (the dimer's
    # unglycosylated MW is 110 kDa; monomer ~= 55 kDa). The 30 mg/kg dose then
    # gives an initial serum concentration consistent with the observed Cmax.
    mw_da <- 55000

    # Structural parameters.
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)
    v_csf <- exp(lv_csf)
    visf <- exp(lvisf)
    k_central_csf <- exp(lk_central_csf)
    k_csf_central <- exp(lk_csf_central)
    k_central_transit1 <- exp(lk_central_transit1)
    ktr <- exp(lktr)
    k_isf_central <- exp(lk_isf_central)

    # Concentrations (nmol/L). Drug compartments are tracked in nmol so that
    # amount / volume yields nmol/L directly.
    Cc <- central / vc
    Cp1 <- peripheral1 / vp
    Cp2 <- peripheral2 / vp2
    Ccsf <- csf / v_csf
    Cisf <- isf / visf

    # Serum three-compartment disposition plus the CSF and brain-ISF exchanges.
    d/dt(central) <- -cl * Cc -
      q * Cc + q * Cp1 -
      q2 * Cc + q2 * Cp2 -
      k_central_csf * central + k_csf_central * csf -
      k_central_transit1 * central + k_isf_central * isf
    d/dt(peripheral1) <- q * Cc - q * Cp1
    d/dt(peripheral2) <- q2 * Cc - q2 * Cp2

    # CSF (observed).
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf

    # Brain interstitial fluid (observed) fed through one transit compartment.
    d/dt(transit1) <- k_central_transit1 * central - ktr * transit1
    d/dt(isf) <- ktr * transit1 - k_isf_central * isf

    # Dose enters central; bioavailability converts the mg dose to nmol
    # (1 mg = 1e6 / mw_da nmol).
    f(central) <- 1e6 / mw_da

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
    Cisf ~ prop(propSd_Cisf)
  })
}
