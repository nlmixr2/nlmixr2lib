Glass_2022_icam1Nanoparticle_modelB_mouse <- function() {
  description <- "Preclinical (mouse). Physics-based multiscale PBPK model (model B) of ICAM-1-targeted nanoparticle (NP) biodistribution after an IV bolus into the venous blood: venous and arterial blood plus seven organs (lung, heart, kidney, liver, spleen, gut, other), each split into a vascular pool, an endothelial-cell (EC) bound pool and a tissue pool (23 linear ODEs). The pulmonary circuit runs heart -> lung -> heart, and gut and spleen drain into the liver vasculature. NP bind the endothelial surface with a diffusion-limited on-rate (Stokes-Einstein diffusion over the glycocalyx thickness, function of NP diameter) and an off-rate set by the size-dependent EC association constant, are taken into tissue by receptor-mediated transcytosis from the EC pool and by non-specific uptake from the vascular pool, and are degraded in every pool. Deterministic typical-value simulator with hand-tuned rate constants; no IIV or residual error."
  reference <- paste(
    "Glass E, Kulkarni S, Eng C, Feng S, Malavia A, Radhakrishnan R.",
    "Multiphysics pharmacokinetic model for targeted nanoparticles.",
    "Front Med Technol. 2022;4:934015. doi:10.3389/fmedt.2022.934015.",
    "Preprint: Physiologically based multiphysics pharmacokinetic model for",
    "determining the temporal biodistribution of targeted nanoparticles.",
    "bioRxiv 2022. doi:10.1101/2022.03.07.483218.",
    "Rate constants and physiological values from the authors' Julia notebook",
    "modelB_julia.ipynb (GitHub emmamglass/Multiscale-PBPK-Nanoparticle-Biodistribution-Model,",
    "commit dc9736aef4), which reproduces Figure 9 of the journal version;",
    "Kon / Koff relations from Section 2.5 and Supplementary Tables S1-S3.",
    sep = " "
  )
  vignette <- "Glass_2022_icam1Nanoparticle"
  units <- list(
    time = "s",
    dosing = "mol",
    concentration = "mol/L"
  )
  dosing <- "venous"

  compartmentData <- list(
    venous = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "not reported",
    weight_range = "not reported (organ weights averaged over male and female mice from Boswell et al.)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy mice (physiological parameters from Diehl and Morse and Boswell et al.); the comparison data set is the Dong 2019 biodistribution of 100 nm PEGylated gold NP.",
    dose_range = "Single IV bolus of 1 mol (relative amount) into the venous blood; outputs are read relative to the initial venous concentration.",
    regions = "Not applicable (in silico model, University of Pennsylvania).",
    notes = "No model was fitted to individual data. Physiological flows and volumes are literature values; Kon / Koff follow from NP diameter (Section 2.5.2); Kdeg, Kup and KNS were hand-tuned by local sensitivity analysis against digitised Dong 2019 %ID per organ (Section 2.5.3).",
    scope_note = "Deterministic typical-value simulator: no inter-individual variability and no residual-error model. Time in seconds; the paper simulates 0-10000 s."
  )

  paper_specific_parameters <- c("np_diam")

  ini({
    # Hand-tuned rate constants (1/s). Section 2.5.3: 'the values of Kdegi,
    # KNSi, Kupi were changed incrementally so the output curve closely
    # resembled that of an experimental data set'; nothing was estimated,
    # hence fixed(). Values are the matrix `p` of modelB_julia.ipynb, which
    # reproduces Figure 9. Supplementary Table S4 'Model B' prints a
    # different set (the MATLAB ModelB.m values) that does not reproduce
    # Figure 9; it is quoted after each line for comparison.
    lkdeg_lung <- fixed(log(2e-6)); label("NP degradation rate constant in lung pools Kdeg_lung (1/s)") # modelB_julia.ipynb p[1,1]; Table S4 = 2e-8
    lkdeg_heart <- fixed(log(2e-6)); label("NP degradation rate constant in heart pools Kdeg_heart (1/s)") # p[2,1]; Table S4 = 2e-6
    lkdeg_kidney <- fixed(log(4e-4)); label("NP degradation rate constant in kidney pools Kdeg_kidney (1/s)") # p[3,1]; Table S4 = 0.002
    lkdeg_liver <- fixed(log(5e-6)); label("NP degradation rate constant in liver pools Kdeg_liver (1/s)") # p[4,1]; Table S4 = 5e-6
    lkdeg_spleen <- fixed(log(2e-5)); label("NP degradation rate constant in spleen pools Kdeg_spleen (1/s)") # p[5,1]; Table S4 = 1e-6
    lkdeg_gut <- fixed(log(3.3e-5)); label("NP degradation rate constant in gut pools Kdeg_gut (1/s)") # p[6,1]; Table S4 = 3.3e-6
    lkdeg_other <- fixed(log(3.3e-5)); label("NP degradation rate constant in other-tissue pools Kdeg_other (1/s)") # p[7,1]; Table S4 = 3.3e-4
    lkdeg_blood <- fixed(log(1 / 6000)); label("NP degradation rate constant in venous and arterial blood Kdeg_vein (1/s)") # modelB_julia.ipynb K_deg_vein = 1/6000; Table S4 = 1.67e-6

    lkup_lung <- fixed(log(1)); label("Receptor-mediated EC-to-tissue uptake rate constant in lung Kup_lung (1/s)") # p[1,2]; Table S4 = 100
    lkup_heart <- fixed(log(0.1)); label("Receptor-mediated EC-to-tissue uptake rate constant in heart Kup_heart (1/s)") # p[2,2]; Table S4 = 0.025
    lkup_kidney <- fixed(log(0.0033)); label("Receptor-mediated EC-to-tissue uptake rate constant in kidney Kup_kidney (1/s)") # p[3,2]; Table S4 = 0.005
    lkup_liver <- fixed(log(0.005)); label("Receptor-mediated EC-to-tissue uptake rate constant in liver Kup_liver (1/s)") # p[4,2]; Table S4 = 100
    lkup_spleen <- fixed(log(0.08)); label("Receptor-mediated EC-to-tissue uptake rate constant in spleen Kup_spleen (1/s)") # p[5,2]; Table S4 = 3
    lkup_gut <- fixed(log(0.01)); label("Receptor-mediated EC-to-tissue uptake rate constant in gut Kup_gut (1/s)") # p[6,2]; Table S4 = 1e-3
    lkup_other <- fixed(log(0.01)); label("Receptor-mediated EC-to-tissue uptake rate constant in other tissue Kup_other (1/s)") # p[7,2]; Table S4 = 1e-3

    lkupns_lung <- fixed(log(1)); label("Non-specific vascular-to-tissue uptake rate constant in lung KNS_lung (1/s)") # p[1,3]; Table S4 = 100
    lkupns_heart <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in heart KNS_heart (1/s)") # p[2,3]; Table S4 = 0.025
    lkupns_kidney <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in kidney KNS_kidney (1/s)") # p[3,3]; Table S4 = 0.0014
    lkupns_liver <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in liver KNS_liver (1/s)") # p[4,3]; Table S4 = 100
    lkupns_spleen <- fixed(log(0.014)); label("Non-specific vascular-to-tissue uptake rate constant in spleen KNS_spleen (1/s)") # p[5,3]; Table S4 = 2.25
    lkupns_gut <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in gut KNS_gut (1/s)") # p[6,3]; Table S4 = 2e-5
    lkupns_other <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in other tissue KNS_other (1/s)") # p[7,3]; Table S4 = 2e-5

    # NP diameter that sets Kon and Koff (Section 2.5.2; Supplementary
    # Tables S1-S3 tabulate 4, 15, 50, 79 and 100 nm). Models A and B are
    # run at 100 nm (modelB_julia.ipynb uses row 5 of the size grid).
    np_diam <- fixed(100); label("Nanoparticle diameter (nm)") # modelB_julia.ipynb K_i_on[5, :]; Table S1 a = 100
  })

  model({
    # Physiological constants from modelB_julia.ipynb. Section 2.5.1 derives
    # them from Diehl and Morse (flows per gram, vascular and interstitial
    # volumes per gram) and Boswell et al. (organ weights). Flows are given
    # in uL/min and volumes in uL, converted to L/s and L.
    q_lung <- 74.83758415 / 60e6
    q_kidney <- 763.9168803 / 60e6
    q_liver <- 284.6716878 / 60e6
    q_spleen <- 224.48828292 / 60e6
    q_gut <- 333 / 60e6
    q_other <- 1000 / 60e6
    v_lung_vas <- 43.65525742e-6
    v_heart_vas <- 20.04395171e-6
    v_kidney_vas <- 1018.55584e-6
    v_liver_vas <- 127.7673516e-6
    v_spleen_vas <- 2.226207538e-6
    v_gut_vas <- 90e-6
    v_other_vas <- 750e-6
    v_lung <- 33.26114851e-6
    v_heart <- 16.03516137e-6
    v_kidney <- 56.02057122e-6
    v_liver <- 75.3542703e-6
    v_spleen <- 7.91726e-6
    v_gut <- 20e-6
    v_other <- 1000e-6
    # Venous and arterial blood volumes are equal (Section 2.5.1).
    v_venous <- 466.9e-6
    v_arterial <- 466.9e-6
    # Eq 8: Qhep = Qliver + Qspleen + Qgut; the venous return is kidney +
    # hepatic + other.
    q_hep <- q_liver + q_spleen + q_gut
    q_venous <- q_kidney + q_hep + q_other

    # Kon = D / l^2 with Stokes-Einstein D = kB*T / (6*pi*mu*r) (Section
    # 2.5.2); kB, T, mu and the glycocalyx thickness l as coded by the
    # authors. r = diameter / 2, converted from nm to m.
    k_boltzmann <- 1.36e-23
    temp_body <- 310
    mu_blood <- 0.0037
    l_glycocalyx <- 1e-7
    kon <- k_boltzmann * temp_body / (6 * pi * mu_blood * (np_diam / 2) * 1e-9) / l_glycocalyx^2

    # log(KEC) is linear in NP radius (Section 2.5.2, from McKenzie et al.
    # Figure 9): slope (22 - 4) / (500 - 50) * 3.9 per nm of radius, through
    # the 100 nm value of Ramakrishnan et al. (Supplementary Table S3, a =
    # 100 nm). The heart value does not change with size (Table S3).
    kec_slope <- (22 - 4) / (500 - 50) * 3.9
    lnkec_lung <- log(1.23e42) + kec_slope * (np_diam / 2 - 50)
    lnkec_heart <- log(10.6565662)
    lnkec_kidney <- log(41793.3924) + kec_slope * (np_diam / 2 - 50)
    lnkec_liver <- log(2.28e12) + kec_slope * (np_diam / 2 - 50)
    lnkec_spleen <- log(7.74e21) + kec_slope * (np_diam / 2 - 50)
    lnkec_gut <- log(3.33e15) + kec_slope * (np_diam / 2 - 50)
    lnkec_other <- log(3.33e15) + kec_slope * (np_diam / 2 - 50)
    # Koff = Kon / log(KEC) (Section 2.5.1; Supplementary Table S2).
    koff_lung <- kon / lnkec_lung
    koff_heart <- kon / lnkec_heart
    koff_kidney <- kon / lnkec_kidney
    koff_liver <- kon / lnkec_liver
    koff_spleen <- kon / lnkec_spleen
    koff_gut <- kon / lnkec_gut
    koff_other <- kon / lnkec_other

    kdeg_lung <- exp(lkdeg_lung)
    kdeg_heart <- exp(lkdeg_heart)
    kdeg_kidney <- exp(lkdeg_kidney)
    kdeg_liver <- exp(lkdeg_liver)
    kdeg_spleen <- exp(lkdeg_spleen)
    kdeg_gut <- exp(lkdeg_gut)
    kdeg_other <- exp(lkdeg_other)
    kdeg_blood <- exp(lkdeg_blood)
    kup_lung <- exp(lkup_lung)
    kup_heart <- exp(lkup_heart)
    kup_kidney <- exp(lkup_kidney)
    kup_liver <- exp(lkup_liver)
    kup_spleen <- exp(lkup_spleen)
    kup_gut <- exp(lkup_gut)
    kup_other <- exp(lkup_other)
    kupns_lung <- exp(lkupns_lung)
    kupns_heart <- exp(lkupns_heart)
    kupns_kidney <- exp(lkupns_kidney)
    kupns_liver <- exp(lkupns_liver)
    kupns_spleen <- exp(lkupns_spleen)
    kupns_gut <- exp(lkupns_gut)
    kupns_other <- exp(lkupns_other)

    # States are NP amounts (mol), so each flow term is Q * amount / V. The
    # equations follow modelB_julia.ipynb, which is the amount form of
    # Equations 6-13.
    # Venous blood (Eq 8)
    d/dt(venous) <- q_kidney * kidney_vas / v_kidney_vas + q_hep * liver_vas / v_liver_vas +
      q_other * other_vas / v_other_vas - q_venous * venous / v_venous - kdeg_blood * venous
    # Arterial blood (Eq 9): fed by the heart outflow, feeds kidney, liver,
    # spleen, gut and other.
    d/dt(arterial) <- q_venous * heart_vas / v_heart_vas -
      (q_kidney + q_liver + q_spleen + q_gut + q_other) * arterial / v_arterial - kdeg_blood * arterial
    # Organ vascular pools (Eqs 10-13)
    d/dt(lung_vas) <- q_lung * heart_vas / v_heart_vas - q_lung * lung_vas / v_lung_vas -
      kon * lung_vas + koff_lung * lung_ec - kupns_lung * lung_vas - kdeg_lung * lung_vas
    d/dt(heart_vas) <- q_venous * venous / v_venous + q_lung * lung_vas / v_lung_vas -
      (q_lung + q_venous) * heart_vas / v_heart_vas -
      kon * heart_vas + koff_heart * heart_ec - kupns_heart * heart_vas - kdeg_heart * heart_vas
    d/dt(kidney_vas) <- q_kidney * arterial / v_arterial - q_kidney * kidney_vas / v_kidney_vas -
      kon * kidney_vas + koff_kidney * kidney_ec - kupns_kidney * kidney_vas - kdeg_kidney * kidney_vas
    d/dt(liver_vas) <- q_spleen * spleen_vas / v_spleen_vas + q_gut * gut_vas / v_gut_vas +
      q_liver * arterial / v_arterial - q_hep * liver_vas / v_liver_vas -
      kon * liver_vas + koff_liver * liver_ec - kupns_liver * liver_vas - kdeg_liver * liver_vas
    d/dt(spleen_vas) <- q_spleen * arterial / v_arterial - q_spleen * spleen_vas / v_spleen_vas -
      kon * spleen_vas + koff_spleen * spleen_ec - kupns_spleen * spleen_vas - kdeg_spleen * spleen_vas
    d/dt(gut_vas) <- q_gut * arterial / v_arterial - q_gut * gut_vas / v_gut_vas -
      kon * gut_vas + koff_gut * gut_ec - kupns_gut * gut_vas - kdeg_gut * gut_vas
    d/dt(other_vas) <- q_other * arterial / v_arterial - q_other * other_vas / v_other_vas -
      kon * other_vas + koff_other * other_ec - kupns_other * other_vas - kdeg_other * other_vas
    # Endothelial-cell bound pools (Eq 6)
    d/dt(lung_ec) <- kon * lung_vas - (koff_lung + kup_lung + kdeg_lung) * lung_ec
    d/dt(heart_ec) <- kon * heart_vas - (koff_heart + kup_heart + kdeg_heart) * heart_ec
    d/dt(kidney_ec) <- kon * kidney_vas - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec
    d/dt(liver_ec) <- kon * liver_vas - (koff_liver + kup_liver + kdeg_liver) * liver_ec
    d/dt(spleen_ec) <- kon * spleen_vas - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec
    d/dt(gut_ec) <- kon * gut_vas - (koff_gut + kup_gut + kdeg_gut) * gut_ec
    d/dt(other_ec) <- kon * other_vas - (koff_other + kup_other + kdeg_other) * other_ec
    # Tissue pools (Eq 7)
    d/dt(lung) <- kup_lung * lung_ec + kupns_lung * lung_vas - kdeg_lung * lung
    d/dt(heart) <- kup_heart * heart_ec + kupns_heart * heart_vas - kdeg_heart * heart
    d/dt(kidney) <- kup_kidney * kidney_ec + kupns_kidney * kidney_vas - kdeg_kidney * kidney
    d/dt(liver) <- kup_liver * liver_ec + kupns_liver * liver_vas - kdeg_liver * liver
    d/dt(spleen) <- kup_spleen * spleen_ec + kupns_spleen * spleen_vas - kdeg_spleen * spleen
    d/dt(gut) <- kup_gut * gut_ec + kupns_gut * gut_vas - kdeg_gut * gut
    d/dt(other) <- kup_other * other_ec + kupns_other * other_vas - kdeg_other * other

    # Venous blood NP concentration, and tissue concentrations (mol/L).
    # Figure 9 plots each tissue concentration relative to the initial
    # venous concentration, i.e. C<organ> * v_venous / dose.
    Cc <- venous / v_venous
    Clung <- lung / v_lung
    Cheart <- heart / v_heart
    Ckidney <- kidney / v_kidney
    Cliver <- liver / v_liver
    Cspleen <- spleen / v_spleen
    Cgut <- gut / v_gut
    Cother <- other / v_other
  })
}
