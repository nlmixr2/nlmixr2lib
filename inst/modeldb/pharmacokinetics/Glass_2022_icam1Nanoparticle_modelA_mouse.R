Glass_2022_icam1Nanoparticle_modelA_mouse <- function() {
  description <- "Preclinical (mouse). Physics-based multiscale PBPK model (model A, the simpler configuration) of ICAM-1-targeted nanoparticle (NP) biodistribution after an IV bolus into the venous blood: venous and arterial blood plus five organs (lung, heart, kidney, liver, spleen) perfused in parallel from the arteries and draining to the veins, each organ split into a vascular pool, an endothelial-cell (EC) bound pool and a tissue pool (17 linear ODEs). No blood degradation. NP bind the endothelial surface with a diffusion-limited on-rate (Stokes-Einstein diffusion over the glycocalyx thickness, function of NP diameter) and an off-rate set by the size-dependent EC association constant, are taken into tissue by receptor-mediated transcytosis from the EC pool and by non-specific uptake from the vascular pool, and are degraded in every pool. Deterministic typical-value simulator with hand-tuned rate constants; no IIV or residual error."
  reference <- paste(
    "Glass E, Kulkarni S, Eng C, Feng S, Malavia A, Radhakrishnan R.",
    "Multiphysics pharmacokinetic model for targeted nanoparticles.",
    "Front Med Technol. 2022;4:934015. doi:10.3389/fmedt.2022.934015.",
    "Preprint: Physiologically based multiphysics pharmacokinetic model for",
    "determining the temporal biodistribution of targeted nanoparticles.",
    "bioRxiv 2022. doi:10.1101/2022.03.07.483218.",
    "Rate constants and physiological values from the authors' Julia notebook",
    "modelA_julia.ipynb (GitHub emmamglass/Multiscale-PBPK-Nanoparticle-Biodistribution-Model,",
    "commit dc9736aef4), which reproduces Figure 8 of the journal version;",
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
    lung = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE)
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
    # hence fixed(). Values are rows 1-5 of the matrix `p` of
    # modelA_julia.ipynb, which reproduces Figure 8. Supplementary Table S4
    # 'Model A' prints a different set (the MATLAB ModelA.m values) that does
    # not reproduce Figure 8; it is quoted after each line for comparison.
    lkdeg_lung <- fixed(log(2e-4)); label("NP degradation rate constant in lung pools Kdeg_lung (1/s)") # modelA_julia.ipynb p[1,1]; Table S4 = 2e-6
    lkdeg_heart <- fixed(log(2e-6)); label("NP degradation rate constant in heart pools Kdeg_heart (1/s)") # p[2,1]; Table S4 = 2e-6
    lkdeg_kidney <- fixed(log(5e-4)); label("NP degradation rate constant in kidney pools Kdeg_kidney (1/s)") # p[3,1]; Table S4 = 0.002
    lkdeg_liver <- fixed(log(5e-6)); label("NP degradation rate constant in liver pools Kdeg_liver (1/s)") # p[4,1]; Table S4 = 5e-5
    lkdeg_spleen <- fixed(log(5e-5)); label("NP degradation rate constant in spleen pools Kdeg_spleen (1/s)") # p[5,1]; Table S4 = 5e-6

    lkup_lung <- fixed(log(1)); label("Receptor-mediated EC-to-tissue uptake rate constant in lung Kup_lung (1/s)") # p[1,2]; Table S4 = 1000
    lkup_heart <- fixed(log(0.1)); label("Receptor-mediated EC-to-tissue uptake rate constant in heart Kup_heart (1/s)") # p[2,2]; Table S4 = 0.0059
    lkup_kidney <- fixed(log(3.35e-3)); label("Receptor-mediated EC-to-tissue uptake rate constant in kidney Kup_kidney (1/s)") # p[3,2]; Table S4 = 1e-3
    lkup_liver <- fixed(log(0.005)); label("Receptor-mediated EC-to-tissue uptake rate constant in liver Kup_liver (1/s)") # p[4,2]; Table S4 = 100
    lkup_spleen <- fixed(log(0.1)); label("Receptor-mediated EC-to-tissue uptake rate constant in spleen Kup_spleen (1/s)") # p[5,2]; Table S4 = 0.0556

    lkupns_lung <- fixed(log(1)); label("Non-specific vascular-to-tissue uptake rate constant in lung KNS_lung (1/s)") # p[1,3]; Table S4 = 1000
    lkupns_heart <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in heart KNS_heart (1/s)") # p[2,3]; Table S4 = 0.01
    lkupns_kidney <- fixed(log(0.002)); label("Non-specific vascular-to-tissue uptake rate constant in kidney KNS_kidney (1/s)") # p[3,3]; Table S4 = 1e-3
    lkupns_liver <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in liver KNS_liver (1/s)") # p[4,3]; Table S4 = 100
    lkupns_spleen <- fixed(log(1.43e-2)); label("Non-specific vascular-to-tissue uptake rate constant in spleen KNS_spleen (1/s)") # p[5,3]; Table S4 = 0.05

    # NP diameter that sets Kon and Koff (Section 2.5.2; Supplementary
    # Tables S1-S3 tabulate 4, 15, 50, 79 and 100 nm). Models A and B are
    # run at 100 nm (modelA_julia.ipynb uses row 5 of the size grid).
    np_diam <- fixed(100); label("Nanoparticle diameter (nm)") # modelA_julia.ipynb K_i_on[5, :]; Table S1 a = 100
  })

  model({
    # Physiological constants from modelA_julia.ipynb. Section 2.5.1 derives
    # them from Diehl and Morse (flows per gram, vascular and interstitial
    # volumes per gram) and Boswell et al. (organ weights). Flows are given
    # in uL/min and volumes in uL, converted to L/s and L. The model A lung
    # flow (1100.8 uL/min) differs from model B (74.8 uL/min) as coded.
    q_lung <- 1100.83758415 / 60e6
    q_heart <- 138.673326 / 60e6
    q_kidney <- 763.9168803 / 60e6
    q_liver <- 284.6716878 / 60e6
    q_spleen <- 224.48828292 / 60e6
    v_lung_vas <- 43.65525742e-6
    v_heart_vas <- 20.04395171e-6
    v_kidney_vas <- 1018.55584e-6
    v_liver_vas <- 127.7673516e-6
    v_spleen_vas <- 2.226207538e-6
    v_lung <- 33.26114851e-6
    v_heart <- 16.03516137e-6
    v_kidney <- 56.02057122e-6
    v_liver <- 75.3542703e-6
    v_spleen <- 7.91726e-6
    # Venous and arterial blood volumes are equal (Section 2.5.1); the
    # authors' code divides the arterial amount by the venous volume.
    v_venous <- 466.9e-6
    # Total flow is the sum of the organ flows (Section 2.5.1).
    q_total <- q_lung + q_heart + q_kidney + q_liver + q_spleen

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
    # Koff = Kon / log(KEC) (Section 2.5.1; Supplementary Table S2).
    koff_lung <- kon / lnkec_lung
    koff_heart <- kon / lnkec_heart
    koff_kidney <- kon / lnkec_kidney
    koff_liver <- kon / lnkec_liver
    koff_spleen <- kon / lnkec_spleen

    kdeg_lung <- exp(lkdeg_lung)
    kdeg_heart <- exp(lkdeg_heart)
    kdeg_kidney <- exp(lkdeg_kidney)
    kdeg_liver <- exp(lkdeg_liver)
    kdeg_spleen <- exp(lkdeg_spleen)
    kup_lung <- exp(lkup_lung)
    kup_heart <- exp(lkup_heart)
    kup_kidney <- exp(lkup_kidney)
    kup_liver <- exp(lkup_liver)
    kup_spleen <- exp(lkup_spleen)
    kupns_lung <- exp(lkupns_lung)
    kupns_heart <- exp(lkupns_heart)
    kupns_kidney <- exp(lkupns_kidney)
    kupns_liver <- exp(lkupns_liver)
    kupns_spleen <- exp(lkupns_spleen)

    # States are NP amounts (mol), so each flow term is Q * amount / V. The
    # equations follow modelA_julia.ipynb, the amount form of Equations
    # 3-7. Equations 3 and 4 also print a blood degradation term that the
    # code (and so Figure 8) omits.
    # Venous blood (Eq 3): every organ drains to the veins.
    d/dt(venous) <- q_lung * lung_vas / v_lung_vas + q_heart * heart_vas / v_heart_vas +
      q_kidney * kidney_vas / v_kidney_vas + q_liver * liver_vas / v_liver_vas +
      q_spleen * spleen_vas / v_spleen_vas - q_total * venous / v_venous
    # Arterial blood (Eq 4): fed by the whole venous return.
    d/dt(arterial) <- q_total * venous / v_venous - q_total * arterial / v_venous
    # Organ vascular pools (Eq 5)
    d/dt(lung_vas) <- q_lung * arterial / v_venous - q_lung * lung_vas / v_lung_vas -
      kon * lung_vas + koff_lung * lung_ec - kupns_lung * lung_vas - kdeg_lung * lung_vas
    d/dt(heart_vas) <- q_heart * arterial / v_venous - q_heart * heart_vas / v_heart_vas -
      kon * heart_vas + koff_heart * heart_ec - kupns_heart * heart_vas - kdeg_heart * heart_vas
    d/dt(kidney_vas) <- q_kidney * arterial / v_venous - q_kidney * kidney_vas / v_kidney_vas -
      kon * kidney_vas + koff_kidney * kidney_ec - kupns_kidney * kidney_vas - kdeg_kidney * kidney_vas
    d/dt(liver_vas) <- q_liver * arterial / v_venous - q_liver * liver_vas / v_liver_vas -
      kon * liver_vas + koff_liver * liver_ec - kupns_liver * liver_vas - kdeg_liver * liver_vas
    d/dt(spleen_vas) <- q_spleen * arterial / v_venous - q_spleen * spleen_vas / v_spleen_vas -
      kon * spleen_vas + koff_spleen * spleen_ec - kupns_spleen * spleen_vas - kdeg_spleen * spleen_vas
    # Endothelial-cell bound pools (Eq 6)
    d/dt(lung_ec) <- kon * lung_vas - (koff_lung + kup_lung + kdeg_lung) * lung_ec
    d/dt(heart_ec) <- kon * heart_vas - (koff_heart + kup_heart + kdeg_heart) * heart_ec
    d/dt(kidney_ec) <- kon * kidney_vas - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec
    d/dt(liver_ec) <- kon * liver_vas - (koff_liver + kup_liver + kdeg_liver) * liver_ec
    d/dt(spleen_ec) <- kon * spleen_vas - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec
    # Tissue pools (Eq 7)
    d/dt(lung) <- kup_lung * lung_ec + kupns_lung * lung_vas - kdeg_lung * lung
    d/dt(heart) <- kup_heart * heart_ec + kupns_heart * heart_vas - kdeg_heart * heart
    d/dt(kidney) <- kup_kidney * kidney_ec + kupns_kidney * kidney_vas - kdeg_kidney * kidney
    d/dt(liver) <- kup_liver * liver_ec + kupns_liver * liver_vas - kdeg_liver * liver
    d/dt(spleen) <- kup_spleen * spleen_ec + kupns_spleen * spleen_vas - kdeg_spleen * spleen

    # Venous blood NP concentration, and tissue concentrations (mol/L).
    # Figure 8 plots each tissue concentration relative to the initial
    # venous concentration, i.e. C<organ> * v_venous / dose.
    Cc <- venous / v_venous
    Clung <- lung / v_lung
    Cheart <- heart / v_heart
    Ckidney <- kidney / v_kidney
    Cliver <- liver / v_liver
    Cspleen <- spleen / v_spleen
  })
}
