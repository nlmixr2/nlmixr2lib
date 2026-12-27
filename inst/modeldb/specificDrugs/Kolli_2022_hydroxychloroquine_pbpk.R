Kolli_2022_hydroxychloroquine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, lysosomal ion-trapping, mrgsolve). Flow-limited",
    "whole-body physiologically based pharmacokinetic model of",
    "hydroxychloroquine (HCQ) in a 70 kg human, built to predict pulmonary",
    "and systemic exposure after oral, intravenous or inhaled dosing for a",
    "theoretical COVID-19 treatment exercise (clinical efficacy was not",
    "established). Ten non-pulmonary tissues (brain, heart, kidney, liver,",
    "gut, spleen, muscle, skin, slow [bone+fat], remainder), arterial and",
    "venous blood and a gut lumen depot, plus a four-region respiratory",
    "tract (upper, conducting, transitional and pulmonary airways), each",
    "lung region split into mucus/surfactant, periciliary layer, cytosol,",
    "interstitial and vascular spaces. Every tissue and lung cytosol nests",
    "an acidic lysosomal sub-compartment; the diprotic weak base partitions",
    "across each membrane by the Trapp diffusive-flux (Nernst-Planck plus",
    "Fick) ion-trapping model, concentrating in lysosomes by pH-dependent",
    "trapping. A P-glycoprotein efflux transporter pumps the unbound neutral",
    "fraction from lung cytosol toward the airway surface; hepatic (linear",
    "CL) and renal (glomerular filtration plus saturable tubular) clearance",
    "remove drug. Deterministic typical-value model: no between-subject or",
    "residual variability. 46 ODE states; concentrations in ng/mL, time in",
    "minutes.",
    sep = " "
  )
  reference <- paste(
    "Kolli AR, Zivkovic Semren T, Bovard D, Majeed S, van der Toorn M,",
    "Scheuner S, et al. Pulmonary Delivery of Aerosolized Chloroquine and",
    "Hydroxychloroquine to Treat COVID-19: In Vitro Experimentation to Human",
    "Dosing Predictions. AAPS J. 2022;24(1):33. doi:10.1208/s12248-021-00666-x.",
    "Structure and parameters from the deposited mrgsolve model code",
    "(Supplementary Information) and Tables I, III, IV and V.",
    sep = " "
  )
  vignette <- "Kolli_2022_chloroquine_hydroxychloroquine_pbpk"
  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  # Default dose: oral, into the gut lumen depot (bioavailability = foral).
  # The venous blood compartment (a_venous) takes an intravenous dose and the
  # four airway mucus compartments take an inhaled (deposited) dose; because
  # every state except `gut` is a CONCENTRATION, an intravenous or inhaled
  # amount must be divided by the receiving compartment volume in the event
  # table (see the validation vignette).
  dosing <- "gut"

  covariateData <- list()

  # Every tissue/lung compartment holds a CONCENTRATION (ng/mL), reconstructed
  # from the deposited mrgsolve ODEs (the `A`-prefixed state names in the
  # source are concentrations, confirmed by dimensional analysis of the gut
  # mass-balance term). `gut` is the only amount state (ng).
  .conc <- function(specimen, analyte = "hydroxychloroquine") {
    list(analyte = analyte, units = "ng/mL", specimen = specimen, verified = TRUE)
  }
  compartmentData <- list(
    a_arterial = .conc("whole blood"),
    a_venous = .conc("whole blood"),
    a_brain = .conc("tissue"),
    a_brain_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_heart = .conc("tissue"),
    a_heart_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_kidney = .conc("tissue"),
    a_kidney_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_liver = .conc("tissue"),
    a_liver_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_gi = .conc("tissue"),
    a_gi_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_spleen = .conc("tissue"),
    a_spleen_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_muscle = .conc("tissue"),
    a_muscle_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_skin = .conc("tissue"),
    a_skin_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_slow = .conc("tissue"),
    a_slow_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_other = .conc("tissue"),
    a_other_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_ua_mucus = .conc("epithelial lining fluid"),
    a_ua_pcl = .conc("epithelial lining fluid", "hydroxychloroquine (periciliary layer)"),
    a_ua_cyt = .conc("tissue"),
    a_ua_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_ua_inter = .conc("tissue", "hydroxychloroquine (interstitial)"),
    a_ua_vas = .conc("whole blood"),
    a_ca_mucus = .conc("epithelial lining fluid"),
    a_ca_pcl = .conc("epithelial lining fluid", "hydroxychloroquine (periciliary layer)"),
    a_ca_cyt = .conc("tissue"),
    a_ca_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_ca_inter = .conc("tissue", "hydroxychloroquine (interstitial)"),
    a_ca_vas = .conc("whole blood"),
    a_ta_mucus = .conc("epithelial lining fluid"),
    a_ta_pcl = .conc("epithelial lining fluid", "hydroxychloroquine (periciliary layer)"),
    a_ta_cyt = .conc("tissue"),
    a_ta_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_ta_inter = .conc("tissue", "hydroxychloroquine (interstitial)"),
    a_ta_vas = .conc("whole blood"),
    a_pa_mucus = .conc("epithelial lining fluid", "hydroxychloroquine (surfactant)"),
    a_pa_cyt = .conc("tissue"),
    a_pa_lys = .conc("tissue", "hydroxychloroquine (lysosomal)"),
    a_pa_inter = .conc("tissue", "hydroxychloroquine (interstitial)"),
    a_pa_vas = .conc("whole blood"),
    gut = list(
      analyte = "hydroxychloroquine",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    disease_state = paste(
      "Theoretical healthy 70 kg adult; the model was qualified against",
      "published intravenous and oral HCQ pharmacokinetics (Tett 1988/1989)",
      "and used to predict COVID-19 dosing. No clinical efficacy established."
    ),
    dose_range = paste(
      "Simulated oral HCQ sulfate 400 mg b.i.d. day 1 then 200 mg b.i.d.",
      "days 2-5, and inhaled emitted doses of 0.33-33 mg t.i.d. (Figure 10,",
      "Table SIII)."
    ),
    notes = paste(
      "Deterministic whole-body PBPK fit to literature HCQ data; the",
      "deposited mrgsolve code implements the human inhalation model (linear",
      "hepatic CL, oral/intravenous/inhaled dosing). Rodent qualification",
      "models (mouse i.p. HCQ, rat i.p. CQ) use the same framework with a",
      "saturable hepatic clearance and intraperitoneal absorption that the",
      "deposited code does not contain and are not packaged here. System",
      "physiology (tissue volumes, blood flows) is Brown et al. standard",
      "human values (Table III); respiratory-tract geometry is Sarangapani",
      "et al. (Table IV); physicochemical and ion-trapping parameters are",
      "Table I."
    )
  )

  ini({
    # ================= physicochemical properties (Table I, HCQ) =============
    BP <- fixed(7.2); label("Blood-to-plasma ratio") # Table I, HCQ BP = 7.2
    Fu <- fixed(0.45); label("Unbound fraction in plasma") # Table I, HCQ fu = 0.45
    logKow <- fixed(3.84); label("Log octanol-water partition coefficient") # Table I, HCQ logKow = 3.84
    pKa1 <- fixed(9.67); label("First (mono-cation) pKa") # Table I, HCQ pKa1 = 9.67
    pKa2 <- fixed(8.27); label("Second (di-cation) pKa") # Table I, HCQ pKa2 = 8.27
    valency1 <- fixed(1); label("Charge of the mono-protonated species") # mono-cation +1 (pKa1 ionization)
    valency2 <- fixed(2); label("Charge of the di-protonated species") # di-cation +2 (pKa1+pKa2 ionization)
    deltaS <- fixed(6.8); label("Relative diffusivity factor") # Table I, HCQ diffusivity factor 6.8
    MW <- fixed(335.9); label("Molecular weight (g/mol)") # HCQ free base, m/z 336 (Fig S10); used for lysosomal buffering only

    # ---------------- membrane diffusion coefficient in mucus ---------------
    # Table I DC = 6.42E-11 cm2/sec for HCQ; converted to cm2/min (x 60) so it
    # shares the per-minute time base of the mucociliary and flow terms.
    DC <- fixed(3.852e-9); label("Mucus diffusion coefficient (cm2/min)")

    # ---------------- physical constants (SI; membrane potential in volts) ---
    Faraday <- fixed(96485); label("Faraday constant (C/mol)")
    Rgas <- fixed(8.314); label("Gas constant (J/mol/K)")
    Temp <- fixed(310); label("Temperature (K)") # 37 C body temperature
    Cyt_E <- fixed(-0.07); label("Cytosol membrane potential (V)") # Table I cell E = -70 mV
    Lys_E <- fixed(0.1); label("Lysosome membrane potential (V)") # Table I lysosome E = 100 mV
    Io <- fixed(0.3); label("Cytosolic/lysosomal ionic strength (mol)") # Table I Io = 0.3

    # ---------------- cell/lysosome composition (Table I) -------------------
    Cyt_lipid <- fixed(0.05); label("Cytosol lipid fraction (g/g)") # Table I cell L = 0.05
    Cyt_water <- fixed(0.95); label("Cytosol water fraction (g/g)") # Table I cell W = 0.95
    Lys_lipid <- fixed(0.05); label("Lysosome lipid fraction (g/g)") # Table I lysosome L = 0.05
    Lys_water <- fixed(0.95); label("Lysosome water fraction (g/g)") # Table I lysosome W = 0.95
    Lys_Diameter <- fixed(5e-5); label("Lysosome diameter (cm)") # Table I lysosome d = 0.5E-6 m
    Lys_buff <- fixed(46); label("Lysosomal buffering capacity (mM)") # Table I lysosome beta = 46 mM

    # ---------------- compartment pH values ---------------------------------
    Cyt_pHinside <- fixed(7.0); label("Non-lung tissue cytosol pH") # paper IPML/Table II cytosol pH 7.0
    Lys_pHinside <- fixed(5.0); label("Non-lung tissue lysosome pH") # paper IPML/Table II lysosome pH 5
    Mucus_pHoutside <- fixed(6.6); label("Airway surface fluid/mucus pH") # Results: human airway surface fluid 6.6
    Inter_pHoutside <- fixed(7.34); label("Lung interstitial pH") # Results: human lung interstitial 7.34
    Cyt_pHinside_lung <- fixed(6.8); label("Lung cytosol pH") # Results: human lung intracellular 6.8
    Lys_pHinside_lung <- fixed(4.5); label("Lung lysosome pH") # Results: human lung lysosomal 4.5 (baboon)

    # ---------------- absorption, metabolism, clearance (Table V, human HCQ) -
    KA <- fixed(4.8e-3); label("Oral absorption rate (1/min)") # Table V, human HCQ Koral = 4.8E-3
    foral <- fixed(0.75); label("Oral bioavailability") # Table V, human HCQ Foral = 0.75
    CL_Liv <- fixed(12.5); label("Hepatic clearance (mL/min)") # Table V, human HCQ CL_Liv = 12.5
    GFR <- fixed(90); label("Glomerular filtration rate (mL/min)") # Table V, human HCQ GFR = 90
    Vmaxrenal <- fixed(541); label("Renal tubular Vmax (ng/mL/min)") # Table V, human HCQ Vmaxkid = 541
    Kmrenal <- fixed(3.36e5); label("Renal tubular Km (ng/mL)") # Table V, human HCQ Kmkid = 3.36E5
    # Humans express a single active P-gp variant (Results); Table V human HCQ
    # 'variant 1' maps to the active transporter.
    Vmaxpgp <- fixed(4.2e6); label("P-gp efflux Vmax (ng/cm2/min)") # Table V, human HCQ Vmaxpgp1 = 4.2E6
    Kmpgp <- fixed(3.86e3); label("P-gp efflux Km (ng/mL)") # Table V, human HCQ Kmpgp1 = 3.86E3

    # ================= physiology (Table III, human 70 kg) ==================
    BW <- fixed(70000); label("Body weight (g)") # 70 kg
    Qc <- fixed(5200); label("Cardiac output (mL/min)") # Methods: human QTotal = 5.2E3 mL/min

    Vbrain_perc <- fixed(2); label("Brain volume (%BW)") # Table III, human brain %V = 2
    Vheart_perc <- fixed(0.5); label("Heart volume (%BW)") # Table III, human heart %V = 0.5
    Vkid_perc <- fixed(0.4); label("Kidney volume (%BW)") # Table III, human kidney %V = 0.4
    Vskin_perc <- fixed(3.7); label("Skin volume (%BW)") # Table III, human skin %V = 3.7
    Vgi_perc <- fixed(1.7); label("GI volume (%BW)") # Table III, human GI %V = 1.7
    Vspleen_perc <- fixed(0.21); label("Spleen volume (%BW)") # Table III, human spleen %V = 0.21
    Vliver_perc <- fixed(2.6); label("Liver volume (%BW)") # Table III, human liver %V = 2.6
    Vmuscle_perc <- fixed(40); label("Muscle volume (%BW)") # Table III, human muscle %V = 40
    Vslow_perc <- fixed(35.7); label("Slow (bone+fat) volume (%BW)") # Table III, human slow %V = 35.7
    Varterial_perc <- fixed(3.4); label("Arterial blood volume (%BW)") # Table III, human arterial %V = 3.4
    Vvenous_perc <- fixed(4.0); label("Venous blood volume (%BW)") # Table III, human venous %V = 4.0

    Qbrain_perc <- fixed(11.4); label("Brain blood flow (%CO)") # Table III, human brain %Q = 11.4
    Qheart_perc <- fixed(4); label("Heart blood flow (%CO)") # Table III, human heart %Q = 4
    Qkid_perc <- fixed(17.5); label("Kidney blood flow (%CO)") # Table III, human kidney %Q = 17.5
    Qskin_perc <- fixed(5.8); label("Skin blood flow (%CO)") # Table III, human skin %Q = 5.8
    Qgi_perc <- fixed(17.6); label("GI blood flow (%CO)") # Table III, human GI %Q = 17.6
    Qspleen_perc <- fixed(0.5); label("Spleen blood flow (%CO)") # Table III, human spleen %Q = 0.5
    Qliver_perc <- fixed(4.6); label("Hepatic arterial blood flow (%CO)") # Table III, human liver %Q = 4.6 (hepatic artery)
    Qmuscle_perc <- fixed(19.1); label("Muscle blood flow (%CO)") # Table III, human muscle %Q = 19.1
    Qslow_perc <- fixed(9.4); label("Slow blood flow (%CO)") # Table III, human slow %Q = 9.4

    Vbrainlys_perc <- fixed(0.05); label("Brain lysosome volume (% cell)") # Table III, brain %Vlys = 0.05
    Vheartlys_perc <- fixed(0.1); label("Heart lysosome volume (% cell)") # Table III, heart %Vlys = 0.1
    Vkidlys_perc <- fixed(0.05); label("Kidney lysosome volume (% cell)") # Table III, kidney %Vlys = 0.05
    Vgilys_perc <- fixed(0.1); label("GI lysosome volume (% cell)") # Table III, GI %Vlys = 0.1
    Vspleenlys_perc <- fixed(0.1); label("Spleen lysosome volume (% cell)") # Table III, spleen %Vlys = 0.1
    Vliverlys_perc <- fixed(0.2); label("Liver lysosome volume (% cell)") # Table III, liver %Vlys = 0.2
    Vmusclelys_perc <- fixed(0.1); label("Muscle lysosome volume (% cell)") # Table III, muscle %Vlys = 0.1
    Vskinlys_perc <- fixed(0.1); label("Skin lysosome volume (% cell)") # Table III, skin %Vlys = 0.1
    Vslowlys_perc <- fixed(0.1); label("Slow lysosome volume (% cell)") # Table III, slow %Vlys = 0.1
    Votherlys_perc <- fixed(0.1); label("Remainder lysosome volume (% cell)") # Table III, remaining %Vlys = 0.1

    # tissue-to-plasma partition coefficients (Table III, KTpu human HCQ)
    PNbrain <- fixed(26); label("Brain partition coefficient") # Table III, human HCQ KTpu brain = 26
    PNheart <- fixed(102); label("Heart partition coefficient") # Table III, human HCQ KTpu heart = 102
    PNkid <- fixed(312); label("Kidney partition coefficient") # Table III, human HCQ KTpu kidney = 312
    PNskin <- fixed(83); label("Skin partition coefficient") # Table III, human HCQ KTpu skin = 83
    PNgut <- fixed(151); label("GI partition coefficient") # Table III, human HCQ KTpu GI = 151
    PNspleen <- fixed(198); label("Spleen partition coefficient") # Table III, human HCQ KTpu spleen = 198
    PNliv <- fixed(284); label("Liver partition coefficient") # Table III, human HCQ KTpu liver = 284
    PNmuscle <- fixed(96); label("Muscle partition coefficient") # Table III, human HCQ KTpu muscle = 96
    PNslow <- fixed(26); label("Slow partition coefficient") # Table III, human HCQ KTpu slow = 26
    PNother <- fixed(10); label("Remainder partition coefficient") # Table III, remaining KTpu = 10 (fixed)

    # ================= respiratory tract (Table IV, human) ==================
    SA_UA <- fixed(138); label("Upper airway surface area (cm2)") # Table IV, human SAUA = 138
    SA_CA <- fixed(2000); label("Conducting airway surface area (cm2)") # Table IV, human SACA = 2E3
    SA_TA <- fixed(6220); label("Transitional airway surface area (cm2)") # Table IV, human SATA = 6.22E3
    SA_PA <- fixed(540000); label("Pulmonary airway surface area (cm2)") # Table IV, human SAPA = 5.4E5
    TUA_mucus <- fixed(8e-4); label("Upper airway mucus thickness (cm)") # Table IV, human TUAmuc = 8E-4
    TCA_mucus <- fixed(4e-4); label("Conducting airway mucus thickness (cm)") # Table IV, human TCAmuc = 4E-4
    TTA_mucus <- fixed(2e-4); label("Transitional airway mucus thickness (cm)") # Table IV, human TTAmuc = 2E-4
    TPA_mucus <- fixed(1e-5); label("Pulmonary surfactant thickness (cm)") # Table IV, human TPAmuc = 1E-5
    TUA_pcl <- fixed(7e-4); label("Upper airway periciliary thickness (cm)") # Table IV, human TUApcl = 7E-4
    TCA_pcl <- fixed(7e-4); label("Conducting airway periciliary thickness (cm)") # Table IV, human TCApcl = 7E-4
    TTA_pcl <- fixed(7e-4); label("Transitional airway periciliary thickness (cm)") # Table IV, human TTApcl = 7E-4
    TUA_tiss <- fixed(1.5e-2); label("Upper airway tissue thickness (cm)") # Table IV, human TUAtiss = 1.5E-2
    TCA_tiss <- fixed(7.5e-3); label("Conducting airway tissue thickness (cm)") # Table IV, human TCAtiss = 7.5E-3
    TTA_tiss <- fixed(3e-3); label("Transitional airway tissue thickness (cm)") # Table IV, human TTAtiss = 3E-3
    TPA_tiss <- fixed(5e-4); label("Pulmonary airway tissue thickness (cm)") # Table IV, human TPAtiss = 5E-4
    KmucUA <- fixed(0.08); label("Upper airway mucociliary clearance (1/min)") # Table IV, KUAmcc = 0.08
    KmucCA <- fixed(3.21e-2); label("Conducting airway mucociliary clearance (1/min)") # Table IV, KCAmcc = 3.21E-2
    KmucTA <- fixed(4.86e-3); label("Transitional airway mucociliary clearance (1/min)") # Table IV, KTAmcc = 4.86E-3
    Qua_perc <- fixed(0.25); label("Upper airway blood flow (%CO)") # Table IV, human QUA = 0.25
    Qca_perc <- fixed(0.75); label("Conducting airway blood flow (%CO)") # Table IV, human QCA = 0.75
    Qta_perc <- fixed(0.67); label("Transitional airway blood flow (%CO)") # Table IV, human QTA = 0.67
    Vairwaylys_perc <- fixed(8); label("UA/CA/TA lysosome volume (% cell)") # Table IV, VUA/CA/TAlys = 8%
    VPAairwaylys_perc <- fixed(0.1); label("PA lysosome volume (% cell)") # Table IV, VPAlys = 0.1%
    Vairway_fVas <- fixed(18.5); label("Airway vascular fraction (% tissue)") # Table IV, Vvas = 18.5
    Vairway_fEW <- fixed(33.6); label("Airway interstitial fraction (% tissue)") # Table IV, Vinter = 33.6
  })

  model({
    BP_Fu <- BP / Fu

    # ------------------------- tissue volumes (mL) --------------------------
    Vbrain <- Vbrain_perc * BW / 100
    Vheart <- Vheart_perc * BW / 100
    Vkid <- Vkid_perc * BW / 100
    Vgi <- Vgi_perc * BW / 100
    Vspleen <- Vspleen_perc * BW / 100
    Vliver <- Vliver_perc * BW / 100
    Vmuscle <- Vmuscle_perc * BW / 100
    Vskin <- Vskin_perc * BW / 100
    Vslow <- Vslow_perc * BW / 100
    Varterial <- Varterial_perc * BW / 100
    Vvenous <- Vvenous_perc * BW / 100

    # airway compartment volumes from thickness x surface area
    VUA_mucus <- TUA_mucus * SA_UA
    VCA_mucus <- TCA_mucus * SA_CA
    VTA_mucus <- TTA_mucus * SA_TA
    VPA_mucus <- TPA_mucus * SA_PA
    VUA_asl <- TUA_pcl * SA_UA
    VCA_asl <- TCA_pcl * SA_CA
    VTA_asl <- TTA_pcl * SA_TA
    VUAtiss <- TUA_tiss * SA_UA
    VCAtiss <- TCA_tiss * SA_CA
    VTAtiss <- TTA_tiss * SA_TA
    VPAtiss <- TPA_tiss * SA_PA
    totalLung <- VUA_mucus + VCA_mucus + VTA_mucus + VPA_mucus +
      VUA_asl + VCA_asl + VTA_asl + VUAtiss + VCAtiss + VTAtiss + VPAtiss

    # remainder tissue volume (subtract the explicit tissues and the lung)
    Vother <- -totalLung + (100 - (Vbrain_perc + Vheart_perc + Vkid_perc +
      Vgi_perc + Vspleen_perc + Vliver_perc + Vmuscle_perc + Vskin_perc +
      Vslow_perc + Varterial_perc + Vvenous_perc)) * BW / 100

    # lysosome volumes (mL)
    Vbrainlys <- Vbrain * Vbrainlys_perc / 100
    Vheartlys <- Vheart * Vheartlys_perc / 100
    Vkidlys <- Vkid * Vkidlys_perc / 100
    Vgilys <- Vgi * Vgilys_perc / 100
    Vspleenlys <- Vspleen * Vspleenlys_perc / 100
    Vliverlys <- Vliver * Vliverlys_perc / 100
    Vmusclelys <- Vmuscle * Vmusclelys_perc / 100
    Vskinlys <- Vskin * Vskinlys_perc / 100
    Vslowlys <- Vslow * Vslowlys_perc / 100
    Votherlys <- Vother * Votherlys_perc / 100
    # Airway tissue-lysosome volumes: the deposited code derives all four from
    # VUAtiss (not each region's own tissue volume); reproduced verbatim.
    VUAtisslys <- VUAtiss * Vairwaylys_perc / 100
    VCAtisslys <- VUAtiss * Vairwaylys_perc / 100
    VTAtisslys <- VUAtiss * Vairwaylys_perc / 100
    VPAtisslys <- VUAtiss * VPAairwaylys_perc / 100

    # airway interstitial and vascular sub-volumes
    VUAtiss_Vas <- Vairway_fVas * VUAtiss / 100
    VCAtiss_Vas <- Vairway_fVas * VCAtiss / 100
    VTAtiss_Vas <- Vairway_fVas * VTAtiss / 100
    VPAtiss_Vas <- Vairway_fVas * VPAtiss / 100
    VUAtiss_EW <- Vairway_fEW * VUAtiss / 100
    VCAtiss_EW <- Vairway_fEW * VCAtiss / 100
    VTAtiss_EW <- Vairway_fEW * VTAtiss / 100
    VPAtiss_EW <- Vairway_fEW * VPAtiss / 100

    # ------------------------- blood flows (mL/min) -------------------------
    Qbrain <- Qbrain_perc * Qc / 100
    Qheart <- Qheart_perc * Qc / 100
    Qkid <- Qkid_perc * Qc / 100
    Qgi <- Qgi_perc * Qc / 100
    Qspleen <- Qspleen_perc * Qc / 100
    Qliver <- Qliver_perc * Qc / 100
    Qmuscle <- Qmuscle_perc * Qc / 100
    Qskin <- Qskin_perc * Qc / 100
    Qslow <- Qslow_perc * Qc / 100
    Qua <- Qua_perc * Qc / 100
    Qca <- Qca_perc * Qc / 100
    Qta <- Qta_perc * Qc / 100
    Qother <- (100 - (Qua_perc + Qca_perc + Qta_perc + Qbrain_perc +
      Qheart_perc + Qkid_perc + Qskin_perc + Qgi_perc + Qspleen_perc +
      Qliver_perc + Qmuscle_perc + Qslow_perc)) * Qc / 100

    # ------------------- lysosome geometry (surface area, cm2) --------------
    # SAlys = (total lysosomal volume / single-lysosome volume) x single SA
    #       = Vlys x 4 pi r^2 / ((4/3) pi r^3) = Vlys x 3 / r.  (Methods text.)
    salys_per_vol <- 3 / (Lys_Diameter / 2)
    SAlysbrain <- Vbrainlys * salys_per_vol
    SAlysheart <- Vheartlys * salys_per_vol
    SAlyskid <- Vkidlys * salys_per_vol
    SAlysgi <- Vgilys * salys_per_vol
    SAlysspleen <- Vspleenlys * salys_per_vol
    SAlysliver <- Vliverlys * salys_per_vol
    SAlysmuscle <- Vmusclelys * salys_per_vol
    SAlysskin <- Vskinlys * salys_per_vol
    SAlysslow <- Vslowlys * salys_per_vol
    SAlysother <- Votherlys * salys_per_vol
    SAlysUAtiss <- VUAtisslys * salys_per_vol
    SAlysCAtiss <- VCAtisslys * salys_per_vol
    SAlysTAtiss <- VTAtisslys * salys_per_vol
    SAlysPAtiss <- VPAtisslys * salys_per_vol

    # ---------------- physicochemical permeabilities (Eqs 6-10) -------------
    Kow <- 10^logKow
    Kowdiss <- 10^(logKow - valency1 * 6.5) # mono-cation, 6.5 log-units lower
    Kowdiss2 <- 10^(logKow - valency2 * 6.5) # di-cation, 13 log-units lower
    Pn <- 10^(logKow - deltaS) # neutral permeability
    Pd1 <- 10^(logKow - valency1 * 6.5 - deltaS) # mono-cation permeability
    Pd2 <- 10^(logKow - valency2 * 6.5 - deltaS) # di-cation permeability
    gamman <- 10^(0.3 * Io)
    gammad1 <- 10^(-0.5 * valency1 * valency1 *
      (sqrt(Io) / (1 + sqrt(Io)) - 0.3 * Io))
    gammad2 <- 10^(-0.5 * valency2 * valency2 *
      (sqrt(Io) / (1 + sqrt(Io)) - 0.3 * Io))

    # ---------------- Nernst exponents (shared) -----------------------------
    Nd1cyt <- valency1 * Cyt_E * Faraday / (Rgas * Temp)
    Nd2cyt <- valency2 * Cyt_E * Faraday / (Rgas * Temp)
    Nd1lys <- valency1 * Lys_E * Faraday / (Rgas * Temp)
    Nd2lys <- valency2 * Lys_E * Faraday / (Rgas * Temp)

    # ---------------- non-lung cytosol fractions (pH = Cyt_pHinside) ---------
    # Identical across all perfusion-limited tissues (same cytosol pH), so
    # computed once (the deposited code repeats this block per tissue).
    Kncyt <- 1.22 * Cyt_lipid * Kow
    Kd1cyt <- 1.22 * Cyt_lipid * Kowdiss
    Kd2cyt <- 1.22 * Cyt_lipid * Kowdiss2
    D1cyt <- 10^(pKa1 - Cyt_pHinside) # mono-cation / neutral ratio
    D2cyt <- 10^((pKa1 - Cyt_pHinside) + (pKa2 - Cyt_pHinside)) # di-cation / neutral
    fncyt <- 1 / (Cyt_water / gamman + Kncyt / gamman +
      D2cyt * Cyt_water / gammad2 + D2cyt * Kd2cyt / gammad2 +
      D1cyt * Cyt_water / gammad1 + D1cyt * Kd1cyt / gammad1)
    fd1cyt <- fncyt * D1cyt
    fd2cyt <- fncyt * D2cyt
    # cytosol -> lysosome permeability (shared across non-lung tissues)
    Jcytlys <- fncyt * Pn +
      fd2cyt * Pd2 * Nd2lys / (exp(Nd2lys) - 1) +
      fd1cyt * Pd1 * Nd1lys / (exp(Nd1lys) - 1)

    # ---------------- lung cytosol fractions (pH = Cyt_pHinside_lung) --------
    Knlys <- 1.22 * Lys_lipid * Kow
    Kd1lys <- 1.22 * Lys_lipid * Kowdiss
    Kd2lys <- 1.22 * Lys_lipid * Kowdiss2
    D1cytL <- 10^(pKa1 - Cyt_pHinside_lung)
    D2cytL <- 10^((pKa1 - Cyt_pHinside_lung) + (pKa2 - Cyt_pHinside_lung))
    fncytL <- 1 / (Cyt_water / gamman + Kncyt / gamman +
      D2cytL * Cyt_water / gammad2 + D2cytL * Kd2cyt / gammad2 +
      D1cytL * Cyt_water / gammad1 + D1cytL * Kd1cyt / gammad1)
    fd1cytL <- fncytL * D1cytL
    fd2cytL <- fncytL * D2cytL

    # aqueous "outside" fractions for lung interstitial (7.34) and mucus (6.6).
    # The deposited code labels fd1=di-cation / fd2=mono-cation here (opposite
    # to the cytosol blocks) yet reuses Pd1/Nd1 (mono) and Pd2/Nd2 (di); the
    # lung membrane fluxes below reproduce that labeling verbatim so the output
    # matches the authors' code. This affects intra-lung distribution only.
    fninter <- 1 / (1 + 10^(pKa1 - Inter_pHoutside) +
      10^((pKa1 - Inter_pHoutside) + (pKa2 - Inter_pHoutside)))
    fd1inter <- fninter * 10^((pKa1 - Inter_pHoutside) + (pKa2 - Inter_pHoutside))
    fd2inter <- fninter * 10^(pKa1 - Inter_pHoutside)
    fnmucus <- 1 / (1 + 10^(pKa1 - Mucus_pHoutside) +
      10^((pKa1 - Mucus_pHoutside) + (pKa2 - Mucus_pHoutside)))
    fd1mucus <- fnmucus * 10^((pKa1 - Mucus_pHoutside) + (pKa2 - Mucus_pHoutside))
    fd2mucus <- fnmucus * 10^(pKa1 - Mucus_pHoutside)

    # lung membrane permeabilities (shared across the four regions)
    Jmuccyt <- fnmucus * Pn +
      fd2mucus * Pd2 * Nd2cyt / (exp(Nd2cyt) - 1) +
      fd1mucus * Pd1 * Nd1cyt / (exp(Nd1cyt) - 1)
    Jcytmuc <- fncytL * Pn +
      fd1cytL * Pd1 * exp(Nd1cyt) * Nd1cyt / (exp(Nd1cyt) - 1) +
      fd2cytL * Pd2 * exp(Nd2cyt) * Nd2cyt / (exp(Nd2cyt) - 1)
    Joutcyt <- fninter * Pn +
      fd2inter * Pd2 * Nd2cyt / (exp(Nd2cyt) - 1) +
      fd1inter * Pd1 * Nd1cyt / (exp(Nd1cyt) - 1)
    Jcytout <- fncytL * Pn +
      fd1cytL * Pd1 * exp(Nd1cyt) * Nd1cyt / (exp(Nd1cyt) - 1) +
      fd2cytL * Pd2 * exp(Nd2cyt) * Nd2cyt / (exp(Nd2cyt) - 1)
    JcytlysL <- fncytL * Pn +
      fd2cytL * Pd2 * Nd2lys / (exp(Nd2lys) - 1) +
      fd1cytL * Pd1 * Nd1lys / (exp(Nd1lys) - 1)

    # ---------------- per-tissue lysosome -> cytosol permeability ------------
    # Lysosomal pH rises as the weak base accumulates (Eq 11; concentration in
    # mM via MW, + sign so a base raises pH). One block per lysosome.
    phlys_brain <- Lys_pHinside + (a_brain_lys / MW / 1000) / Lys_buff
    D1lys_brain <- 10^(pKa1 - phlys_brain)
    D2lys_brain <- 10^((pKa1 - phlys_brain) + (pKa2 - phlys_brain))
    fnlys_brain <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_brain * Lys_water / gammad2 + D2lys_brain * Kd2lys / gammad2 +
      D1lys_brain * Lys_water / gammad1 + D1lys_brain * Kd1lys / gammad1)
    Jlys_brain <- fnlys_brain * Pn +
      fnlys_brain * D1lys_brain * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_brain * D2lys_brain * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_heart <- Lys_pHinside + (a_heart_lys / MW / 1000) / Lys_buff
    D1lys_heart <- 10^(pKa1 - phlys_heart)
    D2lys_heart <- 10^((pKa1 - phlys_heart) + (pKa2 - phlys_heart))
    fnlys_heart <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_heart * Lys_water / gammad2 + D2lys_heart * Kd2lys / gammad2 +
      D1lys_heart * Lys_water / gammad1 + D1lys_heart * Kd1lys / gammad1)
    Jlys_heart <- fnlys_heart * Pn +
      fnlys_heart * D1lys_heart * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_heart * D2lys_heart * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_kid <- Lys_pHinside + (a_kidney_lys / MW / 1000) / Lys_buff
    D1lys_kid <- 10^(pKa1 - phlys_kid)
    D2lys_kid <- 10^((pKa1 - phlys_kid) + (pKa2 - phlys_kid))
    fnlys_kid <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_kid * Lys_water / gammad2 + D2lys_kid * Kd2lys / gammad2 +
      D1lys_kid * Lys_water / gammad1 + D1lys_kid * Kd1lys / gammad1)
    Jlys_kid <- fnlys_kid * Pn +
      fnlys_kid * D1lys_kid * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_kid * D2lys_kid * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_liver <- Lys_pHinside + (a_liver_lys / MW / 1000) / Lys_buff
    D1lys_liver <- 10^(pKa1 - phlys_liver)
    D2lys_liver <- 10^((pKa1 - phlys_liver) + (pKa2 - phlys_liver))
    fnlys_liver <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_liver * Lys_water / gammad2 + D2lys_liver * Kd2lys / gammad2 +
      D1lys_liver * Lys_water / gammad1 + D1lys_liver * Kd1lys / gammad1)
    Jlys_liver <- fnlys_liver * Pn +
      fnlys_liver * D1lys_liver * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_liver * D2lys_liver * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_gi <- Lys_pHinside + (a_gi_lys / MW / 1000) / Lys_buff
    D1lys_gi <- 10^(pKa1 - phlys_gi)
    D2lys_gi <- 10^((pKa1 - phlys_gi) + (pKa2 - phlys_gi))
    fnlys_gi <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_gi * Lys_water / gammad2 + D2lys_gi * Kd2lys / gammad2 +
      D1lys_gi * Lys_water / gammad1 + D1lys_gi * Kd1lys / gammad1)
    Jlys_gi <- fnlys_gi * Pn +
      fnlys_gi * D1lys_gi * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_gi * D2lys_gi * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_spleen <- Lys_pHinside + (a_spleen_lys / MW / 1000) / Lys_buff
    D1lys_spleen <- 10^(pKa1 - phlys_spleen)
    D2lys_spleen <- 10^((pKa1 - phlys_spleen) + (pKa2 - phlys_spleen))
    fnlys_spleen <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_spleen * Lys_water / gammad2 + D2lys_spleen * Kd2lys / gammad2 +
      D1lys_spleen * Lys_water / gammad1 + D1lys_spleen * Kd1lys / gammad1)
    Jlys_spleen <- fnlys_spleen * Pn +
      fnlys_spleen * D1lys_spleen * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_spleen * D2lys_spleen * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_muscle <- Lys_pHinside + (a_muscle_lys / MW / 1000) / Lys_buff
    D1lys_muscle <- 10^(pKa1 - phlys_muscle)
    D2lys_muscle <- 10^((pKa1 - phlys_muscle) + (pKa2 - phlys_muscle))
    fnlys_muscle <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_muscle * Lys_water / gammad2 + D2lys_muscle * Kd2lys / gammad2 +
      D1lys_muscle * Lys_water / gammad1 + D1lys_muscle * Kd1lys / gammad1)
    Jlys_muscle <- fnlys_muscle * Pn +
      fnlys_muscle * D1lys_muscle * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_muscle * D2lys_muscle * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_skin <- Lys_pHinside + (a_skin_lys / MW / 1000) / Lys_buff
    D1lys_skin <- 10^(pKa1 - phlys_skin)
    D2lys_skin <- 10^((pKa1 - phlys_skin) + (pKa2 - phlys_skin))
    fnlys_skin <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_skin * Lys_water / gammad2 + D2lys_skin * Kd2lys / gammad2 +
      D1lys_skin * Lys_water / gammad1 + D1lys_skin * Kd1lys / gammad1)
    Jlys_skin <- fnlys_skin * Pn +
      fnlys_skin * D1lys_skin * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_skin * D2lys_skin * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_slow <- Lys_pHinside + (a_slow_lys / MW / 1000) / Lys_buff
    D1lys_slow <- 10^(pKa1 - phlys_slow)
    D2lys_slow <- 10^((pKa1 - phlys_slow) + (pKa2 - phlys_slow))
    fnlys_slow <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_slow * Lys_water / gammad2 + D2lys_slow * Kd2lys / gammad2 +
      D1lys_slow * Lys_water / gammad1 + D1lys_slow * Kd1lys / gammad1)
    Jlys_slow <- fnlys_slow * Pn +
      fnlys_slow * D1lys_slow * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_slow * D2lys_slow * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_other <- Lys_pHinside + (a_other_lys / MW / 1000) / Lys_buff
    D1lys_other <- 10^(pKa1 - phlys_other)
    D2lys_other <- 10^((pKa1 - phlys_other) + (pKa2 - phlys_other))
    fnlys_other <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_other * Lys_water / gammad2 + D2lys_other * Kd2lys / gammad2 +
      D1lys_other * Lys_water / gammad1 + D1lys_other * Kd1lys / gammad1)
    Jlys_other <- fnlys_other * Pn +
      fnlys_other * D1lys_other * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_other * D2lys_other * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    # per-region lung lysosome -> cytosol permeability (pH = Lys_pHinside_lung)
    phlys_ua <- Lys_pHinside_lung + (a_ua_lys / MW / 1000) / Lys_buff
    D1lys_ua <- 10^(pKa1 - phlys_ua)
    D2lys_ua <- 10^((pKa1 - phlys_ua) + (pKa2 - phlys_ua))
    fnlys_ua <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_ua * Lys_water / gammad2 + D2lys_ua * Kd2lys / gammad2 +
      D1lys_ua * Lys_water / gammad1 + D1lys_ua * Kd1lys / gammad1)
    Jlys_ua <- fnlys_ua * Pn +
      fnlys_ua * D1lys_ua * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_ua * D2lys_ua * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_ca <- Lys_pHinside_lung + (a_ca_lys / MW / 1000) / Lys_buff
    D1lys_ca <- 10^(pKa1 - phlys_ca)
    D2lys_ca <- 10^((pKa1 - phlys_ca) + (pKa2 - phlys_ca))
    fnlys_ca <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_ca * Lys_water / gammad2 + D2lys_ca * Kd2lys / gammad2 +
      D1lys_ca * Lys_water / gammad1 + D1lys_ca * Kd1lys / gammad1)
    Jlys_ca <- fnlys_ca * Pn +
      fnlys_ca * D1lys_ca * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_ca * D2lys_ca * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_ta <- Lys_pHinside_lung + (a_ta_lys / MW / 1000) / Lys_buff
    D1lys_ta <- 10^(pKa1 - phlys_ta)
    D2lys_ta <- 10^((pKa1 - phlys_ta) + (pKa2 - phlys_ta))
    fnlys_ta <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_ta * Lys_water / gammad2 + D2lys_ta * Kd2lys / gammad2 +
      D1lys_ta * Lys_water / gammad1 + D1lys_ta * Kd1lys / gammad1)
    Jlys_ta <- fnlys_ta * Pn +
      fnlys_ta * D1lys_ta * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_ta * D2lys_ta * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    phlys_pa <- Lys_pHinside_lung + (a_pa_lys / MW / 1000) / Lys_buff
    D1lys_pa <- 10^(pKa1 - phlys_pa)
    D2lys_pa <- 10^((pKa1 - phlys_pa) + (pKa2 - phlys_pa))
    fnlys_pa <- 1 / (Lys_water / gamman + Knlys / gamman +
      D2lys_pa * Lys_water / gammad2 + D2lys_pa * Kd2lys / gammad2 +
      D1lys_pa * Lys_water / gammad1 + D1lys_pa * Kd1lys / gammad1)
    Jlys_pa <- fnlys_pa * Pn +
      fnlys_pa * D1lys_pa * Pd1 * exp(Nd1lys) * Nd1lys / (exp(Nd1lys) - 1) +
      fnlys_pa * D2lys_pa * Pd2 * exp(Nd2lys) * Nd2lys / (exp(Nd2lys) - 1)

    # P-gp efflux helpers for each lung region (unbound neutral fraction)
    pgp_ua <- SA_UA * Vmaxpgp * Fu * a_ua_cyt * fncytL /
      (Kmpgp + Fu * a_ua_cyt * fncytL)
    pgp_ca <- SA_CA * Vmaxpgp * Fu * a_ca_cyt * fncytL /
      (Kmpgp + Fu * a_ca_cyt * fncytL)
    pgp_ta <- SA_TA * Vmaxpgp * Fu * a_ta_cyt * fncytL /
      (Kmpgp + Fu * a_ta_cyt * fncytL)
    pgp_pa <- SA_PA * Vmaxpgp * Fu * a_pa_cyt * fncytL /
      (Kmpgp + Fu * a_pa_cyt * fncytL)

    # =========================== ODEs ======================================
    # ---- gut lumen depot (amount, ng) and mucociliary swallowed input -----
    d/dt(gut) <- -KA * gut +
      KmucUA * a_ua_mucus * VUA_mucus + KmucUA * a_ua_pcl * VUA_asl
    f(gut) <- foral

    # ---- perfusion-limited tissues + nested lysosome -----------------------
    d/dt(a_brain) <- 1 / (Vbrain - Vbrainlys) *
      (Qbrain * (a_arterial - BP_Fu * a_brain / PNbrain) -
        SAlysbrain * (Jcytlys * a_brain - Jlys_brain * a_brain_lys))
    d/dt(a_brain_lys) <- 1 / Vbrainlys *
      SAlysbrain * (Jcytlys * a_brain - Jlys_brain * a_brain_lys)

    d/dt(a_heart) <- 1 / (Vheart - Vheartlys) *
      (Qheart * (a_arterial - BP_Fu * a_heart / PNheart) -
        SAlysheart * (Jcytlys * a_heart - Jlys_heart * a_heart_lys))
    d/dt(a_heart_lys) <- 1 / Vheartlys *
      SAlysheart * (Jcytlys * a_heart - Jlys_heart * a_heart_lys)

    d/dt(a_kidney) <- 1 / (Vkid - Vkidlys) *
      (Qkid * a_arterial - Qkid * BP_Fu * a_kidney / PNkid -
        SAlyskid * (Jcytlys * a_kidney - Jlys_kid * a_kidney_lys)) -
      Vmaxrenal * Fu * a_kidney / (Kmrenal + Fu * a_kidney)
    d/dt(a_kidney_lys) <- 1 / Vkidlys *
      SAlyskid * (Jcytlys * a_kidney - Jlys_kid * a_kidney_lys)

    d/dt(a_liver) <- 1 / (Vliver - Vliverlys) *
      (Qliver * a_arterial + Qgi * BP_Fu * a_gi / PNgut +
        Qspleen * BP_Fu * a_spleen / PNspleen -
        (Qliver + Qgi + Qspleen) * BP_Fu * a_liver / PNliv -
        SAlysliver * (Jcytlys * a_liver - Jlys_liver * a_liver_lys) -
        CL_Liv * Fu * a_liver)
    d/dt(a_liver_lys) <- 1 / Vliverlys *
      SAlysliver * (Jcytlys * a_liver - Jlys_liver * a_liver_lys)

    d/dt(a_gi) <- 1 / (Vgi - Vgilys) *
      (Qgi * (a_arterial - BP_Fu * a_gi / PNgut) -
        SAlysgi * (Jcytlys * a_gi - Jlys_gi * a_gi_lys) + KA * gut)
    d/dt(a_gi_lys) <- 1 / Vgilys *
      SAlysgi * (Jcytlys * a_gi - Jlys_gi * a_gi_lys)

    d/dt(a_spleen) <- 1 / (Vspleen - Vspleenlys) *
      (Qspleen * (a_arterial - BP_Fu * a_spleen / PNspleen) -
        SAlysspleen * (Jcytlys * a_spleen - Jlys_spleen * a_spleen_lys))
    d/dt(a_spleen_lys) <- 1 / Vspleenlys *
      SAlysspleen * (Jcytlys * a_spleen - Jlys_spleen * a_spleen_lys)

    d/dt(a_muscle) <- 1 / (Vmuscle - Vmusclelys) *
      (Qmuscle * (a_arterial - BP_Fu * a_muscle / PNmuscle) -
        SAlysmuscle * (Jcytlys * a_muscle - Jlys_muscle * a_muscle_lys))
    d/dt(a_muscle_lys) <- 1 / Vmusclelys *
      SAlysmuscle * (Jcytlys * a_muscle - Jlys_muscle * a_muscle_lys)

    d/dt(a_skin) <- 1 / (Vskin - Vskinlys) *
      (Qskin * (a_arterial - BP_Fu * a_skin / PNskin) -
        SAlysskin * (Jcytlys * a_skin - Jlys_skin * a_skin_lys))
    d/dt(a_skin_lys) <- 1 / Vskinlys *
      SAlysskin * (Jcytlys * a_skin - Jlys_skin * a_skin_lys)

    d/dt(a_slow) <- 1 / (Vslow - Vslowlys) *
      (Qslow * (a_arterial - BP_Fu * a_slow / PNslow) -
        SAlysslow * (Jcytlys * a_slow - Jlys_slow * a_slow_lys))
    d/dt(a_slow_lys) <- 1 / Vslowlys *
      SAlysslow * (Jcytlys * a_slow - Jlys_slow * a_slow_lys)

    d/dt(a_other) <- 1 / (Vother - Votherlys) *
      (Qother * (a_arterial - BP_Fu * a_other / PNother) -
        SAlysother * (Jcytlys * a_other - Jlys_other * a_other_lys))
    d/dt(a_other_lys) <- 1 / Votherlys *
      SAlysother * (Jcytlys * a_other - Jlys_other * a_other_lys)

    # ---- upper airway (UA) -------------------------------------------------
    d/dt(a_ua_mucus) <- 1 / VUA_mucus *
      (-DC / TUA_mucus * SA_UA * (a_ua_mucus - a_ua_pcl)) -
      KmucUA * a_ua_mucus + 1 / VUA_mucus * (KmucCA * a_ca_mucus * VCA_mucus)
    d/dt(a_ua_pcl) <- 1 / VUA_asl *
      (DC / TUA_mucus * SA_UA * (a_ua_mucus - a_ua_pcl) +
        SA_UA * (Jcytmuc * a_ua_cyt - Jmuccyt * a_ua_pcl) + pgp_ua) -
      KmucUA * a_ua_pcl + 1 / VUA_asl * (KmucCA * a_ca_pcl * VCA_asl)
    d/dt(a_ua_cyt) <- 1 / (VUAtiss - VUAtiss_EW - VUAtisslys - VUAtiss_Vas) *
      (-SA_UA * (Jcytmuc * a_ua_cyt - Jmuccyt * a_ua_pcl) +
        SA_UA * (Joutcyt * Fu * a_ua_inter - Jcytout * a_ua_cyt) -
        SAlysUAtiss * (JcytlysL * a_ua_cyt - Jlys_ua * a_ua_lys) - pgp_ua)
    d/dt(a_ua_inter) <- 1 / VUAtiss_EW *
      (Qua * (a_ua_vas / BP - a_ua_inter) -
        SA_UA * (Joutcyt * Fu * a_ua_inter - Jcytout * a_ua_cyt))
    d/dt(a_ua_lys) <- 1 / VUAtisslys *
      SAlysUAtiss * (JcytlysL * a_ua_cyt - Jlys_ua * a_ua_lys)
    d/dt(a_ua_vas) <- 1 / VUAtiss_Vas *
      (Qua * (a_arterial - a_ua_vas) - Qua * (a_ua_vas / BP - a_ua_inter))

    # ---- conducting airway (CA) --------------------------------------------
    d/dt(a_ca_mucus) <- 1 / VCA_mucus *
      (-DC / TCA_mucus * SA_CA * (a_ca_mucus - a_ca_pcl)) -
      KmucCA * a_ca_mucus + 1 / VCA_mucus * (KmucTA * a_ta_mucus * VTA_mucus)
    d/dt(a_ca_pcl) <- 1 / VCA_asl *
      (DC / TCA_mucus * SA_CA * (a_ca_mucus - a_ca_pcl) +
        SA_CA * (Jcytmuc * a_ca_cyt - Jmuccyt * a_ca_pcl) + pgp_ca) -
      KmucCA * a_ca_pcl + 1 / VCA_asl * (KmucTA * a_ta_pcl * VTA_asl)
    d/dt(a_ca_cyt) <- 1 / (VCAtiss - VCAtiss_EW - VCAtisslys - VCAtiss_Vas) *
      (-SA_CA * (Jcytmuc * a_ca_cyt - Jmuccyt * a_ca_pcl) +
        SA_CA * (Joutcyt * Fu * a_ca_inter - Jcytout * a_ca_cyt) -
        SAlysCAtiss * (JcytlysL * a_ca_cyt - Jlys_ca * a_ca_lys) - pgp_ca)
    d/dt(a_ca_inter) <- 1 / VCAtiss_EW *
      (Qca * (a_ca_vas / BP - a_ca_inter) -
        SA_CA * (Joutcyt * Fu * a_ca_inter - Jcytout * a_ca_cyt))
    d/dt(a_ca_lys) <- 1 / VCAtisslys *
      SAlysCAtiss * (JcytlysL * a_ca_cyt - Jlys_ca * a_ca_lys)
    d/dt(a_ca_vas) <- 1 / VCAtiss_Vas *
      (Qca * (a_arterial - a_ca_vas) - Qca * (a_ca_vas / BP - a_ca_inter))

    # ---- transitional airway (TA) ------------------------------------------
    d/dt(a_ta_mucus) <- 1 / VTA_mucus *
      (-DC / TTA_mucus * SA_TA * (a_ta_mucus - a_ta_pcl)) - KmucTA * a_ta_mucus
    d/dt(a_ta_pcl) <- 1 / VTA_asl *
      (DC / TTA_mucus * SA_TA * (a_ta_mucus - a_ta_pcl) +
        SA_TA * (Jcytmuc * a_ta_cyt - Jmuccyt * a_ta_pcl) + pgp_ta) -
      KmucTA * a_ta_pcl
    d/dt(a_ta_cyt) <- 1 / (VTAtiss - VTAtiss_EW - VTAtisslys - VTAtiss_Vas) *
      (-SA_TA * (Jcytmuc * a_ta_cyt - Jmuccyt * a_ta_pcl) +
        SA_TA * (Joutcyt * Fu * a_ta_inter - Jcytout * a_ta_cyt) -
        SAlysTAtiss * (JcytlysL * a_ta_cyt - Jlys_ta * a_ta_lys) - pgp_ta)
    d/dt(a_ta_inter) <- 1 / VTAtiss_EW *
      (Qta * (a_ta_vas / BP - a_ta_inter) -
        SA_TA * (Joutcyt * Fu * a_ta_inter - Jcytout * a_ta_cyt))
    d/dt(a_ta_lys) <- 1 / VTAtisslys *
      SAlysTAtiss * (JcytlysL * a_ta_cyt - Jlys_ta * a_ta_lys)
    d/dt(a_ta_vas) <- 1 / VTAtiss_Vas *
      (Qta * (a_arterial - a_ta_vas) - Qta * (a_ta_vas / BP - a_ta_inter))

    # ---- pulmonary airway (PA): surfactant, no periciliary layer, full CO --
    d/dt(a_pa_mucus) <- 1 / VPA_mucus *
      (SA_PA * (Jcytmuc * a_pa_cyt - Jmuccyt * a_pa_mucus) + pgp_pa)
    d/dt(a_pa_cyt) <- 1 / (VPAtiss - VPAtiss_EW - VPAtisslys - VPAtiss_Vas) *
      (SA_PA * (Jcytmuc * a_pa_cyt - Jmuccyt * a_pa_mucus) * -1 +
        SA_PA * (Joutcyt * Fu * a_pa_inter - Jcytout * a_pa_cyt) -
        SAlysPAtiss * (JcytlysL * a_pa_cyt - Jlys_pa * a_pa_lys) - pgp_pa)
    d/dt(a_pa_inter) <- 1 / VPAtiss_EW *
      (Qc * (a_pa_vas / BP - a_pa_inter) -
        SA_PA * (Joutcyt * Fu * a_pa_inter - Jcytout * a_pa_cyt))
    d/dt(a_pa_lys) <- 1 / VPAtisslys *
      SAlysPAtiss * (JcytlysL * a_pa_cyt - Jlys_pa * a_pa_lys)
    d/dt(a_pa_vas) <- 1 / VPAtiss_Vas *
      (Qc * (a_venous - a_pa_vas) - Qc * (a_pa_vas / BP - a_pa_inter))

    # ---- arterial and venous blood -----------------------------------------
    d/dt(a_arterial) <- 1 / Varterial *
      (Qc * (a_pa_vas - a_arterial) - GFR * Fu / BP * a_arterial)
    d/dt(a_venous) <- 1 / Vvenous *
      (Qbrain * BP_Fu * a_brain / PNbrain + Qheart * BP_Fu * a_heart / PNheart +
        Qkid * BP_Fu * a_kidney / PNkid + Qmuscle * BP_Fu * a_muscle / PNmuscle +
        Qskin * BP_Fu * a_skin / PNskin + Qslow * BP_Fu * a_slow / PNslow +
        Qother * BP_Fu * a_other / PNother +
        (Qliver + Qgi + Qspleen) * BP_Fu * a_liver / PNliv +
        Qua * a_ua_vas + Qca * a_ca_vas + Qta * a_ta_vas - Qc * a_venous)

    # ---- observation: whole-blood HCQ concentration ------------------------
    # The deposited model reports no residual error (deterministic PBPK).
    Cc <- a_venous
  })
}
