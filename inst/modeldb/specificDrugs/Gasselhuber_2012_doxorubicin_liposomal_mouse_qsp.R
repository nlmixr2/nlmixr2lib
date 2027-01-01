Gasselhuber_2012_doxorubicin_liposomal_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Gasselhuber 2012 multi-compartment model",
    "comparing doxorubicin (DOX) delivery by conventional free drug",
    "(Free-DOX), slow-releasing Stealth liposomes (Doxil), and",
    "temperature-sensitive liposomes with intravascular (TSL-i) or",
    "extravascular (TSL-e) heat-triggered release. Eight well-mixed",
    "concentration compartments: free DOX in systemic plasma, lumped body",
    "tissue, heart, tumor plasma, tumor interstitium (EES) and tumor cells,",
    "plus liposome-encapsulated DOX in systemic plasma and tumor EES.",
    "Transvascular transport is diffusion driven by the plasma-EES",
    "concentration difference; cellular uptake follows the El-Kareh two-",
    "mechanism model (passive diffusion + saturable active uptake - efflux),",
    "with 10-fold efflux for the MDR case. Liposomes extravasate into the",
    "tumor EES and release DOX continuously at body temperature and rapidly",
    "when the tumor is heated to 42 C. Deterministic typical-value model",
    "(no IIV, no residual error). Concentrations in ug/mL (= ug/g, density 1",
    "= kg/m^3); time in hours. The single bolus is encoded as an initial",
    "concentration; a formulation is selected through the model parameters",
    "(see the vignette). Default parameters reproduce fast-release TSL-i in",
    "DOX-sensitive cells."
  )
  reference <- paste(
    "Gasselhuber A, Dreher MR, Rattay F, Wood BJ, Haemmerich D. (2012).",
    "Comparison of conventional chemotherapy, stealth liposomes and",
    "temperature-sensitive liposomes in a mathematical model. PLoS One",
    "7(10):e47453. doi:10.1371/journal.pone.0047453. Structure and fixed",
    "constants follow the paper's Materials and Methods, Table 1, and the",
    "Supporting Information (Equations 1-11, 'Complete list of model",
    "parameters'). Plasma volume and the Stealth liposome release/clearance",
    "constants are confirmed against the paper's own Figure 3."
  )
  vignette <- "Gasselhuber_2012_doxorubicin_liposomal"

  # Single bolus is modelled as an initial concentration, so there are no
  # dose events; `dosing` is empty.
  dosing <- character(0)

  # Mechanistic concentration compartments of the Gasselhuber 2012 model.
  # Every state holds a concentration (ug/mL), as the paper writes its ODEs.
  # Free (unencapsulated) DOX: central = systemic plasma (cpB), tissue =
  # lumped body tissue (ctB), heart = heart tissue (ctH), tumor_plasma =
  # tumor plasma (cpT), tumor_ees = tumor interstitium / EES (ceT),
  # tumor_cell = tumor intracellular (ciT). Liposome-encapsulated DOX:
  # lipo_central = systemic plasma (cp_Lip), lipo_tumor_ees = tumor EES
  # (ce_LipT). No canonical analogue exists in data-raw/registers/compartments/.
  paper_specific_compartments <- c(
    "tissue",
    "heart",
    "tumor_plasma",
    "tumor_ees",
    "tumor_cell",
    "lipo_central",
    "lipo_tumor_ees"
  )

  paper_specific_parameters <- c(
    "dose_ug",
    "is_unencapsulated",
    "kuptake_tumor_cell",
    "ke_cl",
    "k_heart_central",
    "k_central_heart",
    "rrel_base_sys",
    "rrel_base_tumor",
    "rrel_heat",
    "rrel_heat_sys",
    "theat_off",
    "theat_on",
    "flag_thermosensitive_liposome",
    "k_tissue_central",
    "k_central_tissue",
    "kflow_tumor_plasma"
  )
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    central = list(analyte = "doxorubicin", units = "ug/mL", specimen = "plasma", verified = TRUE),
    tissue = list(analyte = "doxorubicin", units = "ug/mL", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "doxorubicin", units = "ug/mL", specimen = "tissue", verified = TRUE),
    tumor_plasma = list(analyte = "doxorubicin", units = "ug/mL", specimen = "tumor", verified = TRUE),
    tumor_ees = list(analyte = "doxorubicin", units = "ug/mL", specimen = "tumor", verified = TRUE),
    tumor_cell = list(analyte = "doxorubicin", units = "ug/mL", specimen = "tumor", verified = TRUE),
    lipo_central = list(
      analyte = "liposome-encapsulated doxorubicin",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    lipo_tumor_ees = list(
      analyte = "liposome-encapsulated doxorubicin",
      units = "ug/mL",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = "Theoretical simulation; no animals (deterministic typical-value model).",
    weight_range = "20 g mouse (Table 1)",
    disease_state = "Subcutaneous solid tumor (2 mm diameter), human non-small-cell lung tumor cell uptake kinetics",
    dose_range = "9 mg/kg IV bolus (0.18 mg total) for all formulations; 5 mg/kg for the Kong et al validation case (Figure 12)",
    notes = paste(
      "Mechanistic drug-delivery model for a 20 g tumor-bearing mouse. The",
      "tumor is modelled in detail (plasma, interstitium/EES, cells); heart",
      "is tracked as the cardiac-toxicity marker. Cellular uptake kinetics",
      "are from in-vitro human non-small-cell lung tumor cells (El-Kareh",
      "2005); the MDR case raises cellular efflux ten-fold. Physiological",
      "constants are mouse values from the cited physiology literature."
    )
  )

  ini({
    # ================================================================
    # Dose and distribution volumes (Table 1 / Supporting Information).
    # Concentrations are ug/mL; volumes mL; dose ug.
    # ================================================================
    dose_ug <- fixed(180)
    label("Total DOX bolus dose (ug)") # Table 1 D = 0.18 mg = 9 mg/kg * 0.02 kg = 180 ug
    vd_unencapsulated <- fixed(19)
    label("Free-DOX initial volume of distribution, IC only (mL)") # Table 1 VD = 19e-6 m^3 = 19 mL; sets the Free-DOX initial plasma concentration only
    v_plasma <- fixed(1.12)
    label("Volume of systemic plasma (mL)") # Table 1 VpB = 56.1 mL/kg * 0.02 kg = 1.12 mL; confirmed by Fig 3 (liposomal plasma starts at 0.18 mg / 1.12 mL = 161 ug/g). Supporting-Information table lists 0.54 mL; Fig 3 shows the 1.12 mL value was used
    v_tumor_plasma <- fixed(3.12e-4)
    label("Volume of tumor plasma (mL)") # Table 1 VpT = VT * vpT = 3.12e-4 mL
    frac_vpt <- fixed(0.0745)
    label("Volume fraction of tumor plasma space (unitless)") # Table 1 vpT = vvT*(1-Hct_tumor) = 0.0745
    frac_vet <- fixed(0.454)
    label("Volume fraction of tumor EES (unitless)") # Table 1 veT = 0.454
    frac_vit <- fixed(0.454)
    label("Volume fraction of tumor intracellular space (unitless)") # Table 1 viT = 1-vvT-veT = 0.454

    # ================================================================
    # Transport rate constants. The paper reports these in s^-1; converted
    # to h^-1 (x3600) for a 50-h simulation timescale.
    # ================================================================
    ps_dox <- fixed(17.64)
    label("Permeability-surface-area product for free DOX (1/h)") # Table 1 PSDOX = 4.9e-3 s^-1 * 3600 = 17.64 1/h
    ps_liposome <- fixed(0.2448)
    label("Permeability-surface-area product for liposomes (1/h)") # Supporting-Information table PLS = 6.8e-5 s^-1 * 3600 = 0.2448 1/h (main-text Table 1 prints 4e-6 s^-1; the SI 'complete list' value is used, see vignette)
    kflow_tumor_plasma <- fixed(970.4)
    label("Tumor plasma flow per tumor plasma volume Fpv (1/h)") # Fpv = w0/BV = (108 mL/100 mL/min)/0.06678 = 16.17 1/min * 60 = 970.4 1/h
    k_central_tissue <- fixed(33.84)
    label("Transfer rate constant systemic plasma to lumped tissue (1/h)") # SI table kp = 9.4e-3 s^-1 * 3600 = 33.84 1/h
    k_tissue_central <- fixed(0.2539)
    label("Transfer rate constant lumped tissue to systemic plasma (1/h)") # SI table kt = 7.052e-5 s^-1 * 3600 = 0.2539 1/h
    ke_cl <- fixed(7.56)
    label("Systemic clearance rate constant for free DOX (1/h)") # SI table ke = 2.1e-3 s^-1 * 3600 = 7.56 1/h
    k_central_heart <- fixed(29.88)
    label("Transfer rate constant systemic plasma to heart tissue (1/h)") # SI table kph = 8.3e-3 s^-1 * 3600 = 29.88 1/h (fit via simplex, SI footnote a)
    k_heart_central <- fixed(0.4133)
    label("Transfer rate constant heart tissue to systemic plasma (1/h)") # SI table khp = 1.1481e-4 s^-1 * 3600 = 0.4133 1/h (fit via simplex, SI footnote a)

    # ================================================================
    # El-Kareh 2005 two-mechanism cellular uptake (Equation 6).
    # uptake = k3ci*(k1ci*ceT + k2ci*ceT/(Kici+ceT) - k5ci*ciT)
    # ================================================================
    slope_uptake_passive <- fixed(2.257)
    label("Cellular uptake: passive-diffusion coefficient k1ci (unitless)") # SI table k1ci = 2.257 (El-Kareh 2005)
    vmax_uptake <- fixed(0.0452)
    label("Cellular uptake: saturable active-transport capacity k2ci (ug/mL)") # SI table k2ci = 0.0452 kg/m^3 = 0.0452 ug/mL (El-Kareh 2005)
    kuptake_tumor_cell <- fixed(1.010)
    label("Cellular uptake: overall rate constant k3ci (1/h)") # SI table k3ci = 2.806e-4 s^-1 * 3600 = 1.010 1/h (El-Kareh 2005)
    km_uptake <- fixed(5.29e-4)
    label("Cellular uptake: Michaelis constant Kici (ug/mL)") # SI table Kici = 5.29e-4 kg/m^3 = 5.29e-4 ug/mL (El-Kareh 2005)
    slope_efflux <- fixed(1)
    label("Cellular efflux factor, 1 DOX-sensitive or 10 MDR (unitless)") # SI table k5ci = 1 (sensitive); set to 10 for MDR cells (Sinek 2008)

    # ================================================================
    # Liposome release and clearance (Equations 1-3, 9).
    # Release is split into a tumor-compartment rate (plasma + EES) and a
    # systemic-plasma rate. For TSL the tumor rate switches on only while the
    # tumor is heated; for Stealth both equal k_rel = 1/tau continuously.
    # ================================================================
    kel_liposome <- fixed(0.8021)
    label("Liposome clearance rate constant from systemic plasma (1/h)") # SI table ke_TSL = 2.228e-4 s^-1 * 3600 = 0.8021 1/h (TSL default); Stealth uses k_e_Lip = 0.0339 1/h (Table 1)
    rrel_base_tumor <- fixed(0)
    label("Baseline (unheated) liposome release rate in tumor plasma/EES (1/h)") # TSL default 0 (no release until heated); Stealth uses k_rel = 1/tau = 1/454.4 h = 0.0022 1/h (Table 1, Fig 3)
    rrel_heat <- fixed(970.4)
    label("Heat-triggered liposome release rate in tumor plasma/EES (1/h)") # Table 1 fast TSL-i R = 0.3 s^-1 = 1080 1/h, capped at Fpv (970.4 1/h) by the rule 'if Fpv<=R then R=Fpv'; slow TSL-i uses 0.025 s^-1 = 90 1/h
    rrel_base_sys <- fixed(0.1)
    label("Baseline liposome release rate in systemic plasma, body temperature (1/h)") # R37, 37 C leak. The paper gives R37 ONLY as a biexponential fit to the Fig 1 37 C release data (a brief burst), with neither the fit constants nor the assay-to-rate mapping printed; the maintainers represent it as an effective constant of order 0.1 1/h. It governs only the TSL systemic free-DOX leak (and hence TSL cardiac exposure), not the tumor efficacy outputs. Stealth uses k_rel = 1/tau = 0.0022 1/h. See vignette Errata
    rrel_heat_sys <- fixed(0)
    label("Heat-triggered extra liposome release rate in systemic plasma (1/h)") # TSL-i / Stealth default 0; TSL-e releases in plasma at trigger (1/tau_e, optimal tau_e = 10.9 min)
    theat_on <- fixed(0)
    label("Heating start time (h)") # TSL-i heats 0-0.5 h; TSL-e heats 24-24.5 h
    theat_off <- fixed(0.5)
    label("Heating end time (h)") # 30 min hyperthermia (Materials and Methods)

    # ================================================================
    # Formulation switches.
    # ================================================================
    flag_thermosensitive_liposome <- fixed(1)
    label("Temperature-sensitive-liposome flag, 1 TSL or 0 Stealth (unitless)") # selects the TSL systemic-plasma liposomal balance (Eq 1) vs the Stealth balance (Eq 2)
    is_unencapsulated <- fixed(0)
    label("Free-DOX flag, 1 unencapsulated or 0 liposomal (unitless)") # Free-DOX: bolus into free systemic plasma using vd_free; liposomal: bolus into lipo_central using vpb
  })
  model({
    # Heating indicator from model time (1 while the tumor is heated).
    heat <- (t >= theat_on & t < theat_off)

    # Release rates actually applied (Eqs 1-5, 9). Tumor-compartment release
    # (plasma + EES) and systemic-plasma release.
    rrel_tumor <- rrel_base_tumor + heat * rrel_heat
    rrel_sys <- rrel_base_sys + heat * rrel_heat_sys

    # El-Kareh two-mechanism cellular uptake flux (Eq 6), ug/mL/h.
    uptake <- kuptake_tumor_cell * (slope_uptake_passive * tumor_ees + vmax_uptake * tumor_ees / (km_uptake + tumor_ees) - slope_efflux * tumor_cell)

    # --- Liposome-encapsulated DOX. ------------------------------------
    # Systemic plasma (Eq 1 for TSL; Eq 2 for Stealth via tsl = 0). The
    # tumor-transit release term (scaled by the tumor plasma fraction) is
    # present only for TSL.
    d/dt(lipo_central) <-
      -(flag_thermosensitive_liposome * rrel_tumor * v_tumor_plasma / v_plasma + rrel_sys + kel_liposome) * lipo_central
    # Tumor EES (Eq 3): extravasation from plasma minus release in the EES.
    d/dt(lipo_tumor_ees) <-
      (1 / frac_vet) * ps_liposome * (lipo_central - lipo_tumor_ees) - lipo_tumor_ees * rrel_tumor

    # --- Unencapsulated (free) DOX. ------------------------------------
    # Tumor plasma (Eq 4): transvascular diffusion to EES, perfusion
    # exchange with systemic plasma, release from liposomes in tumor plasma.
    d/dt(tumor_plasma) <-
      -(1 / frac_vpt) * ps_dox * (tumor_plasma - tumor_ees) -
      kflow_tumor_plasma * tumor_plasma + kflow_tumor_plasma * central + lipo_central * rrel_tumor
    # Tumor EES (Eq 5): transvascular diffusion in, cellular uptake out,
    # release from liposomes in the EES.
    d/dt(tumor_ees) <-
      (1 / frac_vet) * ps_dox * (tumor_plasma - tumor_ees) - uptake +
      lipo_tumor_ees * rrel_tumor
    # Tumor cells (Eq 6).
    d/dt(tumor_cell) <- uptake
    # Systemic plasma (Eq 9): perfusion exchange with tumor plasma,
    # clearance, exchange with lumped tissue, release at body temperature.
    d/dt(central) <-
      (v_tumor_plasma / v_plasma) * kflow_tumor_plasma * (tumor_plasma - central) -
      ke_cl * central - k_central_tissue * central + k_tissue_central * tissue + lipo_central * rrel_sys
    # Lumped body tissue (Eq 10).
    d/dt(tissue) <- k_central_tissue * central - k_tissue_central * tissue
    # Heart tissue (Eq 11), the cardiac-toxicity marker.
    d/dt(heart) <- k_central_heart * central - k_heart_central * heart

    # Bolus encoded as initial concentrations (Supporting Information).
    # Free-DOX fills the free systemic plasma using vd_free; liposomal
    # formulations fill the systemic liposomal pool using vpb.
    central(0) <- is_unencapsulated * dose_ug / vd_unencapsulated
    lipo_central(0) <- (1 - is_unencapsulated) * dose_ug / v_plasma

    # --- Readouts (ug/mL = ug/g at density 1). -------------------------
    # Free DOX in systemic plasma.
    Cc <- central
    # Liposome-encapsulated DOX in systemic plasma (Figure 3).
    lipo_plasma <- lipo_central
    # Tumor intracellular DOX, per cell volume (Table 2 'peak intracellular').
    tumor_cell_conc <- tumor_cell
    # Bioavailable tumor tissue DOX (Eq 8): EES + intracellular, volume-weighted.
    tumor_bioavailable <- tumor_cell * frac_vit + tumor_ees * frac_vet
    # Total tumor tissue DOX (Eq 7): adds EES liposomal DOX.
    tumor_total <- tumor_cell * frac_vit + tumor_ees * frac_vet + lipo_tumor_ees * frac_vet
    # Heart tissue DOX (cardiac-toxicity marker).
    heart_conc <- heart
  })
}
