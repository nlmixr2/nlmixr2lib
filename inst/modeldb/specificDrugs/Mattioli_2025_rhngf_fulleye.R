Mattioli_2025_rhngf_fulleye <- function() {
  description <- paste(
    "QSP (ocular transport, 9-compartment, a priori).",
    "Preclinical (rabbit). Full-eye mechanistic model of recombinant human",
    "nerve growth factor (rhNGF) biodistribution after topical / anterior",
    "delivery, from Mattioli 2025. The eye is partitioned into a delivery",
    "device (scleral lens / wafer), tear film, cornea, aqueous humor,",
    "vitreous humor, retina, conjunctiva, sclera and choroid; each state",
    "holds a dose-normalized CONCENTRATION and the nine ODEs (Supplementary",
    "Equations S1-S9) are mass-balance couplings by passive diffusion",
    "(D*S/L terms), epithelial permeation (P*S terms) and bulk flow (tear",
    "drainage, aqueous turnover, uveoscleral, scleral and choroidal",
    "clearance). The model is parameterized ENTIRELY a priori from",
    "literature anatomy/physiology and in-house rhNGF measurements (Table",
    "S1): there are no estimated parameters, no IIV and no residual error.",
    "The authors use it to estimate the route-specific penalty factor fB =",
    "max vitreous mass / dose and the retinal exposure across delivery",
    "routes (Figure 3). Faithfully coded here it reproduces the intravitreal",
    "control exactly (fB = 1) and conserves mass to machine precision, but it",
    "does NOT reproduce the published anterior-route fB magnitudes or",
    "ordering: with the printed near-zero choroidal clearance (Q_ch = 3e-5",
    "uL/s, Table S1) the transscleral route over-delivers. See the vignette",
    "Errata; use Mattioli_2025_rhngf_vitreoretinal for quantitative retinal",
    "predictions. Drug enters by initial condition, not by dose events: set",
    "dose_lens (device, released first order at rel_rate), dose_tear (eye",
    "drop) or dose_vitreous (IVT) to 1 and the others to 0. Time is in",
    "SECONDS, the native unit of Table S1 (the figures' 'one time unit =",
    "28.8 h' is a release-timescale nondimensionalization only).",
    sep = " "
  )
  reference <- paste(
    "Mattioli L, et al. Human nerve growth factor delivery to the retina:",
    "Quantitative methodology and mathematical modeling in preclinical",
    "settings. PNAS Nexus. 2025;4(8):pgaf250. doi:10.1093/pnasnexus/pgaf250.",
    "PMID: 40838018. PMCID: PMC12363669. Full-model ODEs: Supplementary",
    "Methods S1 (Equations S1-S9); parameters: Table S1.",
    sep = " "
  )
  vignette <- "Mattioli_2025_rhngf"

  # Nine anatomically named ocular states, none of them a canonical PK
  # compartment. Each holds a dose-normalized concentration (per uL), so the
  # amount in a compartment is state * volume.
  paper_specific_compartments <- c(
    "lens",
    "tear",
    "cornea",
    "aqueous",
    "vitreous",
    "retina",
    "conj",
    "sclera",
    "choroid"
  )
  paper_specific_parameters <- c(
    "diff_aqueous",
    "diff_choroid",
    "diff_conj",
    "diff_cornea",
    "diff_sclera",
    "diff_vitreous",
    "dose_lens",
    "dose_tear",
    "f_sclera",
    "flow_aqueous",
    "flow_choroid",
    "flow_conj",
    "flow_sclera",
    "flow_tear",
    "len_aqueous",
    "len_choroid",
    "len_conj",
    "len_cornea",
    "len_retina",
    "len_sclera",
    "len_vitreous",
    "perm_conj",
    "perm_cornea",
    "perm_retina",
    "sa_aqueous_vitreous",
    "sa_choroid_retina",
    "sa_choroid_vitreous",
    "sa_conj_sclera",
    "sa_cornea_aqueous",
    "sa_sclera_choroid",
    "sa_tear_conj",
    "sa_tear_cornea",
    "sa_vitreous_retina",
    "v_aqueous",
    "v_choroid",
    "v_conj",
    "v_cornea",
    "v_lens",
    "v_sclera"
  )

  units <- list(
    time = "s",
    dosing = "dose-normalized (ID = 1; drug enters by initial condition, not dose events)",
    concentration = "1/uL (dose fraction per uL; amount = concentration * volume)"
  )

  # Drug enters by initial condition rather than by dose events, so no
  # single compartment is "the" dosing compartment; the route is chosen with
  # dose_lens / dose_tear / dose_vitreous.
  dosing <- "lens"

  compartmentData <- list(
    lens = list(
      analyte = "rhNGF held in the delivery device (scleral lens / wafer), not yet released",
      units = "1/uL",
      specimen = "administration site",
      verified = TRUE
    ),
    tear = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "tear fluid",
      verified = TRUE
    ),
    cornea = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "tissue",
      verified = TRUE
    ),
    aqueous = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "aqueous humour",
      verified = TRUE
    ),
    vitreous = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "vitreous",
      verified = TRUE
    ),
    retina = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "retina",
      verified = TRUE
    ),
    conj = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "tissue",
      verified = TRUE
    ),
    sclera = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "tissue",
      verified = TRUE
    ),
    choroid = list(
      analyte = "rhNGF, free",
      units = "1/uL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand White; translational validation species)",
    n_subjects = 144L,
    n_studies = 1L,
    age_range = NA_character_,
    disease_state = "healthy (preclinical ocular biodistribution)",
    dose_range = paste(
      "Topical eye drops (3 x 30 uL instillations) and single intravitreal",
      "injection (90 uL/eye) of 15N-labelled rhNGF; the model itself is run",
      "with a unit (dose-normalized) input.",
      sep = " "
    ),
    notes = paste(
      "Deterministic a priori model: all parameters are fixed from literature",
      "or in-house measurement (Table S1); the publication reports no IIV and",
      "no residual error. Several anatomical volumes in Table S1 are",
      "literature values that are not rabbit-specific (e.g. vitreous 5380 uL,",
      "aqueous 300 uL), while the reduced companion model uses a rabbit",
      "vitreous of 1.08 mL; the full model is validated against rabbit",
      "eye-drop biodistribution (Table S7). Mattioli 2025 also reports a",
      "two-compartment reduced model calibrated to the intravitreal data,",
      "packaged separately as Mattioli_2025_rhngf_vitreoretinal.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Delivery / dosing (Table S1) -- route is chosen by which dose_* is 1
    # =====================================================================
    rel_rate <- fixed(1e-5)
    label("First-order release rate from the device (1/s)")  # Table S1, r = 1e-5 s^-1 (scleral lens; ref 1)
    dose_lens <- fixed(1)
    label("Unit dose loaded in the device; scleral lens / wafer route (unitless)")  # Table S1, ID = 1 (dose of rhNGF in the lens). Initial condition lens(0) = dose_lens / v_lens.
    dose_tear <- fixed(0)
    label("Unit dose instilled in the tear film; eye-drop route (unitless)")  # Eq S2 note: for eye drops the release term is zero and tear film starts non-zero. tear(0) = dose_tear / v_tear.
    dose_vitreous <- fixed(0)
    label("Unit dose placed in the vitreous; intravitreal route (unitless)")  # IVT bolus: entire dose immediately available in vitreous (main text, fB = 1 by definition). vitreous(0) = dose_vitreous / v_vitreous.

    # =====================================================================
    # Compartment volumes (Table S1), uL
    # =====================================================================
    v_lens <- fixed(1)
    label("Volume of lens / implant / wafer (uL)")  # Table S1, V_l = 1 uL
    v_tear <- fixed(7)
    label("Volume of tear film (uL)")  # Table S1, V_t = 7 uL (refs 3,4)
    v_cornea <- fixed(19)
    label("Volume of cornea (uL)")  # Table S1, V_c = 19 uL (ref 5)
    v_aqueous <- fixed(300)
    label("Volume of aqueous humor (uL)")  # Table S1, V_a = 300 uL (ref 3)
    v_vitreous <- fixed(5380)
    label("Volume of vitreous humor (uL)")  # Table S1, V_v = 5380 uL (ref 6). Literature value, not rabbit-specific; the reduced model uses 1.08 mL for rabbit. See Errata.
    v_retina <- fixed(300)
    label("Volume of retina (uL)")  # Table S1, V_r = 300 uL (ref 7)
    v_conj <- fixed(30)
    label("Volume of conjunctiva (uL)")  # Table S1, V_cj = 30 uL (ref 8)
    v_sclera <- fixed(799)
    label("Volume of sclera (uL)")  # Table S1, V_s = 799 uL (ref 9)
    v_choroid <- fixed(369)
    label("Volume of choroid (uL)")  # Table S1, V_ch = 369 uL (ref 10)

    # =====================================================================
    # Diffusivities (Table S1), cm^2/s
    # =====================================================================
    diff_cornea <- fixed(6.35e-7)
    label("Diffusivity of drug in cornea (cm^2/s)")  # Table S1, D_c = 6.35e-7 cm^2 s^-1 (ref 2, Calc.)
    diff_aqueous <- fixed(1.27e-6)
    label("Diffusivity of drug in aqueous humor (cm^2/s)")  # Table S1, D_a = 1.27e-6 cm^2 s^-1
    diff_choroid <- fixed(1.27e-6)
    label("Diffusivity of drug in choroid (cm^2/s)")  # Table S1, D_ch = 1.27e-6 cm^2 s^-1
    diff_vitreous <- fixed(3.485e-6)
    label("Diffusivity of drug in vitreous humor (cm^2/s)")  # Table S1, D_v = 3.485e-6 cm^2 s^-1
    diff_conj <- fixed(1.27e-6)
    label("Diffusivity of drug in conjunctiva (cm^2/s)")  # Table S1, D_cj = 1.27e-6 cm^2 s^-1
    diff_sclera <- fixed(1.27e-6)
    label("Diffusivity of drug in sclera (cm^2/s)")  # Table S1, D_s = 1.27e-6 cm^2 s^-1

    # =====================================================================
    # Interface surface-area-to-volume ratios (Table S1), cm^-1 (cm^2/cm^3)
    # =====================================================================
    sa_tear_cornea <- fixed(54.74)
    label("Surface area of tear film-cornea interface (cm^-1)")  # Table S1, S_t,c = 54.74 cm^2 cm^-3 (refs 3,5, Calc.)
    sa_tear_conj <- fixed(588.33)
    label("Surface area of tear film-conjunctiva interface (cm^-1)")  # Table S1, S_t,cj = 588.33 cm^2 cm^-3
    sa_cornea_aqueous <- fixed(54.74)
    label("Surface area of cornea-aqueous humor interface (cm^-1)")  # Table S1, S_c,a = 54.74 cm^2 cm^-3
    sa_aqueous_vitreous <- fixed(0.833)
    label("Surface area of aqueous humor-vitreous humor interface (cm^-1)")  # Table S1, S_a,v = 0.833 cm^2 cm^-3
    sa_choroid_vitreous <- fixed(36.86)
    label("Surface area of choroid-vitreous humor interface (cm^-1)")  # Table S1, S_ch,v = 36.86 cm^2 cm^-3
    sa_vitreous_retina <- fixed(3.34)
    label("Surface area of vitreous humor-retina interface (cm^-1)")  # Table S1, S_v,r = 3.34 cm^2 cm^-3
    sa_choroid_retina <- fixed(80.66)
    label("Surface area of choroid-retina interface (cm^-1)")  # Table S1, S_ch,r = 80.66 cm^2 cm^-3
    sa_conj_sclera <- fixed(588.33)
    label("Surface area of conjunctiva-sclera interface (cm^-1)")  # Table S1, S_cj,s = 588.33 cm^2 cm^-3
    sa_sclera_choroid <- fixed(18.89)
    label("Surface area of sclera-choroid interface (cm^-1)")  # Table S1, S_s,ch = 18.89 cm^2 cm^-3

    # =====================================================================
    # Characteristic diffusion lengths (Table S1), cm
    # =====================================================================
    len_cornea <- fixed(0.052)
    label("Characteristic diffusion length in cornea (cm)")  # Table S1, L_c = 0.052 cm (ref 3)
    len_aqueous <- fixed(0.104)
    label("Characteristic diffusion length in aqueous humor (cm)")  # Table S1, L_a = 0.104 cm (ref 3)
    len_vitreous <- fixed(2.4)
    label("Characteristic diffusion length in vitreous humor (cm)")  # Table S1, L_v = 2.4 cm (ref 2)
    len_choroid <- fixed(0.0272)
    label("Characteristic diffusion length in choroid (cm)")  # Table S1, L_ch = 0.0272 cm (ref 15)
    len_retina <- fixed(0.0249)
    label("Characteristic diffusion length in retina (cm)")  # Table S1, L_r = 0.0249 cm (ref 16)
    len_conj <- fixed(0.0033)
    label("Characteristic diffusion length in conjunctiva (cm)")  # Table S1, L_cj = 0.0033 cm (ref 17)
    len_sclera <- fixed(0.053)
    label("Characteristic diffusion length in sclera (cm)")  # Table S1, L_s = 0.053 cm (ref 18)

    # =====================================================================
    # Bulk flow rates (Table S1), uL/s
    # =====================================================================
    flow_tear <- fixed(0.02)
    label("Tear flow rate (uL/s)")  # Table S1, Q_t = 0.02 uL s^-1 (ref 3)
    flow_aqueous <- fixed(0.0416)
    label("Aqueous humor flow rate (uL/s)")  # Table S1, Q_a = 0.0416 uL s^-1 (ref 11)
    flow_conj <- fixed(9e-7)
    label("Outflow rate from conjunctiva into systemic circulation (uL/s)")  # Table S1, Q_cj = 9e-7 uL s^-1 (ref 12)
    flow_sclera <- fixed(0.0083)
    label("Clearance flow rate from sclera (uL/s)")  # Table S1, Q_s = 0.0083 uL s^-1 (ref 11)
    flow_choroid <- fixed(3e-5)
    label("Clearance flow rate from choroid (uL/s)")  # Table S1, Q_ch = 3e-5 uL s^-1 (ref 13)

    # =====================================================================
    # Epithelial permeabilities (Table S1), cm/s
    # =====================================================================
    perm_cornea <- fixed(1e-7)
    label("Permeability of drug across cornea (cm/s)")  # Table S1, P_c = 1e-7 cm s^-1 (ref 14)
    perm_conj <- fixed(1e-6)
    label("Permeability of drug across conjunctiva (cm/s)")  # Table S1, P_cj = 1e-6 cm s^-1 (ref 14)
    perm_retina <- fixed(1.3e-7)
    label("Permeability of drug across choroid-retina interface (cm/s)")  # Table S1, P_r = 1.3e-7 cm s^-1 (Exp.)

    # =====================================================================
    # Other parameters (Table S1)
    # =====================================================================
    f_sclera <- fixed(0.1)
    label("Fraction of aqueous humor clearance entering sclera (unitless)")  # Table S1, f = 0.1 (ref 19), 0 <= f <= 1
    kdeg_retina <- fixed(1e-5)
    label("Degradation rate of drug in retina (1/s)")  # Table S1, k_deg = 1e-5 s^-1
  })

  model({
    # =====================================================================
    # Route-specific initial conditions (Equations S1, S2 note, main text).
    # The release term is active only for the device (lens) route. For eye
    # drops the tear film starts non-zero; for IVT the vitreous starts
    # non-zero. Setting state(0) here overrides rxSolve(inits=); control the
    # route through the dose_* parameters instead (params=).
    # =====================================================================
    lens(0) <- dose_lens / v_lens
    tear(0) <- dose_tear / v_tear
    vitreous(0) <- dose_vitreous / v_vitreous

    # =====================================================================
    # Lumped diffusion conductances, 2*D*S/(L_i + L_j) (Equations S3-S9)
    # =====================================================================
    g_cornea_aqueous <- 2 * diff_cornea * sa_cornea_aqueous / (len_cornea + len_aqueous)
    g_aqueous_vitreous <- 2 * diff_aqueous * sa_aqueous_vitreous / (len_aqueous + len_vitreous)
    g_choroid_vitreous <- 2 * diff_choroid * sa_choroid_vitreous / (len_choroid + len_vitreous)
    g_vitreous_retina <- 2 * diff_vitreous * sa_vitreous_retina / (len_vitreous + len_retina)
    g_conj_sclera <- 2 * diff_conj * sa_conj_sclera / (len_conj + len_sclera)
    g_sclera_choroid <- 2 * diff_sclera * sa_sclera_choroid / (len_sclera + len_choroid)

    # =====================================================================
    # ODEs (Supplementary Equations S1-S9). States are dose-normalized
    # concentrations; a flux written coeff*(Ci - Cj) in compartment i's
    # equation reappears in compartment j's with the volume ratio Vi/Vj,
    # which conserves mass (Vi*dCi + Vj*dCj = 0 for that pair).
    # =====================================================================
    # S1 scleral lens / device
    d/dt(lens) <- -rel_rate * lens

    # S2 tear film (release in, tear drainage out, permeation to cornea and
    # conjunctiva)
    d/dt(tear) <- rel_rate * lens * (v_lens / v_tear) -
      (flow_tear / v_tear) * tear -
      perm_cornea * sa_tear_cornea * (tear - cornea) -
      perm_conj * sa_tear_conj * (tear - conj)

    # S3 cornea
    d/dt(cornea) <- perm_cornea * sa_tear_cornea * (tear - cornea) * (v_tear / v_cornea) -
      g_cornea_aqueous * (cornea - aqueous)

    # S4 aqueous humor
    d/dt(aqueous) <- g_cornea_aqueous * (cornea - aqueous) * (v_cornea / v_aqueous) -
      g_aqueous_vitreous * (aqueous - vitreous) -
      (flow_aqueous / v_aqueous) * aqueous

    # S5 vitreous humor
    d/dt(vitreous) <- g_aqueous_vitreous * (aqueous - vitreous) * (v_aqueous / v_vitreous) +
      g_choroid_vitreous * (choroid - vitreous) * (v_choroid / v_vitreous) -
      g_vitreous_retina * (vitreous - retina)

    # S6 retina (diffusion from vitreous, permeation from choroid, degradation)
    d/dt(retina) <- g_vitreous_retina * (vitreous - retina) * (v_vitreous / v_retina) +
      perm_retina * sa_choroid_retina * (choroid - retina) * (v_choroid / v_retina) -
      kdeg_retina * retina

    # S7 conjunctiva
    d/dt(conj) <- perm_conj * sa_tear_conj * (tear - conj) * (v_tear / v_conj) -
      g_conj_sclera * (conj - sclera) -
      (flow_conj / v_conj) * conj

    # S8 sclera. The printed Equation S8 influx-from-uveoscleral-outflow term
    # is "f * Q_a * C_a" with no volume divisor; that is dimensionally
    # inconsistent with a concentration ODE and with the matching aqueous
    # uveoscleral loss in S4 (which is (Q_a/V_a)*C_a). Mass conservation
    # requires the sclera gain to be f*Q_a*C_a / V_s, used here. See Errata.
    d/dt(sclera) <- f_sclera * flow_aqueous * aqueous / v_sclera +
      g_conj_sclera * (conj - sclera) * (v_conj / v_sclera) -
      g_sclera_choroid * (sclera - choroid) -
      (flow_sclera / v_sclera) * sclera

    # S9 choroid
    d/dt(choroid) <- g_sclera_choroid * (sclera - choroid) * (v_sclera / v_choroid) -
      perm_retina * sa_choroid_retina * (choroid - retina) -
      g_choroid_vitreous * (choroid - vitreous) -
      (flow_choroid / v_choroid) * choroid

    # =====================================================================
    # Outputs. States are concentrations; amount in a compartment is
    # concentration * volume. fB = max over time of mass_vitreous / dose and
    # retinal exposure = AUC of retina concentration are computed from these
    # trajectories in the vignette (a running max is not an ODE output).
    # =====================================================================
    Cc <- retina # therapeutic target: retinal concentration (dose fraction / uL)
    mass_vitreous <- vitreous * v_vitreous
    mass_retina <- retina * v_retina
    pct_id_retina <- retina * v_retina * 100 # retinal delivery as % of unit input dose
  })
}
