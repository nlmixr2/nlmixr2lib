Mulyukov_2026_brolucizumab_qsp <- function() {
  description <- "QSP. Three-compartment (retina, vitreous, aqueous humour) ocular model of intravitreal brolucizumab and VEGF in neovascular age-related macular degeneration (Mulyukov 2026). Each compartment carries free VEGF dimer (V), free brolucizumab (R), the 1:1 complex (VR) and the 2:1 complex (RVR), with bivalent binding (association 2*kon for V + R, dissociation 2*koff for RVR). VEGF is produced in the retina at a zero-order rate vin. Every species moves between retina and vitreous through the inner limiting membrane (ILM), is eliminated from the retina through the retinal pigment epithelium (RPE), moves from vitreous to aqueous at a first-order rate kel and leaves the aqueous with the aqueous-humour outflow. ILM and RPE permeabilities scale with hydrodynamic radius by power laws; ocular half-lives scale linearly with hydrodynamic radius from the 4.4-day brolucizumab half-life, and kel is back-calculated from each half-life. Eight cumulative-loss states record the amounts eliminated through the RPE and the aqueous outflow. Translated from the authors' MATLAB SimBiology code (supplement 2); the VEGF states start at their pre-dose steady state. Deterministic simulation model with no between-subject variability and no residual error."
  reference <- "Mulyukov Z, et al. Alternative posology for brolucizumab: a 6-week loading regimen is as effective as a 4-week regimen for the treatment of nAMD. BMJ Open Ophthalmol. 2026;11(2):e002660. doi:10.1136/bmjophth-2025-002660. PMID: 42276734. PMCID: PMC13264847. Model structure first published in Kearns JD, et al. Sci Transl Med. 2023;15(681):eabq5068. doi:10.1126/scitranslmed.abq5068."
  vignette <- "Mulyukov_2026_brolucizumab"

  paper_specific_compartments <- c(
    "vegf_ret",
    "brol_ret",
    "vr_ret",
    "rvr_ret",
    "vegf_vit",
    "brol_vit",
    "vr_vit",
    "rvr_vit",
    "vegf_aq",
    "brol_aq",
    "vr_aq",
    "rvr_aq",
    "deg_vegf_ret",
    "deg_brol_ret",
    "deg_vr_ret",
    "deg_rvr_ret",
    "deg_vegf_aq",
    "deg_brol_aq",
    "deg_vr_aq",
    "deg_rvr_aq"
  )
  units <- list(
    time = "day",
    dosing = "mg (intravitreal injection into brol_vit)",
    concentration = "pM (pmol/L); states are amounts in fmol and volumes are in mL, so 1 fmol/mL = 1 pM"
  )
  dosing <- "brol_vit"

  compartmentData <- list(
    vegf_ret = list(analyte = "VEGF dimer (free)", units = "fmol", specimen = "retina", verified = TRUE),
    brol_ret = list(analyte = "brolucizumab (free)", units = "fmol", specimen = "retina", verified = TRUE),
    vr_ret = list(analyte = "VEGF-brolucizumab complex", units = "fmol", specimen = "retina", verified = TRUE),
    rvr_ret = list(
      analyte = "brolucizumab-VEGF-brolucizumab complex",
      units = "fmol",
      specimen = "retina",
      verified = TRUE
    ),
    vegf_vit = list(analyte = "VEGF dimer (free)", units = "fmol", specimen = "vitreous", verified = TRUE),
    brol_vit = list(analyte = "brolucizumab (free)", units = "fmol", specimen = "vitreous", verified = TRUE),
    vr_vit = list(analyte = "VEGF-brolucizumab complex", units = "fmol", specimen = "vitreous", verified = TRUE),
    rvr_vit = list(
      analyte = "brolucizumab-VEGF-brolucizumab complex",
      units = "fmol",
      specimen = "vitreous",
      verified = TRUE
    ),
    vegf_aq = list(analyte = "VEGF dimer (free)", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    brol_aq = list(analyte = "brolucizumab (free)", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    vr_aq = list(analyte = "VEGF-brolucizumab complex", units = "fmol", specimen = "aqueous humour", verified = TRUE),
    rvr_aq = list(
      analyte = "brolucizumab-VEGF-brolucizumab complex",
      units = "fmol",
      specimen = "aqueous humour",
      verified = TRUE
    ),
    deg_vegf_ret = list(
      analyte = "VEGF eliminated through the RPE (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_brol_ret = list(
      analyte = "brolucizumab eliminated through the RPE (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_vr_ret = list(
      analyte = "VR complex eliminated through the RPE (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_rvr_ret = list(
      analyte = "RVR complex eliminated through the RPE (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_vegf_aq = list(
      analyte = "VEGF cleared by aqueous outflow (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_brol_aq = list(
      analyte = "brolucizumab cleared by aqueous outflow (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_vr_aq = list(
      analyte = "VR complex cleared by aqueous outflow (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    deg_rvr_aq = list(
      analyte = "RVR complex cleared by aqueous outflow (cumulative)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = NULL,
    weight_range = NULL,
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = "Neovascular (wet) age-related macular degeneration.",
    dose_range = "Brolucizumab 6 mg intravitreal: 3 x q4w or 2 x q6w loading, then q8w or q12w maintenance (supplement 2 run scripts).",
    regions = NULL,
    notes = "Mechanistic simulation model; not fitted to data in Mulyukov 2026. Population variability in baseline VEGF is represented by three VEGF synthesis rates: low 3.7, mean 17.5 and high 31.3 fmol/day (Results, 'VEGF inhibition simulations'; supplement 2 VEGF_prod)."
  )

  ini({
    # Binding (supplement 1 p9 'Parameter Values'; supplement 2 run scripts)
    lkoff <- fixed(log(21.6)); label("Single-site VEGF-brolucizumab off rate koff (1/day)") # supplement 1 p9 koff = 21.6 1/day; supplement 2 'Drug_koff = 86400*2.5e-4'
    lkd <- fixed(log(2070.5)); label("Single-site VEGF-brolucizumab dissociation constant Kd (pM)") # supplement 1 p9 Kd = 2070.5 pM; supplement 2 'Drug_Kd = 101*20.5'

    # VEGF synthesis in the retina; the mean of the three simulated rates
    lksyn_vegf_retina <- fixed(log(17.5)); label("Retinal VEGF synthesis rate vin (fmol/day)") # Results 'mean (17.5 fmol/day)'; supplement 2 VEGF_prod = [3.7 17.5 31.3]

    # Ocular half-life of brolucizumab
    lthalf_brol <- fixed(log(4.4)); label("Ocular half-life of brolucizumab (day)") # supplement 1 p9 thalf_R = 4.4 day; supplement 2 'Drug_t12_R = 4.4'

    # Aqueous-humour outflow
    lcl_aq <- fixed(log(3.6)); label("Clearance from the aqueous chamber (mL/day)") # supplement 1 p9 cl = 3.6 mL/day
  })

  model({
    # Anatomical and physical constants (supplement 2 createModel.m)
    vol_ret <- 0.22 # mL; createModel.m 'Ret' compartment
    vol_vit <- 4.5 # mL; createModel.m 'Vit' compartment
    vol_aq <- 0.16 # mL; createModel.m 'Aq' compartment
    sret <- 9.71 # cm^2; supplement 1 p9 retinal surface area
    mw_brol <- 26281 # g/mol; supplement 2 run scripts 'Drug_MW'

    # Hydrodynamic radii (nm; supplement 1 p9, supplement 2 run scripts)
    rh_v <- 2.39
    rh_r <- 2.268041237113402
    rh_vr <- 3.16
    rh_rvr <- 3.66

    # Permeability power laws (supplement 1 p9; createModel.m rules 4-19)
    prpe_factor <- 4.04e-7 # cm/s
    pilm_factor <- 2.2e-7 # cm/s
    prpe_exp <- -0.48
    pilm_exp <- -0.17
    sec_in_day <- 86400

    prpe_v <- prpe_factor * sec_in_day * rh_v^prpe_exp
    prpe_r <- prpe_factor * sec_in_day * rh_r^prpe_exp
    prpe_vr <- prpe_factor * sec_in_day * rh_vr^prpe_exp
    prpe_rvr <- prpe_factor * sec_in_day * rh_rvr^prpe_exp
    pilm_v <- pilm_factor * sec_in_day * rh_v^pilm_exp
    pilm_r <- pilm_factor * sec_in_day * rh_r^pilm_exp
    pilm_vr <- pilm_factor * sec_in_day * rh_vr^pilm_exp
    pilm_rvr <- pilm_factor * sec_in_day * rh_rvr^pilm_exp

    # Permeability-surface products (mL/day)
    ps_rpe_v <- sret * prpe_v
    ps_rpe_r <- sret * prpe_r
    ps_rpe_vr <- sret * prpe_vr
    ps_rpe_rvr <- sret * prpe_rvr
    ps_ilm_v <- sret * pilm_v
    ps_ilm_r <- sret * pilm_r
    ps_ilm_vr <- sret * pilm_vr
    ps_ilm_rvr <- sret * pilm_rvr

    # Ocular half-lives scale with hydrodynamic radius (createModel.m rules
    # 20-22, with thalf_V set from the drug half-life by the run scripts)
    thalf_r <- exp(lthalf_brol)
    thalf_v <- thalf_r / rh_r * rh_v
    thalf_vr <- thalf_v / rh_v * rh_vr
    thalf_rvr <- thalf_v / rh_v * rh_rvr
    lambda_v <- log(2) / thalf_v
    lambda_r <- log(2) / thalf_r
    lambda_vr <- log(2) / thalf_vr
    lambda_rvr <- log(2) / thalf_rvr

    # Vitreous-to-aqueous elimination rates back-calculated from the long-time
    # decay rates (createModel.m rules 27-30)
    kel_v <- lambda_v - sret / vol_vit * pilm_v +
      ps_ilm_v^2 / (vol_vit * sret * (pilm_v + prpe_v) - vol_vit * vol_ret * lambda_v)
    kel_r <- lambda_r - sret / vol_vit * pilm_r +
      ps_ilm_r^2 / (vol_vit * sret * (pilm_r + prpe_r) - vol_vit * vol_ret * lambda_r)
    kel_vr <- lambda_vr - sret / vol_vit * pilm_vr +
      ps_ilm_vr^2 / (vol_vit * sret * (pilm_vr + prpe_vr) - vol_vit * vol_ret * lambda_vr)
    kel_rvr <- lambda_rvr - sret / vol_vit * pilm_rvr +
      ps_ilm_rvr^2 / (vol_vit * sret * (pilm_rvr + prpe_rvr) - vol_vit * vol_ret * lambda_rvr)

    # Binding constants (createModel.m rules 1-3)
    koff <- exp(lkoff)
    kon <- koff / exp(lkd)
    kon2 <- 2 * kon
    koff2 <- 2 * koff

    ksyn_vegf_retina <- exp(lksyn_vegf_retina)
    cl_aq <- exp(lcl_aq)

    # Pre-dose VEGF steady state (createModel.m rules 31-35; EQ_unit = 1)
    eq_denom <- ps_rpe_v / (vol_vit * kel_v) + 1 + prpe_v / pilm_v
    vegf_vit_ss <- ksyn_vegf_retina / (vol_vit * kel_v) / eq_denom
    vegf_ret_ss <- vegf_vit_ss * (1 + kel_v / (sret / vol_vit * pilm_v))
    vegf_aq_ss <- vegf_vit_ss * vol_vit / cl_aq * kel_v

    vegf_ret(0) <- vegf_ret_ss * vol_ret
    vegf_vit(0) <- vegf_vit_ss * vol_vit
    vegf_aq(0) <- vegf_aq_ss * vol_aq

    # Concentrations (pM)
    c_v_ret <- vegf_ret / vol_ret
    c_r_ret <- brol_ret / vol_ret
    c_vr_ret <- vr_ret / vol_ret
    c_rvr_ret <- rvr_ret / vol_ret
    c_v_vit <- vegf_vit / vol_vit
    c_r_vit <- brol_vit / vol_vit
    c_vr_vit <- vr_vit / vol_vit
    c_rvr_vit <- rvr_vit / vol_vit
    c_v_aq <- vegf_aq / vol_aq
    c_r_aq <- brol_aq / vol_aq
    c_vr_aq <- vr_aq / vol_aq
    c_rvr_aq <- rvr_aq / vol_aq

    # Binding fluxes (fmol/day; supplement 1 p7 'Fluxes')
    vr_on_ret <- kon2 * c_v_ret * c_r_ret * vol_ret
    vr_off_ret <- koff * c_vr_ret * vol_ret
    rvr_on_ret <- kon * c_vr_ret * c_r_ret * vol_ret
    rvr_off_ret <- koff2 * c_rvr_ret * vol_ret
    vr_on_vit <- kon2 * c_v_vit * c_r_vit * vol_vit
    vr_off_vit <- koff * c_vr_vit * vol_vit
    rvr_on_vit <- kon * c_vr_vit * c_r_vit * vol_vit
    rvr_off_vit <- koff2 * c_rvr_vit * vol_vit
    vr_on_aq <- kon2 * c_v_aq * c_r_aq * vol_aq
    vr_off_aq <- koff * c_vr_aq * vol_aq
    rvr_on_aq <- kon * c_vr_aq * c_r_aq * vol_aq
    rvr_off_aq <- koff2 * c_rvr_aq * vol_aq

    # Retina (supplement 1 p6 'ODEs', multiplied through by the volume)
    d/dt(vegf_ret) <- -vr_on_ret + vr_off_ret + ksyn_vegf_retina - ps_rpe_v * c_v_ret -
      ps_ilm_v * c_v_ret + ps_ilm_v * c_v_vit
    d/dt(brol_ret) <- -vr_on_ret + vr_off_ret - rvr_on_ret + rvr_off_ret -
      ps_rpe_r * c_r_ret - ps_ilm_r * c_r_ret + ps_ilm_r * c_r_vit
    d/dt(vr_ret) <- vr_on_ret - vr_off_ret - rvr_on_ret + rvr_off_ret -
      ps_rpe_vr * c_vr_ret - ps_ilm_vr * c_vr_ret + ps_ilm_vr * c_vr_vit
    d/dt(rvr_ret) <- rvr_on_ret - rvr_off_ret -
      ps_rpe_rvr * c_rvr_ret - ps_ilm_rvr * c_rvr_ret + ps_ilm_rvr * c_rvr_vit

    # Vitreous
    d/dt(vegf_vit) <- ps_ilm_v * (c_v_ret - c_v_vit) - vr_on_vit + vr_off_vit -
      kel_v * c_v_vit * vol_vit
    d/dt(brol_vit) <- ps_ilm_r * (c_r_ret - c_r_vit) - vr_on_vit + vr_off_vit -
      rvr_on_vit + rvr_off_vit - kel_r * c_r_vit * vol_vit
    d/dt(vr_vit) <- ps_ilm_vr * (c_vr_ret - c_vr_vit) + vr_on_vit - vr_off_vit -
      rvr_on_vit + rvr_off_vit - kel_vr * c_vr_vit * vol_vit
    d/dt(rvr_vit) <- ps_ilm_rvr * (c_rvr_ret - c_rvr_vit) + rvr_on_vit - rvr_off_vit -
      kel_rvr * c_rvr_vit * vol_vit

    # Aqueous humour
    d/dt(vegf_aq) <- kel_v * c_v_vit * vol_vit - vr_on_aq + vr_off_aq - cl_aq * c_v_aq
    d/dt(brol_aq) <- kel_r * c_r_vit * vol_vit - vr_on_aq + vr_off_aq -
      rvr_on_aq + rvr_off_aq - cl_aq * c_r_aq
    d/dt(vr_aq) <- kel_vr * c_vr_vit * vol_vit + vr_on_aq - vr_off_aq -
      rvr_on_aq + rvr_off_aq - cl_aq * c_vr_aq
    d/dt(rvr_aq) <- kel_rvr * c_rvr_vit * vol_vit + rvr_on_aq - rvr_off_aq - cl_aq * c_rvr_aq

    # Cumulative losses (amounts; SimBiology tracks them as concentrations)
    d/dt(deg_vegf_ret) <- ps_rpe_v * c_v_ret
    d/dt(deg_brol_ret) <- ps_rpe_r * c_r_ret
    d/dt(deg_vr_ret) <- ps_rpe_vr * c_vr_ret
    d/dt(deg_rvr_ret) <- ps_rpe_rvr * c_rvr_ret
    d/dt(deg_vegf_aq) <- cl_aq * c_v_aq
    d/dt(deg_brol_aq) <- cl_aq * c_r_aq
    d/dt(deg_vr_aq) <- cl_aq * c_vr_aq
    d/dt(deg_rvr_aq) <- cl_aq * c_rvr_aq

    # Intravitreal dose in mg converted to fmol: mg * 1e-3 g/mg / MW * 1e15
    f(brol_vit) <- 1e12 / mw_brol

    # Outputs (pM); retinal free VEGF is the endpoint of Figure 3
    Cc_vegf_ret <- c_v_ret
    Cc_vegf_vit <- c_v_vit
    Cc_vegf_aq <- c_v_aq
    Cc_brol_vit <- c_r_vit
    Cc_brol_ret <- c_r_ret
    Cc_brol_aq <- c_r_aq
    ffv_ret <- vegf_ret / (vegf_ret + vr_ret + rvr_ret)
    ffv_vit <- vegf_vit / (vegf_vit + vr_vit + rvr_vit)
    ffv_aq <- vegf_aq / (vegf_aq + vr_aq + rvr_aq)
  })
}
