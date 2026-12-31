# Mechanistic (blood-brain barrier transport) model used by Storelli,
# Anoshchenko & Unadkat 2021 to predict the human steady-state unbound
# brain interstitial-fluid-to-plasma concentration ratio (Kp,uu,brain)
# of P-gp substrates from in vitro transport data scaled to in vivo with
# the proteomics-informed relative expression factor (REF) approach.
#
# This file encodes the in vivo "5C" model (Figure 1b and the
# supplementary differential equations), parameterised for N-DESMETHYL LOPERAMIDE.
# The model is driven by a blood forcing function (the measured plasma
# concentration enters the `central` compartment, held constant here so
# the system relaxes to the steady-state Kp,uu,brain). Blood is NOT a
# mass-balance compartment in the paper: drug effluxed back to blood
# (CLo and P-gp-mediated CL from the apical membrane) leaves the modelled
# system, matching the paper's forcing-function treatment.
#
# The four ODE states (apical membrane, intracellular, basal membrane,
# brain) come verbatim from the supplement. At steady state the solve
# reduces to the paper's Eq 7, Kp,uu,brain = CLi / (CLi + CLP-gp)
# (CLo = CLi), independent of the membrane volumes and unbound fractions,
# which cancel. Those volumes and fractions are retained because they set
# the approach-to-steady-state dynamics and the absolute brain amounts.
#
# All in vivo clearances are the mean IVIV-extrapolated values from
# Table 2; the unbound fractions, blood-to-plasma ratio and volumes are
# from supplementary Table S1.

Storelli_2021_ndesmethylloperamide_bbb <- function() {
  description <- "Mechanistic (blood-brain barrier transport). In vivo five-compartment BMEC model (blood, apical membrane, intracellular, basal membrane, brain) predicting the human steady-state unbound brain-to-plasma concentration ratio (Kp,uu,brain) of N-desmethyl loperamide, a P-gp substrate, from in vitro passive and P-gp-mediated clearances scaled to in vivo with the proteomics-informed relative expression factor (REF) approach. Driven by a plasma forcing function; at steady state Kp,uu,brain = CLi/(CLi+CLP-gp). Deterministic typical-value model (no IIV / residual error)."
  reference <- "Storelli F, Anoshchenko O, Unadkat JD. Successful Prediction of Human Steady-State Unbound Brain-to-Plasma Concentration Ratio of P-gp Substrates Using the Proteomics-Informed Relative Expression Factor Approach. Clin Pharmacol Ther. 2021 Aug;110(2):432-442. doi:10.1002/cpt.2227. PMID:33675056; PMCID:PMC8360000."
  vignette <- "Storelli_2021_bbb_pgp_kpuu"

  units <- list(
    time = "min",
    dosing = "arbitrary plasma-concentration units (the central compartment carries the total blood concentration forcing function; the reference blood volume is folded to 1 since it cancels in the Kp,uu,brain ratio)",
    concentration = "arbitrary (same units as dosing); Kpuu is the dimensionless unbound brain-to-unbound-plasma concentration ratio at steady state"
  )
  dosing <- c("central")

  # `central` is the canonical blood/plasma compartment (held as a forcing
  # function). The four brain microvascular endothelial cell (BMEC) and
  # brain states have no canonical analogue in the register, so each is
  # declared paper-specific (see data-raw/registers/compartments/,
  # "Paper-specific compartments").
  paper_specific_compartments <- c(
    "apical_membrane",
    "cellular",
    "basal_membrane",
    "brain"
  )
  compartmentData <- list(
    central = list(
      analyte = "N-desmethyl loperamide (total blood)",
      units = NA_character_,
      specimen = "whole blood",
      verified = TRUE
    ),
    apical_membrane = list(
      analyte = "N-desmethyl loperamide (total)",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cellular = list(
      analyte = "N-desmethyl loperamide (total)",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    basal_membrane = list(
      analyte = "N-desmethyl loperamide (total)",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    brain = list(
      analyte = "N-desmethyl loperamide (total)",
      units = NA_character_,
      specimen = "brain ISF",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "In vivo human blood-brain barrier prediction. Model parameters are in vitro transport estimates (human P-gp-transfected MDCK-hMDR1cMDR1-KO cells) scaled to in vivo with human brain microvascular endothelial cell (BMEC) proteomic P-gp abundance; verification used PET imaging data (N-desmethyl loperamide, n=14; Kreisl et al. 2010).",
    notes = "N-desmethyl loperamide P-gp fraction transported ft ~ 0.95 (the most P-gp-dependent of the three drugs). Observed Kp,uu,brain = 0.046 (95% CI 0.035-0.057) from the cerebral extraction ratio (Kreisl et al. 2010, composite neocortex). Predicted Kp,uu,brain(method 2, mean of four independent in vitro experiments) = 0.020, an underprediction greater than twofold; the method-1 (efflux-ratio) prediction was 0.043."
  )

  ini({
    # ---- Unbound fractions and blood-to-plasma ratio (Table S1) ----
    fu_plasma <- fixed(0.15)
    label("Fraction unbound in plasma (unitless)")
    # Table S1, N-desmethyl loperamide fu,p = 0.15
    bpr <- fixed(0.86)
    label("Blood-to-plasma concentration ratio (unitless)")
    # Table S1, N-desmethyl loperamide B:P = 0.86 (estimated from Kp,brain/Kb,brain ratios in mice; no human data, Table S1 footnote a)
    fu_membrane <- fixed(0.0004)
    label("Fraction unbound in the BMEC membranes (unitless)")
    # Table S1, N-desmethyl loperamide fu,m = 0.0004 (mean of in vitro estimates, Table 2)
    fu_cellular <- fixed(0.029)
    label("Fraction unbound in the BMEC intracellular compartment (unitless)")
    # Table S1, N-desmethyl loperamide fu,cell = 0.029 (measured by ultrafiltration)
    fu_brain <- fixed(0.008)
    label("Fraction unbound in brain homogenate (unitless)")
    # Table S1, N-desmethyl loperamide fu,brain = 0.008 (measured, lysosomal-trapping corrected)

    # ---- In vivo (IVIV-extrapolated) clearances (Table 2, mean) ----
    ps_dif_bbb <- fixed(287)
    label("In vivo passive unbound diffusion clearance into/out of the membranes, CLi = CLo (mL/min)")
    # Table 2, N-desmethyl loperamide IVIV-extrapolated CLi = 287 mL/min (CLo = CLi, Eq 7)
    cl_pgp <- fixed(18503)
    label("In vivo P-gp-mediated efflux clearance from the apical membrane to blood (mL/min)")
    # Table 2, N-desmethyl loperamide IVIV-extrapolated CLP-gp = 18503 mL/min

    # ---- Physiologic volumes (Table S1) ----
    v_bmec <- fixed(7)
    label("Total brain microvascular endothelial cell volume (mL)")
    # Table S1, VBMEC = 7 mL (all drugs)
    v_brain <- fixed(1400)
    label("Brain volume (interstitial fluid + parenchyma) (mL)")
    # Table S1, Vbrain = 1400 mL (all drugs)
  })

  model({
    # ---- BMEC sub-volumes (Methods / Figure 1 caption) ----
    # The apical and basal membrane volumes are each 5% of the
    # intracellular volume (in vitro assumption carried to in vivo), so
    # VBMEC = Vc + 2*(0.05*Vc) = 1.1*Vc.
    v_c <- v_bmec / 1.1
    v_am <- 0.05 * v_c
    v_bm <- 0.05 * v_c
    # Passive diffusion into and out of the membranes are equal in vivo
    # (no microvilli on the luminal BBB membrane; Methods).
    clo <- ps_dif_bbb

    # ---- Unbound concentrations driving each flux ----
    # Unbound plasma concentration = total blood conc / B:P * fu,p.
    c_blood_unbound <- central * fu_plasma / bpr
    c_apical_membrane_unbound <- apical_membrane * fu_membrane / v_am
    c_cellular_unbound <- cellular * fu_cellular / v_c
    c_basal_membrane_unbound <- basal_membrane * fu_membrane / v_bm
    c_brain_unbound <- brain * fu_brain / v_brain

    # ---- ODEs (supplementary differential equations) ----
    # Blood is a forcing function held at the dosed concentration.
    d/dt(central) <- 0
    d/dt(apical_membrane) <-
      ps_dif_bbb * (c_blood_unbound + c_cellular_unbound) - 2 * clo * c_apical_membrane_unbound - cl_pgp * c_apical_membrane_unbound
    d/dt(cellular) <-
      -2 * ps_dif_bbb * c_cellular_unbound + clo * (c_apical_membrane_unbound + c_basal_membrane_unbound)
    d/dt(basal_membrane) <-
      ps_dif_bbb * (c_cellular_unbound + c_brain_unbound) - 2 * clo * c_basal_membrane_unbound
    d/dt(brain) <-
      clo * c_basal_membrane_unbound - ps_dif_bbb * c_brain_unbound

    # ---- Output: steady-state unbound brain-to-plasma ratio ----
    Kpuu <- c_brain_unbound / c_blood_unbound
  })
}
