BalaguerLluna_2026_inavolisib_mouse <- function() {
  description <- paste(
    "Preclinical (athymic nude mouse). Population PK / CNS-distribution model",
    "for oral inavolisib (GDC-0077, PI3K inhibitor) in athymic nude mice",
    "receiving a single 50 mg/kg oral dose (Balaguer-Lluna 2026), built to",
    "characterise brain and cerebrospinal-fluid (CSF) penetration in",
    "pediatric-type diffuse high-grade glioma models. Plasma disposition is a",
    "two-compartment model with first-order absorption and enterohepatic",
    "recirculation: drug is excreted from central into a gallbladder store",
    "(kbile), released into the gut only during a fixed 4 h emptying window",
    "that opens at Tfirst (kempt), and reabsorbed from gut into central at ka,",
    "producing the observed secondary plasma peak near 18 h. Brain and CSF are",
    "one-way receiver compartments driven by the central amount (k_central_brain,",
    "k_central_csf) with first-order loss to a sink (keff_brain = CLbrain/Vbrain,",
    "keff_csf = CLCSF/VCSF). Only the inavolisib model is packaged here; the",
    "paper's ipatasertib model is deferred (its tabulated transit-absorption",
    "parameters are internally inconsistent -- see the validation vignette)."
  )
  reference <- paste(
    "Balaguer-Lluna L, et al. CNS distribution and preclinical activity of the",
    "PI3K/AKT inhibitors inavolisib and ipatasertib in pediatric-type diffuse",
    "high-grade gliomas. Cancer Chemother Pharmacol. 2026.",
    "doi:10.1007/s00280-026-04950-5"
  )
  vignette <- "BalaguerLluna_2026_inavolisib"
  # Plasma / CSF concentrations are ng/mL; brain is ng/g (assay) and treated as
  # ng/mL with an assumed tissue density of 1 g/mL (Supplementary text,
  # "considering a density of 1 g/mL for the brain tissue"). Dose amounts are in
  # ng so that amount / volume(mL) = ng/mL (apparent volumes V/F in mL).
  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL (plasma, CSF); ng/g (brain)"
  )
  dosing <- "depot"
  population <- list(
    species = "mouse (athymic nude, female)",
    n_subjects = 30L,
    disease_state = "non-tumor-bearing athymic nude mice (CNS-distribution study)",
    dose_range = "single 50 mg/kg oral gavage",
    sex_female_pct = 100,
    age_range = "4 weeks at xenografting",
    notes = paste(
      "Monolix 2024R1 (SAEM). Plasma, brain and CSF sampled at 0.25, 0.5, 1, 2,",
      "6, 12, 18 and 24 h (3 mice per time point). Model fit to pooled plasma,",
      "brain and CSF concentration-time data; parameters are population typical",
      "values from Supplementary Table S4. Bioavailability F was not estimated",
      "so clearances and volumes are apparent (/F)."
    )
  )
  compartmentData <- list(
    depot = list(analyte = "inavolisib", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "inavolisib", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "inavolisib", units = "ng", specimen = "plasma", verified = TRUE),
    gallbladder = list(analyte = "inavolisib", units = "ng", specimen = "bile", verified = TRUE),
    gut = list(analyte = "inavolisib", units = "ng", specimen = "not applicable", verified = TRUE),
    brain = list(analyte = "inavolisib", units = "ng", specimen = "tissue", verified = TRUE),
    csf = list(analyte = "inavolisib", units = "ng", specimen = "CSF", verified = TRUE)
  )
  # `brain` and `gut` are lumped tissue / gut-lumen states that are not in the
  # canonical compartment register (which carries the `brain_<region>` anatomical
  # namespace and the PBPK `gut_lumen`); declared here so checkModelConventions()
  # does not flag them. `gallbladder` and `csf` are canonical.
  paper_specific_compartments <- c("brain", "gut")
  paper_specific_parameters <- c(
    "lkeff_csf",
    "lkempt",
    "ltfirst"
  )

  ini({
    # --- Plasma disposition (Supplementary Table S4, model-building step 1) ---
    lka <- fixed(log(2.31))
    label("Absorption rate constant ka (1/h)") # Table S4 ka = 2.31 1/h (fixed)
    lcl <- log(49.8)
    label("Apparent clearance CL/F (mL/h)") # Table S4 CL/F = 49.8 mL/h (RSE 15.4%)
    lq <- fixed(log(125.6))
    label("Apparent intercompartmental clearance Q/F (mL/h)") # Table S4 Q/F = 125.6 mL/h (fixed)
    lvc <- fixed(log(82.8))
    label("Apparent central volume Vc/F (mL)") # Table S4 Vc/F = 82.8 mL (fixed)
    lvp <- fixed(log(679.3))
    label("Apparent peripheral volume Vp/F (mL)") # Table S4 Vp/F = 679.3 mL (fixed)
    # --- Enterohepatic recirculation (Supplementary Table S4 + Material S1) ---
    lkbile <- log(0.3)
    label("Central-to-gallbladder biliary rate constant kbile (1/h)") # Table S4 kbile = 0.3 1/h (RSE 8.7%)
    lkempt <- log(10.1)
    label("Gallbladder-to-gut emptying rate constant during the window, kempt (1/h)") # Table S4 kemptying = 10.1 1/h (RSE 16.2%)
    ltfirst <- log(18.1)
    label("Gallbladder emptying-window onset time Tfirst (h)") # Table S4 Tfirst = 18.1 h (RSE 11.1%)
    # --- Brain receiver compartment (step 2) ---
    lk_central_brain <- log(0.01)
    label("Plasma-to-brain transfer rate constant kpb (1/h)") # Table S4 kpb = 0.01 1/h (RSE 35.1%)
    lkeff_brain <- log(12.0 / 3.2)
    label("Brain elimination rate constant keff_brain = CLbrain/Vbrain (1/h)") # Table S4 CLbrain 12.0 (RSE 38.0%) / Vbrain 3.2 = 3.75 1/h
    lv_brain <- log(3.2)
    label("Brain volume Vbrain (mL)") # Table S4 Vbrain = 3.2 mL (RSE 25.6%)
    # --- CSF receiver compartment (step 3) ---
    # kpCSF is printed as 2 1/h (fixed) in Table S4, but that value over-predicts
    # CSF ~360x (it gives CSF/plasma AUC 18.2 against the reported 0.05). Encoded
    # here as the reinterpreted 0.0055 1/h that reproduces the reported CSF/plasma
    # AUC ratio 0.05 (= 0.05 * CLCSF 9.1 / Vc 82.8); see the vignette Errata.
    lk_central_csf <- fixed(log(0.0055))
    label("Plasma-to-CSF transfer rate constant kpCSF, reinterpreted per Errata (1/h)") # reinterpreted from Table S4 kpCSF (printed 2, fixed)
    lkeff_csf <- log(9.1 / 0.036)
    label("CSF elimination rate constant keff_csf = CLCSF/VCSF (1/h)") # Table S4 CLCSF 9.1 (RSE 21.5%) / VCSF 0.036 = 252.8 1/h
    lv_csf <- fixed(log(0.036))
    label("CSF volume VCSF (mL)") # Table S4 VCSF = 0.036 mL (fixed, reference mouse value)
    # --- Interindividual variability (Table S4 random effects; CV% via omega^2 = ln(CV^2+1)) ---
    etalcl ~ 0.1206 # Table S4 'IIV_CL' 35.8% CV -> omega^2 = ln(1+0.358^2)
    etaltfirst ~ 0.0511 # Table S4 'IIV_Tfirst' 22.9% CV -> omega^2 = ln(1+0.229^2)
    etalkeff_brain ~ 0.1852 # Table S4 'IIV_CLbrain' 45.1% CV (on CLbrain; Vbrain has no IIV) -> omega^2 = ln(1+0.451^2)
    etalkeff_csf ~ 0.2361 # Table S4 'IIV_CLCSF' 51.6% CV (on CLCSF; VCSF fixed) -> omega^2 = ln(1+0.516^2)
    # --- Residual error (Table S4) ---
    addSd <- 0.36
    label("Additive residual error, plasma (ng/mL)") # Table S4 'RUV_plasma' 0.36 ng/mL
    propSd_Cbrain <- 0.24
    label("Proportional residual error, brain (fraction)") # Table S4 'RUV_brain' 24.0%
    addSd_Ccsf <- fixed(11.7)
    label("Additive residual error, CSF (ng/mL)") # Table S4 'RUV_CSF' 11.7 ng/mL (fixed)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)
    kbile <- exp(lkbile)
    kempt <- exp(lkempt)
    tfirst <- exp(ltfirst + etaltfirst)
    k_central_brain <- exp(lk_central_brain)
    keff_brain <- exp(lkeff_brain + etalkeff_brain)
    v_brain <- exp(lv_brain)
    k_central_csf <- exp(lk_central_csf)
    keff_csf <- exp(lkeff_csf + etalkeff_csf)
    v_csf <- exp(lv_csf)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Gallbladder empties into the gut only during a fixed 4 h window that opens
    # at Tfirst (Supplementary Material S1 Mlxtran: duration = 4; kemptying = kempt
    # for Tfirst < t < Tfirst + 4, else 0). `t` is rxode2's absolute time.
    kempt_gated <- kempt * (t > tfirst) * (t < tfirst + 4)

    # Plasma two-compartment disposition with enterohepatic recirculation:
    # central -> gallbladder (kbile), gallbladder -> gut (gated kempt),
    # gut -> central (ka). Absorption of the oral dose is depot -> central (ka).
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot + ka * gut - kel * central -
      k12 * central + k21 * peripheral1 - kbile * central
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(gallbladder) <- kbile * central - kempt_gated * gallbladder
    d / dt(gut) <- kempt_gated * gallbladder - ka * gut

    # Brain and CSF are one-way receiver compartments driven by the central
    # amount (Supplementary Material S1: ddt_INAV_brain = kpb*INAV_p - kb0*INAV_brain,
    # kb0 = Clbrain/Vbrain; same structure for CSF). They do not deplete central.
    d / dt(brain) <- k_central_brain * central - keff_brain * brain
    d / dt(csf) <- k_central_csf * central - keff_csf * csf

    Cc <- central / vc
    Cbrain <- brain / v_brain
    Ccsf <- csf / v_csf

    Cc ~ add(addSd)
    Cbrain ~ prop(propSd_Cbrain)
    Ccsf ~ add(addSd_Ccsf)
  })
}
