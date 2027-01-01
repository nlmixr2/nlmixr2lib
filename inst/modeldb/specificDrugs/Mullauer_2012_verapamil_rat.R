Mullauer_2012_verapamil_rat <- function() {
  description <- paste(
    "Preclinical (rat, female Sprague-Dawley). Population mixed-effects",
    "PK model for (R)-[11C]verapamil in metabolite-corrected plasma and",
    "whole-brain PET tissue in naive control (n = 11) and 48-h post",
    "pilocarpine-induced status epilepticus (n = 10) rats undergoing",
    "paired PET scans before, during, and after intravenous tariquidar",
    "(3 or 15 mg/kg) administration (Mullauer et al. 2012, EJNMMI Res).",
    "Three-compartment plasma disposition (central + 2 peripherals;",
    "estimated in step 1 and held constant during step 2 brain fitting)",
    "is coupled to a two-compartment brain model (brain_csf = central",
    "brain compartment Vbr1 exchanging with plasma via Qin in and Qout",
    "out; brain_deep = slow-equilibrating peripheral brain compartment",
    "Vbr2 set to 2 mL, exchanging with brain_csf via Qbr). Tariquidar",
    "inhibits BBB efflux Qout by a dose-dependent fractional multiplier",
    "(0.161 at 3 mg/kg, 0.135 at 15 mg/kg), attenuated on the second",
    "post-inhibition scan 2 h later by Effscan = 1.33. Pilocarpine-",
    "induced status epilepticus multiplies Vbr1 by 1.84.",
    sep = " "
  )
  reference <- paste(
    "Mullauer J, Kuntner C, Bauer M, Bankstahl JP, Muller M,",
    "Voskuyl RA, Langer O, Syvanen S.",
    "Pharmacokinetic modeling of P-glycoprotein function at the rat",
    "and human blood-brain barriers studied with (R)-[11C]verapamil",
    "positron emission tomography.",
    "EJNMMI Res. 2012;2(3):58. doi:10.1186/2191-219X-2-58.",
    sep = " "
  )
  vignette <- "Mullauer_2012_verapamil"

  paper_specific_residual_sds <- c("propSd_Cbrain")

  units <- list(
    time = "min",
    dosing = "kBq",
    concentration = "kBq/mL"
  )

  compartmentData <- list(
    central = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "plasma", verified = TRUE),
    brain_csf = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "tissue", verified = TRUE),
    brain_deep = list(analyte = "(R)-[11C]verapamil", units = "kBq", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CONMED_TARIQUIDAR = list(
      description = paste(
        "Time-varying indicator for intravenous tariquidar (P-gp inhibitor)",
        "exposure: 0 = before tariquidar administration (0-60 min of the",
        "baseline PET scan); 1 = during and after tariquidar administration",
        "(60-140 min of scan 1 and the 180-240 min post-inhibition scan 2)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pre-tariquidar baseline)",
      notes = paste(
        "Time-varying within animal across the paired-scan protocol",
        "(Figure 1A). Tariquidar (3 or 15 mg/kg) was administered IV over",
        "60 s at t = 60 min after baseline tracer injection. In Equations",
        "5a and 5b, cov = 0 before tariquidar and cov = 1 after tariquidar;",
        "selects the 3 mg/kg multiplier (0.161) when DOSE_HIGH = 0 or the",
        "15 mg/kg multiplier (0.135) when DOSE_HIGH = 1 on Qout."
      ),
      source_name = "Efftariquidar covariate (cov = 0 or 1)"
    ),
    DOSE_HIGH = list(
      description = paste(
        "Binary indicator for the higher tariquidar dose cohort in rats:",
        "0 = 3 mg/kg IV tariquidar (n = 12); 1 = 15 mg/kg IV tariquidar",
        "(n = 9)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3 mg/kg tariquidar dose group)",
      notes = paste(
        "Time-fixed per rat (Table 1). Selects between Equation 5a",
        "(Efftariquidar3 = 0.161 for 3 mg/kg) and Equation 5b",
        "(Efftariquidar15 = 0.135 for 15 mg/kg) whenever",
        "CONMED_TARIQUIDAR = 1; has no effect when CONMED_TARIQUIDAR = 0."
      ),
      source_name = "tariquidar dose group (3 vs 15 mg/kg)"
    ),
    OCC = list(
      description = paste(
        "Integer scan occasion indicator: 1 = baseline PET scan (0-140 min,",
        "spanning pre-tariquidar 0-60 min and during/after tariquidar",
        "60-140 min); 2 = post-inhibition PET scan (180-240 min, started",
        "2 h after tariquidar administration)."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = "1 (baseline scan; scan2 indicator = 0)",
      notes = paste(
        "Time-varying within animal (Figure 1A). Mapped inside model() to",
        "scan2 = (OCC == 2), matching the exponent cov = 0 (baseline scan)",
        "or 1 (post-inhibition scan) on Effscan = 1.33 in Equations 5a and",
        "5b (Table 4 rat WB). Accounts for partial waning of tariquidar",
        "P-gp inhibition between scan 1 and scan 2 due to tariquidar",
        "elimination."
      ),
      source_name = "Effscan covariate (baseline scan = 0, post-inhibition scan = 1)"
    ),
    DIS_POSTSE_PILOCARPINE = list(
      description = paste(
        "Binary indicator for 48-h post pilocarpine-induced status",
        "epilepticus (SE) rat group: 1 = 48-h post pilocarpine-induced SE",
        "(n = 10); 0 = naive control rat (n = 11)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (naive control rat)",
      notes = paste(
        "Time-fixed per animal (Table 1; original preclinical study by",
        "Bankstahl et al. 2011). Multiplicative theta^cov effect on central",
        "brain volume Vbr1 (Equation 6, Table 4 rat WB: EffSE = 1.84,",
        "RSE 11.7%). No significant effect on plasma parameters or BBB",
        "transport clearances Qin and Qout."
      ),
      source_name = "EffSE / rat group (0 = naive control, 1 = 48-h post SE)"
    )
  )

  population <- list(
    species = "rat (female Sprague-Dawley, Harlan Nederland, Horst, Netherlands)",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "Adult female rats (exact age not reported; Bankstahl et al. 2011 cohort)",
    weight_range = "260 +/- 28 g overall (mean +/- SD; naive 3 mg/kg: 260 +/- 5 g, naive 15 mg/kg: 307 +/- 18 g, 48-h post SE 3 mg/kg: 234 +/- 14 g, 48-h post SE 15 mg/kg: 247 +/- 16 g; Table 1)",
    sex_female_pct = 100,
    race_ethnicity = NA,
    disease_state = paste(
      "Four groups: naive control + 3 mg/kg tariquidar (n = 7), naive",
      "control + 15 mg/kg tariquidar (n = 4), 48-h post pilocarpine-SE +",
      "3 mg/kg tariquidar (n = 5), and 48-h post pilocarpine-SE +",
      "15 mg/kg tariquidar (n = 5) (Table 1)."
    ),
    dose_range = paste(
      "Paired IV bolus injections of (R)-[11C]verapamil: baseline scan",
      "91 +/- 22 MBq (91,000 +/- 22,000 kBq) over 24 +/- 11 s; post-",
      "inhibition scan (started 2 h after tariquidar, t = 180 min)",
      "94 +/- 21 MBq (94,000 +/- 21,000 kBq) over 24 +/- 13 s.",
      "Tariquidar 3 or 15 mg/kg IV over 60 s at t = 60 min (Table 1)."
    ),
    regions = "preclinical (in-vivo rat); AIT Austrian Institute of Technology / Medical University of Vienna, Austria & Leiden University, Netherlands",
    notes = paste(
      "Preclinical dataset originally from Bankstahl et al. (2011) [9] and",
      "Kuntner et al. (2010) [10], scanned on a microPET Focus 220 scanner.",
      "Arterial plasma (R)-[11C]verapamil concentrations (mean plasma-to-",
      "blood ratio 1.29 +/- 0.10) were metabolite-corrected before fitting.",
      "Eight brain VOIs were modeled (WB, CS, EC, SHipp, THipp, Th, Cer,",
      "FMC); this file implements the primary whole-brain (WB, all data",
      "0-140 and 180-240 min) fit from Table 3 and Table 4. Model fitted",
      "in NONMEM VI using ADVAN9 and FOCE-I."
    )
  )

  ini({
    # Plasma 3-compartment parameters (Table 3, Rat column).
    # Estimated in Step 1 from metabolite-corrected plasma curves and held
    # constant during Step 2 combined plasma+brain fitting (Figure 2 '*'
    # markers, Results p. 5, and Table 4 footnote).
    lvc  <- fixed(log(38.8));  label("Plasma central volume Vc, from step-1 plasma fit (mL)")                                # Table 3 rat: Vc = 38.8 mL (RSE 7.27%), held constant in step 2 (Figure 2)
    lvp  <- fixed(log(141));   label("Plasma peripheral 1 volume Vp1, from step-1 plasma fit (mL)")                           # Table 3 rat: Vp1 = 141 mL (RSE 17.6%), held constant in step 2 (Figure 2)
    lvp2 <- fixed(log(1580));  label("Plasma peripheral 2 volume Vp2, from step-1 plasma fit (mL)")                           # Table 3 rat: Vp2 = 1580 mL (RSE 17.6%), held constant in step 2 (Figure 2)
    lcl  <- fixed(log(16.4));  label("Plasma systemic clearance CL, from step-1 plasma fit (mL/min)")                         # Table 3 rat: CL = 16.4 mL/min (RSE 10.3%), held constant in step 2 (Figure 2)
    lq   <- fixed(log(29.1));  label("Inter-compartmental clearance central to peripheral1 Q1, from step-1 plasma fit (mL/min)") # Table 3 rat: Q1 = 29.1 mL/min (RSE 7.77%), held constant in step 2 (Figure 2)
    lq2  <- fixed(log(22.3));  label("Inter-compartmental clearance central to peripheral2 Q2, from step-1 plasma fit (mL/min)") # Table 3 rat: Q2 = 22.3 mL/min (RSE 10.0%), held constant in step 2 (Figure 2)

    # Brain 2-compartment parameters (Table 4, Rat WB all-data column).
    # Vbr2 was set to 2 mL (total volume of a rat brain, ref [38]).
    lv_brain_csf <- log(0.132);       label("Central brain compartment (brain_csf) volume Vbr1 (mL)")                                # Table 4 rat WB: Vbr1 = 0.132 mL (RSE 11.3%)
    lv_brain_deep <- fixed(log(2));    label("Peripheral brain compartment (brain_deep) volume Vbr2, total rat brain volume (mL)")    # Table 4 rat WB & Results: Vbr2 = 2 mL (total rat brain volume, ref [38])
    lcl_brain_influx  <- log(5.62);        label("BBB influx clearance central to brain_csf Qin (mL/min)")                                # Table 4 rat WB: Qin = 5.62 mL/min (RSE 12.5%)
    lcl_brain_efflux <- log(3.60);        label("BBB efflux clearance brain_csf to central Qout (mL/min)")                               # Table 4 rat WB: Qout = 3.60 mL/min (RSE 12.5%)
    lq_brain_csf_deep  <- log(0.115);       label("Inter-compartmental brain clearance brain_csf to brain_deep Qbr (mL/min)")              # Table 4 rat WB: Qbr = 0.115 mL/min (RSE 3.05%)

    # Covariate effects (Table 4, Rat WB column; multiplicative theta^cov
    # form in Equations 5a, 5b, and 6 stored on the log scale).
    cov_dis_postse_pilocarpine_v_brain_csf <- log(1.84)
    label("Log fractional change in Vbr1 for 48-h post pilocarpine-SE rats; theta = 1.84 (unitless)")                         # Table 4 rat WB & Eq. 6: EffSE = 1.84 (RSE 11.7%)
    cov_conmed_tariquidar_cl_brain_efflux <- log(0.161)
    label("Log fractional change in Qout with 3 mg/kg tariquidar; theta = 0.161 (unitless)")                                  # Table 4 rat WB & Eq. 5a: Efftariquidar (3 mg/kg) = 0.161 (RSE 4.16%)
    cov_dose_high_cl_brain_efflux <- log(0.135)
    label("Log fractional change in Qout with 15 mg/kg tariquidar; theta = 0.135 (unitless)")                                 # Table 4 rat WB & Eq. 5b: Efftariquidar (15 mg/kg) = 0.135 (RSE 6.94%)
    cov_occ_cl_brain_efflux <- log(1.33)
    label("Log fractional change in tariquidar-inhibited Qout on post-inhibition scan 2; theta = 1.33 (unitless)")            # Table 4 rat WB & Eq. 5a/5b: Effscan = 1.33 (RSE 5.67%)

    # Inter-animal variability (Table 3, Rat plasma column).
    # Vc, CL, and Q2 share identical variance 0.162 (RSE 52.3%); Vp1 and Q1
    # share identical variance 0.169 (RSE 23.3%). Encoded as two shared etas
    # following the Syvanen_2011_verapamil_rat precedent.
    etalcl ~ 0.162  # Table 3 rat plasma: shared IIV variance = 0.162 (RSE 52.3%) for Vc, CL, and Q2
    etalvp ~ 0.169  # Table 3 rat plasma: shared IIV variance = 0.169 (RSE 23.3%) for Vp1 and Q1

    # Residual error (proportional error models; Table 3 plasma & Table 4 WB brain)
    propSd        <- 0.482
    label("Proportional residual SD on metabolite-corrected plasma concentration Cc (fraction)")                              # Table 3 rat: residual error plasma = 0.482 (RSE 6.93%)
    propSd_Cbrain <- 0.382
    label("Proportional residual SD on whole-brain concentration Cbrain (fraction)")                                          # Table 4 rat WB: residual error brain = 0.382 (RSE 4.61%)
  })

  model({
    # 1. Derived covariate indicators (Equations 5a, 5b, and 6)
    scan2 <- (OCC == 2)
    tar3  <- CONMED_TARIQUIDAR * (1 - DOSE_HIGH)
    tar15 <- CONMED_TARIQUIDAR * DOSE_HIGH

    # 2. Individual PK parameters (Equation 1, 5a, 5b, 6)
    # Shared plasma etas: etalcl on Vc, CL, Q2; etalvp on Vp1, Q1
    vc   <- exp(lvc  + etalcl)
    vp   <- exp(lvp  + etalvp)
    vp2  <- exp(lvp2)
    cl   <- exp(lcl  + etalcl)
    q    <- exp(lq   + etalvp)
    q2   <- exp(lq2  + etalcl)

    v_brain_csf <- exp(lv_brain_csf + cov_dis_postse_pilocarpine_v_brain_csf * DIS_POSTSE_PILOCARPINE)
    v_brain_deep <- exp(lv_brain_deep)
    cl_brain_influx  <- exp(lcl_brain_influx)
    cl_brain_efflux <- exp(lcl_brain_efflux +
                cov_conmed_tariquidar_cl_brain_efflux * tar3 +
                cov_dose_high_cl_brain_efflux * tar15 +
                cov_occ_cl_brain_efflux * CONMED_TARIQUIDAR * scan2)
    qbr  <- exp(lq_brain_csf_deep)

    # 3. Concentrations driving ODE mass-transfer fluxes (kBq/mL)
    cpl  <- central    / vc
    cbr1 <- brain_csf  / v_brain_csf
    cbr2 <- brain_deep / v_brain_deep

    # 4. ODE system (Figure 2, Equations 3 and 4; amounts in kBq, time in min)
    d/dt(central)     <- -cl   * cpl -
                          q    * (cpl - peripheral1 / vp) -
                          q2   * (cpl - peripheral2 / vp2) -
                          cl_brain_influx  * cpl +
                          cl_brain_efflux * cbr1
    d/dt(peripheral1) <-  q    * (cpl - peripheral1 / vp)
    d/dt(peripheral2) <-  q2   * (cpl - peripheral2 / vp2)
    d/dt(brain_csf)   <-  cl_brain_influx  * cpl -
                          cl_brain_efflux * cbr1 -
                          qbr  * (cbr1 - cbr2)
    d/dt(brain_deep)  <-  qbr  * (cbr1 - cbr2)

    # 5. Observations and proportional residual error
    Cc     <- cpl
    Cbrain <- (brain_csf + brain_deep) / (v_brain_csf + v_brain_deep)

    Cc     ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
