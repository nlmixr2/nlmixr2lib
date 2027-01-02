vandenHeuvel_2026_oxaliplatin <- function() {
  description <- "Two-compartment population PK model for unbound (plasma ultrafiltrate) and total plasma oxaliplatin after intravenous infusion and after intraperitoneal administration by electrostatic pressurized intraperitoneal aerosol chemotherapy (ePIPAC-OX) in adults with unresectable colorectal or appendiceal peritoneal metastases (van den Heuvel 2026, CRC-PIPAC-II). The disposition model carries the UNBOUND concentration Cu = central / V2 with linear clearance; the intraperitoneal dose is absorbed first-order (ka fixed) from a depot with absolute bioavailability F = 0.477. Total plasma oxaliplatin is Cc = Cu + Bmax * Cu / (Kd + Cu), a saturable binding term whose capacity Bmax rises linearly with serum albumin. Correlated IIV on CL and V2, and IIV on ka, F and Bmax; combined additive + proportional residual error on each endpoint."
  reference <- "van den Heuvel TBM, Rauwerdink P, Hulshof E, van de Vlasakker VCJ, Moes DJAR, Pluimakers G, Rovers KPB, Creemers GJ, Burger PJWA, Nienhuijs SW, Wiezer RJ, Lurvink RJ, Boerma D, De Hingh IHJT, Deenen MJ. Absolute Bioavailability of Oxaliplatin After Intraperitoneal Administration by Electrostatic Pressurized Intraperitoneal Aerosol Chemotherapy (ePIPAC): Systemic Pharmacokinetics of the CRC-PIPAC-II Trial. Ann Surg Oncol. 2026. doi:10.1245/s10434-025-18874-6. PMID 41580538; PMCID PMC12982276. Parameter estimates from Table 5; model structure, fixed constants and residual-error variances from the NONMEM 'Final model code' printed in the Appendix."
  vignette <- "vandenHeuvel_2026_oxaliplatin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The intraperitoneal (ePIPAC) dose goes into `depot`; the intravenous
  # 2-h infusion goes into `central`.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "oxaliplatin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Peritoneal cavity after ePIPAC-OX (NONMEM ADVAN4 compartment 1). Absorbed into central at ka with bioavailability F1 = fdepot; F applies only to this route (the intravenous dose enters central with F = 1, the Appendix code's AID = 1 branch)."
    ),
    central = list(
      analyte = "oxaliplatin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "ADVAN4 compartment 2 with S2 = V2. Dividing by V2 gives the UNBOUND (ultrafiltrate) concentration: the Appendix code sets CU = F, adds the saturable bound concentration to it to form CTOT, and uses CU as the prediction for FREE = 1 records and CTOT for FREE = 0 records."
    ),
    peripheral1 = list(
      analyte = "oxaliplatin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "ADVAN4 compartment 3 (V3), the slowly equilibrating peripheral compartment."
    )
  )

  covariateData <- list(
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the Appendix code as the LINEAR centred term ALBBMAX = 1 + 0.0798 * (ALB - 29) multiplying Bmax, i.e. Bmax rises 8% per g/L above 29 g/L. The paper prints neither the albumin units nor the cohort albumin values. g/L (the Dutch clinical unit) is the only reading that gives a positive, physiological multiplier: in g/dL the multiplier would be negative (about -1 at 4 g/dL), and in umol/L it would be about 45. The paper's own individual fit for patient 9 (Figures 2 and 3) shows a total-minus-unbound gap of about 2 mg/L at the infusion peak, which corresponds to a multiplier of about 2, i.e. albumin of about 42 g/L. The centring value 29 g/L is printed in the code; whether it was the cohort median is not stated. The paper's Figure 4 simulation (albumin not stated) is reproduced with about 24 g/L, a value back-solved by the maintainers (see the vignette).",
      source_name = "ALB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18,
    n_studies = 1,
    age_range = "42-70 years",
    age_median = "54 years",
    weight_range = "not reported",
    sex_female_pct = 56,
    race_ethnicity = "Not reported (Dutch cohort)",
    disease_state = "Chemotherapy-naive adults (WHO performance 0-1) with unresectable peritoneal metastases of colorectal or appendiceal adenocarcinoma, median Peritoneal Cancer Index 34 (range 24-39); no renal or hepatic disease. Primary tumour in the appendix (44%), ascending colon (44%) or descending colon (11%).",
    dose_range = "Intravenous oxaliplatin as a 2-h infusion, 130 mg/m^2 (CAPOX-bevacizumab, 15 patients) or 85 mg/m^2 (FOLFOX-bevacizumab, 3 patients); individual doses 150-325 mg. Intraperitoneal oxaliplatin 92 mg/m^2 by ePIPAC (145-185 mg) 1-4 weeks after the intravenous cycle.",
    regions = "The Netherlands (two tertiary referral centres; CRC-PIPAC-II phase 2 trial, February 2020 - August 2021)",
    notes = "18 of the 20 CRC-PIPAC-II patients (one received FOLFIRI, one had no evaluable ePIPAC sampling). Each patient was sampled after the first intravenous oxaliplatin cycle (0, 0.5, 1, 2 h plus 48 h or 2-3 weeks) and after the first ePIPAC-OX (0, 0.5, 1, 2 h, plus 16 h and 1 week if still admitted), in plasma (total) and plasma ultrafiltrate (unbound), by graphite-furnace atomic absorption spectrometry. Demographics in Tables 1 and 3; per-patient doses, AUCs, clearances and bioavailabilities in Table 2. The Discussion states that data from the earlier CRC-PIPAC (I) trial were combined with these data; ka, Bmax and Kd were fixed to that earlier model (Lurvink 2020, doi:10.1245/s10434-020-08743-9). Fitted in NONMEM 7.4.4 with FOCE-I."
  )

  ini({
    # Structural disposition (Table 5, 'Mean value'; the parameters
    # refer to the UNBOUND concentration, see compartmentData$central)
    lcl <- log(1.44); label("Clearance CL of unbound oxaliplatin (L/h)") # Table 5 CL = 1.44 L/hour (RSE 6.7%); Appendix code THETA(1) = 1.43
    lvc <- log(31.1); label("Central volume of distribution V2 (L)") # Appendix code THETA(2) = 31.1; Table 5 V2 = 31 L (RSE 12.1%)
    lq <- log(20.4); label("Intercompartmental clearance Q (L/h)") # Table 5 Q = 20.4 L/hour (RSE 11.2%; printed '20,4.'); Appendix code THETA(4) = 20.4
    lvp <- log(150); label("Peripheral volume of distribution V3 (L)") # Table 5 V3 = 150 L (RSE 9.2%); Appendix code THETA(5) = 150

    # Intraperitoneal (ePIPAC) absorption
    lka <- fixed(log(1.93)); label("Absorption rate constant ka from the peritoneal cavity (1/h)") # Table 5 Ka = 1.93 /hour 'Fixed' (to the earlier CRC-PIPAC model); Appendix code THETA(3) = 1.93
    lfdepot <- log(0.477); label("Absolute bioavailability F of the ePIPAC dose (fraction)") # Table 5 F = 0.477 (RSE 9.9%); Appendix code THETA(6) = 0.477

    # Saturable plasma protein binding (Appendix $ERROR block)
    lbmax_pb <- fixed(log(0.95)); label("Maximum binding capacity Bmax at ALB = 29 g/L (mg/L)") # Table 5 Bmax = 0.95 'Fixed' (labelled umol/L); Appendix code THETA(7) = 0.95, used without unit conversion
    lkd_pb <- fixed(log(0.0663)); label("Binding dissociation constant Kd (mg/L)") # Appendix code THETA(9) = 0.0663 FIX; Table 5 prints Kd = 0.0633 'Fixed' (labelled umol/L)
    cov_alb_bmax_pb <- 0.0798; label("Linear effect of serum albumin on Bmax, centred on 29 g/L (L/g)") # Table 5 AlbBmax = 0.0798 (RSE 10.7%); Appendix code ALBBMAX = 1 + THETA(8) * (ALB - 29)

    # IIV (Appendix $OMEGA; Table 5 'CV%' = sqrt(omega) * 100)
    etalcl + etalvc ~ c(0.017, 0.0693, 0.283) # Appendix $OMEGA BLOCK(2) 0.017 / 0.0693 0.283; Table 5 CL 13%, V2 53.2%, correlation printed as 101.1%
    etalka ~ 1.32 # Appendix $OMEGA 1.32 (IIV KA); Table 5 Ka 114.9% (RSE 19%)
    etalfdepot ~ 0.0711 # Appendix $OMEGA 0.0711 (IIV F); Table 5 F 26.7% (RSE 29%)
    etalbmax_pb ~ 0.0304 # Appendix $OMEGA 0.0304 (IIV Bmax); Table 5 Bmax 17.5% (RSE 20%)

    # Residual error (Appendix $SIGMA variances; SD = sqrt(variance))
    propSd <- 0.2383; label("Proportional residual error on total oxaliplatin Cc (fraction)") # Appendix $SIGMA 0.0568 'PROP ERR BOUND' -> sqrt = 0.2383; Table 5 'Bound Proportional' 23.8%
    addSd <- 0.1830; label("Additive residual error on total oxaliplatin Cc (mg/L)") # Appendix $SIGMA 0.0335 'ADD ERR BOUND' -> sqrt = 0.1830; Table 5 'Bound Additive' 0.2 ug/mL
    propSd_Cc_unbound <- 0.1735; label("Proportional residual error on unbound oxaliplatin Cu (fraction)") # Appendix $SIGMA 0.0301 'PROP ERR UNBOUND' -> sqrt = 0.1735; Table 5 'Unbound Proportional' 17.3%
    addSd_Cc_unbound <- 0.1273; label("Additive residual error on unbound oxaliplatin Cu (mg/L)") # Appendix $SIGMA 0.0162 'ADD ERR UNBOUND' -> sqrt = 0.1273; Table 5 'Unbound Additive' 0.1 ug/mL
  })

  model({
    # Individual parameters (Appendix $PK; exponential IIV throughout,
    # including on F)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)

    # Saturable binding capacity with the linear albumin term
    # (Appendix $ERROR: BMAX * ALBBMAX, ALBBMAX = 1 + THETA(8) * (ALB - 29))
    bmax_pb <- exp(lbmax_pb + etalbmax_pb) * (1 + cov_alb_bmax_pb * (ALB - 29))
    kd_pb <- exp(lkd_pb)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Cu: unbound (ultrafiltrate) concentration, CU = F in the code.
    # Cc: total plasma concentration, CTOT = CU + CBOUND.
    Cc_unbound <- central / vc
    Cc_bound <- bmax_pb * Cc_unbound / (kd_pb + Cc_unbound)
    Cc <- Cc_unbound + Cc_bound

    Cc ~ add(addSd) + prop(propSd)
    Cc_unbound ~ add(addSd_Cc_unbound) + prop(propSd_Cc_unbound)
  })
}
