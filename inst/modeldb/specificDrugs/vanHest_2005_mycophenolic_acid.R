vanHest_2005_mycophenolic_acid <- function() {
  description <- "Two-compartment population PK model with time-lagged first-order absorption for mycophenolic acid (MPA, the active moiety of mycophenolate mofetil MMF) in adult renal transplant recipients co-treated with ciclosporin (van Hest 2005). Apparent clearance CL/F carries four covariates (creatinine clearance, serum albumin, ciclosporin daily dose, and sex) and apparent central volume V1/F carries two (creatinine clearance and serum albumin), all as centered power terms except sex, which is a multiplicative factor of 1.11 for MEN: equation 7 prints 1.11^gender with gender = 1 in males, so CL/F = 32.5 L/h is the reference WOMAN's clearance. Doses are milligrams of MMF and f(depot) applies the 0.739 MMF-to-MPA conversion the authors applied before estimation, so CL/F and V/F are referenced to the MPA amount. Log-normal inter-individual variability on Ka, CL/F, V1/F and V2/F, plus inter-occasion variability on Ka, CL/F and V1/F over the paper's nine sampling occasions; the concentration-time data were log-transformed, so the residual error is additive on the natural-log scale. Built from the executable mrgsolve source distributed as S1 File of Maizaud 2025, which re-implements the van Hest 2005 model, and corrected against the primary in the sex direction, the dose conversion, the residual-error scale and the inter-occasion variances, which the re-implementation took from Table II's structural-model column instead of its final-model column (see vignette Errata)."
  reference <- paste(
    "van Hest RM, van Gelder T, Vulto AG, Mathot RAA. Population pharmacokinetics",
    "of mycophenolic acid in renal transplant recipients.",
    "Clin Pharmacokinet. 2005;44(10):1083-1096.",
    "doi:10.2165/00003088-200544100-00006.",
    "Parameter values were first transcribed from the mrgsolve implementation in",
    "S1 File of Maizaud F, Arraki-Zava S, Sayadi H, Fromage Y, Marquet P,",
    "Woillard J-B, Monchaud C. Population pharmacokinetic modeling of missed",
    "mycophenolate mofetil doses: impact on exposure and exploration of",
    "mitigation strategies. PLoS One. 2025;20(8):e0330854.",
    "doi:10.1371/journal.pone.0330854. The primary governs wherever the two",
    "differ; its equations 6 and 7 and Table II are the source of record here.",
    sep = " "
  )
  vignette <- "Maizaud_2025_missed_mycophenolate_doses"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "mycophenolate mofetil (MMF)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = paste(
        "Dose amounts are milligrams of MMF; f(depot) = 0.739 converts them to",
        "the MPA content the authors estimated against, so the state itself",
        "holds MPA-equivalent milligrams."
      )
    ),
    central = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance in raw mL/min (NOT BSA-normalized). Covariate on both",
        "MPA apparent clearance CL/F and apparent central volume V1/F."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at 48 mL/min in both power terms, as van Hest 2005 equations 6",
        "and 7 print them: V1 = 91 * (CLCR/48)^-0.62 * (Alb/30)^-1.13 and",
        "CL = 32.5 * (CLCR/48)^-0.12 * (Alb/30)^-1.07 * (CsA/450)^0.31 *",
        "1.11^gender. Lower renal function raises both apparent clearance and",
        "apparent central volume -- the expected direction for MPA, whose",
        "accumulating MPAG metabolite displaces MPA from albumin in renal",
        "impairment and so increases the free fraction. Creatinine clearance was",
        "computed with the Cockcroft-Gault equation (Covariate Analysis); the",
        "cohort medians were 31, 50 and 60 mL/min on days 3, 28 and 140",
        "(Table I), so the 48 mL/min centering constant is near the day-28",
        "median. The mrgsolve '@covariates' simulation default is 60 mL/min."
      ),
      source_name = "CLCR"
    ),
    ALB = list(
      description = paste(
        "Serum albumin concentration. Covariate on both MPA apparent clearance CL/F",
        "and apparent central volume V1/F."
      ),
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at 30 g/L in both power terms, as van Hest 2005 equations 6",
        "and 7 print them. The source values are already in SI g/L (the canonical unit as of the",
        "2026-06-19 register standardization), so no inline conversion is applied.",
        "Exponents are -1.07 on CL/F and -1.13 on V1/F: MPA is about 97% albumin-bound,",
        "so hypoalbuminaemia raises the free fraction and therefore both the apparent",
        "clearance and the apparent volume of the total-concentration model. The",
        "mrgsolve '@covariates' simulation default is 40 g/L."
      ),
      source_name = "ALB"
    ),
    CONMED_CSA_DOSE = list(
      description = paste(
        "Total daily dose of concomitant ciclosporin (cyclosporine A). Covariate on",
        "MPA apparent clearance CL/F."
      ),
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at 450 mg/day, as van Hest 2005 equation 7 prints it:",
        "(CsA/450)^0.31, the day-28 cohort median (Table I). Ciclosporin inhibits MRP2-mediated",
        "biliary efflux of MPAG and so suppresses enterohepatic recirculation of MPA;",
        "a higher ciclosporin dose therefore raises apparent MPA clearance. All",
        "subjects in the van Hest 2005 cohort received ciclosporin, so the companion",
        "binary CONMED_CSA is 1 throughout and is not carried as a separate covariate",
        "here. The mrgsolve '@covariates' simulation default is 300 mg/day. Setting",
        "CONMED_CSA_DOSE = 0 is NOT meaningful in this model: the power form is",
        "singular at zero and the cohort contains no ciclosporin-free subjects."
      ),
      source_name = "CIC"
    ),
    SEXF = list(
      description = "1 = female, 0 = male. Covariate on MPA apparent clearance CL/F.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "The source column is a MALE indicator: van Hest 2005 equation 4 defines",
        "it as 'the fractional change in clearance in males (in females gender =",
        "0 and in males gender = 1)', equation 7 prints 1.11^gender, and the",
        "Results state that 'males have an 11% higher MPA clearance than",
        "females'. The printed CL/F of 32.5 L/h is therefore the clearance of the",
        "reference WOMAN. To keep the canonical 1 = female orientation while",
        "preserving the published 1.11 verbatim, the factor is applied as",
        "cov_sexf_cl^(1 - SEXF), the construction the register records for",
        "Bajaj_2017_nivolumab.R, Wada_2023_sparsentan.R and",
        "Wang_2019_oral1cmt_covariate.R. The Maizaud 2025 S1 File instead codes",
        "its column as 'Gender : 0 : Gender (0 = male, 1 = female)' and applies",
        "pow(thetaGender, Gender), which gives WOMEN the 11% higher clearance:",
        "the opposite of the primary, and the reason this file does not follow",
        "the S1 form here. The S1 simulation draws sex from rbinom(1000, 1,",
        "0.50), i.e. a 50/50 split; the trial cohort was 52 of 140 female on",
        "day 3 (Table I)."
      ),
      source_name = "gender"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator for inter-occasion variability on Ka, CL/F and V1/F.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "van Hest 2005 reports inter-occasion variability (the paper's kappa terms,",
        "equation 2) on Ka, V1/F and CL/F over NINE occasions: profiles were taken",
        "on days 3, 7, 11, 21, 28, 56, 84, 112 and 140 after transplantation",
        "(Sampling Procedure), with full 12-hour profiles on the first three and a",
        "limited sampling strategy thereafter. All nine are declared here, occasion 1",
        "carrying the estimated variance and occasions 2-9 fixed equal to it per",
        "the NONMEM '$OMEGA BLOCK(1) SAME' convention every shipped IOV model uses,",
        "following the nine-occasion Koopman_2023_factorix.R precedent. Decomposed",
        "inside model() into binary indicators oc1 ... oc9. Records with OCC outside",
        "1-9 carry no IOV, and OCC is required in every event table, also for",
        "zeroRe() runs. For single-occasion simulation pass OCC = 1, which draws one",
        "IOV term per subject per parameter and so reproduces the Maizaud 2025 S1",
        "File behaviour (S1 adds one extra subject-level draw per IOV parameter",
        "inside the same exp(), i.e. it does not vary them by occasion). See",
        "vignette Errata."
      ),
      source_name = "(no column name is printed; see notes)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 140L,
    n_studies = 1L,
    sex_female_pct = 37,
    age_range = "50 y median (range 19-70) on day 3",
    weight_median = "69 kg (range 37-104) on day 3",
    disease_state = "adult renal transplant recipients, >= 18 years old",
    co_medication = "ciclosporin (cyclosporine A) as the concomitant calcineurin inhibitor, plus corticosteroids",
    renal_function = "creatinine clearance (Cockcroft-Gault) median 31 mL/min (range 4-142) on day 3, 50 (7-110) on day 28 and 60 (25-123) on day 140; the covariate terms centre at 48 mL/min",
    dose_range = "450, 950 or 1700 mg MMF BID at start by AUC target group, then titrated to the group's MPA AUC target (16.1, 32.2 or 60.6 mg*h/L); 750-1250 mg MMF BID in the Maizaud 2025 simulations",
    regions = "Netherlands (Erasmus University Medical Center, Rotterdam); 131 of 140 Caucasian on day 3",
    notes = paste(
      "Retrospective analysis of the randomised concentration-controlled trial",
      "described in van Hest 2005 Patients and Methods: 6523 MPA plasma",
      "concentrations from 140 renal transplant recipients, sampled on nine",
      "occasions over 24 weeks, with full 12-hour profiles on the first three",
      "sampling days and a limited sampling strategy thereafter. Demographics",
      "are Table I's day-3 column; 52 of 140 subjects were female, which is the",
      "37% here. The Maizaud 2025 S1 File virtual cohort instead draws sex from",
      "rbinom(1000, 1, 0.50)."
    )
  )

  ini({
    # Structural parameters. Maizaud 2025 S1 File, van Hest '[PARAM] @annotated'
    # block; cross-checked against Maizaud 2025 Table 1 column 'Van Hest et al. [28]'.
    ltlag <- log(0.21); label("Absorption lag time (h)")                          # S1 TVTlag = 0.21; Table 1 'Tlag=0.21 h'
    lka   <- log(4.1);  label("Absorption rate constant (1/h)")                   # S1 TVKA = 4.1; Table 1 'Ka=4.1 h-1'
    lcl   <- log(32.5); label("Apparent clearance of the reference woman (L/h)") # van Hest 2005 eq 7 'CL = 32.5 * ...'; Table II rounds it to 33 L/h. gender = 0 in eq 7 is FEMALE, so this is a woman's CL/F
    lvc   <- log(91);   label("Apparent central volume (L)")                # S1 TVVC = 91; Table 1 'V1/F=91 L'
    lq    <- log(35);   label("Apparent intercompartmental clearance (L/h)") # S1 TVQ = 35; Table 1 'Q/F=35 L/h'
    lvp   <- log(237);  label("Apparent peripheral volume (L)")             # S1 TVVP = 237; Table 1 'V2/F=237 L'

    # Covariate effects. All continuous covariates enter as CENTERED power terms
    # (CRCL/48, ALB/30, CONMED_CSA_DOSE/450); sex enters as a power of the male
    # indicator, which under the canonical 1 = female coding is
    # cov_sexf_cl^(1 - SEXF).
    cov_crcl_cl            <- -0.12; label("Power exponent of creatinine clearance on CL/F (unitless)")   # Table II final model 'CL theta CLCR = -0.12 (30)'
    cov_alb_cl             <- -1.07; label("Power exponent of serum albumin on CL/F (unitless)")          # Table II final model 'CL theta Alb = -1.07 (11)'
    cov_conmed_csa_dose_cl <-  0.31; label("Power exponent of ciclosporin daily dose on CL/F (unitless)") # Table II final model 'CL theta ciclosporin dose = 0.31 (11)'
    cov_sexf_cl            <-  1.11; label("Multiplicative factor on CL/F for men, reference woman (unitless)") # Table II final model 'CL theta gender = 1.11 (4.3)', eq 7's 1.11^gender with gender = 1 in males
    cov_crcl_vc            <- -0.62; label("Power exponent of creatinine clearance on V1/F (unitless)")   # Table II final model 'V1 theta CLCR = -0.62 (16)'
    cov_alb_vc             <- -1.13; label("Power exponent of serum albumin on V1/F (unitless)")          # Table II final model 'V1 theta Alb = -1.13 (23)'

    # IIV. S1 '[OMEGA] @annotated' entries are VARIANCES; Maizaud 2025 Table 1
    # reports the same quantities as SDs (omega). All four cross-check to two
    # decimals: 0.89^2 = 0.792 vs 0.802, 0.30^2 = 0.090 vs 0.091,
    # 0.77^2 = 0.593 vs 0.602, 0.84^2 = 0.706 vs 0.712. The S1 variances are used
    # here because they carry the extra significant figure.
    etalka ~ 0.802 # S1 'ETAKA : 0.802 : IIV on Ka'; Table 1 'omega Ka=0.89'
    etalcl ~ 0.091 # S1 'ETACL : 0.091 : IIV on CL'; Table 1 'omega CL/F=0.30'
    etalvc ~ 0.602 # S1 'ETAVC : 0.602 : IIV on VC'; Table 1 'omega V1/F=0.77'
    etalvp ~ 0.712 # S1 'ETAVP : 0.712 : IIV on VP'; Table 1 'omega V2/F=0.84'

    # IOV (the paper's kappa terms, equation 2, whose random effect has
    # variance pi^2). Table II prints kappa as a CV% for the structural and the
    # final model in separate columns; the FINAL model is the model of record,
    # and it prints kappa ka 116% (11), V1/F 53% (17) and CL/F 20% (11). The
    # paper's CV convention is sqrt(exp(variance) - 1), which reproduces all
    # four of its printed final-model interpatient CVs from the IIV variances
    # above (0.802 -> 110.9% vs 111, 0.602 -> 90.9% vs 91, 0.712 -> 101.9% vs
    # 102, 0.091 -> 30.9% vs 31); a sqrt(variance) reading misses them (89.6,
    # 77.6, 84.4, 30.2). Under the same convention the S1 File's 0.86, 0.384 and
    # 0.084 return 117%, 68% and 30%, which is Table II's STRUCTURAL column
    # (117, 69, 30) and not its final one, so the variances here are derived
    # from the printed final-model percentages instead. See vignette Errata.
    # Occasions 2-9 are fixed equal to occasion 1 per the NONMEM
    # '$OMEGA BLOCK(1) SAME' convention; nine is the paper's own occasion count.
    etaiov_ka_1 ~ log(1 + 1.16^2)        # Table II final model 'kappa ka = 116 (11)'
    etaiov_ka_2 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_3 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_4 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_5 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_6 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_7 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_8 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_ka_9 ~ fixed(log(1 + 1.16^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_1 ~ log(1 + 0.53^2)        # Table II final model 'kappa V1 = 53 (17)'
    etaiov_vc_2 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_3 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_4 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_5 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_6 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_7 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_8 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_vc_9 ~ fixed(log(1 + 0.53^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_1 ~ log(1 + 0.20^2)        # Table II final model 'kappa CL = 20 (11)'
    etaiov_cl_2 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_3 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_4 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_5 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_6 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_7 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_8 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance
    etaiov_cl_9 ~ fixed(log(1 + 0.20^2)) # SAME-equivalent: equal to the occasion-1 IOV variance

    # Residual error. The concentration-time data were log-transformed before
    # estimation, so equation 3 is ln(Cobs) = ln(Cpred) + eps with var(eps) =
    # sigma^2: Table II's "additive error" is additive on the natural-log scale,
    # not in mg/L. This is the ORIGINAL van Hest 2005 estimate, not the
    # deliberately-decreased sigma = 0.001 that Maizaud 2025 substituted for its
    # own simulations (Methods 2.1).
    expSd <- 0.45; label("Log-scale residual error SD (unitless)") # Table II final model 'Additive error (sigma) = 0.45 (2.3)'
  })

  model({
    # Decompose the integer occasion column into binary indicators multiplexing the
    # IOV etas. Pass OCC = 1 for single-occasion simulation.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5 + oc6 * etaiov_ka_6 +
      oc7 * etaiov_ka_7 + oc8 * etaiov_ka_8 + oc9 * etaiov_ka_9
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 +
      oc4 * etaiov_vc_4 + oc5 * etaiov_vc_5 + oc6 * etaiov_vc_6 +
      oc7 * etaiov_vc_7 + oc8 * etaiov_vc_8 + oc9 * etaiov_vc_9
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5 + oc6 * etaiov_cl_6 +
      oc7 * etaiov_cl_7 + oc8 * etaiov_cl_8 + oc9 * etaiov_cl_9

    # Individual parameters. van Hest 2005 equations 6 and 7 give the typical
    # values:
    #   V1 = 91   * (CLCR/48)^-0.62 * (Alb/30)^-1.13
    #   CL = 32.5 * (CLCR/48)^-0.12 * (Alb/30)^-1.07 * (CsA/450)^0.31
    #             * 1.11^gender
    # `gender` is 1 in MALES (equation 4), so 32.5 L/h is the reference woman's
    # CL/F and the factor enters as cov_sexf_cl^(1 - SEXF) under the canonical
    # 1 = female coding. Q and Tlag carry neither IIV nor IOV in this model.
    cl <- exp(lcl + etalcl + iov_cl) *
      (CRCL / 48)^cov_crcl_cl *
      (ALB / 30)^cov_alb_cl *
      (CONMED_CSA_DOSE / 450)^cov_conmed_csa_dose_cl *
      cov_sexf_cl^(1 - SEXF)
    vc <- exp(lvc + etalvc + iov_vc) *
      (CRCL / 48)^cov_crcl_vc *
      (ALB / 30)^cov_alb_vc
    ka   <- exp(lka + etalka + iov_ka)
    q    <- exp(lq)
    vp   <- exp(lvp + etalvp)
    tlag <- exp(ltlag)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ODE system. MMF is dosed into the depot; MPA appears in the central
    # compartment. Doses are milligrams of MMF, and f(depot) is the MMF-to-MPA
    # conversion the authors applied before estimation ("mycophenolate mofetil
    # doses were converted to the equivalent MPA content by multiplying the
    # mycophenolate mofetil dose by 0.739", Pharmacokinetic Analysis), so CL/F
    # and V/F are referenced to the MPA amount. It is a mass conversion, not a
    # bioavailability: 0.739 = MW(MPA) 320.34 / MW(MMF) 433.50.
    mw_ratio <- 0.739

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    f(depot)    <- mw_ratio
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
