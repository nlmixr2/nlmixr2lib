Duvnjak_2026_vedolizumab <- function() {
  description <- paste(
    "Integrated sequential albumin-trend and two-compartment population PK model",
    "for intravenous vedolizumab with parallel linear and Michaelis-Menten",
    "elimination in pregnant patients with inflammatory bowel disease (Crohn's",
    "disease or ulcerative colitis), extending Rosario 2015 with individual",
    "gestational albumin trajectory effects on CL and Vc and a third-trimester",
    "gestational-age effect on CL (Duvnjak 2026)."
  )
  reference <- paste(
    "Duvnjak Z, Michelet R, Steenholdt C, Widigson ESK, Skejo C, Abrantes JA,",
    "Huisinga W, Julsgaard M, Kloft C. Physiologically Motivated Sequential",
    "Population Modeling of Albumin Trends and Vedolizumab Pharmacokinetics for",
    "Pregnancy Dosing Regimen Optimization. Clin Pharmacol Ther.",
    "2026;119(2):457-469. doi:10.1002/cpt.70145 (PMID 41392610; PMCID PMC12816427).",
    "NONMEM model code: https://github.com/Kloft-Lab/Duvnjak-et-al.-2025-model-code.",
    "Non-pregnant reference PK backbone adapted from Rosario et al. (2015)",
    "Aliment Pharmacol Ther 42(2):188-202; see modellib('Rosario_2015_vedolizumab')."
  )
  vignette <- "Duvnjak_2026_vedolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  # Empirical quadratic polynomial coefficients of the Step-1 gestational serum
  # albumin trend submodel (alb_preg.mod; Table 2). Specific to this paper's
  # polynomial albumin-trajectory formulation rather than general PK stems.
  paper_specific_parameters <- c("alb_fa_quad", "alb_fa_lin", "alb_base")

  compartmentData <- list(
    central = list(analyte = "vedolizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vedolizumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    EGA = list(
      description = "Maternal estimated gestational age (time from last menstrual period)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying maternal gestational age in weeks. Fertilization age is",
        "derived as FA = EGA - 2 (Methods; vdz_preg.mod). For FA < 0.02 weeks",
        "(including non-pregnant anchor EGA = 0 and up to conception at EGA = 2),",
        "predicted albumin equals pre-pregnancy baseline and pregnancy effects",
        "collapse to 1. Third-trimester gestational-age effect on CL switches on",
        "at EGA >= 28 weeks as exp((EGA / 28) * cov_ega_cl). Study PK samples",
        "spanned EGA 7-42 weeks."
      ),
      source_name = "GA"
    ),
    WT_BASE = list(
      description = "Pre-pregnancy baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline (pre-pregnancy) body weight; pregnancy weight",
        "gain is excluded from PK scaling in favor of baseline weight per Methods",
        "and vdz_preg.mod ('BWT'). Reference 70 kg (Table S1; Rosario 2015)."
      ),
      source_name = "BWT"
    ),
    SCORE_CALPRO = list(
      description = "Pre-pregnancy baseline fecal calprotectin",
      units = "mg/kg stool",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline fecal calprotectin ('BFCAL' in vdz_preg.mod).",
        "Power-form effect on CL: (SCORE_CALPRO / 700)^0.0310, fixed from",
        "Rosario 2015 (Table 2; Table S1)."
      ),
      source_name = "BFCAL"
    ),
    SCORE_CDAI = list(
      description = "Pre-pregnancy baseline Crohn's Disease Activity Index (CD patients only)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline CDAI score. Power-form effect on CL for CD",
        "patients only: (SCORE_CDAI / 300)^(-0.0515 * IBD_CD), fixed from",
        "Rosario 2015 (Table 2; Table S1; vdz_preg.mod). Gated by IBD_CD so the",
        "factor is 1 for UC patients."
      ),
      source_name = "CDAI"
    ),
    SCORE_PMAYO = list(
      description = "Pre-pregnancy baseline partial Mayo score (UC patients only)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline partial Mayo score (0-9). Power-form effect on",
        "CL for UC patients only: (SCORE_PMAYO / 6)^(0.0408 * (1 - IBD_CD)),",
        "fixed from Rosario 2015 (Table 2; Table S1; vdz_preg.mod). Gated by",
        "(1 - IBD_CD) so the factor is 1 for CD patients."
      ),
      source_name = "MAY"
    ),
    AGE = list(
      description = "Maternal age at conception (baseline)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline age. Power-form effect on CL:",
        "(AGE / 40)^(-0.0346), fixed from Rosario 2015 (Table 2; Table S1)."
      ),
      source_name = "AGE"
    ),
    IBD_CD = list(
      description = "IBD diagnosis indicator (Crohn's disease vs ulcerative colitis)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ulcerative colitis)",
      notes = paste(
        "1 = Crohn's disease (CD), 0 = ulcerative colitis (UC). Derived as",
        "IBD_CD = 1 - UC from vdz_preg.mod ('UC' column), matching the CD flag",
        "used in vdz_preg.mod (THETA(21)^CD) and Table 2 ('CDVC = 1.01').",
        "Switches typical CL between UC (0.159 L/day) and CD (0.155 L/day),",
        "gates SCORE_PMAYO (UC) vs SCORE_CDAI (CD), and scales Vc by 1.01^IBD_CD."
      ),
      source_name = "UC"
    ),
    PRIOR_TNF = list(
      description = "Prior anti-TNF-alpha antagonist therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior anti-TNF-alpha therapy)",
      notes = paste(
        "Multiplicative effect on CL: 1.04^PRIOR_TNF, fixed from Rosario 2015",
        "(Table 2; vdz_preg.mod). All 39 patients (100%) in Duvnjak 2026 had",
        "prior anti-TNF-alpha exposure."
      ),
      source_name = "TNF"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = paste(
        "Multiplicative effect on CL: 1.12^ADA_POS, fixed from Rosario 2015",
        "(Table 2; vdz_preg.mod). All 12 tested low-trough samples in Duvnjak",
        "2026 were ADA-negative (0% positive)."
      ),
      source_name = "ADA"
    ),
    CONMED_AZA = list(
      description = "Concomitant azathioprine use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant azathioprine)",
      notes = "Multiplicative effect on CL: 0.998^CONMED_AZA, fixed from Rosario 2015 (Table 2; vdz_preg.mod).",
      source_name = "AZA"
    ),
    CONMED_MP = list(
      description = "Concomitant 6-mercaptopurine use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant 6-mercaptopurine)",
      notes = "Multiplicative effect on CL: 1.04^CONMED_MP, fixed from Rosario 2015 (Table 2; vdz_preg.mod).",
      source_name = "MP"
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant methotrexate)",
      notes = "Multiplicative effect on CL: 0.983^CONMED_MTX, fixed from Rosario 2015 (Table 2; vdz_preg.mod).",
      source_name = "MTX"
    ),
    CONMED_AMINO = list(
      description = "Concomitant aminosalicylate use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant aminosalicylate)",
      notes = "Multiplicative effect on CL: 1.02^CONMED_AMINO, fixed from Rosario 2015 (Table 2; vdz_preg.mod).",
      source_name = "AMINO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "22.0-42.0 years",
    age_median = "30.0 years",
    weight_range = "48.0-113 kg",
    weight_median = "69.0 kg",
    sex_female_pct = 100,
    disease_state = paste(
      "Pregnant patients with inflammatory bowel disease (56.4% Crohn's disease,",
      "43.6% ulcerative colitis); 89.7% on maintenance vedolizumab at enrollment",
      "and 10.3% initiated during pregnancy; 78% of those treated >6 months prior",
      "to conception were in remission"
    ),
    dose_range = paste(
      "300 mg IV 30-min infusion every 8 weeks (69.2%), every 6 weeks (12.8%),",
      "or every 4 weeks (17.9%)"
    ),
    gestational_age_range = "7-42 weeks across 138 vedolizumab Cmin samples (median 4, range 2-5 per patient)",
    albumin_range = "28.0-50.0 g/L at baseline (median 41.0 g/L; 167 total baseline and pregnancy albumin observations)",
    fecal_calprotectin_range = "21.0-2870 mg/kg at baseline (median 187 mg/kg)",
    prior_tnf_pct = 100,
    ada_positive_pct = 0,
    regions = "Denmark (multicenter prospective observational cohort; Aarhus University Hospital and Odense University Hospital)",
    notes = paste(
      "Baseline demographics from Duvnjak 2026 Table 1 and Methods ('Clinical study",
      "data'). Baseline CDAI (~100) and partial Mayo (~1) scores were not formally",
      "assessed and were approximated by a gastroenterologist (Table 1 footnote b).",
      "Baseline PK structural parameters (except Vc) and baseline covariate effects",
      "were fixed from Rosario 2015 (N = 2554 IBD patients and healthy volunteers)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Step 1: Albumin-trend quadratic polynomial model (Duvnjak 2026 Table 2;
    # alb_preg.mod). Output `alb` is in g/L; fertilization age FA = EGA - 2 wk.
    # ------------------------------------------------------------------
    alb_fa_quad <- 0.0059; label("Quadratic fertilization-age coefficient of maternal serum albumin (g/L/week^2)")  # Table 2, row 'A Quadratic coefficient' = 0.0059 (RSE 23%)
    alb_fa_lin  <- -0.511; label("Linear fertilization-age coefficient of maternal serum albumin (g/L/week)")      # Table 2, row 'B Linear coefficient' = -0.511 (RSE 9%)
    alb_base    <- 40.7;   label("Pre-pregnancy baseline maternal serum albumin intercept (g/L)")                  # Table 2, row 'C Y-intercept (baseline albumin)' = 40.7 (RSE 2%)

    # Normal (additive) IIV on B and C (Table 2 footnote b; alb_preg.mod):
    # variance = SD^2 (IIV_B SD = 0.0860 -> var 0.007396; IIV_C SD = 3.69 -> var 13.6161).
    etaalb_fa_lin ~ 0.0860^2  # Table 2, row 'IIV_B' SD = 0.0860 (RSE 44%, normal distribution)
    etaalb_base   ~ 3.69^2    # Table 2, row 'IIV_C' SD = 3.69 (RSE 29%, normal distribution)

    # Additive residual error on serum albumin (Table 2; alb_preg.mod)
    addSd_alb <- 2.06; label("Additive residual error on maternal serum albumin (g/L)")  # Table 2, row 'RUV_ADD' (albumin) SD = 2.06 g/L (RSE 15%)

    # ------------------------------------------------------------------
    # Step 2: Vedolizumab pregnancy PK model (Duvnjak 2026 Table 2; vdz_preg.mod).
    # Non-pregnant backbone parameters fixed from Rosario 2015 except Vc (estimated).
    # ------------------------------------------------------------------
    lcl    <- fixed(log(0.159)); label("Reference ulcerative colitis linear clearance from Rosario 2015 (L/day)")  # Table 2, row 'CL Reference UC clearance' = 0.159 (fixed)
    lcl_cd <- fixed(log(0.155)); label("Reference Crohn's disease linear clearance from Rosario 2015 (L/day)")     # Table 2, row 'CL Reference CD clearance' = 0.155 (fixed)
    lvc    <- log(4.33);         label("Pre-pregnancy central volume of distribution for reference UC patient (L)") # Table 2, row 'Vc Central volume of distribution' = 4.33 (RSE 8.0%)
    lvp    <- fixed(log(1.65));  label("Peripheral volume of distribution for 70 kg from Rosario 2015 (L)")         # Table 2, row 'Vp Peripheral volume of distribution' = 1.65 (fixed)
    lq     <- fixed(log(0.12));  label("Intercompartmental clearance for 70 kg from Rosario 2015 (L/day)")          # Table 2, row 'Q Intercompartmental clearance' = 0.12 (fixed)
    lvmax  <- fixed(log(0.265)); label("Maximum nonlinear elimination rate for 70 kg from Rosario 2015 (mg/day)")   # Table 2, row 'Vmax Maximum elimination rate' = 0.265 (fixed)
    lkm    <- fixed(log(0.964)); label("Michaelis-Menten constant from Rosario 2015 (mg/L)")                        # Table 2, row 'Km Concentration at half-maximum elimination rate' = 0.964 (fixed)

    # Pregnancy covariate effects (estimated; Table 2 and vdz_preg.mod)
    cov_dalb_cl <- -1.44; label("Linear slope of fractional maternal albumin change on CL (unitless)")   # Table 2, row 'DALBCL' = -1.44 (RSE 22%)
    cov_dalb_vc <- -1.96; label("Linear slope of fractional maternal albumin change on Vc (unitless)")   # Table 2, row 'DALBVC' = -1.96 (RSE 35%)
    cov_ega_cl  <- 0.151; label("Exponential third-trimester gestational-age effect on CL (unitless)")   # Table 2, row 'T3GACL' = 0.151 (RSE 27%), applied for EGA >= 28 wk as exp((EGA/28)*cov_ega_cl)

    # Baseline continuous covariate effects (from Rosario 2015; Table 2)
    cov_wt_cl     <- fixed(0.362);   label("Baseline body-weight exponent on CL from Rosario 2015 (unitless)")        # Table 2, row 'WTCL' = 0.362 (fixed)
    cov_alb_cl    <- fixed(-1.18);   label("Baseline albumin exponent on CL from Rosario 2015 (unitless)")            # Table 2, row 'ALBCL' = -1.18 (fixed)
    cov_calpro_cl <- fixed(0.0310);  label("Baseline fecal calprotectin exponent on CL from Rosario 2015 (unitless)") # Table 2, row 'FCALCL' = 0.0310 (fixed)
    cov_cdai_cl   <- fixed(-0.0515); label("Baseline CDAI score exponent on CL for CD from Rosario 2015 (unitless)")  # Table 2, row 'CDAICL' = -0.0515 (fixed)
    cov_pmayo_cl  <- fixed(0.0408);  label("Baseline partial Mayo exponent on CL for UC from Rosario 2015 (unitless)") # Table 2, row 'MAYCL' = 0.0408 (fixed)
    cov_age_cl    <- fixed(-0.0346); label("Baseline age exponent on CL from Rosario 2015 (unitless)")                # Table 2, row 'AGECL' = -0.0346 (fixed)
    cov_wt_vc     <- fixed(0.467);   label("Baseline body-weight exponent on Vc from Rosario 2015 (unitless)")        # Table 2, row 'WTVC' = 0.467 (fixed)
    cov_wt_vp     <- fixed(1);       label("Allometric body-weight exponent on Vp from Rosario 2015 (unitless)")      # Table 2, row 'WTVP' = 1 (fixed)
    cov_wt_vmax   <- fixed(0.75);    label("Allometric body-weight exponent on Vmax from Rosario 2015 (unitless)")    # Table 2, row 'WTVMAX' = 0.75 (fixed)
    cov_wt_q      <- fixed(0.75);    label("Allometric body-weight exponent on Q from Rosario 2015 (unitless)")       # Table 2, row 'WTQ' = 0.75 (fixed)

    # Baseline categorical covariate multipliers (from Rosario 2015; Table 2)
    cov_priortnf_cl     <- fixed(1.04);  label("Prior anti-TNF-alpha multiplier on CL from Rosario 2015 (unitless)")   # Table 2, row 'TNFCL' = 1.04 (fixed)
    cov_ada_cl          <- fixed(1.12);  label("ADA-positive multiplier on CL from Rosario 2015 (unitless)")           # Table 2, row 'ADACL' = 1.12 (fixed)
    cov_conmed_aza_cl   <- fixed(0.998); label("Azathioprine multiplier on CL from Rosario 2015 (unitless)")           # Table 2, row 'AZACL' = 0.998 (fixed)
    cov_conmed_mp_cl    <- fixed(1.04);  label("6-mercaptopurine multiplier on CL from Rosario 2015 (unitless)")       # Table 2, row 'MPCL' = 1.04 (fixed)
    cov_conmed_mtx_cl   <- fixed(0.983); label("Methotrexate multiplier on CL from Rosario 2015 (unitless)")           # Table 2, row 'MTXCL' = 0.983 (fixed)
    cov_conmed_amino_cl <- fixed(1.02);  label("Aminosalicylate multiplier on CL from Rosario 2015 (unitless)")        # Table 2, row 'AMINOCL' = 1.02 (fixed)
    cov_ibd_cd_vc       <- fixed(1.01);  label("Crohn's disease vs UC multiplier on Vc from Rosario 2015 (unitless)")  # Table 2, row 'CDVC' = 1.01 (fixed)

    # Vedolizumab IIV on CL (log-normal; Table 2 IIV_CL = 19.0% CV -> omega^2 = log(1 + 0.19^2))
    etalcl ~ log(1 + 0.19^2)  # Table 2, row 'IIV_CL' = 19.0% CV (RSE 23%, log-normal distribution)

    # Vedolizumab combined proportional + additive residual error (Table 2; vdz_preg.mod)
    propSd <- 0.171; label("Proportional residual error on vedolizumab concentration (fraction)")  # Table 2, row 'RUV_PRO' = 17.1% CV (RSE 18%)
    addSd  <- 1.11;  label("Additive residual error on vedolizumab concentration (mg/L)")          # Table 2, row 'RUV_ADD' (vedolizumab) SD = 1.11 mg/L (RSE 43%)
  })

  model({
    # 1. Step-1 maternal serum albumin trajectory (alb_preg.mod & vdz_preg.mod)
    # Fertilization age FA = EGA - 2 weeks; below FA = 0.02 weeks, albumin
    # remains at pre-pregnancy baseline (vdz_preg.mod IF (FA.GE.0.02)).
    fa <- EGA - 2
    alb_c <- alb_base + etaalb_base
    alb_b <- alb_fa_lin + etaalb_fa_lin
    alb <- ifelse(fa >= 0.02, alb_fa_quad * fa^2 + alb_b * fa + alb_c, alb_c)
    # Fractional change from individual baseline albumin (vdz_preg.mod:
    # DALBIPRED = (ALBIPRED - COEFFCALB) / COEFFCALB; Table 2 footnote e prints
    # 100*(ALB-C)/C in error -- vdz_preg.mod and reported +38.6% CL / +52.4% Vc
    # confirm the fractional scale).
    dalb <- (alb - alb_c) / alb_c

    # Pregnancy multipliers on CL and Vc (vdz_preg.mod)
    t3_cl_eff <- ifelse(EGA >= 28, exp((EGA / 28) * cov_ega_cl), 1)
    preg_cl_eff <- (1 + dalb * cov_dalb_cl) * t3_cl_eff
    preg_vc_eff <- 1 + dalb * cov_dalb_vc

    # 2. Individual PK parameters (vdz_preg.mod)
    cl_typ <- exp(lcl) * (1 - IBD_CD) + exp(lcl_cd) * IBD_CD
    cl <- cl_typ * exp(etalcl) *
      (WT_BASE / 70)^cov_wt_cl *
      (alb_c / 40)^cov_alb_cl *
      (SCORE_CALPRO / 700)^cov_calpro_cl *
      (SCORE_CDAI / 300)^(cov_cdai_cl * IBD_CD) *
      (SCORE_PMAYO / 6)^(cov_pmayo_cl * (1 - IBD_CD)) *
      (AGE / 40)^cov_age_cl *
      cov_priortnf_cl^PRIOR_TNF *
      cov_ada_cl^ADA_POS *
      cov_conmed_aza_cl^CONMED_AZA *
      cov_conmed_mp_cl^CONMED_MP *
      cov_conmed_mtx_cl^CONMED_MTX *
      cov_conmed_amino_cl^CONMED_AMINO *
      preg_cl_eff

    vc   <- exp(lvc) * (WT_BASE / 70)^cov_wt_vc * cov_ibd_cd_vc^IBD_CD * preg_vc_eff
    vp   <- exp(lvp) * (WT_BASE / 70)^cov_wt_vp
    q    <- exp(lq) * (WT_BASE / 70)^cov_wt_q
    vmax <- exp(lvmax) * (WT_BASE / 70)^cov_wt_vmax
    km   <- exp(lkm)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with parallel linear and Michaelis-Menten
    # elimination from central compartment (vdz_preg.mod $DES)
    Cc <- central / vc
    d/dt(central) <- -k12 * central + k21 * peripheral1 - kel * central -
      vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observations and residual error (vdz_preg.mod & alb_preg.mod $ERROR)
    Cc ~ prop(propSd) + add(addSd)
    alb ~ add(addSd_alb)
  })
}
