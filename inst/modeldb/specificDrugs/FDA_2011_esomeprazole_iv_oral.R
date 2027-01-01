FDA_2011_esomeprazole_iv_oral <- function() {
  description <- paste(
    "Joint intravenous and oral population PK model of esomeprazole with its",
    "5-hydroxy and sulphone metabolites in children aged 0 to 17 years,",
    "fitted by the sponsor (AstraZeneca) and summarised in the FDA Office of",
    "Clinical Pharmacology review of NDA 21-689 S017 (2011). The disposition",
    "part (two-compartment parent with CYP2C19 and CYP3A4 arms forming the",
    "5-hydroxy and sulphone metabolites, allometric weight scaling, Hill",
    "maturation of the 5-hydroxy clearance on postmenstrual age) is fixed",
    "to the sponsor's IV model; the oral part, fitted to 117 children, adds",
    "a Savic transit-compartment chain and first-order absorption,",
    "bioavailability that falls exponentially from birth and then matures",
    "hyperbolically with postnatal age, and postnatal-age power effects on",
    "the mean transit time, the number of transit compartments, the",
    "bioavailability IIV and the esomeprazole residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 21-689 Supplement",
    "17 (SE1; SDN 94 and SDN 114; Nexium I.V., esomeprazole sodium for",
    "injection; AstraZeneca), Pediatric Clinical Pharmacology and",
    "Pharmacometrics Review under PREA, signed 2011-04-05 (Reference ID",
    "2927915), Section 4.1.2 and Table 5 (review pp. 23-25 of 49), reproduced",
    "from the sponsor's Joint Population PK Report p. 39; disposition from",
    "Section 4.1.1, Figure 4 and Table 3. The review fulfils the pediatric",
    "requirement of the NDA 21-689 original approval of 2005-03-31. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21689_Esomeprazole_Clinpharm_Prea.pdf"
  )
  vignette <- "FDA_2011_esomeprazole"
  paper_specific_parameters <- c(
    "lfdepot_pna0",
    "fdepot_pna0",
    "cov_pna_etalogitfdepot",
    "etalogitfdepot",
    "fdepot_typ",
    "pna_scale",
    "pna_days"
  )
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")
  dosing <- c("depot", "central")
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with exponents fixed to 0.75 on every clearance",
        "and Q and 1.0 on every volume, referenced to 70 kg (Table 5 units",
        "and review Section 4.2.5.1)."
      ),
      source_name = "BW"
    ),
    PAGE = list(
      description = "Postmenstrual (corrected) age: gestational age plus postnatal age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the fixed maturation of the 5-hydroxy metabolite",
        "clearance carried over from the IV model, MF = 1 / (1 + (PAGE /",
        "41.6)^-18.9); see FDA_2011_esomeprazole_iv. Declared in weeks."
      ),
      source_name = "age (corrected age)"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The review works in days (Table 5 footnotes f and g); model()",
        "converts with PNA_days = PNA * 30.4375. Drives the oral",
        "bioavailability, the absorption parameters and the esomeprazole",
        "residual error. The factor (log(PNA_days) / 6)^theta is undefined",
        "at or below one day of postnatal age, so supply PNA > 1 day",
        "(0.033 months); the youngest fitted child was 2 days old."
      ),
      source_name = "PNA (days)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "esomeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "esomeprazole", units = "mg", specimen = "tissue", verified = TRUE),
    central_5oh = list(
      analyte = "5-hydroxy esomeprazole",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount divided by the unknown fraction metabolised (fm), as the CL/fm and Vss/fm parameterisation implies."
    ),
    central_sfn = list(
      analyte = "esomeprazole sulphone",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount divided by the unknown fraction metabolised (fm), as the CL/fm and Vss/fm parameterisation implies."
    )
  )
  population <- list(
    species = "human",
    n_subjects = 117L,
    n_studies = 4L,
    n_observations = 591L,
    age_range = "Neonates (< 1 month post term) to 17 years",
    disease_state = "Pediatric patients with GERD or needing acid suppression who received oral esomeprazole",
    dose_range = "Oral esomeprazole once daily; the pooled studies used weight-based (mg/kg) doses in infants and 5-40 mg in children and adolescents",
    regions = "Multinational (not detailed in the review)",
    notes = paste(
      "Oral data from SH-NEC-0002 (< 1 month post term, term = 38",
      "gestational weeks), SH-NEC-0001 (1 to 24 months), D9614C00099 (1 to",
      "11 years) and D9614C00094 (12 to 17 years): 117 patients, 591",
      "samples. The disposition parameters were fixed to the IV model",
      "fitted to Study D9615C00021 (about 50 children), whose raw data were",
      "not refitted. The lower limit of the age range is redacted in the",
      "review ('(b) (4)')."
    )
  )
  ini({
    # Disposition, all fixed to the IV model (Table 5 'Fixed', values = Table 3)
    lcl_3a4 <- fixed(log(2.55)); label("Esomeprazole clearance via CYP3A4, forming the sulphone for a 70 kg subject (L/h)") # Table 5 'CLeso,CYP3A4' 2.55 Fixed
    lcl_2c19 <- fixed(log(5.1)); label("Esomeprazole clearance via CYP2C19, forming the 5-hydroxy metabolite for a 70 kg subject (L/h)") # Table 5 'CLeso,CYP2C19' 5.1 Fixed
    lvc <- fixed(log(2.65)); label("Esomeprazole central volume Vc for a 70 kg subject (L)") # Table 5 'Vc (L/70kg)' 2.65 Fixed
    lq <- fixed(log(27.3)); label("Esomeprazole intercompartmental clearance Q for a 70 kg subject (L/h)") # Table 5 'Q' 27.3 Fixed
    lvp <- fixed(log(12.8)); label("Esomeprazole peripheral volume Vp for a 70 kg subject (L)") # Table 5 'Vp (L/70kg)' 12.8 Fixed
    lcl_5oh <- fixed(log(32.9)); label("5-hydroxy metabolite clearance CL/fm5-hyd for a mature 70 kg subject (L/h)") # Table 5 'CL/fm5-hyd' 32.9 Fixed
    lvc_5oh <- fixed(log(25.2)); label("5-hydroxy metabolite volume Vss/fm5-hyd for a 70 kg subject (L)") # Table 5 'Vss/fm5-hyd' 25.2 Fixed
    lcl_sfn <- fixed(log(3.53)); label("Sulphone metabolite clearance CL/fmsul for a 70 kg subject (L/h)") # Table 5 'CL/fmsul' 3.53 Fixed
    lvc_sfn <- fixed(log(22.5)); label("Sulphone metabolite volume Vss/fmsul for a 70 kg subject (L)") # Table 5 'Vss/fmsul' 22.5 Fixed
    ltmat50 <- fixed(log(41.6)); label("Postmenstrual age at half maturation of CL/fm5-hyd (week)") # Table 5 'MAT CL/fm5-hyd (w)' 41.6 Fixed
    hill <- fixed(18.9); label("Hill coefficient of the CL/fm5-hyd maturation function (unitless)") # Table 5 'SL MAT CL/fm5-hyd' 18.9 Fixed

    # Oral bioavailability as a function of postnatal age (Table 5 footnote f)
    lfdepot_pna0 <- log(0.857); label("Oral bioavailability at birth, start of the exponential decline (fraction)") # Table 5 'theta Fmax,PNA=0 (%)' 85.7
    lfdepot_pna_kdes <- log(0.014); label("Rate of the postnatal decline of the birth bioavailability term, per day of postnatal age (1/day)") # Table 5 'theta kFmax (%/day)' 1.4
    lfdepot_max <- log(0.996); label("Maximum (asymptotic) oral bioavailability of the maturation term (fraction)") # Table 5 'Fmax (%)' 99.6
    lpna50 <- log(1920); label("Postnatal age at half maturation of the bioavailability maturation term (day)") # Table 5 'MAT Fmax (day)' 1920
    cov_pna_etalogitfdepot <- -0.458; label("Power of the postnatal-age factor scaling the bioavailability IIV (unitless)") # Table 5 'theta PNA,F' -0.458

    # Absorption (Table 5)
    lmat <- fixed(log(0.151)); label("Mean absorption time MAbsT = 1/ka (h)") # Table 5 'MAbsT (h)' 0.151 Fixed; footnote h 'estimated as 1/ka'
    lmtt <- log(1.6); label("Mean transit time MTT at log(PNA_days) = 6 (h)") # Table 5 'MTT (h)' 1.6
    lntr <- log(8.43); label("Number of transit compartments n at log(PNA_days) = 6 (unitless)") # Table 5 'n' 8.43
    cov_pna_mtt <- -0.369; label("Power of the postnatal-age factor on MTT (unitless)") # Table 5 'theta PNA,MTT' -0.369
    cov_pna_ntr <- 2.75; label("Power of the postnatal-age factor on n (unitless)") # Table 5 'theta PNA,n' 2.75

    # Residual error (Table 5; SDs, concentrations in umol/L)
    propSd <- 0.252; label("Esomeprazole proportional residual SD at log(PNA_days) = 6 (fraction)") # Table 5 'Esoprop' 0.252
    addSd <- 0.035; label("Esomeprazole additive residual SD at log(PNA_days) = 6 (umol/L)") # Table 5 'Esoadd (umol/L)' 0.035
    cov_pna_propSd <- -0.307; label("Power of the postnatal-age factor on the proportional residual SD (unitless)") # Table 5 'theta PNA,prop' -0.307
    cov_pna_addSd <- 1.5; label("Power of the postnatal-age factor on the additive residual SD (unitless)") # Table 5 'theta PNA,add' 1.5
    propSd_5oh <- fixed(0.08); label("5-hydroxy metabolite proportional residual SD (fraction)") # Table 5 '5-hydprop' 0.08 Fixed
    addSd_5oh <- fixed(0.01); label("5-hydroxy metabolite additive residual SD (umol/L)") # Table 5 '5-hydadd (umol/L)' 0.01 Fixed
    propSd_sfn <- fixed(0.11); label("Sulphone metabolite proportional residual SD (fraction)") # Table 5 'Sulprop' 0.11 Fixed
    addSd_sfn <- fixed(0.03); label("Sulphone metabolite additive residual SD (umol/L)") # Table 5 'Suladd (umol/L)' 0.03 Fixed

    # IIV (Table 5 'IIV%', read as 100 * sqrt(omega^2)); disposition IIV fixed
    etalcl_3a4 ~ fixed(0.6241) # Table 5 IIV 79% Fixed; 0.79^2
    etalcl_2c19 ~ fixed(0.3249) # Table 5 IIV 57% Fixed; 0.57^2
    etalcl_5oh ~ fixed(0.2025) # Table 5 IIV 45% Fixed; 0.45^2
    etalcl_sfn ~ fixed(0.3481) # Table 5 IIV 59% Fixed; 0.59^2
    etalvc ~ fixed(0.3721) # Table 5 IIV 61% Fixed; 0.61^2
    etalq ~ fixed(0.2704) # Table 5 IIV 52% Fixed; 0.52^2
    etalvp ~ fixed(0.1296) # Table 5 IIV 36% Fixed; 0.36^2
    etalvc_5oh ~ fixed(0.3136) # Table 5 IIV 56% shared by both metabolite volumes (footnote e), Fixed; 0.56^2
    etalogitfdepot ~ 0.760384 # Table 5 IIV 87.2% on F at log(PNA_days) = 6, logit scale; 0.872^2
    etalmtt ~ 0.1681 # Table 5 IIV 41% on MTT; 0.41^2
    etalntr ~ 1.0816 # Table 5 IIV 104% on n; 1.04^2
  })
  model({
    wt_ratio <- WT / 70

    # Postnatal-age factor of Table 5 footnote g, log(PNA_days) / 6, where 6
    # is the log of the mean postnatal age in days
    pna_days <- PNA * 30.4375
    pna_scale <- log(pna_days) / 6

    # Disposition (identical to FDA_2011_esomeprazole_iv)
    tmat50 <- exp(ltmat50)
    fmat_5oh <- 1 / (1 + (PAGE / tmat50)^(-hill))
    cl_3a4 <- exp(lcl_3a4 + etalcl_3a4) * wt_ratio^0.75
    cl_2c19 <- exp(lcl_2c19 + etalcl_2c19) * wt_ratio^0.75
    vc <- exp(lvc + etalvc) * wt_ratio
    q <- exp(lq + etalq) * wt_ratio^0.75
    vp <- exp(lvp + etalvp) * wt_ratio
    cl_5oh <- exp(lcl_5oh + etalcl_5oh) * wt_ratio^0.75 * fmat_5oh
    vc_5oh <- exp(lvc_5oh + etalvc_5oh) * wt_ratio
    cl_sfn <- exp(lcl_sfn + etalcl_sfn) * wt_ratio^0.75
    vc_sfn <- exp(lvc_sfn + etalvc_5oh) * wt_ratio
    cl <- cl_3a4 + cl_2c19
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Oral bioavailability: a birth term decaying exponentially with
    # postnatal age plus a hyperbolic maturation term (Table 5 footnote f),
    # with logit-normal IIV whose SD scales with the postnatal-age factor
    fdepot_pna0 <- exp(lfdepot_pna0)
    fdepot_pna_kdes <- exp(lfdepot_pna_kdes)
    fdepot_max <- exp(lfdepot_max)
    pna50 <- exp(lpna50)
    fdepot_typ <- fdepot_pna0 * exp(-fdepot_pna_kdes * pna_days) +
      fdepot_max * pna_days / (pna_days + pna50)
    fdepot <- expit(
      logit(fdepot_typ) + etalogitfdepot * pna_scale^cov_pna_etalogitfdepot
    )

    # Absorption: Savic transit chain, ktr = (n + 1) / MTT, into an
    # absorption compartment emptied at ka = 1 / MAbsT
    mat <- exp(lmat)
    ka <- 1 / mat
    mtt <- exp(lmtt + etalmtt) * pna_scale^cov_pna_mtt
    ntr <- exp(lntr + etalntr) * pna_scale^cov_pna_ntr

    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # transit() reads the dose from podo(depot) and applies fdepot itself, so
    # the dose must not also enter depot as a bolus
    f(depot) <- 0

    # Esomeprazole in umol/L: mg/L * 1000 / 345.4 g/mol (review Section 2.2.2)
    Cc <- central / vc * 1000 / 345.4

    d/dt(central_5oh) <- cl_2c19 * Cc - cl_5oh / vc_5oh * central_5oh
    d/dt(central_sfn) <- cl_3a4 * Cc - cl_sfn / vc_sfn * central_sfn
    Cc_5oh <- central_5oh / vc_5oh
    Cc_sfn <- central_sfn / vc_sfn

    # Esomeprazole residual SDs scale with the postnatal-age factor
    propSd_i <- propSd * pna_scale^cov_pna_propSd
    addSd_i <- addSd * pna_scale^cov_pna_addSd

    Cc ~ add(addSd_i) + prop(propSd_i) + combined2()
    Cc_5oh ~ add(addSd_5oh) + prop(propSd_5oh) + combined2()
    Cc_sfn ~ add(addSd_sfn) + prop(propSd_sfn) + combined2()
  })
}
