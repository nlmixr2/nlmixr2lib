Wolthuis_2025_eliglustat <- function() {
  description <- paste(
    "Two-compartment population PK model for oral and intravenous eliglustat",
    "extrapolated from adults to children aged 0-18 years with Shiga",
    "toxin-producing Escherichia coli hemolytic-uremic syndrome (Wolthuis",
    "2025). The adult model of the marketing authorisation holder (zero-order",
    "input into a depot followed by first-order absorption, CYP2D6",
    "phenotype effects on bioavailability and clearance, a chronic-dosing",
    "effect on bioavailability) is scaled allometrically by total body",
    "weight with a sigmoid CYP2D6 maturation function of postmenstrual age",
    "on clearance. Interindividual variability on F, D1, ka, CL and Vc,",
    "per-dose interoccasion variability on F, and a nominal proportional",
    "residual error. Encoded from the authors' published NONMEM control",
    "stream."
  )
  reference <- paste(
    "Wolthuis DFGJ, Freriksen JJM, ter Avest M, Kartha RV, de Wildt SN,",
    "Wijnsma K, van de Kar NCAJ, ter Heine R. Model-informed repurposing of",
    "eliglustat for treatment and prophylaxis of Shiga toxin-producing",
    "Escherichia coli hemolytic-uremic syndrome (STEC-HUS) in children.",
    "Pediatr Nephrol. 2025;40(6):2009-2019. doi:10.1007/s00467-025-06688-3.",
    "Adult model: Lu Q, Gao Y, Li J, Kanamaluru V. Population",
    "pharmacokinetics of eliglustat in patients with Gaucher disease type 1",
    "(GD1). J Pharmacokinet Pharmacodyn. 2018;45(Suppl 1):W-085; and FDA",
    "CDER Clinical Pharmacology Review, NDA 205494 (eliglustat tartrate,",
    "Cerdelga), 2014.",
    sep = " "
  )
  vignette <- "Wolthuis_2025_eliglustat"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "eliglustat",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "eliglustat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "eliglustat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to a 70 kg reference (Methods 'Population",
        "pharmacokinetic simulations'; ESM 2 control stream): exponent 0.75",
        "on CL and Q, 1 on Vc and Vp, -0.25 on ka. D1 is not scaled."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted inside the model to postmenstrual age in weeks as",
        "PMA = AGE * 52.18 + 40 (ESM 2 control stream line 'PMA=(AGE*52.18)+40',",
        "i.e. term birth assumed), which drives the CYP2D6 maturation",
        "function on CL."
      ),
      source_name = "AGE"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with CYP2D6_IM = 0 and CYP2D6_UM = 0: extensive metabolizer, the reference phenotype)",
      notes = paste(
        "ESM 2 control stream PHENO = 1 (MIXNUM = 1). Multiplies F by",
        "18.8 (THETA 2), uses the poor-metabolizer chronic-dosing factor 1.16",
        "(THETA 5) instead of 1.99, and multiplies CL by 0.703 (THETA 12).",
        "In the source simulations phenotype was assigned with $MIX",
        "probabilities from the Dutch population: PM 6.8%, IM 37.6%, EM",
        "52.5%, UM 3.1%."
      ),
      source_name = "PHENO (MIXNUM)"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with CYP2D6_PM = 0 and CYP2D6_UM = 0: extensive metabolizer)",
      notes = "ESM 2 control stream PHENO = 2 (MIXNUM = 2). Multiplies F by 3.3 (THETA 3).",
      source_name = "PHENO (MIXNUM)"
    ),
    CYP2D6_UM = list(
      description = "CYP2D6 ultrarapid-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with CYP2D6_PM = 0 and CYP2D6_IM = 0: extensive metabolizer)",
      notes = "ESM 2 control stream PHENO = 4 (MIXNUM = 4, 'UM / UR'). Multiplies F by 0.434 (THETA 4).",
      source_name = "PHENO (MIXNUM)"
    ),
    OCC = list(
      description = "Integer-valued occasion index for the interoccasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "ESM 2 control stream multiplexes ETA(1)-ETA(20) with",
        "'IF (OCC.EQ.k) IOV=ETA(k)' over 20 occasions, applied to F1. The",
        "paper does not define an occasion; the 20 slots match the 20 doses",
        "of the 5-day four-times-daily oral regimen, so OCC = k is taken as",
        "the dosing interval opened by the k-th oral dose. Records with OCC",
        "outside 1..20 carry no IOV."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1000,
    age_range = "0-18 years",
    weight_median = "30.7 kg (interquartile range 19.7-47.1 kg)",
    sex_female_pct = 50,
    race_ethnicity = "Caucasian (virtual population)",
    disease_state = paste(
      "Virtual children for dose finding in Shiga toxin-producing",
      "Escherichia coli hemolytic-uremic syndrome (STEC-HUS) treatment and",
      "prophylaxis; the underlying adult model was developed in adults with",
      "Gaucher disease type 1 and healthy volunteers"
    ),
    dose_range = paste(
      "Oral 21, 42, 84 or 126 mg four times daily for 5 days by weight band",
      "(<12.5, 12.5-25, 25-50, >50 kg); intravenous continuous infusion",
      "16.8, 33.6, 67.2 or 100.8 mg per 24 h for 5 days by the same bands"
    ),
    cyp2d6_distribution = "PM 6.8%, IM 37.6%, EM 52.5%, UM 3.1% (Dutch population; ESM 2 $MIX)",
    regions = "Netherlands (virtual population)",
    notes = paste(
      "No children were observed: the model is the adult population PK",
      "model of the marketing authorisation holder (Lu 2018; FDA Clinical",
      "Pharmacology Review NDA 205494) extrapolated by allometry and CYP2D6",
      "maturation and simulated in 1000 virtual Caucasian children generated",
      "with PopGen (Methods 'Population pharmacokinetic simulations'). The",
      "paper reports no demographics table for the adult model-building",
      "population. A Simcyp PBPK model (Sahasrabudhe 2022) used for",
      "verification is not part of this file."
    )
  )

  ini({
    # All values are taken from the authors' NONMEM simulation control stream
    # (ESM 2, 'Supplemental material - NONMEM control stream', $THETA /
    # $OMEGA / $SIGMA). The adult values were inherited from the marketing
    # authorisation holder's model and the maturation constants from the
    # literature; the paper re-used them without re-fitting, so every value
    # is fixed().

    # Bioavailability (extensive metabolizer, single / short-term dosing)
    lfdepot <- fixed(log(0.0417))
    label("Oral bioavailability in CYP2D6 extensive metabolizers (fraction)") # ESM 2 $THETA 1 = 0.0417 '1 EM F1'
    cov_cyp2d6_pm_fdepot <- fixed(18.8)
    label("Ratio of poor- to extensive-metabolizer bioavailability (unitless)") # ESM 2 $THETA 2 = 18.8 '2 PM TO EM F1 RATIO'
    cov_cyp2d6_im_fdepot <- fixed(3.3)
    label("Ratio of intermediate- to extensive-metabolizer bioavailability (unitless)") # ESM 2 $THETA 3 = 3.3 '3 IM TO EM F1 RATIO'
    cov_cyp2d6_um_fdepot <- fixed(0.434)
    label("Ratio of ultrarapid- to extensive-metabolizer bioavailability (unitless)") # ESM 2 $THETA 4 = 0.434 '4 UM TO EM F1 RATIO'
    cov_chronic_pm_fdepot <- fixed(1.16)
    label("Multiplier on bioavailability for chronic dosing beyond 168 h in poor metabolizers (unitless)") # ESM 2 $THETA 5 = 1.16 '5 CHRONIC DOSING PM ON F1'
    cov_chronic_fdepot <- fixed(1.99)
    label("Multiplier on bioavailability for chronic dosing beyond 168 h in non-poor metabolizers (unitless)") # ESM 2 $THETA 6 = 1.99 '6 CHRONIC DOSING NOT-PM ON F1'

    # Absorption
    ld1 <- fixed(log(0.603))
    label("Duration of zero-order input into the depot, D1 (h)") # ESM 2 $THETA 7 = 0.603 '7 D1'
    lka <- fixed(log(0.438))
    label("First-order absorption rate constant at 70 kg (1/h)") # ESM 2 $THETA 8 = 0.438 '8 KA'
    cov_wt_ka <- fixed(-0.25)
    label("Allometric exponent of body weight on ka (unitless)") # ESM 2 $PK 'KA=THETA(8)*((WT/70)**(-0.25))'

    # Clearance and CYP2D6 maturation
    lcl <- fixed(log(55.6))
    label("Clearance at 70 kg in mature non-poor metabolizers (L/h)") # ESM 2 $THETA 9 = 55.6 '9 CLBASE'
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on CL and Q (unitless)") # ESM 2 $PK 'CLALLO=((WT/70)**0.75)', used for CL and Q
    tmat50 <- fixed(40.3)
    label("Postmenstrual age at half-maximal CYP2D6 maturation, TM50 (week)") # ESM 2 $THETA 10 = 40.3 '10 TM50 WEEKS' (T'Jollyn 2015)
    hill_mat <- fixed(-9.09)
    label("Hill coefficient of CYP2D6 maturation in the 1/(1+(PMA/TM50)^HILL) form (unitless)") # ESM 2 $THETA 11 = -9.09 '11 HILL'; $PK comment 'HILL 9.09'
    cov_cyp2d6_pm_cl <- fixed(0.703)
    label("Multiplier on CL in CYP2D6 poor metabolizers (unitless)") # ESM 2 $THETA 12 = 0.703 '12 PM ON CL'

    # Distribution
    lvc <- fixed(log(96.1))
    label("Central volume of distribution at 70 kg (L)") # ESM 2 $THETA 13 = 96.1 '13 VC'
    lvp <- fixed(log(272))
    label("Peripheral volume of distribution at 70 kg (L)") # ESM 2 $THETA 14 = 272 '14 VP'
    lq <- fixed(log(52.5))
    label("Intercompartmental clearance at 70 kg (L/h)") # ESM 2 $THETA 15 = 52.5 '15 Q'
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on Vc and Vp (unitless)") # ESM 2 $PK 'VC=THETA(13)*(WT/70)', 'VP=THETA(14)*(WT/70)'

    # Interindividual variability (log-scale variances)
    etalfdepot ~ fixed(0.717) # ESM 2 $OMEGA 0.717 '21 IIV F1'
    etald1 ~ fixed(0.458) # ESM 2 $OMEGA 0.458 '22 IIV D1'
    etalka ~ fixed(0.0538) # ESM 2 $OMEGA 0.0538 '23 IIV KA'
    etalcl ~ fixed(0.0745) # ESM 2 $OMEGA 0.0745 '24 IIV CL'
    etalvc ~ fixed(0.3552) # ESM 2 $OMEGA 0.3552 '25 IIV VC'

    # Interoccasion variability on F, one eta per occasion (OCC 1-20)
    etaiov_fdepot_1 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) 0.195 '1 IOV F1'
    etaiov_fdepot_2 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_4 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_5 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_6 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_7 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_8 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_9 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_10 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_11 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_12 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_13 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_14 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_15 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_16 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_17 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_18 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_19 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_20 ~ fixed(0.195) # ESM 2 $OMEGA BLOCK(1) SAME

    # Residual error
    propSd <- fixed(0.01)
    label("Proportional residual error (fraction)") # ESM 2 $SIGMA 0.0001 'DUMMY PROP ERR PK' (variance); sqrt(0.0001) = 0.01
  })
  model({
    # 1. Derived covariate terms
    # Postmenstrual age (weeks) from postnatal age (years), term birth assumed
    pma <- AGE * 52.18 + 40
    # CYP2D6 maturation, coded as 1/(1+(PMA/TM50)^HILL) with HILL = -9.09,
    # which equals PMA^9.09 / (TM50^9.09 + PMA^9.09)
    f_mat <- 1 / (1 + (pma / tmat50)^hill_mat)
    # Chronic dosing indicator: simulation time beyond 7 days (168 h) from
    # the first record, as coded ('IF (TIME.GT.168) CHRONIC=1')
    chronic <- 0
    if (t > 168) {
      chronic <- 1
    }
    # Extensive metabolizer is the reference phenotype
    cyp2d6_nonpm <- 1 - CYP2D6_PM

    # Occasion indicators for the per-dose IOV on F
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)
    oc11 <- (OCC == 11)
    oc12 <- (OCC == 12)
    oc13 <- (OCC == 13)
    oc14 <- (OCC == 14)
    oc15 <- (OCC == 15)
    oc16 <- (OCC == 16)
    oc17 <- (OCC == 17)
    oc18 <- (OCC == 18)
    oc19 <- (OCC == 19)
    oc20 <- (OCC == 20)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6 +
      oc7 * etaiov_fdepot_7 + oc8 * etaiov_fdepot_8 +
      oc9 * etaiov_fdepot_9 + oc10 * etaiov_fdepot_10 +
      oc11 * etaiov_fdepot_11 + oc12 * etaiov_fdepot_12 +
      oc13 * etaiov_fdepot_13 + oc14 * etaiov_fdepot_14 +
      oc15 * etaiov_fdepot_15 + oc16 * etaiov_fdepot_16 +
      oc17 * etaiov_fdepot_17 + oc18 * etaiov_fdepot_18 +
      oc19 * etaiov_fdepot_19 + oc20 * etaiov_fdepot_20

    # 2. Individual parameters
    # Typical bioavailability by phenotype and chronic dosing (ESM 2 'FA')
    fa <- exp(lfdepot) *
      cov_cyp2d6_pm_fdepot^CYP2D6_PM *
      cov_cyp2d6_im_fdepot^CYP2D6_IM *
      cov_cyp2d6_um_fdepot^CYP2D6_UM *
      cov_chronic_pm_fdepot^(chronic * CYP2D6_PM) *
      cov_chronic_fdepot^(chronic * cyp2d6_nonpm)
    fdepot <- fa * exp(iov_fdepot + etalfdepot)
    d1 <- exp(ld1 + etald1)
    ka <- exp(lka + etalka) * (WT / 70)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q * f_mat *
      cov_cyp2d6_pm_cl^CYP2D6_PM
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q

    # 3. Micro-constants exactly as coded in ESM 2 ('K23=VC/Q', 'K32=VP/Q',
    # 'K20=CL/VC'). The intercompartmental terms are the reciprocals of the
    # conventional Q/Vc and Q/Vp; see the vignette for the consequences.
    kel <- cl / vc
    k12 <- vc / q
    k21 <- vp / q

    # 4. ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - (kel + k12) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Bioavailability and zero-order input duration (oral doses into
    # depot; D1 requires dose records with rate = -2). Intravenous doses go
    # into central with F = 1.
    f(depot) <- fdepot
    dur(depot) <- d1

    # 6. Observation and error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
