Hoelzen_2025_valineniclosamide <- function() {
  description <- paste(
    "Preclinical (mouse). Combined prodrug-parent population PK model for the",
    "valine-niclosamide prodrug and its cleaved active parent niclosamide in",
    "male C57BL/6 mice given single IV or oral doses (NONMEM 7.5.0, FOCE-I).",
    "Each analyte is linear two-compartment with first-order oral absorption;",
    "the valine conjugate occupies the unsuffixed canonical compartments and",
    "niclosamide the niclosamide-suffixed compartments. A fraction Fm of the",
    "prodrug's central clearance is routed into the niclosamide central",
    "compartment as the metabolite-formation flux (Kmet = Fm * Kel), the",
    "remainder (1 - Fm) is eliminated. Amounts are molar (umol) so the",
    "prodrug-to-parent conversion is 1:1. IIV (log-normal) and the proportional",
    "residual error were used in the fit but their magnitudes are not reported;",
    "they are carried as fixed(0) with no inter-individual variability."
  )
  reference <- "Hoelzen L, Sondhi AK, Hyatt DC, et al. Valine-Niclosamide for Treatment of Androgen Receptor Splice Variant-Positive Hepatocellular Carcinoma. Cancers (Basel). 2025;17(15):2535. doi:10.3390/cancers17152535"
  vignette <- "Hoelzen_2025_valine_niclosamide"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    depot = list(analyte = "valine-niclosamide", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "valine-niclosamide", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "valine-niclosamide", units = "umol", specimen = "plasma", verified = TRUE),
    depot_niclosamide = list(
      analyte = "niclosamide",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central_niclosamide = list(analyte = "niclosamide", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_niclosamide = list(analyte = "niclosamide", units = "umol", specimen = "plasma", verified = TRUE)
  )

  # Prodrug dosed IV (central) or orally (depot); parent dosed IV
  # (central_niclosamide) or orally (depot_niclosamide) in a separate cohort.
  dosing <- c("depot", "central", "depot_niclosamide", "central_niclosamide")

  population <- list(
    species = "mouse (male C57BL/6)",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = "Healthy male C57BL/6 mice (preclinical PK)",
    dose_range = "Single IV (valine-niclosamide 2.8 mg/kg; niclosamide 2 mg/kg) or oral (valine-niclosamide 56.4 mg/kg; niclosamide 40 mg/kg) at molar-equivalent doses; mouse body weight ~30 g",
    regions = "In-life study and LC/MS bioanalysis at Charles River Laboratories (Wilmington, MA, USA)",
    notes = "Combined model fit jointly to valine-niclosamide (prodrug) plasma data and niclosamide (parent) plasma data, the latter from both in vivo cleavage of the prodrug and a separate parent-dosed cohort. 36 mice total across the three prodrug-parent pairs in the paper (12 per pair). Section 2.12, Figure 7, Figure S9. Fm = 0.226 (23% converted)."
  )

  ini({
    # Valine-niclosamide (prodrug), Figure S9B Theta table. Molar (umol) amounts.
    lka <- log(0.316) # Figure S9B Theta 6 KAVNIC = 0.316 1/h (RSE 11%)
    label("Valine-niclosamide absorption rate constant Ka (1/h)")
    lcl <- log(0.0503) # Figure S9B Theta 1 CLVNIC = 0.0503 L/h (RSE 22%)
    label("Valine-niclosamide clearance CL (L/h)")
    lvc <- log(0.0176) # Figure S9B Theta 2 V2VNIC = 0.0176 L (RSE 23%)
    label("Valine-niclosamide central volume V2 (L)")
    lvp <- fixed(log(0.00597)) # Figure S9B Theta 4 V3VNIC = 0.00597 L (fixed, no RSE)
    label("Valine-niclosamide peripheral volume V3 (L)")
    lq <- fixed(log(0.00468)) # Figure S9B Theta 5 Q1 = 0.00468 L/h (fixed, no RSE)
    label("Valine-niclosamide intercompartmental clearance Q1 (L/h)")
    lfdepot <- fixed(log(0.806)) # Figure S9B Theta 12 B1 = 0.806 (fixed, no RSE)
    label("Valine-niclosamide oral bioavailability B1 (fraction)")
    fm <- 0.226 # Figure S9B Theta 3 FM = 0.226 (RSE 29%); fraction of prodrug converted to niclosamide
    label("Fraction of valine-niclosamide metabolized to niclosamide (fraction)")

    # Niclosamide (parent), Figure S9B Theta table.
    lka_niclosamide <- log(1.71) # Figure S9B Theta 11 KANIC = 1.71 1/h (RSE 23%)
    label("Niclosamide absorption rate constant Ka (1/h)")
    lcl_niclosamide <- log(0.3) # Figure S9B Theta 7 CLNIC = 0.3 L/h (RSE 41%)
    label("Niclosamide clearance CLp (L/h)")
    lvc_niclosamide <- log(0.0158) # Figure S9B Theta 8 V4NIC = 0.0158 L (RSE 48%)
    label("Niclosamide central volume V4 (L)")
    lvp_niclosamide <- fixed(log(0.00514)) # Figure S9B Theta 9 V5NIC = 0.00514 L (fixed, no RSE)
    label("Niclosamide peripheral volume V5 (L)")
    lq_niclosamide <- fixed(log(0.00274)) # Figure S9B Theta 10 Q2 = 0.00274 L/h (fixed, no RSE)
    label("Niclosamide intercompartmental clearance Q2 (L/h)")
    lfdepot_niclosamide <- fixed(log(0.166)) # Figure S9B Theta 13 B2 = 0.166 (fixed, no RSE)
    label("Niclosamide oral bioavailability B2 (fraction)")

    # Residual error: Section 2.12 states a proportional error model; the
    # magnitude (sigma) is not reported. Carried as fixed(0).
    propSd <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, valine-niclosamide; not reported (fraction)")
    propSd_niclosamide <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, niclosamide; not reported (fraction)")
  })

  model({
    # Valine-niclosamide (prodrug) disposition
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    # Niclosamide (parent) disposition
    kam <- exp(lka_niclosamide)
    clm <- exp(lcl_niclosamide)
    vcm <- exp(lvc_niclosamide)
    vpm <- exp(lvp_niclosamide)
    qm <- exp(lq_niclosamide)

    kel <- cl / vc # prodrug total elimination rate constant (Kel = CL/V2)
    k23 <- q / vc
    k32 <- q / vp
    kelm <- clm / vcm
    k45 <- qm / vcm
    k54 <- qm / vpm
    kmet <- fm * kel # metabolite-formation flux fraction (Kmet = Fm * Kel)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k23 * central + k32 * peripheral1
    d/dt(peripheral1) <- k23 * central - k32 * peripheral1
    d/dt(depot_niclosamide) <- -kam * depot_niclosamide
    d/dt(central_niclosamide) <- kam * depot_niclosamide + kmet * central -
      kelm * central_niclosamide - k45 * central_niclosamide + k54 * peripheral1_niclosamide
    d/dt(peripheral1_niclosamide) <- k45 * central_niclosamide - k54 * peripheral1_niclosamide

    f(depot) <- exp(lfdepot)
    f(depot_niclosamide) <- exp(lfdepot_niclosamide)

    Cc <- central / vc
    Cc_niclosamide <- central_niclosamide / vcm

    Cc ~ prop(propSd)
    Cc_niclosamide ~ prop(propSd_niclosamide)
  })
}
