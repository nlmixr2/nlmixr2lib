Gao_2013_tenofovir_vaginal_gel <- function() {
  description <- paste(
    "Mechanistic spatial PK (method-of-lines discretised PDE; human). Topical",
    "delivery of tenofovir from a 1% vaginal gel across the vaginal mucosa",
    "(Gao 2013). A four-region mass-transport model: a gel layer, the vaginal",
    "epithelium and the stroma are each a 1-D unsteady-diffusion compartment",
    "(Fick second law, Eq. 1a-c), coupled to a single well-mixed blood",
    "compartment (Eq. 3a). Drug is loaded in the gel at C0, diffuses inward",
    "with first-order dilution/leakage loss in the gel (kD) and first-order",
    "loss to blood and lymphatics in the stroma (kB); blood is cleared",
    "first-order (kL). Both interface partition coefficients are unity, so",
    "concentration is continuous across the gel-epithelium and",
    "epithelium-stroma faces; the gel centreline and the deep stromal margin",
    "are zero-flux. The mucosa is discretised by the method of lines into ",
    "5 gel, 5 epithelium and 25 stroma cells (equal width within each",
    "layer). Outputs are the depth-averaged gel, epithelium, stroma and",
    "simulated-biopsy (epithelium + stroma) concentrations and the plasma",
    "concentration Cc. Defaults are the Table 1 standard conditions for a",
    "single 4 mL application. No inter-individual or residual variability",
    "(deterministic mechanistic framework)."
  )
  reference <- paste(
    "Gao Y, Katz DF. Multicompartmental Pharmacokinetic Model of Tenofovir",
    "Delivery by a Vaginal Gel. PLoS One. 2013;8(9):e74404.",
    "doi:10.1371/journal.pone.0074404. Equations 1-3 and Table 1 of the",
    "article; validation targets in Tables 2-3 and Figures 2-4.",
    sep = " "
  )
  vignette <- "Gao_2013_tenofovir_vaginal_gel"

  paper_specific_parameters <- c(
    "diffusivity_epithelium",
    "diffusivity_gel",
    "diffusivity_stroma",
    "thickness_epithelium",
    "thickness_gel_half_layer",
    "thickness_stroma",
    "sa_mucosa",
    "k_gel_dilution",
    "k_stroma_central",
    "conc_gel_loaded"
  )
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    gel_slab1 = list(analyte = "tenofovir", units = "ng", specimen = "administration site", verified = TRUE),
    gel_slab2 = list(analyte = "tenofovir", units = "ng", specimen = "administration site", verified = TRUE),
    gel_slab3 = list(analyte = "tenofovir", units = "ng", specimen = "administration site", verified = TRUE),
    gel_slab4 = list(analyte = "tenofovir", units = "ng", specimen = "administration site", verified = TRUE),
    gel_slab5 = list(analyte = "tenofovir", units = "ng", specimen = "administration site", verified = TRUE),
    epithelium_slab1 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    epithelium_slab2 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    epithelium_slab3 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    epithelium_slab4 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    epithelium_slab5 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab1 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab2 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab3 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab4 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab5 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab6 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab7 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab8 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab9 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab10 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab11 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab12 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab13 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab14 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab15 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab16 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab17 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab18 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab19 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab20 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab21 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab22 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab23 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab24 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    stroma_slab25 = list(analyte = "tenofovir", units = "ng", specimen = "tissue", verified = TRUE),
    central = list(analyte = "tenofovir", units = "ng", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "Not applicable (reproductive-age women, model geometry)",
    weight_range = "Not applicable",
    sex_female_pct = 100,
    race_ethnicity = "Not applicable",
    disease_state = "HIV pre-exposure prophylaxis (healthy vaginal mucosa)",
    dose_range = "Single 4 mL application of 1% tenofovir gel (40 mg); daily dosing explored in the article",
    regions = "Not applicable",
    notes = paste(
      "No individual subjects were fitted. The three loss-rate constants",
      "(kD, kB, kL) were fitted by the authors to single-dose human vaginal",
      "PK (Schwartz 2011, CONRAD); the model was then compared against the",
      "MTN-001 daily-dosing biopsy data. Geometry and diffusion/partition",
      "parameters are from in vitro and ex vivo tissue measurements (Table 1)."
    )
  )

  ini({
    sa_mucosa <- fixed(100); label("Mucosal cross-sectional / net surface area (cm^2)") # Methods 'a net surface area of 100 cm2' [35,36]
    thickness_gel_half_layer <- fixed(0.04); label("Gel half-layer thickness (cm)") # Table 1 hG = 0.04 cm; 400 um half-gel, symmetric about the centreline (4 mL over 100 cm2)
    thickness_epithelium <- fixed(0.02); label("Epithelium thickness (cm)") # Table 1 hE = 0.02 cm (200 um)
    thickness_stroma <- fixed(0.28); label("Stroma thickness (cm)") # Table 1 hS = 0.28 cm (2800 um)
    diffusivity_gel <- fixed(6e-6); label("Gel diffusion coefficient (cm^2/s)") # Table 1 DG = 6e-6 cm2/s
    diffusivity_epithelium <- fixed(5e-8); label("Epithelium diffusion coefficient (cm^2/s)") # Table 1 DE = 5e-8 cm2/s
    diffusivity_stroma <- fixed(5e-8); label("Stroma diffusion coefficient (cm^2/s)") # Table 1 DS = 5e-8 cm2/s
    k_gel_dilution <- fixed(0.551); label("Gel dilution/leakage loss rate (1/h)") # Table 1 kD = 0.551 1/hr (fitted, Nelder-Mead to Schwartz 2011 PK)
    k_stroma_central <- fixed(0.122); label("Stroma-to-blood/lymphatic transfer rate (1/h)") # Table 1 kB = 0.122 1/hr (fitted)
    kel <- fixed(1.19); label("Blood first-order loss rate (1/h)") # Table 1 kL = 1.19 1/hr (fitted)
    conc_gel_loaded <- fixed(1e7); label("Loaded gel concentration (ng/mL)") # Table 1 C0 = 1e7 ng/mL (1% gel = 10 mg/mL; table image shows 10^7, trimmed text mangled the exponent to '107')
    vc <- fixed(75); label("Blood compartment volume of distribution (L)") # Table 1 VB = 75 L [17]
  })

  model({
    # Diffusion coefficients cm^2/s -> cm^2/hr (time unit of the model is hours)
    DGh <- diffusivity_gel * 3600
    DEh <- diffusivity_epithelium * 3600
    DSh <- diffusivity_stroma * 3600
    # Method-of-lines mesh: nG=5 gel, nE=5 epithelium, nS=25 stroma
    # equal-width cells within each layer. dx recomputed from the thickness
    # parameters so hE can be varied (Table 3) without re-meshing.
    dxG <- thickness_gel_half_layer / 5
    dxE <- thickness_epithelium / 5
    dxS <- thickness_stroma / 25
    # Cell volumes (cm^3 = mL): cross-sectional area A times cell width.
    vG <- sa_mucosa * dxG
    vE <- sa_mucosa * dxE
    vS <- sa_mucosa * dxS
    # Face conductances D*A/dx (mL/hr); interface faces use the series
    # resistance of the two half-cells. Both interface partition coefficients
    # are unity (Table 1 phiGE = 1; text takes the partition 'of unity'), so
    # concentration is continuous across the gel-epithelium and
    # epithelium-stroma faces (Eq. 2b, 2c with phi = 1).
    condG <- sa_mucosa * DGh / dxG
    condE <- sa_mucosa * DEh / dxE
    condS <- sa_mucosa * DSh / dxS
    condGE <- sa_mucosa / (dxG / (2 * DGh) + dxE / (2 * DEh))
    condES <- sa_mucosa / (dxE / (2 * DEh) + dxS / (2 * DSh))
    
    # Local concentrations (ng/mL) = slab amount / slab volume
    cg1 <- gel_slab1 / vG
    cg2 <- gel_slab2 / vG
    cg3 <- gel_slab3 / vG
    cg4 <- gel_slab4 / vG
    cg5 <- gel_slab5 / vG
    ce1 <- epithelium_slab1 / vE
    ce2 <- epithelium_slab2 / vE
    ce3 <- epithelium_slab3 / vE
    ce4 <- epithelium_slab4 / vE
    ce5 <- epithelium_slab5 / vE
    cs1 <- stroma_slab1 / vS
    cs2 <- stroma_slab2 / vS
    cs3 <- stroma_slab3 / vS
    cs4 <- stroma_slab4 / vS
    cs5 <- stroma_slab5 / vS
    cs6 <- stroma_slab6 / vS
    cs7 <- stroma_slab7 / vS
    cs8 <- stroma_slab8 / vS
    cs9 <- stroma_slab9 / vS
    cs10 <- stroma_slab10 / vS
    cs11 <- stroma_slab11 / vS
    cs12 <- stroma_slab12 / vS
    cs13 <- stroma_slab13 / vS
    cs14 <- stroma_slab14 / vS
    cs15 <- stroma_slab15 / vS
    cs16 <- stroma_slab16 / vS
    cs17 <- stroma_slab17 / vS
    cs18 <- stroma_slab18 / vS
    cs19 <- stroma_slab19 / vS
    cs20 <- stroma_slab20 / vS
    cs21 <- stroma_slab21 / vS
    cs22 <- stroma_slab22 / vS
    cs23 <- stroma_slab23 / vS
    cs24 <- stroma_slab24 / vS
    cs25 <- stroma_slab25 / vS
    
    # Diffusive fluxes between adjacent cells (ng/hr), positive from the gel
    # centreline (x = 0, zero-flux symmetry, Eq. 2a) down toward the stroma.
    Jg1 <- condG * (cg1 - cg2)
    Jg2 <- condG * (cg2 - cg3)
    Jg3 <- condG * (cg3 - cg4)
    Jg4 <- condG * (cg4 - cg5)
    Jge <- condGE * (cg5 - ce1)
    Je1 <- condE * (ce1 - ce2)
    Je2 <- condE * (ce2 - ce3)
    Je3 <- condE * (ce3 - ce4)
    Je4 <- condE * (ce4 - ce5)
    Jes <- condES * (ce5 - cs1)
    Js1 <- condS * (cs1 - cs2)
    Js2 <- condS * (cs2 - cs3)
    Js3 <- condS * (cs3 - cs4)
    Js4 <- condS * (cs4 - cs5)
    Js5 <- condS * (cs5 - cs6)
    Js6 <- condS * (cs6 - cs7)
    Js7 <- condS * (cs7 - cs8)
    Js8 <- condS * (cs8 - cs9)
    Js9 <- condS * (cs9 - cs10)
    Js10 <- condS * (cs10 - cs11)
    Js11 <- condS * (cs11 - cs12)
    Js12 <- condS * (cs12 - cs13)
    Js13 <- condS * (cs13 - cs14)
    Js14 <- condS * (cs14 - cs15)
    Js15 <- condS * (cs15 - cs16)
    Js16 <- condS * (cs16 - cs17)
    Js17 <- condS * (cs17 - cs18)
    Js18 <- condS * (cs18 - cs19)
    Js19 <- condS * (cs19 - cs20)
    Js20 <- condS * (cs20 - cs21)
    Js21 <- condS * (cs21 - cs22)
    Js22 <- condS * (cs22 - cs23)
    Js23 <- condS * (cs23 - cs24)
    Js24 <- condS * (cs24 - cs25)
    
    # Blood input rate = integral of the stromal loss term kB*CS over the
    # stromal volume (Eq. 3a MdotSB); each slab contributes kB * amount.
    MdotSB <- k_stroma_central * (stroma_slab1 + stroma_slab2 + stroma_slab3 + stroma_slab4 + stroma_slab5 + stroma_slab6 + stroma_slab7 + stroma_slab8 + stroma_slab9 + stroma_slab10 + stroma_slab11 + stroma_slab12 + stroma_slab13 + stroma_slab14 + stroma_slab15 + stroma_slab16 + stroma_slab17 + stroma_slab18 + stroma_slab19 + stroma_slab20 + stroma_slab21 + stroma_slab22 + stroma_slab23 + stroma_slab24 + stroma_slab25)
    
    # Gel layer (Eq. 1a): diffusion + first-order dilution/leakage loss kD.
    # Cell 1 is at the gel centreline with a zero-flux (reflecting) outer face.
    d/dt(gel_slab1) <- -Jg1 - k_gel_dilution * gel_slab1
    d/dt(gel_slab2) <- Jg1 - Jg2 - k_gel_dilution * gel_slab2
    d/dt(gel_slab3) <- Jg2 - Jg3 - k_gel_dilution * gel_slab3
    d/dt(gel_slab4) <- Jg3 - Jg4 - k_gel_dilution * gel_slab4
    d/dt(gel_slab5) <- Jg4 - Jge - k_gel_dilution * gel_slab5
    # Epithelium (Eq. 1b): pure diffusion, no loss term.
    d/dt(epithelium_slab1) <- Jge - Je1
    d/dt(epithelium_slab2) <- Je1 - Je2
    d/dt(epithelium_slab3) <- Je2 - Je3
    d/dt(epithelium_slab4) <- Je3 - Je4
    d/dt(epithelium_slab5) <- Je4 - Jes
    # Stroma (Eq. 1c): diffusion + first-order loss kB to blood/lymphatics.
    # The deepest cell has a zero-flux (reflecting) far face (Eq. 2d).
    d/dt(stroma_slab1) <- Jes - Js1 - k_stroma_central * stroma_slab1
    d/dt(stroma_slab2) <- Js1 - Js2 - k_stroma_central * stroma_slab2
    d/dt(stroma_slab3) <- Js2 - Js3 - k_stroma_central * stroma_slab3
    d/dt(stroma_slab4) <- Js3 - Js4 - k_stroma_central * stroma_slab4
    d/dt(stroma_slab5) <- Js4 - Js5 - k_stroma_central * stroma_slab5
    d/dt(stroma_slab6) <- Js5 - Js6 - k_stroma_central * stroma_slab6
    d/dt(stroma_slab7) <- Js6 - Js7 - k_stroma_central * stroma_slab7
    d/dt(stroma_slab8) <- Js7 - Js8 - k_stroma_central * stroma_slab8
    d/dt(stroma_slab9) <- Js8 - Js9 - k_stroma_central * stroma_slab9
    d/dt(stroma_slab10) <- Js9 - Js10 - k_stroma_central * stroma_slab10
    d/dt(stroma_slab11) <- Js10 - Js11 - k_stroma_central * stroma_slab11
    d/dt(stroma_slab12) <- Js11 - Js12 - k_stroma_central * stroma_slab12
    d/dt(stroma_slab13) <- Js12 - Js13 - k_stroma_central * stroma_slab13
    d/dt(stroma_slab14) <- Js13 - Js14 - k_stroma_central * stroma_slab14
    d/dt(stroma_slab15) <- Js14 - Js15 - k_stroma_central * stroma_slab15
    d/dt(stroma_slab16) <- Js15 - Js16 - k_stroma_central * stroma_slab16
    d/dt(stroma_slab17) <- Js16 - Js17 - k_stroma_central * stroma_slab17
    d/dt(stroma_slab18) <- Js17 - Js18 - k_stroma_central * stroma_slab18
    d/dt(stroma_slab19) <- Js18 - Js19 - k_stroma_central * stroma_slab19
    d/dt(stroma_slab20) <- Js19 - Js20 - k_stroma_central * stroma_slab20
    d/dt(stroma_slab21) <- Js20 - Js21 - k_stroma_central * stroma_slab21
    d/dt(stroma_slab22) <- Js21 - Js22 - k_stroma_central * stroma_slab22
    d/dt(stroma_slab23) <- Js22 - Js23 - k_stroma_central * stroma_slab23
    d/dt(stroma_slab24) <- Js23 - Js24 - k_stroma_central * stroma_slab24
    d/dt(stroma_slab25) <- Js24 - k_stroma_central * stroma_slab25
    # Blood plasma (Eq. 3a): input from stroma, first-order loss kL.
    d/dt(central) <- MdotSB - kel * central
    
    # Depth-averaged (volume-averaged) concentrations per compartment (ng/mL).
    Cgel <- (gel_slab1 + gel_slab2 + gel_slab3 + gel_slab4 + gel_slab5) / (sa_mucosa * thickness_gel_half_layer)
    Cepi <- (epithelium_slab1 + epithelium_slab2 + epithelium_slab3 + epithelium_slab4 + epithelium_slab5) / (sa_mucosa * thickness_epithelium)
    Cstroma <- (stroma_slab1 + stroma_slab2 + stroma_slab3 + stroma_slab4 + stroma_slab5 + stroma_slab6 + stroma_slab7 + stroma_slab8 + stroma_slab9 + stroma_slab10 + stroma_slab11 + stroma_slab12 + stroma_slab13 + stroma_slab14 + stroma_slab15 + stroma_slab16 + stroma_slab17 + stroma_slab18 + stroma_slab19 + stroma_slab20 + stroma_slab21 + stroma_slab22 + stroma_slab23 + stroma_slab24 + stroma_slab25) / (sa_mucosa * thickness_stroma)
    # Simulated biopsy = epithelium + full stroma averaged over their combined
    # depth (standard 3 mm punch = 0.02 cm epithelium + 0.28 cm stroma).
    Cbiopsy <- (epithelium_slab1 + epithelium_slab2 + epithelium_slab3 + epithelium_slab4 + epithelium_slab5 + stroma_slab1 + stroma_slab2 + stroma_slab3 + stroma_slab4 + stroma_slab5 + stroma_slab6 + stroma_slab7 + stroma_slab8 + stroma_slab9 + stroma_slab10 + stroma_slab11 + stroma_slab12 + stroma_slab13 + stroma_slab14 + stroma_slab15 + stroma_slab16 + stroma_slab17 + stroma_slab18 + stroma_slab19 + stroma_slab20 + stroma_slab21 + stroma_slab22 + stroma_slab23 + stroma_slab24 + stroma_slab25) / (sa_mucosa * (thickness_epithelium + thickness_stroma))
    # Plasma concentration (ng/mL): blood amount / VB, VB in L -> mL.
    Cc <- central / (vc * 1000)
    
    # Initial condition: the gel is loaded uniformly at C0 (Eq. 2e); the
    # epithelium, stroma and blood start drug-free (Eq. 2f, 2g).
    gel_slab1(0) <- conc_gel_loaded * sa_mucosa * thickness_gel_half_layer / 5
    gel_slab2(0) <- conc_gel_loaded * sa_mucosa * thickness_gel_half_layer / 5
    gel_slab3(0) <- conc_gel_loaded * sa_mucosa * thickness_gel_half_layer / 5
    gel_slab4(0) <- conc_gel_loaded * sa_mucosa * thickness_gel_half_layer / 5
    gel_slab5(0) <- conc_gel_loaded * sa_mucosa * thickness_gel_half_layer / 5
  })
}
