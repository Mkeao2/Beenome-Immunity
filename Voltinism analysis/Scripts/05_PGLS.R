
#read in data
dat <- fread("Voltinism analysis/EarlGreyESA.csv")
tree <- read.tree("Voltinism analysis/Source data files/Beenome100_330t_BUSCO_Dated_FinalTree_7Aug2026.tre")

#make first column species name row names
dat2 <- dat %>%
  column_to_rownames(var = "Species")

#make sure names match
name.check <- name.check(tree, dat2)
name.check

#drop tips if necessary
tips <- species_list <- c(
  "Ammophila_pubescens",
  "Andrena_aliciae",
  "Andrena_amphibola",
  "Andrena_astragali",
  "Andrena_barbilabris",
  "Andrena_cerasifolii",
  "Andrena_clarkella",
  "Andrena_helianthi",
  "Andrena_lawrencei",
  "Andrena_milwaukeensis",
  "Andrena_miserabilis",
  "Andrena_scotica",
  "Andrena_vicina",
  "Anopheles_gambiae",
  "Anthidium_manicatum",
  "Anthidium_oblongatum",
  "Anthidium_palmarum",
  "Anthidium_tenuiflorae",
  "Anthidium_xuezhongi",
  "Anthoglossa_nigrocincta",
  "Anthophora_californica",
  "Anthophora_peritomae",
  "Apis_andreniformis",
  "Ashmeadiella_sp_nov_az1",
  "Augochloropsis_metallica",
  "Bombus_affinis",
  "Bombus_bifarius",
  "Bombus_bimaculatus",
  "Bombus_dahlbomii",
  "Bombus_ephippiatus",
  "Bombus_fervidus",
  "Bombus_flavifrons",
  "Bombus_fraternus",
  "Bombus_huntii",
  "Bombus_insularis",
  "Bombus_jonellus",
  "Bombus_lantschouensis",
  "Bombus_lucorum",
  "Bombus_melanopygus",
  "Bombus_monticola",
  "Bombus_occidentalis",
  "Bombus_patagiatus",
  "Bombus_pensylvanicus",
  "Bombus_rufofasciatus",
  "Bombus_sitkensis",
  "Bombus_sonorus",
  "Bombus_sylvicola",
  "Bombus_terricola",
  "Bombus_vancouverensis_nearcticus",
  "Bombus_vandykei",
  "Bombyx_mori",
  "Brachymelecta_larreae",
  "Brachynomada_nimia",
  "Caenaugochlora_inermis",
  "Calliopsis_andreniformis",
  "Caupolicana_electa",
  "Caupolicana_yarrowi_2",
  "Centris_agilis",
  "Centris_flavofasciata",
  "Centris_inermis",
  "Centris_nitida",
  "Centris_obsoleta",
  "Centris_pallida",
  "Centris_rhodopus",
  "Ceratina_cockerelli",
  "Cerceris_ruficornis",
  "Coelioxys_galactiae",
  "Coelioxys_octodentatus",
  "Coelioxys_rufitarsis",
  "Coelioxys_sayi",
  "Colletes_inaequalis",
  "Colletes_latitarsis",
  "Colletes_simulans",
  "Colletes_ultravalidus",
  "Ctenocolletes_nigricans",
  "Ctenocolletes_smaragdinus",
  "Ctenocolletes_tricolor",
  "Deltoptila_montezuma_nsp",
  "Diadasia_enavata",
  "Dieunomia_bolliana",
  "Dieunomia_heteropoda",
  "Dieunomia_nevadensis",
  "Dioxys_pacifica",
  "Drosophila_melanogaster",
  "Dufourea_longiceps",
  "Dufourea_trochantera",
  "Epeolus_pusillus",
  "Epeolus_scutellaris",
  "Ericrocis_lata",
  "Eucera_mavromoustakisi",
  "Eufriesea_mexicana",
  "Euglossa_dilemma",
  "Euglossa_viridissima",
  "Eulaema_meriana",
  "Eulaema_nigrita",
  "Eulaema_polychroma",
  "Eulonchopria_punctatissima",
  "Exaerete_frontalis",
  "Fidelia_ulrikeae",
  "Florilegus_condignus_2",
  "Frieseomelitta_nigra",
  "Gaesischia_exul",
  "Habropoda_laboriosa",
  "Habropoda_pallida",
  "Halictus_parallelus",
  "Halictus_tripartitus",
  "Heriades_leavitti",
  "Hesperapis_oraria",
  "Hesperapis_rhodocerata",
  "Holcopasites_calliopsidis",
  "Hoplitis_louisae",
  "Hylaeus_anthracinus",
  "Hylaeus_dilatatus",
  "Hylaeus_inquilina",
  "Hylaeus_ornatus",
  "Hylaeus_pictipes",
  "Hylaeus_punctatus",
  "Hylaeus_volcanicus",
  "Lasioglossum_callidum",
  "Lasioglossum_cephalotes",
  "Lasioglossum_gotham",
  "Lasioglossum_imitatum",
  "Lasioglossum_lionotus",
  "Lasioglossum_lustrans",
  "Lasioglossum_subviridatum",
  "Lasioglossum_zephyrum",
  "Lithurgopsis_echinocacti",
  "Macropis_nuda",
  "Macrotera_arcuata",
  "Martinapis_luteicornis",
  "Megachile_albitarsis",
  "Megachile_campanulae",
  "Megachile_frigida",
  "Megachile_latimanus",
  "Megachile_petulans",
  "Megachile_rugifrons",
  "Megandrena_enceliae",
  "Megandrena_mentzeliae",
  "Melissodes_comptoides",
  "Melitoma_taurea",
  "Mesoxaea_nigerrima",
  "Mexalictus_arizonensis",
  "Mohavena_yucaipa",
  "Myrmecia_vindex",
  "Nasonia_vitripennis",
  "Nomada_cressonii",
  "Nomada_imbricata",
  "Nomada_luteoloides",
  "Nomada_obliterata",
  "Nomada_vicina",
  "Nomada_vincta",
  "Nomia_melanderi",
  "Novomessor_ensifer",
  "Nysson_spinosus",
  "Oreopasites_vanduzeei",
  "Osmia_cornifrons",
  "Osmia_taurus",
  "Panurginus_polytrichus",
  "Paragapostemon_coelestinus",
  "Pararhophites_quadratus",
  "Paratetrapedia_moesta",
  "Pemphredon_lugubris",
  "Perdita_georgica",
  "Perdita_maritima",
  "Perdita_meconis_pabco",
  "Perdita_robustula",
  "Perdita_sphaeralceae",
  "Plebeia_jatiformis",
  "Promelitta_alboclypeata",
  "Protandrena_mexicanorum",
  "Protandrena_neomexicanus",
  "Protandrena_passiflorae",
  "Protosmia_rubifloris",
  "Protoxaea_gloriosa",
  "Pseudomasaris_zonalis",
  "Pulverro_laevis",
  "Scaptotrigona_hellwegeri",
  "Solenopsis_invicta",
  "Sphecodes_ephippius",
  "Sphecodes_pecosensis",
  "Stelis_foederalis_aff",
  "Stelis_lateralis",
  "Steniolia_obliqua",
  "Svastra_aegis",
  "Svastra_machaerantherae_cf",
  "Svastra_petulca",
  "Tetragona_ziegleri",
  "Townsendiella_pulchra",
  "Trachusa_mitchelli",
  "Tribolium_castaneum",
  "Triepeolus_distinctus",
  "Triepeolus_kathrynae",
  "Triepeolus_pectoralis",
  "Triepeolus_verbesinae",
  "Vespula_germanica",
  "Xenoglossa_angustior",
  "Xenoglossa_exquisita",
  "Xenoglossa_pacifica",
  "Xenoglossa_pruinosa",
  "Xylocopa_dejeanii",
  "Xylocopa_tabaniformis_parkonsinae",
  "Xylocopa_wilmattae"
)
  
trimmed_tree <- drop.tip(tree, tip = tips)

# get total % RE 
dat3 <- dat2 %>%
  mutate(
    percent_RE = rowSums(
      across(c(
        DNA_Pct_Genome,
        LINE_Pct_Genome,
        LTR_Pct_Genome,
        SINE_Pct_Genome,
        Unclassified_Pct_Genome,
        Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome,
        Rolling_Circle_Pct_Genome,
        Penelope_Pct_Genome
      )),
      na.rm = TRUE
    )
  )

#check normality of traits
qqnorm(dat3$percent_RE)
qqline(dat3$percent_RE, col = "red")

#log transform
dat_log <- dat3 %>%
  mutate(
    across(
      where(is.numeric) & !starts_with("Voltinism") & !starts_with("Voltinsm"),
      log
    )
  )

#make matrix for PGLS
mat <- corBrownian(phy = trimmed_tree, form = ~ species)# construct matrix
mat

#make voltinism a factor
dat_log$Voltinism <- factor(
  dat_log$Voltinism,
  levels = c("1", "2", "3") #0 = univoltine, 1 = bi or multivoltine
)


#change species names back from row names to column 
dat_log <- dat_log %>%
  rownames_to_column(var = "species")

#fit models - run for Genome size, percent_RE, and voltinism
model<-gls(Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome~Voltinism, data=Halictidae, correlation=mat)
model_interaction<-gls(percent_RE~Family * Genome_Size, data=dat_log2, correlation=mat)
summary(model)


#plot relationship (continuous)
plot(
  Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome ~ Voltinism,
  data = dat_log,
  pch = 1,
  col = "#8050A0",    
  xlab = "Log RE content %",
  ylab = "Log Genome Size",
  main = "",
  bty = "l"
)
abline(
  model,
  lwd = 2,
  col = "#00A6A6",  
)


# Boxplot
plot(
  Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome ~ Voltinism,
  data = dat_log,
  col = "white",
  border = "black",   # Teal boxplots
  xlab = "Voltinism",
  ylab = "Log RE content %",
  main = "",
  bty = "l",
  outline = FALSE
)

# Overlay individual data points
stripchart(
  Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome ~ Voltinism,
  data = dat_log,
  vertical = TRUE,
  method = "jitter",
  jitter = 0.15,
  pch = 1,              # Open circles
  col = "#8050A0",      # Purple
  cex = 1.1,
  lwd = 1.2,
  add = TRUE
)


#run models for genome size and all other repeat categories

# Select repeat-element categories
variables <- c(
  "LINE_Pct_Genome",
  "LTR_Pct_Genome",
  "SINE_Pct_Genome",
  "Other_Simple_Repeat_Microsatellite_RNA_Pct_Genome",
  "Rolling_Circle_Pct_Genome",
  "Penelope_Pct_Genome"
)

# join by family 

dat_log_families <- dat_log %>%
  select(-any_of("Family")) %>%
  mutate(species_key = tolower(trimws(species))) %>%
  left_join(
    Fam %>%
      mutate(
        species_key = tolower(gsub("\\s+", "_", trimws(Species)))
      ) %>%
      select(species_key, Family) %>%
      distinct(species_key, .keep_all = TRUE),
    by = "species_key"
  ) %>%
  select(-species_key)

# Check family assignments
table(dat_log_families$Family, useNA = "ifany")


# Keep only Apidae and Halictidae
dat_sub <- dat_log %>%
 filter(Family %in% c("Apidae", "Halictidae")) 

# Fit separate PGLS models for each family
family_results <- split(
  dat_log_families,
  dat_log_families$Family
) %>%
  imap_dfr(function(dat, family_name) {
    
    # Keep species present in the tree with complete data
    dat <- dat %>%
      filter(
        species %in% trimmed_tree$tip.label,
        is.finite(Genome_Size),
        !is.na(Voltinism)
      ) %>%
      mutate(Voltinism = droplevels(factor(Voltinism))) %>%
      distinct(species, .keep_all = TRUE)
    
    # Skip families with fewer than 3 species
    # or fewer than 2 voltinism categories
    if (nrow(dat) < 3 ||
        n_distinct(dat$Voltinism) < 2) {
      message("Skipping ", family_name, ": insufficient data")
      return(NULL)
    }
    
    # Prune tree to species in this family
    family_tree <- keep.tip(
      trimmed_tree,
      dat$species
    )
    
    # Order data to match tree tips
    dat <- dat[
      match(family_tree$tip.label, dat$species),
      ,
      drop = FALSE
    ]
    
    # Phylogenetic correlation
    mat <- corBrownian(
      value = 1,
      phy = family_tree,
      form = ~ species
    )
    
    # Fit PGLS models
    model <- gls(
      percent_RE ~ Voltinism,
      data = dat,
      correlation = mat,
      method = "ML"
    )
    
    model_null <- gls(
      percent_RE ~ 1,
      data = dat,
      correlation = mat,
      method = "ML"
    )
    
    # Likelihood ratio test
    comparison <- anova(model_null, model)
    
    tibble(
      Family = family_name,
      n = nrow(dat),
      LR = comparison$L.Ratio[2],
      p_value = comparison$`p-value`[2]
    )
  })

# View results
family_results

# Check species counts by family and voltinism
table(
  dat_log_families$Family,
  dat_log_families$Voltinism
)


# Pairwise comparisons
family_data <- split(dat_log_families, dat_log_families$Family)
list2env(family_data, envir = .GlobalEnv)

emm <- emmeans(model, ~ Voltinism)
pairs(emm, adjust = "holm")

