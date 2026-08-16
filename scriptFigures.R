library(ape)
library(phytools)
library(CompQuadForm)
library(Qapprox)
library(palaeoverse)

#replace "/home/gilles/Dropbox/EmpiricalMomentsReconstruction/submission" by your own working directory
setwd("/home/gilles/Dropbox/EmpiricalMomentsReconstruction/submission")

#If remotes is not installed, uncomment the following line
#install.packages("remotes")


remotes::install_github(
  "gilles-didier/PhyloTraitDynamics",
  subdir = "PhyloTraitDynamics"
)

library(PhyloTraitDynamics)

remotes::install_github(
  "gilles-didier/PastMoments",
  subdir = "PastMoments"
)
library(PastMoments)

##########################################################################
##################### Figure 1
##########################################################################

tree <- read.tree(text = "(((A:0.2,B:0.2):0.3,C:0.4):0.5,(D:0.8, E:0.4):0.2);")
df <- fixed_tree_simulate_brownian_realization(tree, sigma2 = 100, time_step=0.001, seed=55555)
pdf(file = "Figure1.pdf", width = 10, height = 7.5)
fixed_tree_plot_brownian_realization(df, cex=1.3)
dev.off()


##########################################################################
##################### Cetacea dataset
##########################################################################

library(geiger)
data(whales)
prepared <- prepare_tree_trait(whales$phy, whales$dat[,2])
tree = make_tips_contemporaneous(prepared$tree,prepared$tree$tip.label)
trait = prepared$trait
clades <- list(
  Physeteroidea = c(
    "Kogia_breviceps_KBU72040__",
    "Kogia_simus_AF304072",
    "Physeter_catodon_X75589"
  ),

  Platanistidae = c(
    "Platanista_gangetica_AF304070_",
    "Platanista_minor_X92543"
  ),

  Ziphiidae = c(
    "Tasmacetus_shepherdi_AF334484",
    "Mesoplodon_ginkgodens_AY579544",
    "Mesoplodon_europaeus_X92537",
    "Mesoplodon_bowdoini_AY579536",
    "Mesoplodon_stejnegeri_AY579554",
    "Mesoplodon_grayi_AY579546",
    "Mesoplodon_densirostris_X92536",
    "Mesoplodon_hectori_AY228109_",
    "Mesoplodon_bidens_X92538",
    "Mesoplodon_mirus_AY579552",
    "Mesoplodon_layardii_AY579550",
    "Indopacetus_pacificus_AY162441_AY162442__",
    "Hyperoodon_planifrons_AY579559",
    "Hyperoodon_ampullatus_X92539",
    "Berardius_bairdii_X92541",
    "Berardius_arnuxii_AY579565",
    "Ziphius_cavirostris_AF304075__"
  ),

  Delphinidae = c(
    "Stenella_longirostris_AF084103",
    "Sousa_chinensis_AF084080",
    "Stenella_attenuata_AF084096",
    "Lagenodelphis_hosei_AF084099__",
    "Delphinus_delphis_AF084085_",
    "Stenella_clymene_AF084083",
    "Stenella_coeruleoalba_AF084082__",
    "Stenella_frontalis_AF084090",
    "Tursiops_aduncus_AF084091__",
    "Tursiops_truncatus_AF084095_",
    "Sotalia_fluviatilis_AF304067",
    "Steno_bredanensis_AF084077",
    "Lissodelphis_borealis_AF084064",
    "Lagenorhynchus_obliquidens_AF084067",
    "_Lagenorhynchus_obscurus_AY257161",
    "Cephalorhynchus_heavisidii_AF084070__",
    "Cephalorhynchus_commersonii_AF084073",
    "Cephalorhynchus_hectori_AF084071",
    "Lagenorhynchus_australis_AF084069",
    "Lagenorhynchus_cruciger_AF084068",
    "Lagenorhynchus_albirostris",
    "Lagenorhynchus_acutus_AF084075",
    "Feresa_attenuata_AF084052",
    "Globicephala_macrorhynchus_AF084055",
    "Globicephala_melas_AF084056",
    "Grampus_griseus_AF084059",
    "Pseudorca_crassidens__AF084057",
    "Orcaella_brevirostris_AF084063",
    "Orcinus_orca_AF084061"
  ),

  Phocoenidae = c(
    "Phocoenoides_dalli_PDU09679",
    "Phocoena_phocoena_PPU72039",
    "Phocoena_dioptrica_ADU09681",
    "Phocoena_spinipinnis_PSU09676",
    "Phocoena_sinus_AF084051",
    "Neophocaena_phocaenoides_AF334489"
  ),

  Monodontidae = c(
    "Monodon_monoceros_MMU72038",
    "Delphinapterus_leucas_DLU72037"
  ),

  Iniidae = c(
    "Inia_geoffrensis_geoffrensis_AF334485",
    "Inia_geoffrensis_boliviensis_AF334487"
  ),

  Balaenidae = c(
    "Balaena_mysticetus",
    "Eubalaena_australis",
    "Balaena_glacialis_X75587"
  ),

  Balaenopteridae_sl = c(
    "Balaenoptera_acutorostrata",
    "Balaenoptera_musculus",
    "Balaenoptera_borealis_X75582",
    "Balaenoptera_edeni_X75583",
    "Balaenoptera_omurai",
    "Eschrichtius_robustus_X75585",
    "Balaenoptera_physalus",
    "Megaptera_novaeangliae_X75584"
  )
)


clades_coarse <- list(
  Ziphiidae = clades$Ziphiidae,
  Delphinidae = clades$Delphinidae,
  Mysticeti = c("Caperea_marginata_X75586",
    clades$Balaenidae,
    clades$Balaenopteridae_sl
  )
)

result_all <- reconstruct_empirical_moments(
    tree,
    trait,
	mean_probs = c(0.25, 0.75),
    variance_probs = c(0.25, 0.50, 0.75),
    verbose = TRUE
)
result_clades <- reconstruct_empirical_moments(
    tree,
    trait,
    clades = clades_coarse,
    variance_probs = c(0.25, 0.50, 0.75),
    verbose = TRUE
)

colors <- make_clade_colors(names(clades_coarse))

##########################################################################
##################### Figure 2
##########################################################################

pdf(file = "Figure2.pdf", width = 15, height = 15)
plot(
result_all,
panels = c("tree", "mean", "variance"),
colors = NULL,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "conditional_quantiles",
mean_envelope_style = "ribbon",
variance_envelope_style = "ribbon",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
variance_display = "both",
common_style = list(cex.lab = 4, cex.axis = 3.5,  cex.legend = 4),
mean_style = list(),
variance_style = list(),
time_start = NULL,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 15,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body length (log)", cex.lab = 2.5, cex.axis = 2),
xlab="Time before present (Ma)",
legend_pos = "topleft"
)
dev.off()

##########################################################################
##################### Figure 3
##########################################################################

pdf(file = "Figure3.pdf", width = 15, height = 15)
plot(
result_clades,
panels = c("tree", "mean", "variance"),
colors = colors,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "conditional_quantiles",
mean_envelope_style = "ribbon",
variance_envelope_style = "ribbon",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
variance_display = "both",
common_style = list(cex.lab = 4, cex.axis = 3.5,  cex.legend = 4),
mean_style = list(),
variance_style = list(),
time_start = 7,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 15,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body length (log)", cex.lab = 2.5, cex.axis = 2),
xlab="Time before present (Ma)",
legend_pos = "bottomleft"
)
dev.off()

##########################################################################
##################### Figure 4
##########################################################################

pdf(file = "Figure4.pdf", width = 15, height = 15)
plot(
result_clades,
panels = c("tree", "mean"),
colors = colors,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "expected_sd",
mean_envelope_style = "both",
variance_envelope_style = "none",
variance_display = "none",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
mean_style = list(ylab = "Body length (log)"),
variance_style = list(),
time_start = 7,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 15,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
common_style = list(halo_style = "hatched", halo_alpha = 0.2, hatch_density = 20, hatch_angle = 45, cex.lab = 3, cex.axis = 2.5,  cex.legend = 3), 
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body length (log)", cex.lab = 2., cex.axis = 1.5),
xlab="Time before present (Ma)",
legend_pos = "topleft"
)
dev.off()


##########################################################################
##################### Figure 5
##########################################################################
result_comparison <- result_clades
all_rows <- result_all$data[
      result_all$data$quantity == "empirical_variance",
      ,
      drop = FALSE
  ]
all_rows$clade <- "all"

result_comparison$data <- rbind(
  result_comparison$data,
  all_rows
)

result_comparison$clades <- c(
  list(all = result_all$tree$tip.label),
  result_comparison$clades
)
colors_comparison <- c(all = "black", colors)

pdf(file = "Figure5.pdf", width = 15, height = 7)
plot(
result_comparison,
panels = c("disparity_level"),
colors = colors_comparison,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "conditional_quantiles",
mean_envelope_style = "ribbon",
variance_envelope_style = "ribbon",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
variance_display = "both",
common_style = list(cex.lab = 2.5, cex.axis = 2,  cex.legend = 2),
mean_style = list(),
variance_style = list(),
time_start = NULL,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 15,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body length (log)", cex.lab = 2, cex.axis = 1.5), 
xlab="Time before present (Ma)",
legend_pos = "bottomleft"
)
dev.off()



##########################################################################
##################### Mammals dataset
##########################################################################


tree <- read.tree("/home/gilles/Dropbox/EmpiricalMomentsReconstruction/data/mammal/mammal.phy")
data <- read.csv("/home/gilles/Dropbox/EmpiricalMomentsReconstruction/data/mammal/mammal_mass.csv")
prepared <- prepare_tree_trait(tree, data, trait_col="mean", taxa_col="Taxon")
depths <- compute_node_depths(prepared$tree)
tree = make_tips_contemporaneous(prepared$tree,prepared$tree$tip.label[which(depths[1:length(prepared$tree$tip.label)]>max(depths)-0.0001)])
trait = prepared$trait

result_all <- reconstruct_empirical_moments(
    tree = tree,
    trait = trait,
	quantities = c("mean", "variance", "disparity_level"),
	mean_probs = c(0.25, 0.75),
    variance_probs = c(0.25, 0.50, 0.75),
    verbose = TRUE
)


##########################################################################
##################### Figure 6
##########################################################################

pdf(file = "Figure6.pdf", width = 15, height = 17)
plot(
result_all,
panels = c("tree", "mean", "variance"),
colors = NULL,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "conditional_quantiles",
mean_envelope_style = "ribbon",
variance_envelope_style = "ribbon",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
variance_display = "both",
common_style = list(cex.lab = 4, cex.axis = 3.5,  cex.legend = 4),
mean_style = list(),
variance_style = list(),
time_start = NULL,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 0L,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body mass (log)", cex.lab = 2.5, cex.axis = 2),
geological_scale = TRUE,
geological_background_alpha = 0.20,
geological_rank = c("period", "era"),
legend_pos = "topleft"
)
dev.off()

##########################################################################
##################### Figure 7
##########################################################################

pdf(file = "Figure7.pdf", width = 15, height = 7)
plot(
result_all,
panels = c("disparity_level"),
colors = NULL,
palette = "Dark 3",
mean_display = "expectation",
mean_envelope = "conditional_quantiles",
mean_envelope_style = "ribbon",
variance_envelope_style = "ribbon",
mean_envelope_probs = NULL,
variance_envelope_probs = NULL,
variance_display = "both",
common_style = list(cex.lab = 2.5, cex.axis = 2,  cex.legend = 2),
mean_style = list(),
variance_style = list(),
time_start = NULL,
xlim = NULL,
time_orientation = "before_present",
present_time = NULL,
bands = NULL,
n_bands = 0L,
band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
tree_style = list(tree_fraction = 0.25, trait_axis_label = "Body mass (log)"),
geological_scale = TRUE,
geological_background_alpha = 0.20,
geological_rank = c("period", "era"),
legend_pos = NULL
)
dev.off()
