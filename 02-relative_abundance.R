##Overview: using rarefied phyloseq objects to look at relative abundance measures
## relative abundance and visualization
#load necessary packages
library(ggplot2)
library(phyloseq)
library(here)
library(fantaxtic)
library(ggpubr)
library(ggpubfigs)
library(dplyr)
library(rstatix)
library(broom)
library(tidyr)
library(ggh4x)

#set seed for reproducibility
set.seed(123)


## load phyloseq object
ps <- readRDS(here::here("output/og.ps.rds"))
ps.rare <- rarefy_even_depth(ps, sample.size = 2008, rngseed = 999) #97 ASVs removed, 16 samples removed
saveRDS(ps.rare, here::here("output/ps.rare.rds"))

ps.rare <- readRDS(here::here("output/ps.rare.rds"))


####let's subset to just look at ticks (not soil)

ticks <- subset_samples(ps.rare, Type=="BLT")
nonrare.ticks <- subset_samples(ps, Type=="BLT") #just to see if we lose any EPF


## Transform to relative abundance ====
ps.trans <- transform_sample_counts(ticks, function(OTU) (OTU/sum(OTU)*100))
#check sample sums to 100
sample_sums(ps.trans)

#rename the NAs to higher taxa level
# Fill in names for NA taxa, not including their rank
ps.trans <- name_na_taxa(ps.trans, include_rank = FALSE, na_label = "Unclassified <tax>")
tax_table(ps.trans)

#sample colors
sample_colors <- c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F","#EDC948","#B07AA1","#FF9DA7","#9C755F","darkblue","#BAB0AC","#AA4499","#661100","black")
rev_sample_colors <- rev(c("#4E79A7","#F28E2B","#E15759","#76B7B2","#59A14F","#EDC948","#B07AA1","#FF9DA7","#9C755F","darkblue","#BAB0AC","#AA4499","#661100","black"))
tol12 <- c("#332288", "#6699CC", "#88CCEE", "#44AA99", "#117733", "#999933", 
           "#DDCC77", "#661100", "#CC6677", "#AA4499", "#882255", "#CCBB44","black") 



#melt at genus level
ps_trans_genus_melt <- ps.trans %>%
  tax_glom(taxrank = "Genus") %>%
  psmelt()

#get genera with mean relative abundance >1% across all samples
genus_sum <- ps_trans_genus_melt %>% group_by(Genus) %>% dplyr::summarise(Average = mean(Abundance), sd = sd(Abundance), min = min(Abundance), max = max(Abundance))
genus_sub <- genus_sum[which(genus_sum$Average > 1),]
gen_names <- genus_sub$Genus
gen_names

write.csv(genus_sub, here::here("output/top_relabund_genera.csv"))

#replace genus with <1% abundance with NAs
ps_trans_genus_melt$genus <- ps_trans_genus_melt$Genus

ps_trans_genus_melt$genus[ps_trans_genus_melt$genus != "Alternaria" & 
                          ps_trans_genus_melt$genus != "Mycosphaerella" &
                          ps_trans_genus_melt$genus != "Paraphaeosphaeria" &
                          ps_trans_genus_melt$genus != "Ramularia" &
                          ps_trans_genus_melt$genus != "Unclassified Basidiomycota" &
                          ps_trans_genus_melt$genus != "Unclassified Fungi" &
                          ps_trans_genus_melt$genus != "Unclassified Mycosphaerellaceae" &
                          ps_trans_genus_melt$genus != "Cladosporium" &
                          ps_trans_genus_melt$genus != "Papiliotrema" & 
                          ps_trans_genus_melt$genus != "Plectosphaerella" &
                          ps_trans_genus_melt$genus != "Unclassified Amphisphaeriales" &
                          ps_trans_genus_melt$genus != "Unclassified Didymellaceae" &
                          ps_trans_genus_melt$genus != "Unclassified Leotiomycetes" & 
                          ps_trans_genus_melt$genus != "Vishniacozyma"  ] <- NA

#make our plot
colors <- c(friendly_pal("glasbey_twelve"),"lightgrey","maroon")
#reorder colors to match genera of other plots for consistency
colors <- c("#9A4D42","#FF0000","#000033","#00FF00","maroon","#009FFF","#FFD300","#005300","#0000FF","orange","#00FFBE","#FF00B6","#1F9698","lightgrey")

plot_genus = ggplot(ps_trans_genus_melt, aes(x = Treatment, y=Abundance)) + 
  geom_bar(stat="identity", position="fill", aes(fill = reorder(genus, Abundance))) +
  scale_fill_manual(values= colors, 
                   na.value = "transparent")  +
  facet_grid(~Habitat, scales = "free_x", space = "free_x") +
  theme_bw(base_line_size = 1, base_rect_size = 1.5) +
  theme(axis.text = element_text(face = "bold", size = 14), 
        axis.title = element_text(face = "bold", size = 14), 
        title = element_text(face = "bold")) +
  ylab("Relative Abundance (%)") +
  xlab("Treatment") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11)) +
  scale_x_discrete(labels = c("mowed" = "managed", "unmowed" = "unmanaged", "burned", "unmanaged" = "unburned")) +
  theme(strip.text = element_text(face = "bold", size = 11)) +
  theme(legend.position = "right", legend.text = element_text(face = "bold", size = 10))+
  labs(fill = "Genus")
plot_genus

#save fig
ggplot2::ggsave(here::here("output/plot_rel_abund.png"), plot_genus,
                height = 500, width = 500, units = "mm",
                scale = 0.5, dpi = 1000)


#================

#what if we do the same thing but separated by habitat and look at top 30 most abundant
forest <- subset_samples(ps.trans, Habitat=="forested")
open <- subset_samples(ps.trans, Habitat=="open")


###maybe 1% abundance is better
#melt at genus level
ps_trans_forest_melt <- forest %>%
  tax_glom(taxrank = "Genus") %>%
  psmelt()

#get genera with mean relative abundance >1% across all samples
forest_sum <- ps_trans_forest_melt %>% group_by(Genus) %>% dplyr::summarise(Average = mean(Abundance), sd = sd(Abundance), min = min(Abundance), max = max(Abundance))
forest_sub <- forest_sum[which(forest_sum$Average > 1),]
forest_names <- forest_sub$Genus
forest_names

write.csv(forest_sub, here::here("output/top_forest_relabund_genera.csv"))

#replace genus with <1% abundance with NAs
ps_trans_forest_melt$genus <- ps_trans_forest_melt$Genus

ps_trans_forest_melt$genus[ps_trans_forest_melt$genus != "Cladosporium" & 
                            ps_trans_forest_melt$genus != "Fusarium" &
                            ps_trans_forest_melt$genus != "Papiliotrema" &
                            ps_trans_forest_melt$genus != "Plectosphaerella" &
                            ps_trans_forest_melt$genus != "Unclassified Basidiomycota" &
                            ps_trans_forest_melt$genus != "Unclassified Fungi" &
                            ps_trans_forest_melt$genus != "Unclassified Mycosphaerellaceae" &
                            ps_trans_forest_melt$genus != "Curvibasidium" &
                            ps_trans_forest_melt$genus != "Mycosphaerella" &
                            ps_trans_forest_melt$genus != "Ramularia" &
                            ps_trans_forest_melt$genus != "Unclassified Helotiales" &
                            ps_trans_forest_melt$genus != "Pilidium" &
                            ps_trans_forest_melt$genus != "Unclassified Amphisphaeriales" &
                            ps_trans_forest_melt$genus != "Unclassified Didymellaceae" &
                            ps_trans_forest_melt$genus != "Unclassified Leotiomycetes" & 
                            ps_trans_forest_melt$genus != "Vishniacozyma"  ] <- NA

#make our plot
#reorder colors to match genera of other plots for consistency
colors <- c("#FF00B6","lightgrey","#00FFBE","orange","#1F9698","#FFD300","#009FFF","#00FF00","#005300","#000033","#9A4D42","maroon","#FF0000","#FF9DA7","#440154","#0000FF")
#ugh these are reversed!
colors <- rev(c("#FF00B6","lightgrey","#00FFBE","orange","#1F9698","#FFD300","#009FFF","#00FF00","#005300","#000033","#9A4D42","maroon","#FF0000","#FF9DA7","#440154","#0000FF"))
#also reorder lifestage levels
ps_trans_forest_melt$Lifestage <- factor(ps_trans_forest_melt$Lifestage, levels = c("larva", "nymph","adult"))
#and season levels so they group together nicely
ps_trans_forest_melt$Season <- factor(ps_trans_forest_melt$Season, levels = c("spring", "fall"))

plot_forest = ggplot(ps_trans_forest_melt, aes(x = Lifestage, y=Abundance)) + 
  geom_bar(stat="identity", position="fill", aes(fill = reorder(genus, Abundance))) +
  scale_fill_manual(values= colors, 
                    na.value = "transparent")  +
  facet_grid(Treatment~Season, scales = "free_x", space = "free_x") +
  theme_bw(base_line_size = 1, base_rect_size = 1.5) +
  theme(axis.text = element_text(face = "bold", size = 14), 
        axis.title = element_text(face = "bold", size = 14), 
        title = element_text(face = "bold")) +
  ylab("Relative Abundance (%)") +
  #xlab("Life Stage") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        axis.title.x = element_blank()) +
  theme(strip.text = element_text(face = "bold", size = 11)) +
  theme(legend.position = "right", legend.text = element_text(face = "bold", size = 10))+
  labs(fill = "Genus")
plot_forest

#save fig
ggplot2::ggsave(here::here("output/plot_forest_relabund.png"), plot_forest,
                height = 500, width = 500, units = "mm",
                scale = 0.5, dpi = 1000)

#====================
#now with open data
#melt at genus level
ps_trans_open_melt <- open %>%
  tax_glom(taxrank = "Genus") %>%
  psmelt()

#get genera with mean relative abundance >1% across all samples
open_sum <- ps_trans_open_melt %>% group_by(Genus) %>% dplyr::summarise(Average = mean(Abundance), sd = sd(Abundance), min = min(Abundance), max = max(Abundance))
open_sub <- open_sum[which(open_sum$Average > 1),]
open_names <- open_sub$Genus
open_names

write.csv(open_sub, here::here("output/top_open_relabund_genera.csv"))

#replace genus with <1% abundance with NAs
ps_trans_open_melt$genus <- ps_trans_open_melt$Genus

ps_trans_open_melt$genus[ps_trans_open_melt$genus != "Cladosporium" & 
                             ps_trans_open_melt$genus != "Alternaria" &
                             ps_trans_open_melt$genus != "Papiliotrema" &
                             ps_trans_open_melt$genus != "Dioszegia" &
                             ps_trans_open_melt$genus != "Hannaella" &
                             ps_trans_open_melt$genus != "Unclassified Fungi" &
                             ps_trans_open_melt$genus != "Mrakia" &
                             ps_trans_open_melt$genus != "Paraphaeosphaeria" &
                             ps_trans_open_melt$genus != "Parastagonospora" &
                             ps_trans_open_melt$genus != "Septoria" &
                             ps_trans_open_melt$genus != "Stagonosporopsis" &
                             ps_trans_open_melt$genus != "Tricellula" &
                             ps_trans_open_melt$genus != "Unclassified Didymellaceae" &
                             ps_trans_open_melt$genus != "Vishniacozyma"  ] <- NA

#make our plot
#reorder colors to match genera of other plots for consistency
colors <- c("lightgrey","#1F9698","#0000FF","orange","#FF0000","#005300","#FF9DA7","maroon","#440154","#9A4D42","#00FF00","#000033","#009FFF","#FFD300")
#reverse the order
colors <- rev(c("lightgrey","#1F9698","#0000FF","orange","#FF0000","#005300","#FF9DA7","maroon","#440154","#9A4D42","#00FF00","#000033","#009FFF","#FFD300"))

ps_trans_open_melt$Season <- factor(ps_trans_open_melt$Season, levels = c("spring", "fall"))

plot_open = ggplot(ps_trans_open_melt, aes(x = Lifestage, y=Abundance)) + 
  geom_bar(stat="identity", position="fill", aes(fill = reorder(genus, Abundance))) +
  scale_fill_manual(values= colors, 
                    na.value = "transparent")  +
  facet_grid(Treatment~Season, scales = "free_x", space = "free_x") +
  theme_bw(base_line_size = 1, base_rect_size = 1.5) +
  theme(axis.text = element_text(face = "bold", size = 14), 
        axis.title = element_text(face = "bold", size = 14), 
        title = element_text(face = "bold")) +
  ylab("Relative Abundance (%)") +
  xlab("Season") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11)) +
  theme(strip.text = element_text(face = "bold", size = 11)) +
  theme(legend.position = "right", legend.text = element_text(face = "bold", size = 10))+
  labs(fill = "Genus")
plot_open

#save fig
ggplot2::ggsave(here::here("output/plot_open_relabund.png"), plot_open,
                height = 500, width = 500, units = "mm",
                scale = 0.5, dpi = 1000)


#===============================

## Let's try to just look at some of the entomopathogens
##change for revisions to look at higher taxonomic level

#let's do specific Hypocreales families first
## need to update taxon info for Paecilomyces because it was recently moved into Hypocreales

tax <- as(tax_table(ps.trans), "matrix")
idx <- which(tax[, "Genus"] == "Paecilomyces")
#update Class, Order, and Family for those rows
tax[idx, "Class"]  <- "Sordariomycetes"
tax[idx, "Order"]  <- "Hypocreales"
tax[idx, "Family"] <- "Clavicipitaceae"

#reassign back to the phyloseq object
tax_table(ps.trans) <- tax_table(tax)


ps.pathogens <- subset_taxa(ps.trans, Family == "Cordycipitaceae" |
                              Family == "Ophiocordycipitaceae" |
                              Family == "Clavicipitaceae" |
                              Family == "Polycephalomycetaceae")

# ps.pathogens <- subset_taxa(ps.trans, Genus == "Metarhizium" | 
#                               Genus == "Beauveria" | 
#                               Genus == "Lecanicillium" |
#                               Genus == "Cordyceps" |
#                               Genus == "Paecilomyces" )

# ##we'll do it for the non-rarefied one too just to check everything
# #let's do specific Hypocreales families first
# ## need to update taxon info for Paecilomyces because it was recently moved into Hypocreales
# 
# tax.nonrare <- as(tax_table(nonrare.ticks), "matrix")
# idx.nonrare <- which(tax.nonrare[, "Genus"] == "Paecilomyces")
# #update Class, Order, and Family for those rows
# tax.nonrare[idx.nonrare, "Class"]  <- "Sordariomycetes"
# tax.nonrare[idx.nonrare, "Order"]  <- "Hypocreales"
# tax.nonrare[idx.nonrare, "Family"] <- "Clavicipitaceae"
# 
# #reassign back to the phyloseq object
# tax_table(nonrare.ticks) <- tax_table(tax.nonrare)
# 
# 
# nonrare.paths <- subset_taxa(nonrare.ticks, Family == "Cordycipitaceae" |
#                               Family == "Ophiocordycipitaceae" |
#                               Family == "Clavicipitaceae" |
#                               Family == "Polycephalomycetaceae")
# #trim samples to just get the ones with entos
# nonrare.paths.pruned <- prune_samples(sample_sums(nonrare.paths@otu_table) > 0, nonrare.paths) #37 samples, 28 ento ASVs
# #compare to other phyloseq obj
# setdiff(taxa_names(nonrare.paths.pruned), taxa_names(path.pruned)) #ASV617 Marquandomyces marquandii (not different)
# setdiff(sample_names(nonrare.paths.pruned), sample_names(path.pruned)) #"SBUTadult25Mfall" "SBUTadult5Mfall" so 2 fall adults in untreated sugarbush




#trim samples to just get the ones with entos
path.pruned <- prune_samples(sample_sums(ps.pathogens@otu_table) > 0, ps.pathogens) #35 samples, 27 ento ASVs

#put treatments and lifestage in order for the plot (first need to change the names and then relevel)
sample_data(path.pruned)$Treatment[sample_data(path.pruned)$Treatment == "unmanaged"] <- "unburned"
sample_data(path.pruned)$Treatment[sample_data(path.pruned)$Treatment == "burned"] <- "burned"
sample_data(path.pruned)$Treatment[sample_data(path.pruned)$Treatment == "unmowed"] <- "unmanaged"
sample_data(path.pruned)$Treatment[sample_data(path.pruned)$Treatment == "mowed"] <- "managed"


path.pruned@sam_data$Treatment <- factor(path.pruned@sam_data$Treatment, levels = c("unmanaged","managed","unburned","burned"))
path.pruned@sam_data$Lifestage <- factor(path.pruned@sam_data$Lifestage, levels = c("larva","nymph","adult"))


#add column for taxon ID with genus+species info
tax_df <- as.data.frame(tax_table(path.pruned))

tax_df$Species <- paste(tax_df$Genus, tax_df$Species, sep = " ")

tax_table(path.pruned) <- tax_table(as.matrix(tax_df))

## entomopathogen relative abundance figure
plot.totals <- plot_bar(path.pruned, x="Lifestage", fill = "Genus") +
  facet_grid(~Habitat+Treatment, scales = "free_x", space = "free_x") +
  geom_bar(stat="identity")+
  scale_fill_manual(values = sample_colors)
plot.totals <- plot.totals + theme_bw(base_line_size = 1, base_rect_size = 1) +
  theme(axis.text = element_text(face = "bold", size = 14), 
        axis.title = element_text(face = "bold", size = 14), 
        title = element_text(face = "bold")) +
  theme(axis.text.x = element_text(face = "bold", size = 11.5, angle = 45, hjust = 1, vjust = 1), 
        axis.text.y = element_text(face = "bold", size = 11.5), title = element_text(face = "bold")) + xlab("Life Stage") + ylab("Relative Abundance (%)") +
  theme(strip.text = element_text(face = "bold", size = 11)) +
  theme(legend.position = "right", legend.text = element_text(face = "bold", size = 10))
plot.totals


##we should probably plot these as mean relative abundance since we have a higher sample size now
#agglomerate to genus
# 1. Melt path.pruned directly (no tax_glom needed—dplyr handles the exact Genus summation)
df.melted <- psmelt(path.pruned)

# 2. Sum relative abundance by Genus WITHIN each individual sample first
df.sample.genus <- df.melted %>%
  group_by(Sample, Habitat, Treatment, Lifestage, Genus) %>%
  summarise(SampleAbundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# 3. Calculate true sample counts (n) per Habitat, Treatment, and Lifestage
sample_counts <- df.sample.genus %>%
  distinct(Sample, Habitat, Treatment, Lifestage) %>%
  count(Habitat, Treatment, Lifestage, name = "n") %>%
  mutate(Lifestage_label = paste0(Lifestage, "\n(n=", n, ")"))

# Preserve original Lifestage factor order if Lifestage is already an ordered factor
if (is.factor(df.melted$Lifestage)) {
  sample_counts <- sample_counts %>%
    arrange(Lifestage) %>%
    mutate(Lifestage_label = factor(Lifestage_label, levels = unique(Lifestage_label)))
}

# 4. Join counts, compute true group means across samples, and reorder Genus
df.bubble <- df.sample.genus %>%
  left_join(sample_counts, by = c("Habitat", "Treatment", "Lifestage")) %>%
  group_by(Lifestage_label, Habitat, Treatment, Genus) %>%
  summarise(MeanAbundance = mean(SampleAbundance, na.rm = TRUE), .groups = "drop") %>%
  filter(MeanAbundance > 0) %>%
  mutate(Genus = reorder(Genus, MeanAbundance, FUN = sum))

##save this
write.csv(df.bubble, here::here("output/means_genus_pathogen_bubbles.csv"))


# 5. Define target genera and find their exact y-axis row positions
target_genera <- c("Beauveria", "Metarhizium", "Lecanicillium", "Paecilomyces")

highlight_df <- data.frame(
  Genus = levels(df.bubble$Genus),
  y_pos = seq_along(levels(df.bubble$Genus))
) %>%
  filter(Genus %in% target_genera)

# 6. Calculate horizontal divider positions
y_dividers <- seq(1.5, length(unique(df.bubble$Genus)) - 0.5, by = 1)

# 7. Build the plot (identical styling to your current code)
plot.entos <- ggplot(df.bubble, aes(x = Lifestage_label, y = Genus, size = MeanAbundance, color = MeanAbundance)) +
  ggh4x::facet_nested(
    ~Habitat + Treatment,
    scales = "free_x",
    space = "free_x",
    nest_line = element_line(linetype = 1, linewidth = 0.6),
    strip = strip_nested(
      background_x = elem_list_rect(fill = c("grey85", "grey95")),
      by_layer_x = TRUE
    )
  ) +
  geom_rect(
    data = highlight_df,
    aes(ymin = y_pos - 0.5, ymax = y_pos + 0.5),
    xmin = -Inf, xmax = Inf,
    fill = "gold", alpha = 0.25,
    inherit.aes = FALSE
  ) +
  geom_hline(yintercept = y_dividers, color = "grey80", linewidth = 0.4) +
  geom_point(alpha = 0.9) +
  scale_color_gradient(
    low = "lightgreen",
    high = "#08306B",
    name = "Mean Relative\nAbundance (%)"
  ) +
  scale_size_continuous(
    range = c(2, 12),
    name = "Mean Relative\nAbundance (%)"
  ) +
  guides(
    color = guide_colorbar(barwidth = 1.2, barheight = 10, order = 1),
    size = "none"
  ) +
  theme_bw(base_line_size = 1, base_rect_size = 1) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(face = "bold", size = 14), 
    axis.title = element_text(face = "bold", size = 14), 
    title = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold", size = 11.5, angle = 45, hjust = 1, vjust = 1), 
    axis.text.y = element_text(face = "bold", size = 11.5),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", 
    legend.text = element_text(face = "bold", size = 10),
    legend.title = element_text(face = "bold", size = 11)
  ) + 
  xlab("Life Stage") + 
  ylab("Genus")

plot.entos

ggplot2::ggsave(here::here("output/plot.entos.png"), plot.entos,
                height = 400, width = 600, units = "mm",
                scale = 0.5, dpi = 1000)


##let's do means for just this subset of n=35
melt.prune <- psmelt(path.pruned)
sample_totals <- melt.prune %>%
  dplyr::summarise(
    Total_Pathogen_Abund = sum(Abundance, na.rm = TRUE),
    .by = c(Sample, Treatment, Season, Sex, Habitat, Lifestage)
  )

#melt.prune %>%
#  dplyr::select(Sample, Abundance, Treatment, Family, Season, Sex, Habitat, Lifestage) -> melt.prune

means.life.prune <- sample_totals %>%
  dplyr::summarise(mean = mean(Total_Pathogen_Abund), sd = sd(Total_Pathogen_Abund), .by = Lifestage) %>%
  arrange()
means.season.prune <- sample_totals %>%
  dplyr::summarise(mean = mean(Total_Pathogen_Abund), sd = sd(Total_Pathogen_Abund), .by = Season) %>%
  arrange()
means.hab.prune <- sample_totals %>%
  dplyr::summarise(mean = mean(Total_Pathogen_Abund), sd = sd(Total_Pathogen_Abund), .by = Habitat) %>%
  arrange()
means.treatment.prune <- sample_totals %>%
  dplyr::summarise(mean = mean(Total_Pathogen_Abund), sd = sd(Total_Pathogen_Abund), .by = Treatment) %>%
  arrange()
means.sex.prune <- sample_totals %>%
  dplyr::summarise(mean = mean(Total_Pathogen_Abund), sd = sd(Total_Pathogen_Abund), .by = Sex) %>%
  arrange()

#save this output
bind_rows(means.hab.prune, means.life.prune, means.treatment.prune, means.season.prune, means.sex.prune) -> means.pruned.output
write.csv(means.pruned.output, here::here("output/means_pruned_pathogens.csv"))

## means of just the 35 entos by groups
means.life.treat <- sample_totals %>%
  dplyr::summarise(
    mean = mean(Total_Pathogen_Abund),
    sd = sd(Total_Pathogen_Abund),
    .by = c(Lifestage, Treatment)
  )

##save
write.csv(means.life.treat, here::here("output/means_life_treatment_pruned.csv"))


#we don't have a lot of replication but we can see if we can do stats (across all tick samples)
#tick n=133
melt <- psmelt(ps.pathogens)
melt %>%
  dplyr::select(Sample, Abundance, Treatment, Family, Season, Sex, Habitat, Lifestage) -> melt



#take average relative abundance between lifestages in forested habitat
melt %>%
  filter(Habitat == "forested") %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Lifestage) %>%
  arrange()

## let's compare mean relative abundance of entomopathogens by Lifestage, Habitat, Treatment, Sex, Season

kw_Season <- broom::tidy(kruskal.test(Abundance ~ Season, data = melt)) #NS
kw_Season$var <- "season"

kw_Treatment <- broom::tidy(kruskal.test(Abundance ~ Treatment, data = melt)) #sig
kw_Treatment$var <- "treatment"
dunn_Treatment <- as.data.frame(dunn_test(Abundance ~ Treatment, data = melt, p.adjust.method = "fdr")) # which
dunn_Treatment$var <- "treatment"

kw_Habitat <- broom::tidy(kruskal.test(Abundance ~ Habitat, data = melt)) #ALMOST sig
kw_Habitat$var <- "Habitat"

kw_Sex <- broom::tidy(kruskal.test(Abundance ~ Sex, data = melt)) #NS
kw_Sex$var <- "sex"

kw_Lifestage <- broom::tidy(kruskal.test(Abundance ~ Lifestage, data = melt)) #sig
kw_Lifestage$var <- "lifestage"
dunn_Lifestage <- as.data.frame(dunn_test(Abundance ~ Lifestage, data = melt, p.adjust.method = "fdr")) # double check (2 sig 1 NS)
dunn_Lifestage$var <- "lifestage"


means.life <- melt %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Lifestage) %>%
  arrange()
means.season <- melt %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Season) %>%
  arrange()
means.hab <- melt %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Habitat) %>%
  arrange()
means.treatment<- melt %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Treatment) %>%
  arrange()
means.sex<- melt %>%
  dplyr::summarise(mean = mean(Abundance), sd = sd(Abundance), .by = Sex) %>%
  arrange()

#total relative abundance by lifestage by treatment
total.abund.life.mowed <- melt %>%
  filter(Treatment == "mowed") %>%
  dplyr::summarise(total = sum(Abundance), .by = Lifestage, Treatment = "mowed") %>%
  arrange()

total.abund.life.unmowed <- melt %>%
  filter(Treatment == "unmowed") %>%
  dplyr::summarise(total = sum(Abundance), .by = Lifestage, Treatment = "unmowed") %>%
  arrange()

total.abund.life.burned <- melt %>%
  filter(Treatment == "burned") %>%
  dplyr::summarise(total = sum(Abundance), .by = Lifestage, Treatment = "burned") %>%
  arrange()

total.abund.life.unmanaged <- melt %>%
  filter(Treatment == "unmanaged") %>%
  dplyr::summarise(total = sum(Abundance), .by = Lifestage, Treatment = "unmanaged") %>%
  arrange()

#save output
rbind(kw_Season, kw_Habitat, kw_Lifestage, kw_Sex, kw_Treatment) -> kw_output
write.csv(kw_output, here::here("output/kw_output.csv"))

rbind(dunn_Treatment, dunn_Lifestage) -> dunn_output
write.csv(dunn_output, here::here("output/dunn_output.csv"))

rbind(total.abund.life.mowed, total.abund.life.unmowed, total.abund.life.burned, total.abund.life.unmanaged) -> total.abund.life.output
write.csv(total.abund.life.output, here::here("output/total_abundance_lifestage_pathogens.csv"))

bind_rows(means.hab, means.life, means.treatment, means.season, means.sex) -> means.all.output
write.csv(means.all.output, here::here("output/means_all_pathogens.csv"))





