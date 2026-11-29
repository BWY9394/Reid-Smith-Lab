#Install packages on workstation
#setting the working directory
#setwd("C:/Users/BWeeYang/Downloads/HapSelect-2.0.0/HapSelect-2.0.0/") #if the extracted main folder remains
#install.packages(c("rrBLUP", "GA", "ggplot2", "cowplot", "dplyr", "purrr", "furrr", "future", "Rcpp", "data.table", "progressr", "cli", "jsonlite", "processx"))
#install.packages('C:/Users/BWeeYang/Downloads/genomicSimulation_0.3.zip')
#install.packages("./", type = "source", repos = NULL)
#devtools::install_github("jiabowang/GAPIT")

#1. Begin setup. Load packages ####
library(genomicSimulation)
library(GAPIT)
library(tidyverse)
library(HapSelect)
library(ggrepel)
library(cowplot)
theme_set(theme_cowplot())
library(Polychrome)

# 1.1 Setwd ####
setwd("C:/Users/BWeeYang/OneDrive - LA TROBE UNIVERSITY/Consultation/Meysam/GRDC(PEA_LENTILS)/GWAS/Glasshouse")
list.files()
 
#1.2 Load in VCF files and filter zygosity/MAF ####
genotypes = HapSelect::read_vcf_geno("./complete_lentil_genos_5_22.vcf")
str(genotypes)
genotypes = HapSelect::beagle_impute_geno(geno = genotypes)
str(genotypes)

#1.2.1 Check and filter zygosity ####

# genotype_df contains SNP, Chrom, Position, then one column per plant

G <- genotypes %>%
  select(,-c("Chromosome","Position")) %>%
  column_to_rownames(var = "SNP")

# If 1 means heterozygous, calculate the fraction of called SNPs coded 1
n_called <- colSums(!is.na(G))
n_called
n_het <- colSums(G == 1, na.rm = TRUE)
n_het
het_rate <- n_het / n_called
het_rate
hist(het_rate, breaks = 50)

n_called_SNP <- rowSums(!is.na(G))
n_called_SNP
n_het_SNP <- rowSums(G == 1, na.rm = TRUE)
n_het_SNP
het_rate_SNP <- n_het_SNP / n_called_SNP
het_rate_SNP
hist(het_rate_SNP, breaks = 50)
280/50

#zygosity of individual genotypes across SNPs    
zygosity <- data.frame(
  Taxa = colnames(G),
  Heterozygosity = het_rate, #example, het_rate = xx means % of SNPs for the that plants are heterozygous 
  Called_SNPs = n_called
)

#freq of individual SNP zygosity across genotypes
zygosity_markers <- data.frame(
  Taxa = genotypes$SNP,
  Heterozygosity = het_rate_SNP, #example, het_rate_SNP = 0.20 means 20% of plants with a call at that SNP are heterozygous
  Called_SNPs = n_called_SNP
) 

#creating some het cutoffs just for zygosity of individual genotypes across SNPS
mean_het <- mean(zygosity$Heterozygosity, na.rm = TRUE)
sd_het <- sd(zygosity$Heterozygosity, na.rm = TRUE)
mean_het
cutoff <- mean_het + 3 * sd_het
cutoff #0.2833345
summary(het_rate)


zygosity <- zygosity %>%
  mutate(cutoff = case_when(Heterozygosity>cutoff ~ "FLAG",
                            TRUE~ "PASS")) %>%
  arrange(dplyr::desc(Heterozygosity))

flagged_genos <- zygosity %>%
  filter(cutoff == "FLAG") %>%
  pull(Taxa)

# Categorizing allelic frequencies (maf) 
allele_freq <- rowMeans(G, na.rm = TRUE) / 2 #lentil is diploid so expect 2 copies per allele
allele_freq 
# 0 means only 1 allele observed across genotypes. SNP has no variation in this dataset.
# 0.5 the 2 alleles are equally common

maf <- pmin(allele_freq, 1 - allele_freq)

maf <- as.data.frame(maf) %>%
  rownames_to_column(var = "SNP")

#Might need to do some filtering before BLUE

#MAF filter: (maf) remove SNPs where the less common allele is too rare. This helps exclude very rare variants.

#Heterozygosity filter (het): remove SNPs with unusually high rates of heterozygous calls, which can indicate poor-quality markers or unexpected genotype calls.


#1.2.2 Apply het filter and compute downstream objects required
colnames(genotypes)
flagged_genos #9
genotypes_filt <- genotypes %>%
  dplyr::select(-all_of(flagged_genos)
  )

map = genotypes_filt[,c("SNP","Chromosome","Position")] #extract SNPs and associated positional information 
str(map)

geno <- genotypes_filt %>%
  select(,-c("SNP","Chromosome","Position"))#extract genos
head(geno)

individuals = colnames(geno) #extract geno names
SNP = map$SNP #extract just SNPs

geno <-  t(geno) %>%
  as.data.frame() %>%
  rownames_to_column(var = "Taxa") #testing if there's a difference

#geno = data.frame(Taxa = individuals, t(geno)) #transpose

colnames(geno)[2:ncol(geno)] = SNP #assign colnames from captured SNP IDs

str(geno)

#1.3 Load BLUE data and also exclude het filtered genotypes ####
# Below code is chickpea specific- sanity checks and cleaning for 1:1 genotype name matching
# genotype_match = read.table("Genotype_Information/SNF_sequence_vcf_file_info.csv", sep = ",", header = TRUE, stringsAsFactors = FALSE)
# genotype_match$pheno_file = tolower(gsub("[^[:alnum:]]", "", genotype_match$Genotype.name))
# genotype_match[298,"pheno_file"] = "ilc8748"
# genotype_match = genotype_match[-c(243:252, 284), ]
# 
# genotype_match = genotype_match[order(genotype_match$VCF_Samples), ]
# 
# idx <- match(geno$Taxa, genotype_match$VCF_Samples)

# Replace Taxa with phenotype identifiers

# geno$Taxa <- genotype_match$pheno_file[idx]

BLUE = read.table("./Lentil/lentil_BLUE.csv", sep = ",", header = TRUE)

str(BLUE)

#pivot wider for true wide format
BLUE <- BLUE %>%
  rename("Taxa"="Genotype") %>%
  pivot_wider(
    id_cols = Taxa, #constant
    names_from = Nitrogen, #Treatment
    values_from = -c(Taxa, Nitrogen), #everything else that will be mutated
    names_glue = "{.value}_{Nitrogen}" #how to append treatment to Treatment
  ) %>%
  as.data.frame() %>%
  dplyr::filter(!Taxa %in% flagged_genos)

#Genotype name check
unique(BLUE$Taxa) #304
unique(geno$Taxa) #280
setdiff(unique(BLUE$Taxa), unique(geno$Taxa))  # in BLUE, not geno
setdiff(unique(geno$Taxa), unique(BLUE$Taxa))  # in geno, not BLUE

#uh oh this indicates naming is not synced

#1.3.1 making a key to link genotype names across vcf and BLUE files ####
#Make genotype name library.
genokey <- data.frame("VCFgeno" = geno$Taxa) %>% 
  mutate(masterkey= str_to_lower(str_remove_all(VCFgeno, "[-&/\\s]+"))
  ) 

bluekey <- data.frame("BLUEgeno" = BLUE$Taxa) %>% 
  mutate(masterkey= str_to_lower(str_remove_all(BLUEgeno, "[-/\\s]+"))
  ) %>% #now merge in genokeys 
  full_join(genokey, by="masterkey", relationship="one-to-one") %>%
  mutate(
    "Presc_Absc" = case_when(!is.na(BLUEgeno) & !is.na(VCFgeno)~ "Present Both",
                             !is.na(BLUEgeno) & is.na(VCFgeno) ~ "Present BLUE only",
                             is.na(BLUEgeno) & !is.na(VCFgeno) ~ "Present VCF only",
                             TRUE ~ NA_character_)
      )

#writexl::write_xlsx(bluekey,path="./Lentil/Genotype_Key.xlsx") #If want the full library, regenerate genokey first based on all genotypes and not filter genotypes

sync_individuals <- bluekey %>%
  filter(Presc_Absc == "Present Both") 

str(sync_individuals) #280 genotypes

#1.3.2 redo for VCF, just keeping genotypes that are present in both files.  ####
#Technically we don't need to do it for the VCF file since all VCF files are present, but just keeping it in for posterity 
genotypes_sync <- genotypes_filt %>%
  select(SNP, Chromosome, Position, all_of(sync_individuals$VCFgeno)) #280 genotypes

map_sync = genotypes_sync[,c("SNP","Chromosome","Position")] #extract SNPs and associated positional information 
str(map)

geno_sync <- genotypes_sync %>%
  select(,-c("SNP","Chromosome","Position"))#extract genos
head(geno_sync)

individuals_sync = colnames(geno_sync) #extract geno names
SNP_sync = map_sync$SNP #extract just SNPs

geno_sync <-  t(geno_sync) %>%
  as.data.frame() %>%
  rownames_to_column(var = "Taxa") #testing if there's a difference

#geno_sync = data.frame(Taxa = individuals_sync, t(geno_sync)) #transpose

colnames(geno_sync)[2:ncol(geno_sync)] = SNP #assign colnames from captured SNP IDs

#1.3.3 redo for BLUE so that genotype names match to those in the VCF file.
BLUE_sync <- BLUE %>%
  filter(Taxa %in% sync_individuals$BLUEgeno) %>% #retain only genotypes in both VCF and BLUE
  mutate(Taxa = sync_individuals$VCFgeno[match(Taxa, sync_individuals$BLUEgeno)]) #the key column is just there to sync the names- literally a key. so we know Genotype F-141 AND F 141 are the same.So basically replaces the BLUE names with corresponding VCF names

setdiff(BLUE_sync$Taxa, geno_sync$Taxa) # so there is now a 1:1 match in genotype names

str(BLUE_sync)
str(geno_sync)
#colnames(BLUE)[1] = "Taxa" 
#BLUE = BLUE[,1:28]

#Use match() inside mutate() to look up Taxa in sync_individuals$BLUEgeno and replace it with the corresponding value from sync_individuals$masterkey.


#2.0 Now ready to run GAPIT ####
# Number of traits
ncol(BLUE_sync) - 1

#2.1.1 PCA3 GAPIT run ####
if (!dir.exists("./Lentil/GAPIT_Results/3PCA")) {
  dir.create("./Lentil/GAPIT_Results/3PCA")
}
#setwd("C:/Users/BWeeYang/OneDrive - LA TROBE UNIVERSITY/Consultation/Meysam/GRDC(PEA_LENTILS)/GWAS/Glasshouse")
setwd("./Lentil/GAPIT_Results/3PCA")
getwd()
results <- GAPIT(
  Y = BLUE_sync,
  GD = geno_sync,
  GM = map_sync,
  model = "FarmCPU",
  #Random.model = FALSE,  #fails at randommodel step, taxa_CV not found, try skipping first: update that solution was to reinstall GAPIT
  PCA.total = 3, #try for 3, which accounts for ~50% variance based on the generated scree plot
  Inter.Plot=T,
  Multiple_analysis=TRUE,
  file.output = TRUE
)
#note to self next time switch to folder for output of saved results before running



#2.1.2 PCA8 GAPIT run ####
setwd("C:/Users/BWeeYang/OneDrive - LA TROBE UNIVERSITY/Consultation/Meysam/GRDC(PEA_LENTILS)/GWAS/Glasshouse")
if (!dir.exists("./Lentil/GAPIT_Results/8PCA")) {
  dir.create("./Lentil/GAPIT_Results/8PCA")
}
setwd("./Lentil/GAPIT_Results/8PCA")

results <- GAPIT(
  Y = BLUE_sync,
  GD = geno_sync,
  GM = map_sync,
  model = "FarmCPU",
  #Random.model = FALSE,  #fails at randommodel step, taxa_CV not found, try skipping first: update that solution was to reinstall GAPIT
  PCA.total = 8, #try for 8, which accounts for ~70% variance based on the generated scree plot
  Inter.Plot=T,
  Multiple_analysis=TRUE,
  file.output = TRUE
)

list.files()


setwd("C:/Users/BWeeYang/OneDrive - LA TROBE UNIVERSITY/Consultation/Meysam/GRDC(PEA_LENTILS)/GWAS/Glasshouse")


#Load in filtered and summarized GWAS results ####
gapit_results_3 = read.table("./Lentil/GAPIT_Results/3PCA/GAPIT.Association.Filter_GWAS_results.csv", sep = ",", header = TRUE)
gapit_results_8 = read.table("./Lentil/GAPIT_Results/8PCA/GAPIT.Association.Filter_GWAS_results.csv", sep = ",", header = TRUE)

str(gapit_results_3)
str(gapit_results_8)

gapit_results_3 <- gapit_results_3 %>%
  mutate(
    traits = gsub("^FarmCPU\\.(.*)\\(NYC\\)$", "\\1", traits),
    traits = gsub("_", " ", traits),
    N = ifelse(grepl("Low$", traits), "Low", "High"),
    traits = gsub(" (High|Low)$", "", traits),
    PCArun = "3 PCs used"
  )

gapit_results_8 <- gapit_results_8 %>%
  mutate(
    traits = gsub("^FarmCPU\\.(.*)\\(NYC\\)$", "\\1", traits),
    traits = gsub("_", " ", traits),
    N = ifelse(grepl("Low$", traits), "Low", "High"),
    traits = gsub(" (High|Low)$", "", traits),
    PCArun = "8 PCs used"
  )


gapit_results_both <- gapit_results_both %>%
  dplyr::group_by(SNP, N, traits) %>%
  dplyr::mutate(
    SharedSNP = dplyr::if_else(
      any(PCArun == "3 PCs used") & any(PCArun == "8 PCs used"),
      "Shared SNP",
      "Independent"
    )
  ) %>%
  dplyr::ungroup()


#gapit_results$traits = gsub("^FarmCPU\\.(.*)\\(NYC\\)$", "\\1", gapit_results$traits)
#gapit_results$traits = gsub("_", " ", gapit_results$traits)
#gapit_results$N = ifelse(grepl("^.*Low$", gapit_results$traits),"Low", "High")
#gapit_results$N = ifelse(gapit_results$traits == "Shoot Wt mg Ratio", "NA", gapit_results$N)
#gapit_results$traits = gsub("^(.*) [H|L]$", "\\1", gapit_results$traits)

# Prepare data

plot_dat <- gapit_results_both %>%
  mutate(
    Chr = as.character(Chr),
    N = factor(N, levels = c("Low", "High", "NA")),
    traits = factor(traits)
  ) %>%
  filter(is.finite(P.value), P.value > 0, is.finite(Pos))

# Calculate cumulative chromosome positions
chr_info <- plot_dat %>%
  group_by(Chr) %>%
  summarise(chr_len = max(Pos, na.rm = TRUE), .groups = "drop") %>%
  arrange(as.numeric(Chr)) %>%
  mutate(
    offset = lag(cumsum(chr_len + max(chr_len) * 0.02), default = 0),
    center = offset + chr_len / 2
  )

# Add cumulative positions
# Genome-wide coordinate range
genome_span <- diff(range(plot_dat$Pos, na.rm = TRUE)) +
  sum(chr_info$offset[!duplicated(chr_info$Chr)])

plot_dat <- plot_dat %>%
  left_join(chr_info %>% select(Chr, offset), by = "Chr") %>%
  mutate(
    BPcum = Pos + offset,
    logP = -log10(P.value)
  ) %>%
  arrange(SNP, traits, N) %>%
  group_by(SNP) %>%
  mutate(
    slot = row_number() - (n() + 1) / 2,
    BP_plot = BPcum + slot * genome_span * 0.00015,
    logP_plot = logP + slot * 0.015
  ) %>%
  ungroup()

# Label each unique SNP once
label_dat <- plot_dat %>%
  distinct(SNP, .keep_all = TRUE)


trait_levels <- levels(plot_dat$traits)

trait_colors <- Polychrome::palette36.colors(length(trait_levels))

names(trait_colors) <- trait_levels

common_lines <- plot_dat %>%
  dplyr::filter(SharedSNP == "Shared SNP") %>%
  dplyr::distinct(SNP, traits, PCArun, BP_plot)

# Manhattan plot
dev.off()
p_manhattan <- ggplot(
  plot_dat,
  aes(
    x = BP_plot,
    y = logP_plot,
    color = traits,
    shape = N
  )
) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_vline(
    data = common_lines,
    aes(xintercept = BP_plot, color = traits),
    linetype = "dashed",
    alpha = 0.5,
    linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(
    breaks = chr_info$center,
    labels = chr_info$Chr
  ) +
  scale_shape_manual(
    values = c(
      "Low" = 16,
      "High" = 17,
      "NA" = 15
    ),
    drop = FALSE
  ) + 
  scale_color_manual(values = trait_colors) +
  ylim(0,NA) +
  facet_wrap(~PCArun,ncol=1)+
  labs(
    x = "Chromosome",
    y = expression(-log[10](P)),
    color = "Trait",
    shape = "Nitrogen",
    title = "GWAS associations across traits",
    subtitle = "Comparing results from models using 3 and 8 principal components",
    caption = "Dashed lines mark SNPs detected in both PC runs for the same trait and N category."
  ) +
  theme(
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    strip.background = element_blank()
  )

print(p_manhattan)
View(p_manhattan)
ggsave(p_manhattan, filename="./Lentil/GWAS_prelim_facets.pdf",height = 25,width=25,units="cm")
ggsave(p_manhattan, filename="./Lentil/GWAS_prelim_facets.png",height = 25,width=25,dpi=500,units="cm")
# savepoint ####
setwd("C:/Users/BWeeYang/OneDrive - LA TROBE UNIVERSITY/Consultation/Meysam/GRDC(PEA_LENTILS)/GWAS/Glasshouse")
save.image(".RData")
dev.off()


# 
# blocks = read.table("Haploblocking/chickpea_haploblocks_50k_t_0.3_tol_3.csv", sep = ",", header = TRUE)
# blocks = readRDS("Haploblocking/no_missing_localGEBV_NDFAL_50k_t_0.3_tol_3.RDS")
# blocks = blocks$Haploblocks
# 
# sig_snps <- gapit_results %>%
#   distinct(SNP, Chr, Pos, traits, N, P.value)
# 
# block_gwas <- sig_snps %>%
#   inner_join(
#     blocks,
#     by = join_by(
#       Chr == Chrom,
#       Pos >= Start_Pos,
#       Pos <= End_Pos
#     )
#   )
# 
# block_overlap <- sig_snps %>%
#   full_join(
#     blocks,
#     by = join_by(
#       Chr == Chrom,
#       Pos >= Start_Pos,
#       Pos <= End_Pos
#     )
#   )
# 
# block_signal <- blocks %>%
#   left_join(
#     block_gwas %>%
#       count(Block_ID, name = "Block_Var"),
#     by = "Block_ID"
#   ) %>%
#   mutate(Block_Var = tidyr::replace_na(Block_Var, 0L))
# 
# block_signal_list = list(Haploblocks = block_signal)
# 
# 
# plot_blocks <- function(
#     haploblock_obj,
#     variance = "Block_Var",
#     chrom_fill = NA,
#     height = 0.3,
#     single_width_bp = NULL
# ) {
#   
#   haploblock_df <- haploblock_obj$Haploblocks
#   
#   # Validate input
#   required_cols <- c("Chrom", "Start_Pos", "End_Pos", variance)
#   
#   if (!all(required_cols %in% names(haploblock_df))) {
#     stop("Haploblocks must contain: ",
#          paste(required_cols, collapse = ", "))
#   }
#   
#   if (!is.numeric(haploblock_df[[variance]])) {
#     stop("The variance column must be numeric.")
#   }
#   
#   if (!is.numeric(height) || length(height) != 1 || height <= 0) {
#     stop("'height' must be a positive numeric value.")
#   }
#   
#   if (!is.null(single_width_bp) &&
#       (!is.numeric(single_width_bp) ||
#        length(single_width_bp) != 1 ||
#        single_width_bp <= 0)) {
#     stop("'single_width_bp' must be NULL or a positive numeric value.")
#   }
#   
#   # Prepare chromosome information
#   haploblock_df$Chrom <- as.factor(haploblock_df$Chrom)
#   
#   chrom_sizes <- haploblock_df %>%
#     group_by(Chrom) %>%
#     summarise(
#       Chr_len = max(End_Pos, na.rm = TRUE),
#       .groups = "drop"
#     ) %>%
#     mutate(y = row_number())
#   
#   haploblock_df <- haploblock_df %>%
#     mutate(
#       y = as.integer(match(as.character(Chrom),
#                            as.character(chrom_sizes$Chrom)))
#     )
#   
#   # Separate intervals and single markers
#   block_regions <- haploblock_df %>%
#     filter(Start_Pos != End_Pos) %>%
#     mutate(
#       xmin = Start_Pos,
#       xmax = End_Pos
#     )
#   
#   single_markers <- haploblock_df %>%
#     filter(Start_Pos == End_Pos)
#   
#   # Determine single-marker display width
#   if (is.null(single_width_bp)) {
#     med_len <- median(chrom_sizes$Chr_len, na.rm = TRUE)
#     single_width_bp <- max(med_len * 5e-05, 1)
#   }
#   
#   single_markers <- single_markers %>%
#     mutate(
#       xmin = pmax(0, Start_Pos - single_width_bp / 2),
#       xmax = Start_Pos + single_width_bp / 2
#     )
#   
#   # Add vertical boundaries
#   chrom_sizes <- chrom_sizes %>%
#     mutate(
#       ymin = y - height,
#       ymax = y + height
#     )
#   
#   block_regions <- block_regions %>%
#     mutate(
#       ymin = y - height,
#       ymax = y + height
#     )
#   
#   single_markers <- single_markers %>%
#     mutate(
#       ymin = y - height,
#       ymax = y + height
#     )
#   
#   # Shared colour limits, excluding zero
#   positive_values <- haploblock_df[[variance]][
#     haploblock_df[[variance]] > 0 &
#       is.finite(haploblock_df[[variance]])
#   ]
#   
#   if (length(positive_values) > 0) {
#     colour_limits <- range(positive_values)
#   } else {
#     colour_limits <- c(0, 1)
#   }
#   
#   # Plot
#   haploblock_plot <- ggplot() +
#     theme_cowplot() +
#     
#     # Chromosome backgrounds
#     geom_rect(
#       data = chrom_sizes,
#       aes(
#         xmin = 0,
#         xmax = Chr_len,
#         ymin = ymin,
#         ymax = ymax
#       ),
#       fill = chrom_fill,
#       color = NA
#     ) +
#     
#     # Haplotype blocks
#     geom_rect(
#       data = block_regions,
#       aes(
#         xmin = xmin,
#         xmax = xmax,
#         ymin = ymin,
#         ymax = ymax,
#         fill = .data[[variance]]
#       ),
#       color = NA,
#       alpha = 0.9
#     ) +
#     
#     # Single markers
#     geom_rect(
#       data = single_markers,
#       aes(
#         xmin = xmin,
#         xmax = xmax,
#         ymin = ymin,
#         ymax = ymax,
#         fill = .data[[variance]]
#       ),
#       color = NA,
#       alpha = 0.9
#     ) +
#     
#     # Chromosome outlines
#     geom_rect(
#       data = chrom_sizes,
#       aes(
#         xmin = 0,
#         xmax = Chr_len,
#         ymin = ymin,
#         ymax = ymax
#       ),
#       fill = NA,
#       color = "black"
#     ) +
#     
#     # Shared colour scale
#     scale_fill_gradientn(
#       colours = c("blue", "#A01FF0"),
#       limits = colour_limits,
#       na.value = "transparent",
#       name = "Number of significant SNPs"
#     ) +
#     
#     scale_x_continuous(
#       "Position",
#       expand = c(0, 0)
#     ) +
#     
#     scale_y_continuous(
#       breaks = chrom_sizes$y,
#       labels = chrom_sizes$Chrom
#     ) +
#     
#     ylab("Chromosome")
#   
#   return(haploblock_plot)
# }
# 
# SNP_Block = plot_blocks(block_signal_list) +
#   scale_x_continuous(
#     breaks = seq(0, 8e7, 1e7),
#     limits = c(0, 8.1e7),
#     labels = as.character(seq(0, 8e7, 1e7) / 1e6),
#     name = "Position, Mb"
#   ) 
# 
# ggsave("Figures/GWAS_Haploblock.png", SNP_Block, width = 11, height = 6, units = "in", dpi = 450, bg = "transparent", device = "png")
 ggsave("Figures/GWAS_Manhattan.png", p_manhattan, width = 11, height = 6, units = "in", dpi = 450, bg = "transparent", device = "png")
# 
