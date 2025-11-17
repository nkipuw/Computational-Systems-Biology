homedir <- "H:/My Drive/RBIF108/wk3/HW-file"
setwd(homedir)

########################################################
### Cellular Networks Analysis from scRNAseq Dataset ###
########################################################

# Perform an intercellular signaling network analysis on the Single cell sequencing 
# dataset named “s_obj_TA_M.rds” that has been provided. The analysis includes an 
# investigation of the intercellular relationships that occur between Macrophages, 
# smooth muscle cells (SMC) and endothelial cells (EC). Also includes maps of the 
# most predominant intercellular signaling pathways between each one of these cell types.

library(Seurat)

## Load pre-analyzed data set and label the cluster of cells by cell-type.
# Get the data
my_scData <- readRDS(file.path(homedir, "s_obj_TA_M.rds"))
# define names for cell types, then assign them to the 'levels'
new_names <- c("M2 Macrophage", "Macrophage", "EC", "CD8+ T cell", "SMC")
names(new_names) <- levels(my_scData)
my_scData <- RenameIdents(object = my_scData, new_names)
# plot the data
DimPlot(my_scData, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)  

# Load the (normalized) data
data_input <- GetAssayData(my_scData, assay = "RNA", layer = "data") # normalized data matrix
# label the cell-types
my_labels <- Idents(my_scData)
# create a data frame of the cell labels
my_meta <- data.frame(group = my_labels, row.names = names(my_labels))
# create the cellChat object
cellchat <- createCellChat(object = data_input, meta = my_meta, group.by = "group")

# set up the cellChat database to infer cell-cell interactions based on ligand-
# receptor pairs across cell types, and load the database of ligands and their
# associated receptors.
# get the database
CellChatDB <- CellChatDB.mouse # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)

dplyr::glimpse(CellChatDB$interaction)

# subset the cellChat object to include only ligand-receptor pairs
CellChatDB.use <- CellChatDB 
cellchat@DB <- CellChatDB.use
# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat)

## Map inter-cellular signaling networks
# map by computing the inter-cellular communication probability of each inter-
# cellular signaling pathway and infer cellular communication networks.
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE)

# Filter out the cell-cell communication if there are only few number of cells
# in certain cell groups.
cellchat <- filterCommunication(cellchat, min.cells = 5)
# compute the probability
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F,
                 title.name = "Number of interactions")

# get all pathways and pick one
cellchat@netP$pathways
pathways.show <- c("NOTCH")
#pathways.show <- c("CXCL") 
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")

# alternate visualization: Circle Plot
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Oranges")

## Look at the corresponding expression levels of the NOTCH and CXCL signaling
## pathways across all cell types.  
plotGeneExpression(cellchat, signaling = "CXCL")
plotGeneExpression(cellchat, signaling = "NOTCH")

ptm = Sys.time()
# Compute the network centrality scores
# the slot 'netP' means the inferred inter-cellular communication network of 
# signaling pathways
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP") 
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show, width = 8, height = 2.5, font.size = 10)

## Visualization of ligand-receptor pairs across all cell-cell interactions  
netVisual_bubble(cellchat, sources.use = 3, targets.use = c(1:5), remove.isolate = FALSE)
netVisual_chord_gene(cellchat, sources.use = 3, targets.use = c(1:5), lab.cex = 0.5,legend.pos.y = 30)


##============================================================================##
###################################
### Proteomics Dataset Analysis ###
###################################

# Perform a differential protein expression analysis of Mass Spectrometry data
# using the DEP package.
# Use the dataset from ProteomeXchange database, ID: PXD011839, and download the
# MaxQuant folder to get the ”proteinGroups.txt” file. Then format the data into 
# a format that can be used with the DEP package.


# PXD011839 from ProteomeXchange
# BiocManager::install("DEP")
#install.packages("data.table")
#install.packages("makeunique")
library(data.table)
library(makeunique)
library(DEP)
library(dplyr)
library(tidyr)
library(SummarizedExperiment)

# Change the working directory to the directory of the unzipped downloaded 
# MaxQuant file. Then execute the following code to format the data into a 
# format that can be used with the DEP package.

# read in data file
my_data <- fread(file = "H:/My Drive/RBIF108/wk3/HW-file/MaxQuant_Output/proteinGroups.txt")
# grab only specific columns while keeping all the rows
my_data2 <- my_data[,c("Majority protein IDs","Peptide counts (all)", colnames(my_data)[grep("Intensity", colnames(my_data), ignore.case = TRUE)],
                "Protein names", "Gene names"), with = FALSE]
# add "Sample" column to the data
my_data2$Sample <- "Plasma"
# combine the columns
my_data2 <- cbind(my_data2[,!grepl("intensity", colnames(my_data2), ignore.case = TRUE), with = FALSE],
              my_data2[,grepl("LFQ", colnames(my_data2), ignore.case = TRUE), with = FALSE])

# grab only select columns
my_data3 <- my_data2[,c("Sample", "Majority protein IDs", "Gene names", "Protein names", "Peptide counts (all)",
                colnames(my_data2)[grepl("LFQ", colnames(my_data2))]), with = FALSE]
# change the column headers
setnames(my_data3, colnames(my_data3)[1:5], c("Sample", "ProteinID", "GeneSymbol", "Description", "Numberofpeptides"))
# count the number of peptides
my_data3$Numberofpeptides <- sapply(my_data3$Numberofpeptides, function(x){ sum(as.numeric(strsplit(x, ";")[[1]])) })
# filter out the columns that contain "Liver_Rep"
my_data3 <- my_data3[,!grepl("Liver_Rep", colnames(my_data3)), with = FALSE]
# filter out the columns that contain "_Top14Top6Depl_"
my_data3 <- my_data3[,!grepl("_Top14Top6Depl_", colnames(my_data3)), with = FALSE]
# filter out the columns that contain "_Top6Top14Depl_"
my_data3 <- my_data3[,!grepl("_Top6Top14Depl_", colnames(my_data3)), with = FALSE]

# rename the columns
Cnames <- gsub("20170405.+_Human_", "", colnames(my_data3))
# rename the columns
Cnames <- gsub("_F.+", "", Cnames)
colnames(my_data3) <- makeunique::make_unique(Cnames, "_", wrap_in_brackets = FALSE)

# grab only the first protein ID
my_data4 <- my_data3
my_data4$ProteinID <- sapply(my_data4$ProteinID, function(x){ strsplit(x, ";")[[1]][1] })
# grab only the first gene symbol
my_data4$GeneSymbol <- sapply(my_data4$GeneSymbol, function(x){ strsplit(x, ";")[[1]][1] })
# grab only the first description
my_data4$Description <- sapply(my_data4$Description, function(x){ strsplit(x, ";")[[1]][1] })

# check for duplicates in the GeneSymbol column
my_data4$GeneSymbol %>% duplicated() %>% any()
# make a table of the duplicates
duplicates_tb <- my_data4 %>% 
  filter(!is.na(GeneSymbol)) %>%
  group_by(GeneSymbol) %>% 
  summarize(frequency = n()) %>% 
  arrange(desc(frequency)) %>% 
  filter(frequency > 1)

# Use DEP's make_unique() to create 'name' and 'ID' columns required by make_se()
# Convert to data.frame if needed (DEP functions work better with data.frames)
my_data5 <- as.data.frame(my_data4)
my_data5 <- make_unique(my_data5, "GeneSymbol", "ProteinID", delim = ";")
my_data5$name %>% duplicated() %>% any()
my_data5$ID %>% duplicated() %>% any()

# Generate a SummarizedExperiment object using an experimental design
# get LFQ column numbers
LFQ_cols <- grep("LFQ", colnames(my_data5))

# get the experimental design
# make a table with 3 columns: label, condition, replicate
# for label, get the column name
expt <- data.frame(label = colnames(my_data5)[LFQ_cols],
                   condition = "",
                   replicate = gsub(".*_", "", expt$label),
                   stringsAsFactors = FALSE)
for(i in 1:nrow(expt)){
    # if the sample name contains "Cirrhosis", then the condition is "Cirrhosis"
    # if the sample name contains "Healthy", then the condition is "Healthy"
    # if the sample name contains "NAFLD", then the condition is "NAFLD"
    if(grepl("Cirrhosis", expt$label[i])){
        expt$condition[i] = "Cirrhosis"
    } else if(grepl("Healthy", expt$label[i])){
        expt$condition[i] = "Healthy"
    } else if(grepl("NAFLD", expt$label[i])){
        expt$condition[i] = "NAFLD"
    }
}

# make the summarized experiment object
my_se <- make_se(my_data5, LFQ_cols, expt)
# Generate a SummarizedExperiment object by parsing condition information from the column names
# Use the same LFQ columns (already defined above)
my_se_parsed <- make_se_parse(my_data5, LFQ_cols)
# Let's have a look at the SummarizedExperiment object
my_se

# Plot a barplot of the protein identification overlap between samples
plot_frequency(my_se)

# Filter for proteins that are identified in all replicates of at least one condition
my_se_filt <- filter_missval(my_se, thr = 0)
plot_numbers(my_se_filt)
plot_coverage(my_se_filt)

# Normalize the data
my_se_norm <- normalize_vsn(my_se_filt)
# Visualize normalization by boxplots for all samples before and after normalization
plot_normalization(my_se_filt, my_se_norm)

# Plot a heatmap of proteins with missing values
plot_missval(my_se_filt)
# Plot intensity distributions and cumulative fraction of proteins with and without missing values
plot_detect(my_se_filt)

# Impute missing data using random draws from a Gaussian distribution centered around a minimal value (for MNAR)
my_se_imp <- impute(my_se_norm, fun = "MinProb", q = 0.01)
# Impute missing data using random draws from a manually defined left-shifted Gaussian distribution (for MNAR)
my_se_imp_man <- impute(my_se_norm, fun = "man", shift = 1.8, scale = 0.3)
# Impute missing data using the k-nearest neighbour approach (for MAR)
my_se_imp_knn <- impute(my_se_norm, fun = "knn", rowmax = 0.9)
# Plot intensity distributions before and after imputation
plot_imputation(my_se_norm, my_se_imp)

## DEP Analysis ##
# Differential enrichment analysis  based on linear models and empherical Bayes statistics

# Test every sample versus control
my_se_diff <- test_diff(my_se_imp, type = "control", control = "Healthy")

# Test all possible comparisons of samples
my_se_diff_all <- test_diff(my_se_imp, type = "all")

# Test manually defined comparisons
my_se_diff_manual <- test_diff(my_se_imp, type = "manual", 
                              test = c("Cirrhosis_vs_Healthy", "NAFLD_vs_Healthy"))

# significant proteins are defined by user-defined cutoffs using add_rejections.
# Denote significant proteins based on user defined cutoffs
my_se_dep <- add_rejections(my_se_diff, alpha = 0.05, lfc = log2(1.5))

## Visualize the results
# PCA plot
# Plot the first and second principal components
plot_pca(my_se_dep, x = 1, y = 2, n = 87, point_size = 4)

# A correlation matrix can be plotted as a heatmap, to visualize the 
# Pearson correlations between the different samples.
# Plot the Pearson correlation matrix
plot_cor(my_se_dep, significant = TRUE, lower = 0, upper = 1, pal = "Reds")

# Plot a heatmap of all significant proteins with the data centered per protein
plot_heatmap(my_se_dep, type = "centered", kmeans = TRUE, 
             k = 6, col_limit = 4, show_row_names = FALSE,
             indicate = c("condition", "replicate"))

# Alternatively, Plot a heatmap of all significant proteins (rows) 
# and the tested contrasts (columns).
plot_heatmap(my_se_dep, type = "contrast", kmeans = TRUE, 
             k = 6, col_limit = 10, show_row_names = FALSE)

# Plot a volcano plot for the contrast
plot_volcano(my_se_dep, contrast = "Cirrhosis_vs_Healthy", label_size = 2, add_names = TRUE)

# Plot a barplot for ALB and APO6 (single proteins of interest)
plot_single(my_se_dep, proteins = c("ALB", "APO6"))
# Plot a barplot for the protein ALB with the data centered
plot_single(my_se_dep, proteins = "SERPINA1", type = "centered")

# Proteins can be differentially enriched/expressed in multiple comparisons. 
# Visualize the distribution of significant conditions per protein and the
# overlap between conditions.
# Plot a frequency plot of significant proteins for the different conditions
plot_cond(my_se_dep)

## Extract essential results to a table
# Generate a results table
my_se_results <- get_results(my_se_dep)
# Number of significant proteins
my_se_results %>% filter(significant) %>% nrow()
# Column names of the results table
colnames(my_se_results)

# Generate a data frame from the resulting SE object
# Generate a wide data.frame
mydf_wide <- get_df_wide(my_se_dep)


#----------------------------------------------------------------------------#
#############################################
## EXAMPLE Dataset to perform DEP analysis ##
#############################################
library(dplyr)
library(tidyr)
library(SummarizedExperiment)
# run_app("LFQ")

# example data from Intro to DEP vignette
ex_data <- UbiLength
data <- filter(ex_data, Reverse != "+", Potential.contaminant != "+")
dim(ex_data)
colnames(ex_data)
ex_data$Gene.names %>% duplicated() %>% any()
ex_data %>% group_by(Gene.names) %>% summarize(frequency = n()) %>% 
  arrange(desc(frequency)) %>% filter(frequency > 1)
# Make unique names using the annotation in the "Gene.names" column as primary names and the annotation in "Protein.IDs" as name for those that do not have an gene name.
data_unique <- make_unique(data, "Gene.names", "Protein.IDs", delim = ";")
# Are there any duplicated names?
data_unique$name %>% duplicated() %>% any()


# Generate a SummarizedExperiment object using an experimental design
LFQ_columns <- grep("LFQ.", colnames(data_unique)) # get LFQ column numbers
experimental_design <- UbiLength_ExpDesign
data_se <- make_se(data_unique, LFQ_columns, experimental_design)
# Generate a SummarizedExperiment object by parsing condition information from the column names
LFQ_columns <- grep("LFQ.", colnames(data_unique)) # get LFQ column numbers
data_se_parsed <- make_se_parse(data_unique, LFQ_columns)
# Let's have a look at the SummarizedExperiment object
data_se

# Plot a barplot of the protein identification overlap between samples
plot_frequency(data_se)

# Filter for proteins that are identified in all replicates of at least one condition
data_filt <- filter_missval(data_se, thr = 0)
plot_numbers(data_filt)
plot_coverage(data_filt)

# Normalize the data
data_norm <- normalize_vsn(data_filt)

# Visualize normalization by boxplots for all samples before and after normalization
plot_normalization(data_filt, data_norm)

# Plot a heatmap of proteins with missing values
plot_missval(data_filt)
# Plot intensity distributions and cumulative fraction of proteins with and without missing values
plot_detect(data_filt)

# Impute missing data using random draws from a Gaussian distribution centered around a minimal value (for MNAR)
data_imp <- impute(data_norm, fun = "MinProb", q = 0.01)
# Impute missing data using random draws from a manually defined left-shifted Gaussian distribution (for MNAR)
data_imp_man <- impute(data_norm, fun = "man", shift = 1.8, scale = 0.3)
# Impute missing data using the k-nearest neighbour approach (for MAR)
data_imp_knn <- impute(data_norm, fun = "knn", rowmax = 0.9)
# Plot intensity distributions before and after imputation
plot_imputation(data_norm, data_imp)


## DEP Analysis ##
# Differential enrichment analysis  based on linear models and empherical Bayes statistics

# Test every sample versus control
data_diff <- test_diff(data_imp, type = "control", control = "Ctrl")

# Test all possible comparisons of samples
data_diff_all_contrasts <- test_diff(data_imp, type = "all")

# Test manually defined comparisons
data_diff_manual <- test_diff(data_imp, type = "manual", 
                              test = c("Ubi4_vs_Ctrl", "Ubi6_vs_Ctrl"))

# significant proteins are defined by user-defined cutoffs using add_rejections.
# Denote significant proteins based on user defined cutoffs
dep <- add_rejections(data_diff, alpha = 0.05, lfc = log2(1.5))

# Visualize the results

# PCA plot
# Plot the first and second principal components
plot_pca(dep, x = 1, y = 2, n = 500, point_size = 4)

# A correlation matrix can be plotted as a heatmap, to visualize the 
# Pearson correlations between the different samples.
# Plot the Pearson correlation matrix
plot_cor(dep, significant = TRUE, lower = 0, upper = 1, pal = "Reds")

# Plot a heatmap of all significant proteins with the data centered per protein
plot_heatmap(dep, type = "centered", kmeans = TRUE, 
             k = 6, col_limit = 4, show_row_names = FALSE,
             indicate = c("condition", "replicate"))

# Alternatively, Plot a heatmap of all significant proteins (rows) 
# and the tested contrasts (columns).
plot_heatmap(dep, type = "contrast", kmeans = TRUE, 
             k = 6, col_limit = 10, show_row_names = FALSE)

# Plot a volcano plot for the contrast "Ubi6 vs Ctrl""
plot_volcano(dep, contrast = "Ubi6_vs_Ctrl", label_size = 2, add_names = TRUE)

# Plot a barplot for USP15 and IKBKG (single proteins of interest)
plot_single(dep, proteins = c("USP15", "IKBKG"))
# Plot a barplot for the protein USP15 with the data centered
plot_single(dep, proteins = "USP15", type = "centered")


# Proteins can be differentially enriched/expressed in multiple comparisons. 
# Visualize the distribution of significant conditions per protein and the
# overlap between conditions.
# Plot a frequency plot of significant proteins for the different conditions
plot_cond(dep)


## Extract essential results to a table ##
# Generate a results table
data_results <- get_results(dep)
# Number of significant proteins
data_results %>% filter(significant) %>% nrow()
# Column names of the results table
colnames(data_results)
# the p.val and p.adj columns contain the raw and adjusted p values, respectively,
# for the contrast as depicted in the column name. The ratio columns contain the
# average log2 fold changes. The significant columns indicate whether the protein 
# is differentially enriched/expressed, as defined by the chosen cutoffs. The
# centered columns contain the average log2 fold changes scaled by protein-wise centering.

# Generate a data frame from the resulting SE object
# Generate a wide data.frame
df_wide <- get_df_wide(dep)
# Generate a long data.frame
df_long <- get_df_long(dep)

# Save analyzed data
#save(data_se, data_norm, data_imp, data_diff, dep, file = "data.RData")
# These data can be loaded in future R sessions using this command
#load("data.RData")
#----------------------------------------------------------------------------#