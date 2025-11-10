# Install CRAN packages
#install.packages(c(
#  "seqinr",
#  "DECIPHER",
#  "ape",
#  "ggplot2",
#  "dplyr",
#  "reshape2"
#))

# Install BiocManager if missing
#if (!requireNamespace("BiocManager", quietly = TRUE)) {
#  install.packages("BiocManager")
#}

# Install Bioconductor packages
#BiocManager::install(c(
#  "ggtree",
#  "treeio",
#  "ggtreeExtra"
#))


# -------------------------------------------------------------------------------------------------
# Remove all stored objects & unload non-base packages
rm(list = ls())

detachAllPackages <- function() {
  base_pkgs <- c("stats", "graphics", "grDevices", "utils", "datasets", "methods", "base")
  loaded_pkgs <- search()[grep("package:", search())]
  pkgs_to_detach <- setdiff(loaded_pkgs, paste("package:", base_pkgs, sep = ""))
  
  if (length(pkgs_to_detach) > 0) {
    lapply(pkgs_to_detach, function(pkg) detach(pkg, character.only = TRUE))
  }
}

detachAllPackages()

# -------------------------------------------------------------------------------------------------
# Load required libraries
library(seqinr)
library(DECIPHER)
library(ape)
library(ggtree)
library(ggtreeExtra)
library(ggplot2)
library(dplyr)
library(reshape2)
library(treeio)

# -------------------------------------------------------------------------------------------------
# Set working directory automatically (RStudio only)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat("Current working directory:", getwd(), "\n")

# -------------------------------------------------------------------------------------------------
# load the sequences from the file
# change "DNA" to "RNA" or "AA" if necessary
seqs <- readDNAStringSet("Theobroma.fasta", format = "fasta")

# look at some of the sequences (optional)
seqs

# -------------------------------------------------------------------------------------------------
# Optional: check the result
seqs

# nucleotide sequences need to be in the same orientation
# if they are not, then they can be reoriented (optional)
seqs <- OrientNucleotides(seqs)

# perform the alignment
aligned <- AlignSeqs(seqs)

# view the alignment in a browser (optional)
#BrowseSeqs(aligned, highlight=0)

# write the alignment to a new FASTA file
writeXStringSet(aligned, file="aligned.fa")

# read in the aligned data
dna <- read.alignment("aligned.fa", format = "fasta")

# create a distance matrix for the alignment 
D <- dist.alignment(dna, matrix = "similarity")

#Write distance table to file and save
df <- melt(as.matrix(D), varnames = c("row", "col"))
df[df$row > df$col,]
write.csv(df, file ="distance_table.csv")

#create tree object
tree <- nj(D)
class(tree) #all trees created using {ape} package will be of class phylo

tree <- ladderize(tree)

#check the formatting of the tip.labels in the tree
tree$tip.label


#####################################################################################################
# Import metadata from excel file
metadata = read.csv("metadata.csv")

# inspect the first 6 Sample_IDs
head(metadata$Sample_ID) 

#determine if all samples are present in the tree file and vice versa
metadata$Sample_ID %in% tree$tip.label
tree$tip.label %in% metadata$Sample_ID

#show any sample IDs that are not on the tree
metadata$Sample_ID[!tree$tip.label %in% metadata$Sample_ID]#character(0) = none


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ plot tree ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
p <- ggtree(tree, color="black", size=1)
p
#linear with fasta
#options(ignore.negative.edge = TRUE)

# basic tree plot (linear)
p <- ggtree(tree, layout = "rectangular", branch.length="none", color = "black", size = 0.7) %<+% metadata +
  geom_tiplab(aes(label = Species),
              offset = 0.5, hjust = 0, vjust = 0.5,
              size = 2, align = TRUE, linetype = "dotted", linesize = 0.2) +
  theme_tree2() +
  theme(axis.line.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank())
p

# Read the alignment
aln <- readDNAStringSet("aligned.fa")

# Clean up names — keep only the first word (up to first space)
names(aln) <- sub(" .*", "", names(aln))

# Write back the cleaned FASTA
writeXStringSet(aln, "aligned_clean.fa")

# Now use the cleaned file in msaplot()
p <- msaplot(p, fasta = "aligned_clean.fa", offset = 12,
             color = c("white", "#cfea2b", "#fffe34", "#fabc02", "#f72d0e", "#a6194c"),
             bg_line = FALSE)
p
p = p + theme(
  panel.grid = element_blank(),  # Removes grid lines
  panel.background = element_blank(),  # Removes background color
  panel.border = element_blank(),  # Removes any borders
  legend.text = element_text(size = 6),      # smaller legend text
  legend.title = element_text(size = 7),     # smaller legend title
  legend.key.size = unit(0.3, "cm"),         # shrink legend boxes
  legend.spacing = unit(0.2, "cm")           # reduce spacing between items
)
p

ggsave("tree.jpeg", width = 10, height = 5,  units='cm', plot = p, dpi = 600)

