library(arrow)
library(tidyverse)
library(rhdf5)

# Change this with the path to your atlas directory
atlas.path <- "C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/atlas_zhuqing/"

# Loading and cleaning up the annoation data frame
annot.df <- read_parquet(file.path(atlas.path,"Genecatalog/annotations/eggNOG.parquet")) %>%
  select(-contains("Seed")) %>% # Eliminates extra columns that we do not want
  filter(str_detect(KO,"ko:")) # We keep only columns that contain a KO id

# Loading the gene statistics. Since this file is smaller, we are going to use it to determine which genes to load (those with KO ids)
gene.stats <- read_parquet(file.path(atlas.path,"Genecatalog/counts/gene_coverage_stats.parquet"))
index_of_genes_to_load <- as.numeric(rownames(gene.stats)[gene.stats$GeneName %in% annot.df$Query])

# Now, lets load the raw counts matrix
abundance_file <- file.path(atlas.path,"Genecatalog/counts/median_coverage.h5")
count.df <- h5read(file = abundance_file, name = "data")[index_of_genes_to_load,]  # This way of loading is faster than the one in atlas

# add sample names
attributes= h5readAttributes(abundance_file, "data")
colnames(count.df) <- attributes$sample_names

# add gene names (e.g. Gene00001) as rownames
gene_names = paste0("Gene", formatC(format="d",index_of_genes_to_load,flag="0",width=ceiling(log10(max(nrow(gene.stats))))))
rownames(count.df) <- gene_names

## Normalize for gene copies per million (analogous to transcript per million)
sample.stats <- read_tsv(file.path(atlas.path,"Genecatalog/counts/sample_coverage_stats.tsv")) %>% 
  column_to_rownames(var="...1") # Doing this we set the sample names as rownames


total_coverage <- sample.stats[colnames(count.df)  ,"Sum_coverage"]
gcpm.df <- as.data.frame(count.df %*% diag(1/total_coverage) *1e6)
colnames(gcpm.df) <- colnames(count.df)
rownames(gcpm.df) <- gene_names

save(annot.df,gcpm.df,file="atlas_processed.RData")

