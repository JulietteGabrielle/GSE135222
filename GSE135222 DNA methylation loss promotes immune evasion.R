if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager :: install(c(
  "GEOquery",
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "ComplexHeatmap",
  "limma",
  "EnhancedVolcano"
))
install.packages("msigdbr")
library(EnhancedVolcano)
library(tidyverse)
library(GEOquery)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(limma)
library(msigdbr)


##téléchargement des fichiers
#métadata
gse_nsclc <- getGEO("GSE135222", GSEMatrix = TRUE)
length(gse_nsclc)
metadata <- pData(gse_nsclc[[1]])
colnames(metadata)
head(metadata[,c("title", "characteristics_ch1", "characteristics_ch1.3","geo_accession", "progression-free survival (pfs):ch1", "status")])
#counts
getGEOSuppFiles("GSE135222")
counts_df <-read_tsv("C:/Users/bouta/OneDrive/Documents/GSE135222/GSE135222_GEO_RNA-seq_omicslab_exp.tsv.gz" )
head(counts_df[,1:5])
##nettoyage et mise en forme des metadatas :)

metadatap <- metadata %>% 
  dplyr :: select(
    geo_accession,
    title,
    age = "age:ch1",
    gender = "gender:ch1",
    pfs_statut = "progression-free survival (pfs):ch1",
    pfs_time = "pfs.time:ch1",
  )%>%
  mutate(
    age = as.numeric(age),
    gender = as.factor(gender),
    pfs_time = as.numeric(pfs_time),
    pfs_statut = as.factor(pfs_statut) 
  )
rownames(metadatap)<-metadatap$title
rownames(metadatap)<-gsub(" ","", rownames(metadatap))

table(metadata$"progression-free survival (pfs):ch1")
# création d'un seuil à 90 jours pour intégrer le pfs time dans l'analyse
seuil <- 90
metadatap<-metadatap %>%
  mutate(
    pfs_group = case_when(
      pfs_statut == "1" & pfs_time < seuil  ~ "progression_precoce",
      pfs_time >= seuil                     ~ "controle_prolonge",
      TRUE ~ NA_character_   # censurés trop tôt -> on ne sait pas les classer, on les exclut
    ),
    pfs_group = factor(pfs_group, levels = c("controle_prolonge", "progression_precoce"))
  )
table(metadatap$pfs_group)
# on retire les échantillons ambigus (NA) avant DESeq2
metadatap <- metadatap %>% filter(!is.na(pfs_group))



## nettoyage et mise en forme de la matrice de comptage

id <-counts_df[[1]]
counts_matrix <- as.matrix(counts_df[, -1])
rownames(counts_matrix) <- id
counts_matrix <- round(counts_matrix)

# filtres des gènes faiblement exprimés

genes_signifiants <- rowSums(counts_matrix) > 10
counts_matrix <- counts_matrix[genes_signifiants,]

dim(counts_matrix)
colnames(counts_matrix)[1:5]

dim(metadatap)
rownames(metadatap)[1:5]



#correspondance des deux frames
common <- intersect(rownames(metadatap),colnames(counts_matrix))
counts_final <- counts_matrix[,common]
metadata_final <- metadatap[common,]
all(colnames(counts_final) == rownames(metadata_final))


#creation d'un objet DESseq2 et premier filtrage
dds <- DESeqDataSetFromMatrix(countData = counts_final,
                       colData = metadata_final,
                       design = ~ gender + pfs_group)

#PCA pour voir s'il y a des outliers

vsd <- vst(dds, blind = TRUE)
plotPCA(vsd, intgroup = "pfs_statut")
plotPCA(vsd, intgroup = "gender")
plotPCA(vsd, intgroup = "pfs_group")
pca_data <- plotPCA(vsd, intgroup = "pfs_group", returnData = TRUE)
ggplot(pca_data, aes(PC1, PC2, label = name, color = pfs_statut)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5, size = 3)


mat <- assay(vsd)
mat_corrected <- removeBatchEffect(mat, batch = vsd$gender)
vsd_corrected <- vsd
assay(vsd_corrected) <- mat_corrected
plotPCA(vsd_corrected, intgroup = "pfs_group")

dds<-DESeq(dds)
res <- results(dds,contrast = c("pfs_group", "progression_precoce", "controle_prolonge"))

res
summary(res)
resultsNames(dds)

res0.05 <-results(dds, contrast = c("pfs_group", "progression_precoce", "controle_prolonge"), alpha = 0.05)
summary(res0.05)

res0.05df <- as.data.frame(res0.05) %>%
  rownames_to_column(var = "gene_id")

difexpgene <- res0.05df %>% 
  filter(!is.na(padj)& padj <0.05) %>%
  arrange(padj)


res0.05df$gene_id_clean <- sub("\\..*", "", res0.05df$gene_id)
#récupération des noms des gènes en version "clair
res0.05df$symbol <- mapIds(org.Hs.eg.db,
                            keys = res0.05df$gene_id_clean,
                            column = "SYMBOL",
                            keytype = "ENSEMBL",
                            multiVals = "first")
genes_up <- difexpgene %>% filter(log2FoldChange > 0)
genes_down <- difexpgene %>% filter(log2FoldChange < 0)


volcanoplot <- EnhancedVolcano(res0.05df,
                lab = res0.05df$symbol,
                x= "log2FoldChange",
                y="padj",
                pCutoff = 0.05,
                title = "diferentiallt expressed genes",
                drawConnectors = TRUE,
                widthConnectors = 0.5,
                maxoverlapsConnectors = Inf,
                labSize = 3)
## Analyse KEGG GO
#prep des données
res0.05df$entrez <- mapIds(org.Hs.eg.db,
                           keys = res0.05df$gene_id_clean,
                           column = "ENTREZID",
                           keytype = "ENSEMBL",
                           multiVals = "first")
genes_up<- res0.05df %>% filter (! is.na(padj) & log2FoldChange >0)
genes_down <- res0.05df %>% filter (!is.na (padj) & log2FoldChange <0)

entrez_up <-na.omit(genes_up$entrez)
entrez_down <-na.omit(genes_down$entrez)

universe_entrez <- na.omit(res0.05df$entrez)

analysego_up <- enrichGO(gene          = entrez_up,
                   universe      = universe_entrez,
                   OrgDb         = org.Hs.eg.db,
                   keyType       = "ENTREZID",
                   ont           = "BP",       
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.2,
                   readable      = TRUE)       

analysego_down <- enrichGO(gene = entrez_down,
                           universe      = universe_entrez,
                           OrgDb         = org.Hs.eg.db,
                           keyType       = "ENTREZID",
                           ont           = "BP",       
                           pAdjustMethod = "BH",
                           pvalueCutoff  = 0.05,
                           qvalueCutoff  = 0.2,
                           readable      = TRUE) 
                            
head(as.data.frame(analysego_up))
head(as.data.frame(analysego_down))

dotplot(analysego_up, showCategory = 15, title = "GO enrichment - gènes surexprimés")
dotplot(analysego_down, showCategory = 15, title = "GO enrichment - gènes sous-exprimés")

#analyse KEGG
analykegg_up <- enrichKEGG(gene         = entrez_up,
                       universe     = universe_entrez,
                       organism     = "hsa",   
                       pvalueCutoff = 0.05)

analykegg_down <- enrichKEGG(gene         = entrez_down,
                         universe     = universe_entrez,
                         organism     = "hsa",
                         pvalueCutoff = 0.05)

head(as.data.frame(analykegg_up))
head(as.data.frame(analykegg_down))

dotplot(analykegg_up, showCategory = 15, title = "KEGG enrichment - gènes surexprimés")
dotplot(analykegg_down, showCategory = 15, title = "KEGG enrichment - gènes sous-exprimés")
#analyse GSEA

gene_list <- res0.05df$stat
names(gene_list) <- res0.05df$entrez

gene_list <- gene_list[!is.na(names(gene_list))]
gene_list <- gene_list[!duplicated(names(gene_list))]

gene_list <- sort(gene_list, decreasing = TRUE)


gsea_res <- gseGO(
  geneList     = gene_list,
  OrgDb        = org.Hs.eg.db,
  ont          = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)


gsea_resdf <- as.data.frame(gsea_res)

top_5up <- gsea_resdf %>%
  filter(NES > 0) %>%
  arrange(p.adjust)%>%
  head(5)

top_5downg<- gsea_resdf %>%
  filter(NES < 0) %>%
  arrange(p.adjust)%>%
  head(5)

top_10 <-rbind(top_5up,top_5downg)
top_10 %>% dplyr::select(Description, NES, p.adjust)
dotplot(gsea_res, showCategory = top_10$Description, split = ".sign") + 
  facet_grid(.~.sign)
#analyse avec Hallmark pour enlever le "bruit" des élément ciliés
# 1. Préparation des jeux de gènes Hallmark MSigDB
hallmark_gene_sets <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, entrez_gene) %>%
  mutate(entrez_gene = as.character(entrez_gene))

# 2. Exécution de GSEA sur les signatures Hallmark
gsea_hallmark <- GSEA(
  geneList     = gene_list,
  TERM2GENE    = hallmark_gene_sets,
  pvalueCutoff = 0.25, # L'article utilise un seuil FDR < 0.25 pour le GSEA
  pAdjustMethod = "BH"
)

# 3. Visualisation avec dotplot 
dotplot(gsea_hallmark, showCategory = 15, split = ".sign") + 
  facet_grid(.~.sign) +
  theme_bw() +
  ggtitle("GSEA Hallmark - Progression Précoce vs Contrôle Prolongé")
                                        
#Intepretation biologique : Best result with hallmark (used also in reference article). Interferon alpha and gamma reply strongly decreased in the "early progression " sample, also inflammatory reply and complement. MYC oncogene overexpression, Wtn and notch also overlyespressed.