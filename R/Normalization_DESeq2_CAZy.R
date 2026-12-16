
# 1/27/2025
# eggnog transdecoder but with salmon 
  # Using  CAZY counts: divided count by # assignments the eggnog algo gave it
  # adjusting for "uncertainty according to Brandon, Corinn
# WHAT I AM DOING:
  # use relative abundance - multiple wayss
  # use deseq normalization f
  # compare results

rm(list=ls())

library(tidyverse) # not working right now. 
library(ggplot2)
library(dplyr)
library(readr)
library(DESeq2) 
library(broom)
library(lme4)
library(vsn)
library(hexbin)
library(apeglm)
library(here)
library(ggpubr)

date <- Sys.Date()
source(here("Scripts/DIGME_RNA_functionsModified.R"))


#############################################################################
# BRING in and process FILES !!!
#############################################################################

here::i_am("Scripts/Normalization_DESeq2_CAZy.R")


# FIRST OFF : bring in total number of functionally annotated genes by eggNOG

# bring in counts files
cazy_counts_init= read.csv("L0/cazy_counts_scaled_011725_RNA.csv")  %>% 
  rename_with(tolower, .cols = "CAZy")

# bring in extra gene description files
cazy_desc <- read.delim("L0/Extra files for analysis/cazy_data_20260910.txt" )

# total number of annotated reads
total_eggnog_annotations  = read.csv("L0/annotated_eggnog_reads_persample_RNA.csv")

#add coreuniqueID col.
cazy_counts_init$CoreUniqueID <- gsub(pattern = "_S[0-9].*", replacement = "", cazy_counts_init$SampleID)
total_eggnog_annotations$CoreUniqueID <- gsub(pattern = "_S[0-9].*", replacement = "", total_eggnog_annotations$SampleID)

# bring in finalized metadata
#meta <- read.csv("L0/DIGME_data_global.csv") # noteL C02_eq is measurements 2-4
#meta_new = meta %>% filter(SiteCode == "ukulingadrt.za")  # keep only ukulinga
meta <- read.csv("L1/Ukulinga_Metadata_full.csv") # noteL C02_eq is measurements 2-4

# merge with meta
cazy_counts_init2 =merge(cazy_counts_init,meta,by= "CoreUniqueID")
total_eggnog_annotations_wmeta =merge( total_eggnog_annotations, meta,by= "CoreUniqueID")


# calculate totalcazy and cazy counts per sample
cazy_counts_all = cazy_counts_init2 %>% group_by(SampleID) %>% summarize(totalcazysample = sum(count))

# merge count data with both "sample counts" - database specific. and total annotated. 
cazy_counts_init3 = merge (cazy_counts_init2 , total_eggnog_annotations, by = c("CoreUniqueID", "SampleID") )

cazy_counts = merge(cazy_counts_init3, cazy_counts_all, by= "SampleID")


# Count up BOTH relative abundance measurements
  # relabundance out of all annotated eggnog
cazy_counts$relabun_eggnog = cazy_counts$count / cazy_counts$totalsamplereads * 100


# relative abundance out of all annotated database-specific
cazy_counts$relabun_cazy = cazy_counts$count / cazy_counts$totalcazysample * 100


# a couple plots to look aat how closely correlated these are
plot(cazy_counts$relabun_cazy,cazy_counts$relabun_eggnog) # very CLOse!
plot(cazy_counts$relabun_cazy,cazy_counts$TPM) # less close,,,,,, 
plot(cazy_counts$relabun_eggnog,cazy_counts$TPM)

cazy_counts$logWP <- -log10(cazy_counts$ActualWP)
hist (cazy_counts$logWP )

############################################################
# Sample x gene to do deseq normalization. 
############################################################

#### cazy
sitexsp_raw_wmeta <-cazy_counts %>% 
  dplyr::select(c(SampleID,RainTrt,logWP,CO2_eq,cazy,count,FieldRep)) %>% 
  pivot_wider(names_from=cazy, values_from = count, values_fill = 0)
names(sitexsp_raw_wmeta)

# make raw sample x gene table

metadata_names = c('SampleID','RainTrt','logWP','CO2_eq','FieldRep')
sitexsp_raw <- as.data.frame (sitexsp_raw_wmeta %>% select(-metadata_names) )

sitexsp_raw_metadata <- as.data.frame (sitexsp_raw_wmeta %>% select(metadata_names) )
sitexsp_raw_metadata$RainTrt <- as.factor(sitexsp_raw_metadata$RainTrt)
sitexsp_raw_metadata$FieldRep <- as.factor(sitexsp_raw_metadata$FieldRep)
table(sitexsp_raw_metadata$RainTrt )
levels(sitexsp_raw_metadata$RainTrt )

sitexsp_raw_t =t(sitexsp_raw )
sitexsp_raw_t <- round(sitexsp_raw_t)


write.csv(sitexsp_raw_wmeta, here (paste0("L1/RNA_SitexSp_raw_cazys", date, " .csv") ),row.names=F)
############################################################
# cazy : run deseq2  
  # in order to get filtered, normalized (NOT transformed!) counts for downstresm
# To assess which cazys have a relationship with GWC in A and D treatments.
############################################################

######ALL !
# with plot to check

# dds with plot
dds_FR <- DESeqDataSetFromMatrix(countData = sitexsp_raw_t,
                                 colData = sitexsp_raw_metadata,
                                 design = ~RainTrt:FieldRep +RainTrt + RainTrt:poly(logWP,2)) 

###


dds <- DESeqDataSetFromMatrix(countData = round (sitexsp_raw_t ), # round, since i divided
                                  colData = sitexsp_raw_metadata,
                                  design = ~RainTrt + RainTrt:poly(logWP,2)) # TESTED THIS !!!! Design does not matter for normalization output.

dds <- estimateSizeFactors(dds) # estimate size factors
length(dds ) 

plot( sizeFactors(dds), colSums(counts(dds)), # assess them
      ylab = "library sizes", xlab = "size factors", cex = .6 ) #read counts normalized for sequencing depth 

deseq_counts_init = counts(dds,normalized =T) # 

# GOING FORWARD: using filtered-by-abundance, NOT !!! rlog- transformed data.
deseq_counts_t = as.data.frame (t(deseq_counts_init))
deseq_counts= rownames_to_column(deseq_counts_t, var="SampleID")
deseq_counts_long = deseq_counts %>% pivot_longer(!SampleID, names_to = "cazy", values_to ="deseq_counts")

write.csv(deseq_counts_long,here ( paste0 ("L1/deseq_normalized_counts_CAZy", date, ".csv" ) ), row.names=F)


# QUICK comparison of normalization methods
allcountmethods  = deseq_counts_long  %>% 
  merge (cazy_counts %>% select (cazy, relabun_cazy, relabun_eggnog,SampleID), by = c ("SampleID", "cazy")) # %>% # they are just zeroes
  #pivot_longer(cols = c (deseq_counts, relabun_cazy,relabun_eggnog ), names_to = "method", values_to = "count")


relabun_cazy = allcountmethods %>% 
  ggplot (aes ( x  =deseq_counts , y =  relabun_cazy )) +
  geom_point(alpha = 0.4) +
  theme_bw()  +
    stat_cor(aes(label = after_stat(rr.label)), color = "black", r.digits = 4)


relabun_egg = allcountmethods %>% 
  ggplot (aes ( x  =deseq_counts , y =  relabun_eggnog )) +
  geom_point(alpha = 0.4) +
  theme_bw()  +
  stat_cor(aes(label = after_stat(rr.label)), color = "black", r.digits = 4)

combo = ggarrange (relabun_cazy ,relabun_egg ,nrow = 1 )

ggsave ("Figures/Figure_Sup_NormCompare_cazy.png", plot = combo, width =6, height = 3, dpi = 300)



########################
# filtering genes by abundance.
########################

# NOW we filter !!!!
counts(dds)
#keep_genes <- rowSums (counts(dds) > 5  ) > 3 # keep genes with at more than 5 genes in at least 4 samples.

32*.2
table(rowSums (counts(dds)!=0) > 5) # must be in at least 6 samples
table(rowSums (counts(dds)!=0) > 3) # must be in at least 4 samples 
table(rowSums (counts(dds)!=0) > 4) 
table(rowSums (counts(dds) > 5  ) > 3 ) # okay so this knocks off like a few? 
# you can filter genes after normalization!!!!!

# this would be keeping genes that are present in at least 4 sampless 
keep_genes = rowSums (counts(dds)!=0) > 3
table(keep_genes)
dds <- dds[ keep_genes, ] 
dim(dds) # 7593   32 # GOING WITH THIS!@@@@
# 7469   32 wgen taking out the ribosomal

dds= DESeq(dds)



# TESTING plot

# RUN model
design(dds_FR)
dds_FR<- dds_FR[ keep_genes, ] 
# run against model WITHOUT fieldrep!!!!
dds_FR= DESeq(dds_FR, test = "LRT", reduced = ~ RainTrt + RainTrt:poly(logWP, 2))
resultsNames(dds_FR)
dds_FRtrt <- results(dds_FR) # get results. You can customize this

dds_FRtrt  %>% as.data.frame %>% filter(padj<0.05) %>% nrow() 
dds_FRtrt  %>% as.data.frame %>% filter(pvalue<0.05) %>% nrow()
dds_FRtrt  %>% as.data.frame %>% filter(pvalue<0.05) %>% nrow()
dds_FRtrt  %>% as.data.frame %>% filter(pvalue>0.05) %>% nrow()
dds_FRtrt  %>% as.data.frame () %>% View() 



########################
# the hypothesis testing. 
 # approach: is there a significant linear and/or quadratic relationship with WP...
    # within each treatment?
########################



###################
# Analysis 0 less important: overall more/less abundant in drought trt?
###################

res.trt <- results(dds, name= "RainTrt_Drought_vs_Ambient") # get results. You can customize this
hist(res.trt$padj)

# shrink log fold changes association with condition:
res_lfcShrink.trt <- lfcShrink(dds, coef=2, type = "apeglm")
hist(res.trt$log2FoldChange)  # fucked
hist(res_lfcShrink.trt$log2FoldChange) # thsssee aare incredibly shrunken now....

plotMA(res_lfcShrink.trt ) # sigs have very low LFC

res_lfcShrink.trt %>% as.data.frame %>% filter(padj<0.05) %>% nrow() # 98 significant p value, but very low LFC
res_lfcShrink.trt %>% as.data.frame %>% filter(padj<0.05 & abs(log2FoldChange) >=1) %>% nrow()

#res_lfcShrink_sig.trt <- res_lfcShrink.trt %>%  as.data.frame() %>% filter(padj<0.05  & abs(log2FoldChange) >= 1) \
#nrow(res_lfcShrink_sig.trt) # only one gene with LFC > 1....
res_lfcShrink_sig.trt <- res_lfcShrink.trt %>%  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
#hist(res_lfcShrink_sig.trt$log2FoldChange, breaks=200) # these are useless. 
#write.csv(res_lfcShrink_sig.trt, "L2/A_vs_D_deseq_sig_028925.csv")

#write.csv(res_lfcShrink.trt, "L2/A_vs_D_deseq_all_028925.csv")


###################
# Analysis 1: Are there linear relationships of expression with WP in ambient trt? Drt trt?
###################


######### AMBIENT - linear 

resultsNames(dds)
res.amb.lin <- results(dds, name= "RainTrtAmbient.poly.logWP..2.1") # get results. You can customize this
hist(res.amb.lin$padj) 

res_lfcShrink_amb_lin <- lfcShrink(dds, coef=3, type = "apeglm")
hist(res.amb.lin$log2FoldChange)  # 
hist(res_lfcShrink_amb_lin$log2FoldChange) # better!

plotMA(res_lfcShrink_amb_lin ) # good.

#res_lfcShrink_sig_amb_lin <- res_lfcShrink_amb_lin %>%  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
res_lfcShrink_amb_lin_df <- res_lfcShrink_amb_lin  %>%  as.data.frame() 
res_lfcShrink_amb_lin_df$test <- "Linear_amb"

# make an initial list of significant ambient linear genes
res_lfcShrink_amb_lin_sigInit <- res_lfcShrink_amb_lin_df %>% filter (padj < 0.05 & abs(log2FoldChange)>=1)

###########
# Drought - LINEAR
resultsNames(dds)
res.drt.lin <- results(dds, name= "RainTrtDrought.poly.logWP..2.1") # get results. You can customize this
res.drt.lin
hist(res.drt.lin$pvalue)
hist(res.drt.lin$padj) # lots


res_lfcShrink_drt_lin <- lfcShrink(dds, coef=4, type = "apeglm")
#apeglm was what the tutorial recommended but apeglm not working
hist(res.drt.lin$log2FoldChange)  
hist(res_lfcShrink_drt_lin$log2FoldChange) # better!

plotMA(res_lfcShrink_drt_lin ) # some sig have very low LFCs. 

res.drt.lin %>% as.data.frame %>% filter(padj<0.05) %>% nrow() # 1141 significant
res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.05  & abs(log2FoldChange) >= 2)  %>% nrow() # only 100 > 2
res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.05  & abs(log2FoldChange) >= 1)  %>% nrow() # 438 > 1
res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.01) %>% nrow() #

res_lfcShrink_drt_lin_df <- res_lfcShrink_drt_lin %>% as.data.frame()
res_lfcShrink_drt_lin_df$test <- "Linear_drt"

res_lfcShrink_drt_lin_sigInit <- res_lfcShrink_drt_lin_df %>% filter (padj < 0.05 & abs(log2FoldChange)>=1)

###################
# Analysis 2: Are there Quadratic expressions WP in ambient trt? Drt trt?
###################

###########
# results : WP under ambient - quadratic
resultsNames(dds)
res.amb.quad <- results(dds, name= "RainTrtAmbient.poly.logWP..2.2") # get results. You can customize this

res_amb_quad_df <- res.amb.quad  %>% as.data.frame()
res_amb_quad_df$test <- "Quadratic_amb"
#res_lfcShrink_amb_quad <- lfcShrink(dds, coef=5, type = "apeglm") # sone riws diudnit cinverge

#plotMA(res_lfcShrink_amb_quad ) # good.
res_amb_quad_sigInit <- res_amb_quad_df  %>% filter (padj < 0.05 )


#make a vector of responsive ambient genes 
ambient_responsive_genes_vector <-unique ( c (rownames (res_lfcShrink_amb_lin_sigInit ), rownames (res_amb_quad_sigInit)  ) )




####### LRT TEST for linear vs drought! with in ambient trt

design(dds)

dds_ambient <- dds[, dds$RainTrt == "Ambient"]

# Drop unused factor levels
dds_ambient$RainTrt <- droplevels(dds_ambient$RainTrt)


# Fit linear vs. quadratic model on the subset
design(dds_ambient) <- ~ poly(logWP, 2)
dds_ambient_lrt <- DESeq(  dds_ambient, test = "LRT",  reduced = ~ poly(logWP, 1))

res_ambient_lrt <- results(dds_ambient_lrt)
# before filtering out the non sig: p value
res_ambient_lrt %>% as.data.frame %>% filter (padj < 0.1) # five.


# CALCULATE adjuste p values ON A SUBSET! since we only care about ones that have been identified as sig
res_ambient_lrt_sub <- res_ambient_lrt[rownames(res_ambient_lrt ) %in% ambient_responsive_genes_vector, ]

res_ambient_lrt_df<- res_ambient_lrt_sub %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )

res_ambient_lrt_df %>% as.data.frame %>% filter (padj < 0.1) # six!

res_ambient_lrt_df$test <-  "LRT_QUAD_amb"


# res_ambient_lrt_df <- res_ambient_lrt %>% as.data.frame
res_ambient_lrt_df$test <-  "LRT_QUAD_amb"


###########
# results : WP under drought - QUAD
resultsNames(dds)
res.drt.quad <- results(dds, name= "RainTrtDrought.poly.logWP..2.2") # get results. You can customize this
res.drt.quad
hist(res.drt.quad$pvalue)
hist(res.drt.quad$padj) # lots

res_drt_quad_df <- res.drt.quad  %>% as.data.frame()
res_drt_quad_df$test <- "Quadratic_drt"

res_drt_quad_sigInit <- res_drt_quad_df %>% filter (padj < 0.05)


# make a vector of all responsive genes in drouhgth treatment 
drought_responsive_genes_vector <-unique ( c (rownames (res_lfcShrink_drt_lin_sigInit ), rownames (res_drt_quad_sigInit)  ) )



###### LRT TEST for linear vs quad in drought treatment!!

dds_drought <- dds[, dds$RainTrt == "Drought"]

# Drop unused factor levels
dds_drought$RainTrt <- droplevels(dds_drought$RainTrt)

# Fit linear vs. quadratic model on the subset
design(dds_drought) <- ~ poly(logWP, 2)
dds_drought_lrt <- DESeq(  dds_drought, test = "LRT",  reduced = ~ poly(logWP, 1))

res_drought_lrt <- results(dds_drought_lrt)
res_drought_lrt %>% as.data.frame %>% filter (padj < 0.1) # 9? it looks like


# res_drought_lrt_df <- res_drought_lrt %>% as.data.frame

# CALCULATE ON A SUBSET! only the ones previously sig. 
res_drought_lrt_sub <- res_drought_lrt[rownames(res_drought_lrt) %in% drought_responsive_genes_vector, ]

res_drought_lrt_df<- res_drought_lrt_sub  %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )

res_drought_lrt_df %>% as.data.frame %>% filter (padj < 0.1) # 10 I think

hist(res_drought_lrt_df$padj)

res_drought_lrt_df$test <- "LRT_QUAD_drt"

###################
# Analysis 3: Are slopes of curves different in A and D??
###################


all_responsive_genes_vector = unique (c (ambient_responsive_genes_vector, 
                                         drought_responsive_genes_vector))

# one way: totally differnt design.
# dds2 <- dds
# # update design 
# design(dds2) <- ~ RainTrt + poly(logWP, 2) + RainTrt:poly(logWP, 2)
# 
# dds2_lrt_shape <- DESeq(
#   dds2, 
#   test = "LRT", 
#   reduced = ~ RainTrt + poly(logWP, 2)
# )
# 
# dds2_lrt_shape
# # one way to do this: see if specifically L or Q differ 
# res_lrt_shape <- results( dds2_lrt_shape ) # if p is sig, significantly different profile. 
# #any part of the trajectory sha
# res_lrt_shape %>% as.data.frame() %>% filter (padj<0.05)


######### Does the linear slope differ between treatments?
res_linear_diff <- results(dds,  contrast =  
                             list("RainTrtDrought.poly.logWP..2.1", "RainTrtAmbient.poly.logWP..2.1"))

res_linear_diff_shrunk <- lfcShrink(dds,  # shrink PFC with ashr
                                    contrast = list("RainTrtDrought.poly.logWP..2.1", 
                                                    "RainTrtAmbient.poly.logWP..2.1"), 
                                    type = "ashr",  res = res_linear_diff)
summary(res_linear_diff_shrunk)
# res_linear_diff_shrunk_df <- res_linear_diff_shrunk %>% as.data.frame()
res_linear_diff_shrunk %>% as.data.frame() %>% filter (padj<0.1) # six overall...
res_linear_diff_shrunk [rownames(res_linear_diff_shrunk ) %in% all_responsive_genes_vector, ] %>% as.data.frame() %>% filter (padj<0.1 ) # three of my geenes
##########
hist (res_linear_diff_shrunk$padj )


# SUBSET TO GENES WE CARE ABOUT.
res_linear_diff_shrunk_sub <- res_linear_diff_shrunk [rownames(res_linear_diff_shrunk ) %in% all_responsive_genes_vector, ]

res_linear_diff_shrunk_df <- res_linear_diff_shrunk_sub  %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )

res_linear_diff_shrunk_df %>% filter (padj<0.1)
hist (res_linear_diff_shrunk_df$padj)

############

res_linear_diff_shrunk_df$test <- "Compare_slopes_linear"

hist (res_linear_diff_shrunk_df$padj)
res_linear_diff_shrunk_df %>% filter (padj<0.1)  %>% nrow()
  
######### compare quadratic slopes
res_quadratic_diff <- results(dds, contrast = 
                                  list("RainTrtDrought.poly.logWP..2.2", "RainTrtAmbient.poly.logWP..2.2"))

# note: I do not think the log fold change is meaningful here.
# how on earth to interpret a lfc of change in slope...
res_quadratic_diff_shrunk <- lfcShrink(dds,  # shrink lfc with ashr
                                       contrast = list("RainTrtDrought.poly.logWP..2.2", 
                                                       "RainTrtAmbient.poly.logWP..2.2"), 
                                       type = "ashr", res = res_quadratic_diff)


# SUBSET TO GENES WE CARE ABOUT.
res_quadratic_diff_shrunk_sub <- res_quadratic_diff_shrunk [rownames(res_quadratic_diff_shrunk ) %in% all_responsive_genes_vector, ]

res_quadratic_diff_shrunk_df <- res_quadratic_diff_shrunk_sub  %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )

#res_quadratic_diff_shrunk_df <- res_quadratic_diff_shrunk %>% as.data.frame()
res_quadratic_diff_shrunk_df$test <- "Compare_slopes_drought"

res_quadratic_diff_shrunk_df %>% filter (padj<0.1)  %>% nrow() # six.


###################
# combine
##################@



all_res <- bind_rows(
  res_lfcShrink_amb_lin_df  %>% rownames_to_column("KO"), # is there a sig linear trend? amb
  res_lfcShrink_drt_lin_df %>% rownames_to_column("KO"), # is there a sig linear trend? drt
  res_amb_quad_df %>% rownames_to_column("KO"), # is there a sig quadratic term amb
  res_drt_quad_df %>% rownames_to_column("KO"), # is there a sig quadratic term drt
  res_ambient_lrt_df %>% rownames_to_column("KO"), # Does LRT indicate that quadratic term improves fit amb
  res_drought_lrt_df %>% rownames_to_column("KO"), # Does LRT indicate that quadratic term improves fit drt
  res_linear_diff_shrunk_df %>% rownames_to_column("KO"), # do linear slopes differ between A and D
  res_quadratic_diff_shrunk_df %>% rownames_to_column("KO") # do quadratic slopes differ between A and D
)



all_res_wide <- all_res %>% 
  pivot_wider(
    id_cols = KO,
    names_from = test,
    values_from = c(baseMean, log2FoldChange, lfcSE, pvalue, padj,stat),
    names_glue = "{.value}_{test}"
  ) 


names (all_res_wide )
cat (noquote (names (all_res_wide ) ) )

all_res_wide_sel <- all_res_wide %>% 
  dplyr::select (KO,
                 baseMean_Linear_amb , 
                 log2FoldChange_Linear_amb,
                 log2FoldChange_Linear_drt ,
                 log2FoldChange_Quadratic_amb, # not for sig but for dir.
                 log2FoldChange_Quadratic_drt,
                 stat_Quadratic_amb,
                 stat_Quadratic_drt,
                 padj_Linear_amb,
                 padj_Linear_drt,
                 padj_Quadratic_amb,
                 padj_Quadratic_drt,
                 padj_LRT_QUAD_amb,
                 padj_LRT_QUAD_drt,
                 padj_Compare_slopes_linear,
                 padj_Compare_slopes_drought,
                 stat_Quadratic_amb,
                 stat_Quadratic_drt
  ) %>% dplyr::rename(  baseMean =baseMean_Linear_amb)

names (all_res_wide_sel)
all_res_wide_desc <- all_res_wide_sel %>%
  mutate( direction_amb = case_when (
    padj_Linear_amb <0.05 & log2FoldChange_Linear_amb >= 1 ~"Increase as it gets wetter", # sig p,lfc pos and at least 1
    padj_Linear_amb <0.05 & log2FoldChange_Linear_amb <= -1  ~"Increase as it gets drier", # sig p,lfc neg and at <-1
    .default                    = "n/s linear trend" ) ,
    direction_drt = case_when (
      padj_Linear_drt <0.05 & log2FoldChange_Linear_drt >= 1  ~"Increase as it gets wetter", # sig p,lfc pos and at least 1
      padj_Linear_drt <0.05 & log2FoldChange_Linear_drt <= -1 ~"Increase as it gets drier",  # sig p,lfc neg and at <-1
      .default                    = "n/s linear trend" )  
  ) %>% 
  mutate (
    quadratic_amb = case_when (
      padj_Quadratic_amb <0.05 &  # if sig quad
        padj_LRT_QUAD_amb < 0.1  &  # and sig improvement with quadratic term
        log2FoldChange_Quadratic_amb > 0 & # and positive sign
        direction_amb == "Increase as it gets wetter"  # and already know its increasing
      ~"U shaped increasing as it gets wetter", # then this is acceleration u shaped with overall trend towards inc with wp
      padj_Quadratic_amb <0.05 &  # if sig quad
        padj_Quadratic_drt < 0.1  &  # and sig improvement with quadratic term
        log2FoldChange_Quadratic_amb > 0 & # and positive sign
        direction_amb == "Increase as it gets drier"  # and already know its decreasing
      ~"U shaped increasing as it gets drier", # then this is acceleration u shaped with overall trend towards dec with wp
      padj_Quadratic_amb <0.05 &  # if sig quad
        padj_Quadratic_drt < 0.1  &  # and sig improvement with quadratic term
        log2FoldChange_Quadratic_amb < 0 & # and negative sign
        direction_amb == "Increase as it gets wetter"  # and already know its increasing
      ~"Hump shaped increasing with WP", # hump shaped, tend 
      padj_Quadratic_amb <0.05 &  # sig quad
        padj_Quadratic_drt < 0.1  &  # sig improvement with quadratic term
        log2FoldChange_Quadratic_amb < 0 & # negative sign
        direction_amb == "Increase as it gets drier"  # already know its increasing
      ~"Hump shaped increasing as it gets drier",
      padj_Quadratic_amb <0.05 &  # if sig quad
        padj_Quadratic_drt < 0.1  &  # and sig improvement with quadratic term
        log2FoldChange_Quadratic_amb > 0 & # and positive sign
        direction_amb == "n/s linear trend"  # no linear trend
      ~"U shaped", # then it is u shaped.
      padj_Quadratic_amb <0.05 &  # if sig quad
        padj_Quadratic_drt < 0.1  &  # and sig improvement with quadratic term
        log2FoldChange_Quadratic_amb < 0 & # and negative sign
        direction_amb == "n/s linear trend"  # no linear trend
      ~"Hump shaped", # then it is hump shaped.
      .default                    = "not sig quad" 
    )
  ) %>% mutate (
    quadratic_drt = case_when (
      padj_Quadratic_drt <0.05 &  # sig quad
        padj_LRT_QUAD_drt < 0.1  &  # sig improvement with quadratic term
        log2FoldChange_Quadratic_drt > 0 & # positive sign
        direction_drt == "Increase as it gets wetter"  # already know its increasing
      ~"U shaped increasing as it gets wetter",
      padj_Quadratic_drt <0.05 &  # sig quad
        padj_Quadratic_drt < 0.1  &  # sig improvement with quadratic term
        log2FoldChange_Quadratic_drt > 0 & # positive sign
        direction_drt == "Increase as it gets drier"  # already know its decreasing
      ~"U shaped increasing as it gets drier",
      padj_Quadratic_drt <0.05 &  # sig quad
        padj_Quadratic_drt < 0.1  &  # sig improvement with quadratic term
        log2FoldChange_Quadratic_drt < 0 & # negative sign
        direction_drt == "Increase as it gets wetter"  # already know its increasing
      ~"Hump shaped increasing with WP",
      padj_Quadratic_drt <0.05 &  # sig quad
        padj_Quadratic_drt < 0.1  &  # sig improvement with quadratic term
        log2FoldChange_Quadratic_drt < 0 & # positive sign
        direction_drt == "Increase as it gets drier"  # already know its increasing
      ~"Hump shaped increasing as it gets drier",
      .default                    = "not sig quad"
    )
  )  %>% 
  mutate ( Dif_Amb_Drt_Lin = case_when (
    padj_Compare_slopes_linear < 0.1 & # p value sig
      (direction_amb != "n/s linear trend" | direction_amb != "n/s linear trend")  # at least one of the linear trends is sig
    ~ "Different linear slopes",
    .default                    = "n/s"),
    Dif_Amb_Drt_quad = case_when (padj_Compare_slopes_linear < 0.1 &
                                    (quadratic_amb != "not sig quad" | quadratic_amb != "not sig quad")  # at least one of the quadratic curves is sig
                                  ~ "Different quadratic curves",
                                  .default                    = "n/s")
  )



all_res_wide_desc %>% 
  group_by (direction_amb,direction_drt,quadratic_amb,quadratic_drt,Dif_Amb_Drt_Lin, Dif_Amb_Drt_quad) %>% 
  dplyr::count() %>% 
  View()

# how many show overall linear trend??
all_res_wide_desc %>% 
  filter (direction_amb != "n/s linear trend") %>% dplyr::count() #58 

all_res_wide_desc %>% 
  filter (direction_drt != "n/s linear trend") %>% dplyr::count() # 122 more than double

# how many have a quadratic curve?
all_res_wide_desc %>% 
  filter (quadratic_amb!="not sig quad") %>% dplyr::count() # 33
all_res_wide_desc %>% 
  filter (quadratic_drt!="not sig quad") %>% dplyr::count() # 21

# how many show only a quadratic trend?
all_res_wide_desc %>% 
  filter (direction_amb == "n/s linear trend" & 
            quadratic_amb!="not sig quad") %>% dplyr::count() # 26
all_res_wide_desc %>% 
  filter (direction_drt == "n/s linear trend" & 
            quadratic_drt!="not sig quad") %>% dplyr::count() # none

all_res_wide_desc  %>% group_by (direction_amb,direction_drt) %>% dplyr::count()

write.csv(all_res_wide_desc , here (paste0("L2/Deseq_response_categories_cazy",date, ".csv")) )




###########

# old but some overlap.
























# results : RainTrt
res.trt <- results(dds, name= "RainTrt_Drought_vs_Ambient") # get results. You can customize this
hist(res.trt$padj)

# shrink log fold changes association with condition:
res_lfcShrink.trt <- lfcShrink(dds, coef=2, type = "apeglm")
hist(res.trt$log2FoldChange)  # fucked
hist(res_lfcShrink.trt$log2FoldChange) # thsssee aare incredibly shrunken now....

plotMA(res_lfcShrink.trt ) # sigs have very low LFC

res_lfcShrink.trt %>% as.data.frame %>% filter(padj<0.05) %>% nrow() # 3 significant p value, but very low LFC
res_lfcShrink.trt %>% as.data.frame %>% filter(padj<0.05 & abs(log2FoldChange) >=1) %>% nrow()



###########
# results : WP under ambient - LINEAR
resultsNames(dds)
res.amb.lin <- results(dds, name= "RainTrtAmbient.poly.logWP..2.1") # get results. You can customize this
hist(res.amb.lin$padj) 

res_lfcShrink_amb_lin <- lfcShrink(dds, coef=3, type = "apeglm")
hist(res.amb.lin$log2FoldChange)  # 
hist(res_lfcShrink_amb_lin$log2FoldChange) # better!

plotMA(res_lfcShrink_amb_lin ) # good.

res_lfcShrink_sig_amb_lin <- res_lfcShrink_amb_lin %>%  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
res_lfcShrink_sig_amb_lin 

###########
# results : WP under drought - LINEAR
resultsNames(dds)
res.drt.lin <- results(dds, name= "RainTrtDrought.poly.logWP..2.1") # get results. You can customize this
res.drt.lin
hist(res.drt.lin$pvalue)
hist(res.drt.lin$padj) # lots


res_lfcShrink_drt_lin <- lfcShrink(dds, coef=4, type = "apeglm")
hist(res.drt.lin$log2FoldChange)  # fucked
hist(res_lfcShrink_drt_lin$log2FoldChange) # better!

plotMA(res_lfcShrink_drt_lin ) # some sig have very low LFCs. 


res_lfcShrink_sig_drt_lin <- res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
dim(res_lfcShrink_sig_drt_lin) 


###########
# results : WP under ambient - quadratic
resultsNames(dds)
design(dds)
res.amb.quad <- results(dds, name= "RainTrtAmbient.poly.logWP..2.2") # get results. You can customize this

res_lfcShrink_amb_quad <- lfcShrink(dds, coef=5, type = "apeglm") # sone riws diudnit cinverge


plotMA(res_lfcShrink_amb_quad ) # good.

res_lfcShrink_sig_amb_quad <- res_lfcShrink_amb_quad %>%  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
res_lfcShrink_sig_amb_quad

dds_lrt_amb <- DESeq(dds, test = "LRT", reduced = ~~RainTrt + RainTrt:poly(logWP, 1))
res_lrt_amb <- results( dds_lrt_amb )
res_lrt_amb %>% as.data.frame %>% filter (padj < 0.05)

###########
# results : WP under drought - QUAD
resultsNames(dds)
res.drt.quad <- results(dds, name= "RainTrtDrought.poly.logWP..2.2") # get results. You can customize this
res.drt.quad
hist(res.drt.quad$pvalue)
hist(res.drt.quad$padj) # lots


res_lfcShrink_drt_quad <- lfcShrink(dds, coef=6, type = "apeglm")

hist(res.drt.quad$log2FoldChange)  # fucked
hist(res_lfcShrink_drt_quad$log2FoldChange) # better!

plotMA(res_lfcShrink_drt_quad ) # some sig have very low LFCs. 

dds_lrt_drt <- DESeq(dds, test = "LRT", reduced = ~~RainTrt + RainTrt:poly(logWP, 1))
res_lrt_drt <- results( dds_lrt_drt )
res_lrt_drt %>% as.data.frame %>% filter (padj < 0.05)


res_lfcShrink_sig_drt_quad <- res_lfcShrink_drt_quad %>%  
  as.data.frame() %>% filter(padj<0.05 &  abs(log2FoldChange) >= 0.5)
dim(res_lfcShrink_sig_drt_quad) 



# combine the four
# SIG ONLY:
res_lfcShrink_sig_amb_lin$TrtSig = "Ambient"
res_lfcShrink_sig_drt_lin$TrtSig = "Drought"
res_lfcShrink_sig_amb_quad$TrtSig = "Ambient"
res_lfcShrink_sig_drt_quad$TrtSig = "Drought"

res_lfcShrink_sig_amb_lin$Term = "Linear"
res_lfcShrink_sig_drt_lin$Term = "Linear"
res_lfcShrink_sig_amb_quad$Term = "Quadratic"
res_lfcShrink_sig_drt_quad$Term = "Quadratic"

res_lfcShrink_sig_amb_lin <- rownames_to_column(res_lfcShrink_sig_amb_lin, var = "cazy")
res_lfcShrink_sig_drt_lin <- rownames_to_column(res_lfcShrink_sig_drt_lin, var = "cazy")
res_lfcShrink_sig_amb_quad<- rownames_to_column(res_lfcShrink_sig_amb_quad, var = "cazy")
res_lfcShrink_sig_drt_quad <- rownames_to_column(res_lfcShrink_sig_drt_quad, var = "cazy")


res_lfcShrink_sig_all = rbind(res_lfcShrink_sig_amb_lin, res_lfcShrink_sig_drt_lin,
                              res_lfcShrink_sig_amb_quad, res_lfcShrink_sig_drt_quad)
head(res_lfcShrink_sig_all)
dim(res_lfcShrink_sig_all)

write.csv(res_lfcShrink_sig_all, paste0("L2/DESeq2_sig_cazy_genes", date,".csv" ), row.names=F)

min(abs(res_lfcShrink_sig_all$log2FoldChange))
max(res_lfcShrink_sig_all$pvalue )


# NOW all genes including nonsig
res_lfcShrink_amb_lin$TrtSig = "Ambient"
res_lfcShrink_drt_lin$TrtSig = "Drought"
res_lfcShrink_amb_quad$TrtSig = "Ambient"
res_lfcShrink_drt_quad$TrtSig = "Drought"

res_lfcShrink_amb_lin$Term = "Linear"
res_lfcShrink_drt_lin$Term = "Linear"
res_lfcShrink_amb_quad$Term = "Quadratic"
res_lfcShrink_drt_quad$Term = "Quadratic"

res_lfcShrink_amb_lin <- rownames_to_column(as.data.frame(res_lfcShrink_amb_lin), var = "cazy")
res_lfcShrink_drt_lin <- rownames_to_column(as.data.frame(res_lfcShrink_drt_lin), var = "cazy")
res_lfcShrink_amb_quad<- rownames_to_column(as.data.frame(res_lfcShrink_amb_quad), var = "cazy")
res_lfcShrink_drt_quad <- rownames_to_column(as.data.frame(res_lfcShrink_drt_quad), var = "cazy")
#intersect(res_lfcShrink_amb$cazy, res_lfcShrink_drt$cazy)
# 224 genes are shared . (238)( now 236 with no ribosomes)

res_lfcShrink_all = rbind(res_lfcShrink_amb_lin, res_lfcShrink_drt_lin,
                              res_lfcShrink_amb_quad, res_lfcShrink_drt_quad)
head(res_lfcShrink_all)
dim(res_lfcShrink_all)

write.csv(res_lfcShrink_all,  paste0("L2/DESeq2_genes_CAZy_ALL", date,".csv" ), row.names=F)


########### PLOT shape of curve  for significant genes. 




##### AMBIENT  - lienar
significant_lin_amb  = deseq_counts_long  %>% 
  mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
  merge (meta_new, by = "CoreUniqueID") %>% 
  filter (RainTrt == "Ambient") %>%
  merge (res_lfcShrink_sig_amb_lin %>% select(cazy, log2FoldChange) , by = "cazy") %>%   # merge with ambient. 
  merge (cazy_desc, by = "cazy", all.x = T) %>% 
  mutate(short1 = gsub("\\;.*", "", cazy_description)) %>%  # add short label
  mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
  filter (!cazy %in% res_lfcShrink_sig_amb_quad$cazy ) %>%  # remove if in quad 
  mutate(lfc_posorneg = log2FoldChange>0)
  
significant_lin_amb_fig = significant_lin_amb %>% 
  ggplot(aes (x = ActualWP, y = deseq_counts )) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus , expand = c (0,0)) +
  geom_text(
    aes(x = Inf, y = Inf, label = cazy , color = lfc_posorneg) ,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 4) +
    geom_text(
      data = significant_lin_amb %>% select (cazy,deseq_counts,short,lfc_posorneg) %>% group_by(short,cazy,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
      aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
      hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
      vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
      size = 4) +
  geom_text(
    aes(x = Inf, y = Inf, label = short , color = lfc_posorneg) ,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = -10 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 4) +
  facet_wrap(~cazy, scales = "free") + theme_bw() + 
  scale_color_manual(values = c ("red", "blue")) +
  theme( #panel.spacing.x =   unit(-1, "lines"), # 5
       # panel.spacing.y =   unit(-0.5, "lines"), # 3
         axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
         axis.text.y = element_text(size = 7),
        strip.background = element_blank(),
        strip.text = element_blank() ,
        legend.position = "none") 

significant_lin_amb_fig

ggsave ("Figures/Figure_Sup_SigGenes_A_L.png", plot = significant_lin_amb_fig, width =12, height = 12, dpi = 300)

##### AMBIENT  - quad

significant_quad_amb = deseq_counts_long  %>% 
  mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
        merge (meta_new, by = "CoreUniqueID") %>% 
  filter (RainTrt == "Ambient") %>%
  merge (res_lfcShrink_sig_amb_quad %>% select(cazy, log2FoldChange) , by = "cazy") %>% 
  merge (cazy_desc, by = "cazy", all.x = T) %>% 
  mutate(short1 = gsub("\\;.*", "", cazy_description)) %>%  # add short label
  mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
  mutate(lfc_posorneg = log2FoldChange>0) 

significant_quad_amb_fig = significant_quad_amb %>% 
  ggplot(aes (x = ActualWP, y = deseq_counts )) +
  geom_point(size = 0.5, alpha = 0.5) +
 # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
       #      inherit.aes = F) +
  #scale_x_log10() +
  scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus) +
    geom_text(
      data = significant_quad_amb %>% select (cazy,deseq_counts,short,lfc_posorneg) %>% group_by(short,cazy,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
      aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
      hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
      vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
      size = 4) +
  geom_text(
    aes(x = Inf, y = Inf, label = cazy , color = lfc_posorneg) ,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1   # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
  ) +
  facet_wrap(~cazy, scales = "free") + theme_bw() + 
  scale_color_manual(values = c ("red", "blue")) +
  theme(panel.spacing.x =   unit(0, "lines"),
        panel.spacing.y =   unit(0, "lines"),
        axis.text.x = element_text(angle = 45, hjust = 1 , size = 7),
        axis.text.y = element_text(size = 7),
        strip.background = element_blank(),
        strip.text = element_blank() ,
        legend.position = "none")




ggsave ("Figures/Figure_Sup_SigGenes_A_Q.png", plot = significant_quad_amb_fig, width =8, height = 8, dpi = 300)



# DROUght - ambient 
significant_lin_drt = deseq_counts_long  %>% 
  mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
  merge (meta_new, by = "CoreUniqueID") %>% 
  filter (RainTrt == "Drought") %>%
  merge (res_lfcShrink_sig_drt_lin %>% select(cazy, log2FoldChange) , by = "cazy") %>%   # merge with ambient. 
  filter (!cazy %in% res_lfcShrink_sig_drt_quad$cazy ) %>%  # remove if in quad 
  merge (cazy_desc, by = "cazy", all.x = T) %>% 
  mutate(short1 = gsub("\\;.*", "", cazy_description)) %>%  # add short label
  mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
  mutate(lfc_posorneg = log2FoldChange>0)

significant_lin_drt_fig = significant_lin_drt %>% 
  ggplot(aes (x = ActualWP, y = deseq_counts )) +
  geom_point(size = 0.5, alpha = 0.5) +
  # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
  #      inherit.aes = F) +
  #scale_x_log10() +
  scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus , expand = c (0,0)) +
    geom_text(
      data = significant_lin_drt %>% select (cazy,deseq_counts,short,lfc_posorneg) %>% group_by(short,cazy,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
      aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
      hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
      vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
      size = 4) +
  geom_text(
    aes(x = Inf, y = Inf, label = cazy , color = lfc_posorneg) ,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 4) +
  facet_wrap(~cazy, scales = "free") + theme_bw() + 
  scale_color_manual(values = c ("red", "blue")) +
  theme( #panel.spacing.x =   unit(-1, "lines"), # 5
    # panel.spacing.y =   unit(-0.5, "lines"), # 3
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    strip.background = element_blank(),
    strip.text = element_blank() ,
    legend.position = "none") 

#significant_lin_drt_fig

ggsave ("Figures/Figure_Sup_SigGenes_D_L.png", plot = significant_lin_amb_fig, width =12, height = 12, dpi = 300)



# DROUGHT!!  QUAD !!!!!!!!!!!
significant_quad_drt =deseq_counts_long  %>% 
  mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
  merge (meta_new, by = "CoreUniqueID") %>% 
  filter (RainTrt == "Drought") %>%
  merge (res_lfcShrink_sig_drt_quad %>% select(cazy, log2FoldChange) , by = "cazy") %>% 
  merge (cazy_desc, by = "cazy", all.x = T) %>% 
  mutate(short1 = gsub("\\;.*", "", cazy_description)) %>%  # add short label
  mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) )  %>%
  mutate(lfc_posorneg = log2FoldChange>0)

significant_quad_drt_fig = significant_quad_drt %>% 
  ggplot(aes (x = ActualWP, y = deseq_counts )) +
  geom_point(size = 0.5, alpha = 0.5) +
  # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
  #      inherit.aes = F) +
  #scale_x_log10() +
  scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus) +
  geom_text(
    data = significant_quad_drt %>% select (cazy,deseq_counts,short,lfc_posorneg) %>% group_by(short,cazy,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
    aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 4) +
  geom_text(
    aes(x = Inf, y = Inf, label = cazy , color = lfc_posorneg) ,  size = 7,
    hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1   # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
  ) +
  facet_wrap(~cazy, scales = "free") + theme_bw() + 
  scale_color_manual(values = c ("red", "blue")) +
  theme(panel.spacing.x =   unit(0, "lines"),
        panel.spacing.y =   unit(0, "lines"),
        axis.text.x = element_text(angle = 45, hjust = 1 , size = 7),
        axis.text.y = element_text(size = 7),
        strip.background = element_blank(),
        strip.text = element_blank() ,
        legend.position = "none")

ggsave ("Figures/Figure_Sup_SigGenes_D_Q.png", plot = significant_quad_drt_fig, width =11, height = 11, dpi = 300)




list_of_significant_quad_genes <- unique (significant_quad_drt$cazy, significant_quad_amb$cazy )

list_of_significant_lin_genes <- unique (significant_lin_drt$cazy, significant_lin_amb$cazy )

#################
# second approach: do slopes differ by treatment?
#################

# one way to do this: see if specifically L or Q differ 
resultsNames(dds)

######### compare linear slopes with results
res_linear_diff <- results(dds,  contrast =  
                             list("RainTrtDrought.poly.logWP..2.1", "RainTrtAmbient.poly.logWP..2.1"))

res_linear_diff_shrunk <- lfcShrink(dds,  # shrink PFC with ashr
                                    contrast = list("RainTrtDrought.poly.logWP..2.1", 
                                                    "RainTrtAmbient.poly.logWP..2.1"), 
                                    type = "ashr",  res = res_linear_diff)
summary(res_linear_diff_shrunk)


######### compare quadratic slopes
res_quadratic_diff <- results(dds, contrast = 
                          list("RainTrtDrought.poly.logWP..2.2", "RainTrtAmbient.poly.logWP..2.2"))

res_quadratic_diff_shrunk <- lfcShrink(dds,  # shrink lfc with ashr
                                  contrast = list("RainTrtDrought.poly.logWP..2.2", 
                                                  "RainTrtAmbient.poly.logWP..2.2"), 
                                  type = "ashr", res = res_quadratic_diff)

summary(res_quadratic_diff_shrunk)



################
########## combine horizontally to more easily label genes
################

extract_metrics <- function(res_obj, prefix) {
  df <- as.data.frame(res_obj)[, c("log2FoldChange", "padj")]
  colnames(df) <- paste0(prefix, "_", c("LFC", "padj"))
  return(df)
}

res_lfcShrink_amb_lin %>% as.data.frame () %>% filter (abs(log2FoldChange )>= 0.5) %>% 
  filter (padj < 0.05) %>% nrow() # should be 70 ambient linear responders.
res_lfcShrink_amb_quad %>% as.data.frame () %>% filter (abs(log2FoldChange )>= 0.5) %>% 
  filter (padj < 0.05) %>% nrow() # should be 24 drought quad responders.
res_lfcShrink_drt_lin %>% as.data.frame () %>% filter (abs(log2FoldChange )>= 0.5) %>% 
  filter (padj < 0.05) %>% nrow() # should be 146 drought linear responders.
res_lfcShrink_drt_quad %>% as.data.frame () %>% filter (abs(log2FoldChange )>= 0.5) %>% 
  filter (padj < 0.05) %>% nrow() # should be 43 drought quad responders.

# Combine all structural terms into one master matrix
metrics_df <- data.frame(row.names = rownames(dds))
metrics_df <- cbind(metrics_df, extract_metrics(res_lfcShrink_amb_lin, "AmbLin"))
metrics_df <- cbind(metrics_df, extract_metrics(res_lfcShrink_drt_lin, "DrtLin"))
metrics_df <- cbind(metrics_df, extract_metrics(res_lfcShrink_amb_quad ,   "AmbQuad"))
metrics_df <- cbind(metrics_df, extract_metrics(res_lfcShrink_drt_quad,   "DrtQuad"))
metrics_df <- cbind(metrics_df, extract_metrics(res_linear_diff_shrunk, "IntLin"))
metrics_df <- cbind(metrics_df, extract_metrics(res_quadratic_diff_shrunk, "IntQuad"))


# set p value and 
fdr_within_trt  <- 0.05   # Strict 5% FDR for within-treatment slopes
lfc_threshold  <- 0.5  # 0.5 LFC cutoff for within treatment. 
fdr_interaction <- 0.10   # Relaxed 10% FDR for interaction terms wit hlower power



# categorize shapes. 
get_shape_label <- function(lfc_lin, padj_lin, lfc_quad, padj_quad) {
  
  lfc_lin   <- as.numeric(lfc_lin)
  padj_lin  <- as.numeric(padj_lin)
  lfc_quad  <- as.numeric(lfc_quad)
  padj_quad <- as.numeric(padj_quad)
  
  is_lin  <-  padj_lin < fdr_within_trt # test: is p value smaller than cutoff
  is_quad <-  padj_quad < fdr_within_trt # test: is p values smaller than cutoff
  
  is_lin  <- isTRUE(is_lin)
  is_quad <- isTRUE(is_quad)
  
  if (is_lin  & isTRUE(abs(lfc_lin) < lfc_threshold))  is_lin  <- FALSE
  if (is_quad & isTRUE(abs(lfc_quad) < lfc_threshold)) is_quad <- FALSE
  
  # ============================================================================
  # CASE A: BOTH terms significant (Asymmetric curves)
  # NOTE: Formatted for a negative gradient (-0.015 = Wet -> -2.83 = Dry)
  # ============================================================================
  if (is_lin & is_quad) {
    
    # linear and quad sig 
    if (isTRUE(lfc_quad > 0)) { # all of these positive quatratic term
      if (isTRUE(lfc_lin < 0)) {  # if linear trend is negative with WP..
        return("Accelerating U-Shape (Overall higher in dry conditions)")
      } else { # if linear trend is Positive with WP..
        return("De-escalating U-Shape (Overall higher in wet conditions)")
      }
    }
    
    # linear and quad sig 
    if (isTRUE(lfc_quad < 0)) { # all of these are negative quadratic 
      if (isTRUE(lfc_lin < 0)) { # if linear trend is negative with WP..
        return("Late Peak Hump (Overall higher in dry conditions)")
      } else { # if linear trend is Positive with WP..
        return("Early Peak Hump (Overall higher in wet conditions)")
      }
    }
    
    # ============================================================================
    # ONLY linear term significant (Strictly straight lines)
    # ============================================================================
  } else if (is_lin & !is_quad) {
    if (isTRUE(lfc_lin < 0))  return("Positive Linear increases with WP")
    if (isTRUE(lfc_lin > 0))  return("Negative Linear decreases with WP")
    
    # ============================================================================
    # ONLY quadratic term significant 
    # ============================================================================
  } else if (!is_lin & is_quad) { # no overall linear trend
    if (isTRUE(lfc_quad > 0)) return("U-Shape (High at extremes)")
    if (isTRUE(lfc_quad < 0)) return("Hump shaped")
  }
  
  return("Unresponsive to logWP")
}


##### classify each gene according to:
  # is it sensitive to WP in ambient drought or both
  # does the response differ based on drought treatment
all_genes <- rownames(metrics_df)
num_genes <- length(all_genes)

category_table <- data.frame(
  cazy = all_genes,
  Ambient_Baseline_Shape = character(num_genes),
  Drought_Baseline_Shape = character(num_genes),
  Publication_Category   = character(num_genes),
  stringsAsFactors = FALSE
)

# for checking an obviously responsive gene. 
#i= 2284
#K08720
#which ( rownames (metrics_df) == 'K08720' )

for (i in 1:num_genes) {
  gene <- all_genes[i]
  m <- metrics_df[gene, , drop = TRUE]
  
  # generate shape label : wants arguments in this shape: lfc_lin, padj_lin, lfc_quad, padj_quad
  amb_shape <- get_shape_label(m$AmbLin_LFC, m$AmbLin_padj, m$AmbQuad_LFC, m$AmbQuad_padj)
  drt_shape <- get_shape_label(m$DrtLin_LFC, m$DrtLin_padj, m$DrtQuad_LFC, m$DrtQuad_padj)
  
  # Interaction (Did the treatment statistically alter the trajectory?)
  lin_diffs  <- !is.na(m$IntLin_padj) & m$IntLin_padj < fdr_interaction
  quad_diffs <- !is.na(m$IntQuad_padj) & m$IntQuad_padj < fdr_interaction
  
  lin_diffs  <- isTRUE(lin_diffs)
  quad_diffs <- isTRUE(quad_diffs)
  
  # Map comparisons into response categories based on the interaction results
  
  # SITUATION 1: Interaction is NOT significant (The trajectories are statistically parallel/identical)
  if (!lin_diffs & !quad_diffs) {
    # If they are parallel AND flat in both, the gene didn't respond to anything.
    if (amb_shape == "Unresponsive to logWP" & drt_shape == "Unresponsive to logWP") {
      final_category <- "Non-Responder"
      # If they are parallel but have a shape, the treatment had zero effect on the stress response.
      # The gene behaves identically in both Ambient and Drought.
    } else {
      final_category <- paste0("Shared Response Profile (Both are ", amb_shape, ")")
    }
    
    # SITUATION 2: The interaction IS significant (Drought fundamentally altered the shape or slope)
  } else {
    
    # Condition A: It was flat in Ambient, but became a curve/line in Drought.
    # This means the gene's sensitivity to water potential was completely "turned on" by drought.
    if (amb_shape == "Unresponsive to logWP" & drt_shape != "Unresponsive to logWP") {
      final_category <- paste0("Condition-Specific Induction (Flat in Ambient -> ", drt_shape, " in Drought)")
      
      # Condition B: It had a response profile in Ambient, but flattened out entirely in Drought.
      # This means Drought completely desensitized or broke the gene's ability to respond to water potential.
    } else if (amb_shape != "Unresponsive to logWP" & drt_shape == "Unresponsive to logWP") {
      final_category <- paste0("Drought-Induced Suppression (", amb_shape, " in Ambient -> Flat in Drought)")
      
      # Condition C: The descriptive shape string is exactly the same in both (e.g., both are "Positive Linear")
      # BUT we know the interaction is significant. This means the overall shape didn't flip,
      # but the curve in Drought is significantly steeper, hyper-accelerated, or shallower.
    } else if (amb_shape == drt_shape) {
      final_category <- paste0("Intensity Shift (Same shape [", amb_shape, "], but statistically steeper/altered magnitude)")
      
      # Condition D: The shape string is different in Ambient vs. Drought (e.g., Linear Up vs. Hump-shaped).
      # The treatment caused a complete structural change in how the gene handles the environmental gradient.
    } else {
      final_category <- paste0("Shape Reversal (", amb_shape, " in Ambient -> ", drt_shape, " in Drought)")
    }
  }
  
  # SAFETY NET: Caught by statistics. The interaction term says the curves differ,
  # but when looking at Ambient and Drought individually, neither model could confidently declare a shape.
  # This happens with highly noisy data or when a true response sits exactly on the threshold of your FDR cutoff.
  if ((lin_diffs | quad_diffs) & amb_shape == "Unresponsive to logWP" & drt_shape == "Unresponsive to logWP") {
    final_category <- "Statistical Artifact (Differing lines, but neither individually significant)"
  }
  
  category_table$Ambient_Baseline_Shape[i] <- amb_shape
  category_table$Drought_Baseline_Shape[i] <- drt_shape
  category_table$Final_Category[i]   <- final_category
}



myfinaltable <- merge (rownames_to_column(metrics_df, "cazy") , category_table)

table (myfinaltable$Ambient_Baseline_Shape)
table (myfinaltable$Drought_Baseline_Shape)
table (myfinaltable $Final_Category)
myfinaltable_sig <- myfinaltable %>% filter (Final_Category != "Non-Responder" &
                                               Final_Category!= "Statistical Artifact (Differing lines, but neither individually significant)")

nrow(myfinaltable_sig )
########### Updated plots of significant genes 


deseq_counts_with_results_sig <-  deseq_counts_long  %>% 
   filter (cazy %in% myfinaltable_sig$cazy ) %>% 
  mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
  merge (meta_new, by = "CoreUniqueID") %>% 
  merge (myfinaltable_sig) 


plot_of_sig_genes <- deseq_counts_with_results_sig  %>% 
  ggplot(aes (x = ActualWP, y = deseq_counts )) +
  geom_point(size = 0.5, alpha = 0.5 , aes (color = RainTrt)) +
  scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus , expand = c (0,0)) +
  geom_text(
    aes(x = 0, y = -Inf, label = cazy ) ,
    color = "red" ,
    hjust = 2.5  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = -10 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 3) +
  geom_text(
    aes(x = Inf, y = Inf, label = Ambient_Baseline_Shape ) ,
    color = "cornflowerblue" ,
    hjust = 0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 2) +
  geom_text(
    aes(x = Inf, y = Inf, label = Drought_Baseline_Shape ) ,
    color = "orange" ,
    hjust = 0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = 3 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 2) +

  geom_text(
    aes(x = 0, y = 0, label =  Final_Category) , # categiry
    hjust = 0.5  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
    vjust = -0.5 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
    size = 2) +
  facet_wrap(~ cazy, scales = "free_y", ncol = 4 ) +
  theme_bw() + 
  theme(
   
    strip.background = element_blank(), # Removes the background box of the facet strip
    strip.text = element_blank(),       # Removes the text label completely
    panel.spacing = unit(0, "lines"),    # Removes the default space/gap between panels
    axis.text.x = element_text(angle = 45, hjust = 1),
    # Removes the border outlines around the individual panels if they look like empty containers
    panel.border = element_blank()
  ) +
  scale_color_manual(values = c ("cornflowerblue", "orange")) 

plot_of_sig_genes 
# +
  # theme( #panel.spacing.x =   unit(-1, "lines"), # 5
  #   # panel.spacing.y =   unit(-0.5, "lines"), # 3
  #   axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
  #   axis.text.y = element_text(size = 7),
  #   strip.background = element_blank(),
  #   strip.text = element_blank() ,
  #   legend.position = "none") 


  
write.csv (myfinaltable_sig, here ("L2/Deseq_genes_with_significance_categories.csv"))

