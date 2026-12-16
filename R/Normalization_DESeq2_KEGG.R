
# 1/27/2025
# eggnog transdecoder but with salmon 
  # Using ADJUSTED KO AND CAZY counts: divided count by # assignments the eggnog algo gave it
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

here::i_am("Scripts/Normalization_DESeq2_KEGG.R")


# FIRST OFF : bring in total number of functionally annotated genes by eggNOG

# bring in counts files
ko_counts_init= read.csv("L0/ko_counts_scaled_011725_RNA.csv")

# bring in extra gene description files
ko_desc <- read.csv("L0/Extra files for analysis/ko_descriptions.csv")

# total number of annotated reads
total_eggnog_annotations  = read.csv("L0/annotated_eggnog_reads_persample_RNA.csv")

#add coreuniqueID col.
ko_counts_init$CoreUniqueID <- gsub(pattern = "_S[0-9].*", replacement = "", ko_counts_init$SampleID)
total_eggnog_annotations$CoreUniqueID <- gsub(pattern = "_S[0-9].*", replacement = "", total_eggnog_annotations$SampleID)

# bring in updated metadata from Luciana 1-16-25
#meta <- read.csv("L0/DIGME_data_global.csv") # noteL C02_eq is measurements 2-4
#meta_new = meta %>% filter(SiteCode == "ukulingadrt.za")  # keep only ukulinga
meta <- read.csv("L1/Ukulinga_Metadata_full.csv") # noteL C02_eq is measurements 2-4



# merge with meta
ko_counts_init2 =merge(ko_counts_init,meta,by= "CoreUniqueID")
total_eggnog_annotations_wmeta =merge( total_eggnog_annotations, meta,by= "CoreUniqueID")

# remove ribosomal rrna!!
pathway_to_ko_init <- read.csv("L0/Extra files for analysis/KEGG KO to pathway.csv")
names(pathway_to_ko_init)
ribosomal = pathway_to_ko_init %>% filter(Pathway =="map03010")

ko_counts_init3  = ko_counts_init2 %>% filter(!KO %in% ribosomal$KO)

# calculate totalKO and cazy counts per sample
ko_counts_all = ko_counts_init3 %>% group_by(SampleID) %>% summarize(totalKOsample = sum(count))

# merge count data with both "sample counts" - database specific. and total annotated. 
ko_counts_init4 = merge (ko_counts_init3 , total_eggnog_annotations, by = c("CoreUniqueID", "SampleID") )

ko_counts = merge(ko_counts_init4, ko_counts_all, by= "SampleID")


# Count up BOTH relative abundance measurements
  # relabundance out of all annotated eggnog
ko_counts$relabun_eggnog = ko_counts$count / ko_counts$totalsamplereads * 100


# relative abundance out of all annotated database-specific
ko_counts$relabun_KO = ko_counts$count / ko_counts$totalKOsample * 100


# a couple plots to look aat how closely correlated these are
plot(ko_counts$relabun_KO,ko_counts$relabun_eggnog) # very CLOse!
plot(ko_counts$relabun_KO,ko_counts$TPM) # less close,,,,,, 
plot(ko_counts$relabun_eggnog,ko_counts$TPM)

ko_counts$logWP <- -log10(ko_counts$ActualWP)
hist (ko_counts$logWP )


############################################################
# Site x species to do deseq normalization. 
############################################################

#### KO
sitexsp_raw_wmeta <-ko_counts %>% 
  dplyr::select(c(SampleID,RainTrt,logWP,CO2_eq,KO,count,FieldRep)) %>% 
  pivot_wider(names_from=KO, values_from = count, values_fill = 0)
names(sitexsp_raw_wmeta)

metadata_names = c('SampleID','RainTrt','logWP','CO2_eq','FieldRep')

sitexsp_raw <- as.data.frame (sitexsp_raw_wmeta %>% select(-metadata_names) )
rownames(sitexsp_raw) = sitexsp_raw_wmeta$SampleID

sitexsp_raw_metadata <- as.data.frame (sitexsp_raw_wmeta %>% select(metadata_names) )
sitexsp_raw_metadata$RainTrt <- as.factor(sitexsp_raw_metadata$RainTrt)
sitexsp_raw_metadata$FieldRep <- as.factor(sitexsp_raw_metadata$FieldRep)
table(sitexsp_raw_metadata$RainTrt )
levels(sitexsp_raw_metadata$RainTrt )

sitexsp_raw_t =t(sitexsp_raw )
sitexsp_raw_t <- round(sitexsp_raw_t)

length(unique(ko_counts$KO))
#write.csv(sitexsp_wmeta, "RNA_SitexSp_KOs.csv",row.names=F)
############################################################
# KO : run deseq2  
  # in order to get filtered, normalized (NOT transformed!) counts for downstresm
# To assess which KOs have a relationship with GWC in A and D treatments.
############################################################


# dds with plot
dds_FR <- DESeqDataSetFromMatrix(countData = sitexsp_raw_t,
                              colData = sitexsp_raw_metadata,
                              design = ~RainTrt:FieldRep +RainTrt + RainTrt:poly(logWP,2)) 

######ALL !
dds <- DESeqDataSetFromMatrix(countData = sitexsp_raw_t,
                                  colData = sitexsp_raw_metadata,
                                  design = ~RainTrt + RainTrt:poly(logWP,2)) 
dds <- estimateSizeFactors(dds) # estimate size factors
length(dds ) # y

plot( sizeFactors(dds), colSums(counts(dds)), # assess them
      ylab = "library sizes", xlab = "size factors", cex = .6 ) #read counts normalized for sequencing depth 

deseq_counts_init = counts(dds,normalized =T) # 

# GOING FORWARD: using filtered-by-abundance, NOT !!! rlog- transformed data.
deseq_counts_t = as.data.frame (t(deseq_counts_init))
deseq_counts= rownames_to_column(deseq_counts_t, var="SampleID")
deseq_counts_long = deseq_counts %>% pivot_longer(!SampleID, names_to = "KO", values_to ="deseq_counts")

write.csv(deseq_counts_long,here ( paste0 ("L1/deseq_normalized_counts", date, ".csv" ) ), row.names=F)


# QUICK compaarison of normalization methods
allcountmethods  = deseq_counts_long  %>% 
  merge (ko_counts %>% select (KO, relabun_KO, relabun_eggnog,SampleID), by = c ("SampleID", "KO")) # %>% # they are just zeroes
  #pivot_longer(cols = c (deseq_counts, relabun_KO,relabun_eggnog ), names_to = "method", values_to = "count")


relabun_KO = allcountmethods %>% 
  ggplot (aes ( x  =deseq_counts , y =  relabun_KO )) +
  geom_point(alpha = 0.4) +
  theme_bw()  +
    stat_cor(aes(label = after_stat(rr.label)), color = "black", r.digits = 4)


relabun_egg = allcountmethods %>% 
  ggplot (aes ( x  =deseq_counts , y =  relabun_eggnog )) +
  geom_point(alpha = 0.4) +
  theme_bw()  +
  stat_cor(aes(label = after_stat(rr.label)), color = "black", r.digits = 4)

combo = ggarrange (relabun_KO ,relabun_egg ,nrow = 1 )

ggsave ("Figures/Figure_Sup_NormCompare.png", plot = combo, width =6, height = 3, dpi = 300)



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
# KEEP 7432, toss 4994
# you can filter genes after normalization!!!!!

# this would be keeping genes that are present in at least 4 sampless 
keep_genes = rowSums (counts(dds)!=0) > 3
table(keep_genes)
dds <- dds[ keep_genes, ] 
dim(dds) # 7593   32 # GOING WITH THIS!@@@@
# 7469   32 wgen taking out the ribosomal


dds= DESeq(dds)

names(dds)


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
hist(res_lfcShrink_sig.trt$log2FoldChange, breaks=200) # these are useless. 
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
res.drt.lin           %>%  as.data.frame() %>% filter(padj<0.05  & abs(log2FoldChange) >= 1)  %>% nrow() # 2352
res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.05  & abs(log2FoldChange) >= 1)  %>% nrow() # 438 > 1
res_lfcShrink_drt_lin %>%  as.data.frame() %>% filter(padj<0.01) %>% nrow() #

res_lfcShrink_drt_lin_df <- res_lfcShrink_drt_lin %>% as.data.frame()
res_lfcShrink_drt_lin_df$test <- "Linear_drt"

# make an initial list of significant ambient linear genes
res_lfcShrink_drt_lin_sigInit <- res_lfcShrink_drt_lin_df %>% filter (padj < 0.05 & abs(log2FoldChange)>=1)

plot (res.drt.lin$log2FoldChange, res_lfcShrink_drt_lin$log2FoldChange)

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

res_amb_quad_sigInit <- res_amb_quad_df  %>% filter (padj < 0.05 )


#plotMA(res_lfcShrink_amb_quad ) # good.

design(dds)

#make a vector of responsive ambient genes 
ambient_responsive_genes_vector <-unique ( c (rownames (res_lfcShrink_amb_lin_sigInit ), rownames (res_amb_quad_sigInit)  ) )


########## LRT TEST within AMBIENT TREATMENT.
dds_ambient <- dds[, dds$RainTrt == "Ambient"]

# Drop unused factor levels
dds_ambient$RainTrt <- droplevels(dds_ambient$RainTrt)

# Fit linear vs. quadratic model on the subset
design(dds_ambient) <- ~ poly(logWP, 2)
dds_ambient_lrt <- DESeq(  dds_ambient, test = "LRT",  reduced = ~ poly(logWP, 1))

res_ambient_lrt <- results(dds_ambient_lrt)

# CALCULATE ON A SUBSET!
res_ambient_lrt_sub <- res_ambient_lrt[rownames(res_ambient_lrt ) %in% ambient_responsive_genes_vector, ]

res_ambient_lrt_df<- res_ambient_lrt_sub %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )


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


drought_responsive_genes_vector <-unique ( c (rownames (res_lfcShrink_drt_lin_sigInit ), rownames (res_drt_quad_sigInit)  ) )

#res_lfcShrink_drt_quad <- lfcShrink(dds, coef=6, type = "apeglm")

dds_drought <- dds[, dds$RainTrt == "Drought"]


### then do LRT!!!!!
# Drop unused factor levels
dds_drought$RainTrt <- droplevels(dds_drought$RainTrt)

# make a list of sig genes ambient or quadratic 


# Fit linear vs. quadratic model on the subset
design(dds_drought) <- ~ poly(logWP, 2)
dds_drought_lrt <- DESeq(  dds_drought, test = "LRT",  reduced = ~ poly(logWP, 1))

res_drought_lrt <- results(dds_drought_lrt)
res_drought_lrt %>% as.data.frame %>% filter (padj < 0.1)

# CALCULATE ON A SUBSET!
res_drought_lrt_sub <- res_drought_lrt[rownames(res_drought_lrt) %in% drought_responsive_genes_vector, ]

res_drought_lrt_df<- res_drought_lrt_sub  %>%
  as.data.frame() %>%
  #rownames_to_column("KO") %>% 
  filter(!is.na(pvalue)) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH")     # Recalculate BH FDR on subset
  )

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
hist (res_linear_diff_shrunk_df$padj)

############
#res_linear_diff_shrunk_df <- res_linear_diff_shrunk %>% as.data.frame()
res_linear_diff_shrunk_df$test <- "Compare_slopes_linear"

hist (res_linear_diff_shrunk_df$padj)
res_linear_diff_shrunk_df %>% filter (padj<0.1)  




######### compare quadratic slopes
res_quadratic_diff <- results(dds, 
                              contrast = list("RainTrtDrought.poly.logWP..2.2", "RainTrtAmbient.poly.logWP..2.2"))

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
hist (res_quadratic_diff_shrunk$padj )
res_quadratic_diff_shrunk %>% as.data.frame() %>% filter (padj <0.1 ) %>% nrow()
res_quadratic_diff_shrunk_df %>% filter (padj <0.1 ) %>% nrow()
hist (res_quadratic_diff_shrunk_df$padj)


# res_quadratic_diff_shrunk_df <- res_quadratic_diff_shrunk %>% as.data.frame()
res_quadratic_diff_shrunk_df$test <- "Compare_slopes_drought"

res_quadratic_diff_shrunk_df %>% filter (padj<0.1)  %>% nrow()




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

write.csv (all_res , here("L2/Deseq_all_res_wide.csv"), row.names = F)


# pivot wider. 
all_res_wide <- all_res %>% 
  pivot_wider(
    id_cols = KO,
    names_from = test,
    values_from = c(baseMean, log2FoldChange, stat, lfcSE, pvalue, padj,stat),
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


# all_res_wide_desc2 <- all_res_wide_desc %>% 
#   mutate (sig_in_any_way = case_when (
#     ( coalesce (direction_amb!= "n/s linear trend" , FALSE)|
#         coalesce ( direction_drt!="n/s linear trend" , FALSE)|
#         coalesce ( quadratic_amb!="not sig quad" , FALSE)|
#         coalesce( quadratic_drt!="not sig quad" , FALSE))   ~
#       "yes",
#     .default = "no"
#   )
#   )
# all_res_wide_desc2_SIG <- all_res_wide_desc2  %>% filter (sig_in_any_way=="yes") 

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

write.csv(all_res_wide_desc , here (paste0("L2/Deseq_response_categories_kegg",date, ".csv")) )

########### PLOT shape of curve  for significant genes. 
# 
# 
# ko_desc <- read.csv("L0/Extra files for analysis/ko_descriptions.csv")
# 
# 
# ##### AMBIENT  - lienar
# significant_lin_amb  = deseq_counts_long  %>% 
#   mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
#   merge (meta_new, by = "CoreUniqueID") %>% 
#   filter (RainTrt == "Ambient") %>%
#   merge (res_lfcShrink_sig_amb_lin %>% select(KO, log2FoldChange) , by = "KO") %>%   # merge with ambient. 
#   merge (ko_desc, by = "KO", all.x = T) %>% 
#   mutate(short1 = gsub("\\;.*", "", ko_description)) %>%  # add short label
#   mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
#   filter (!KO %in% res_lfcShrink_sig_amb_quad$KO ) %>%  # remove if in quad 
#   mutate(lfc_posorneg = log2FoldChange>0)
#   
# significant_lin_amb_fig = significant_lin_amb %>% 
#   ggplot(aes (x = ActualWP, y = deseq_counts )) +
#   geom_point(size = 0.5, alpha = 0.5) +
#   scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus , expand = c (0,0)) +
#   geom_text(
#     aes(x = Inf, y = Inf, label = KO , color = lfc_posorneg) ,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#     size = 4) +
#     geom_text(
#       data = significant_lin_amb %>% select (KO,deseq_counts,short,lfc_posorneg) %>% group_by(short,KO,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
#       aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
#       hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#       vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#       size = 4) +
#   geom_text(
#     aes(x = Inf, y = Inf, label = short , color = lfc_posorneg) ,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = -10 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#     size = 4) +
#   facet_wrap(~KO, scales = "free") + theme_bw() + 
#   scale_color_manual(values = c ("red", "blue")) +
#   theme( #panel.spacing.x =   unit(-1, "lines"), # 5
#        # panel.spacing.y =   unit(-0.5, "lines"), # 3
#          axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
#          axis.text.y = element_text(size = 7),
#         strip.background = element_blank(),
#         strip.text = element_blank() ,
#         legend.position = "none") 
# 
# significant_lin_amb_fig
# 
# ggsave ("Figures/Figure_Sup_SigGenes_A_L.png", plot = significant_lin_amb_fig, width =12, height = 12, dpi = 300)
# 
# ##### AMBIENT  - quad
# 
# significant_quad_amb = deseq_counts_long  %>% 
#   mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
#         merge (meta_new, by = "CoreUniqueID") %>% 
#   filter (RainTrt == "Ambient") %>%
#   merge (res_lfcShrink_sig_amb_quad %>% select(KO, log2FoldChange) , by = "KO") %>% 
#   merge (ko_desc, by = "KO", all.x = T) %>% 
#   mutate(short1 = gsub("\\;.*", "", ko_description)) %>%  # add short label
#   mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
#   mutate(lfc_posorneg = log2FoldChange>0) 
# 
# significant_quad_amb_fig = significant_quad_amb %>% 
#   ggplot(aes (x = ActualWP, y = deseq_counts )) +
#   geom_point(size = 0.5, alpha = 0.5) +
#  # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
#        #      inherit.aes = F) +
#   #scale_x_log10() +
#   scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus) +
#     geom_text(
#       data = significant_quad_amb %>% select (KO,deseq_counts,short,lfc_posorneg) %>% group_by(short,KO,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
#       aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
#       hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#       vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#       size = 4) +
#   geom_text(
#     aes(x = Inf, y = Inf, label = KO , color = lfc_posorneg) ,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = 1.1   # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#   ) +
#   facet_wrap(~KO, scales = "free") + theme_bw() + 
#   scale_color_manual(values = c ("red", "blue")) +
#   theme(panel.spacing.x =   unit(0, "lines"),
#         panel.spacing.y =   unit(0, "lines"),
#         axis.text.x = element_text(angle = 45, hjust = 1 , size = 7),
#         axis.text.y = element_text(size = 7),
#         strip.background = element_blank(),
#         strip.text = element_blank() ,
#         legend.position = "none")
# 
# 
# 
# 
# ggsave ("Figures/Figure_Sup_SigGenes_A_Q.png", plot = significant_quad_amb_fig, width =8, height = 8, dpi = 300)
# 
# 
# 
# # DROUght - ambient 
# significant_lin_drt = deseq_counts_long  %>% 
#   mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
#   merge (meta_new, by = "CoreUniqueID") %>% 
#   filter (RainTrt == "Drought") %>%
#   merge (res_lfcShrink_sig_drt_lin %>% select(KO, log2FoldChange) , by = "KO") %>%   # merge with ambient. 
#   filter (!KO %in% res_lfcShrink_sig_drt_quad$KO ) %>%  # remove if in quad 
#   merge (ko_desc, by = "KO", all.x = T) %>% 
#   mutate(short1 = gsub("\\;.*", "", ko_description)) %>%  # add short label
#   mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) ) %>% 
#   mutate(lfc_posorneg = log2FoldChange>0)
# 
# significant_lin_drt_fig = significant_lin_drt %>% 
#   ggplot(aes (x = ActualWP, y = deseq_counts )) +
#   geom_point(size = 0.5, alpha = 0.5) +
#   # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
#   #      inherit.aes = F) +
#   #scale_x_log10() +
#   scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus , expand = c (0,0)) +
#     geom_text(
#       data = significant_lin_drt %>% select (KO,deseq_counts,short,lfc_posorneg) %>% group_by(short,KO,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
#       aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
#       hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#       vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#       size = 4) +
#   geom_text(
#     aes(x = Inf, y = Inf, label = KO , color = lfc_posorneg) ,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#     size = 4) +
#   facet_wrap(~KO, scales = "free") + theme_bw() + 
#   scale_color_manual(values = c ("red", "blue")) +
#   theme( #panel.spacing.x =   unit(-1, "lines"), # 5
#     # panel.spacing.y =   unit(-0.5, "lines"), # 3
#     axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
#     axis.text.y = element_text(size = 7),
#     strip.background = element_blank(),
#     strip.text = element_blank() ,
#     legend.position = "none") 
# 
# #significant_lin_drt_fig
# 
# ggsave ("Figures/Figure_Sup_SigGenes_D_L.png", plot = significant_lin_amb_fig, width =12, height = 12, dpi = 300)
# 
# 
# 
# # DROUGHT!!  QUAD !!!!!!!!!!!
# significant_quad_drt =deseq_counts_long  %>% 
#   mutate (CoreUniqueID = gsub( "_.*" , "", SampleID)  ) %>% 
#   merge (meta_new, by = "CoreUniqueID") %>% 
#   filter (RainTrt == "Drought") %>%
#   merge (res_lfcShrink_sig_drt_quad %>% select(KO, log2FoldChange) , by = "KO") %>% 
#   merge (ko_desc, by = "KO", all.x = T) %>% 
#   mutate(short1 = gsub("\\;.*", "", ko_description)) %>%  # add short label
#   mutate(short =  gsub ("E[0-9]\\..*" , "" , gsub ("[A-Za-z0-9]{6,}", "", short1)) )  %>%
#   mutate(lfc_posorneg = log2FoldChange>0)
# 
# significant_quad_drt_fig = significant_quad_drt %>% 
#   ggplot(aes (x = ActualWP, y = deseq_counts )) +
#   geom_point(size = 0.5, alpha = 0.5) +
#   # geom_point(data = predicted_drt_w_lfc_wquad_long, aes (x=ActualWP, y = predicted_counts ), size = 0.5, alpha = 0.5 , color= "blue",
#   #      inherit.aes = F) +
#   #scale_x_log10() +
#   scale_x_continuous(trans = ggforce::trans_reverser('log10'), labels = label_trueminus) +
#   geom_text(
#     data = significant_quad_drt %>% select (KO,deseq_counts,short,lfc_posorneg) %>% group_by(short,KO,lfc_posorneg) %>% summarize (max = max(deseq_counts) ), 
#     aes(x = Inf, y = max*.85, label = short , color = lfc_posorneg) ,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = 1.1 ,  # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#     size = 4) +
#   geom_text(
#     aes(x = Inf, y = Inf, label = KO , color = lfc_posorneg) ,  size = 7,
#     hjust = -0.1  , # Adjusts horizontal alignment (1 is flush right, 1.1 adds padding)
#     vjust = 1.1   # Adjusts vertical alignment (1 is flush top, 1.5 adds padding)
#   ) +
#   facet_wrap(~KO, scales = "free") + theme_bw() + 
#   scale_color_manual(values = c ("red", "blue")) +
#   theme(panel.spacing.x =   unit(0, "lines"),
#         panel.spacing.y =   unit(0, "lines"),
#         axis.text.x = element_text(angle = 45, hjust = 1 , size = 7),
#         axis.text.y = element_text(size = 7),
#         strip.background = element_blank(),
#         strip.text = element_blank() ,
#         legend.position = "none")
# 
# ggsave ("Figures/Figure_Sup_SigGenes_D_Q.png", plot = significant_quad_drt_fig, width =11, height = 11, dpi = 300)
# 
# 
# 
# 
# list_of_significant_quad_genes <- unique (significant_quad_drt$KO, significant_quad_amb$KO )
# 
# list_of_significant_lin_genes <- unique (significant_lin_drt$KO, significant_lin_amb$KO )

#################
# second approach: do slopes differ by treatment?
#################

