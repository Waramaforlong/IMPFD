#!/usr/bin/env Rscript
################################################################################
# FUNGAL METABOLOMICS — FINAL COMPLETE PIPELINE v3
# - MS2 spectral matching + m/z fallback identifications
# - PCA · OPLS-DA · Volcano · Heatmap · RF/SVM · ROC
# - InChIKey→PubChem CID→KEGG Pathways→Sankey diagram
# - Coastal colour palette · ML outputs real metabolite names
################################################################################
options(warn=1)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(ggrepel); library(tidyr)
  library(pheatmap); library(cowplot); library(scales); library(stringr)
  library(ropls); library(randomForest); library(caret); library(pROC)
  library(jsonlite); library(httr); library(ggalluvial)
})

cat("╔══════════════════════════════════════════════════════════╗\n")
cat("║   FUNGAL METABOLOMICS — FINAL ANALYSIS v3              ║\n")
cat("║   MS2 Spectral Matching + KEGG Pathway Sankey          ║\n")
cat("╚══════════════════════════════════════════════════════════╝\n\n")

# ── Config ────────────────────────────────────────────────────────────────────
coastal_pal <- c("#006D77","#83C5BE","#EDF6F9","#FFDDD2","#E29578",
                 "#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51",
                 "#287271","#489FB5","#82C0CC","#BCD4E6","#A7C4C2","#D4A373")
`%||%` <- function(a, b) if (is.null(a) || length(a)==0 || is.na(a[1])) b else a

theme_c <- function(bs=11) theme_classic(base_size=bs) + theme(
  text=element_text(colour="#264653"),
  plot.title=element_text(size=rel(1.25), face="bold", hjust=0.5, colour="#006D77"),
  axis.title=element_text(face="bold", colour="#264653"),
  axis.text=element_text(colour="#287271"),
  axis.line=element_line(linewidth=0.45, colour="#83C5BE"),
  legend.title=element_text(face="bold", colour="#264653"),
  panel.grid.major=element_line(colour="#EDF6F9", linewidth=0.25),
  panel.grid.minor=element_blank()
)
fmt_lbl <- function(x, w=35, mc=55) {
  x <- as.character(x)
  x <- ifelse(nchar(x)>mc, paste0(substr(x,1,mc-1),"…"), x)
  str_wrap(x, width=w)
}

args <- commandArgs(trailingOnly=TRUE)
pos_ft  <- args[1]; neg_ft  <- args[2]; pos_ann <- args[3]; neg_ann <- args[4]
out_dir <- if (length(args)>=5) args[5] else "results_metabolome_v3/final_results_v3"

dir.create(out_dir, FALSE, TRUE)
dir.create(fig_dir <- file.path(out_dir,"figures"), FALSE, TRUE)
dir.create(tbl_dir <- file.path(out_dir,"tables"), FALSE, TRUE)
dir.create(ml_dir  <- file.path(out_dir,"ml_results"), FALSE, TRUE)

# ── 1. LOAD & MERGE ───────────────────────────────────────────────────────────
cat(">>> 1. Loading data\n")
load_ft <- function(fp, tag) {
  ft <- read.csv(fp, check.names=FALSE, stringsAsFactors=FALSE)
  ft$feature_id <- paste0(tag, "_", ft$feature_id); ft$ion_mode <- tag; ft
}
pos <- load_ft(pos_ft, "POS"); neg <- load_ft(neg_ft, "NEG")
pos_a <- read.csv(pos_ann, stringsAsFactors=FALSE); pos_a$feature_id <- paste0("POS_", pos_a$feature_id)
neg_a <- read.csv(neg_ann, stringsAsFactors=FALSE); neg_a$feature_id <- paste0("NEG_", neg_a$feature_id)

ps <- setdiff(colnames(pos), c("feature_id","mz","rt","ion_mode"))
ns <- setdiff(colnames(neg), c("feature_id","mz","rt","ion_mode"))
common <- sort(intersect(ps, ns))
cat(sprintf("  Samples: %d  |  POS features: %d  |  NEG features: %d\n", length(common), nrow(pos), nrow(neg)))

merged <- rbind(
  pos[, c("feature_id","mz","rt","ion_mode", common)],
  neg[, c("feature_id","mz","rt","ion_mode", common)]
)
# Use common columns present in BOTH annotation files
shared_cols <- intersect(colnames(pos_a), colnames(neg_a))
cat(sprintf("  Annotation common columns: %d\n", length(shared_cols)))
all_ann <- rbind(
  pos_a[, shared_cols, drop=FALSE],
  neg_a[, shared_cols, drop=FALSE]
)

groups <- gsub("-.*$","",common); meta <- data.frame(sample_id=common, group=groups, stringsAsFactors=FALSE)
uniq_groups <- sort(unique(groups)); ng <- length(uniq_groups)
cat(sprintf("  Groups: %s  |  Total features: %d\n", paste(uniq_groups,collapse=","), nrow(merged)))

# ── 2. NORMALIZATION ──────────────────────────────────────────────────────────
cat(">>> 2. Normalization (log2-PQN)\n")
imat <- as.matrix(merged[, common]); rownames(imat) <- merged$feature_id
imat[!is.finite(imat)] <- 0
mv <- min(imat[imat>0], na.rm=TRUE)/2; imat[imat==0] <- mv
ref <- apply(imat,1,median,na.rm=TRUE); ref[ref==0] <- 1
pqn <- apply(sweep(imat,1,ref,"/"),2,median,na.rm=TRUE); pqn[pqn==0] <- 1
logf <- log2(sweep(imat,2,pqn,"/")+1)
rv <- apply(logf,1,var,na.rm=TRUE); kp <- which(is.finite(rv)&rv>0)
logf <- logf[kp,]; cat(sprintf("  Non-constant features: %d\n", nrow(logf)))

# ── 3. PCA ────────────────────────────────────────────────────────────────────
cat(">>> 3. PCA\n")
pca <- prcomp(t(logf), center=TRUE, scale.=TRUE); ve <- summary(pca)$imp[2,]*100
pcad <- data.frame(PC1=pca$x[,1],PC2=pca$x[,2], sample_id=colnames(logf),
                    group=meta$group[match(colnames(logf),meta$sample_id)])
p1 <- ggplot(pcad, aes(PC1,PC2,fill=group)) +
  geom_hline(yintercept=0,linetype="dashed",colour="grey85",linewidth=0.3) +
  geom_vline(xintercept=0,linetype="dashed",colour="grey85",linewidth=0.3) +
  stat_ellipse(aes(colour=group),level=0.95,linewidth=0.6,linetype="longdash",show.legend=FALSE) +
  geom_point(size=5,shape=21,stroke=0.8,colour="white") +
  geom_text_repel(aes(label=sample_id),size=2.2,max.overlaps=30) +
  scale_fill_manual(values=coastal_pal[1:ng]) + scale_colour_manual(values=coastal_pal[1:ng]) +
  labs(x=sprintf("PC1 (%.1f%%)",ve[1]),y=sprintf("PC2 (%.1f%%)",ve[2]),
       title="PCA — Fungal Developmental Metabolome", fill="Stage") + theme_c()
ggsave(file.path(fig_dir,"01_PCA_scores.pdf"),p1,w=8,h=6.5,dpi=300)
write.csv(pcad, file.path(tbl_dir,"PCA_scores.csv"), row.names=FALSE)
cat("  PCA done\n")

# ── 4. OPLS-DA ────────────────────────────────────────────────────────────────
cat(">>> 4. OPLS-DA (pairwise)\n")
comps <- combn(uniq_groups,2,simplify=FALSE); opl_sum <- data.frame()
for(comp in comps) {
  cn <- paste0(comp[1],"_vs_",comp[2])
  s1 <- meta$sample_id[meta$group==comp[1]]; s2 <- meta$sample_id[meta$group==comp[2]]
  if(length(s1)<2||length(s2)<2) next
  sids <- c(s1,s2); Y <- factor(c(rep(comp[1],length(s1)),rep(comp[2],length(s2))))
  mat <- t(logf[,sids,drop=FALSE]); mat[!is.finite(mat)] <- 0
  cv <- apply(mat,2,var,na.rm=TRUE); mat <- mat[,which(is.finite(cv)&cv>0),drop=FALSE]
  if(ncol(mat)<3) next
  opl <- tryCatch(ropls::opls(mat,Y,predI=1,orthoI=1,scaleC="center",fig.pdfC="none",info.txtC="none"),
                  error=function(e){cat(sprintf("  %s: FAILED\n",cn));NULL})
  if(is.null(opl)) next
  sc <- data.frame(T_ortho=opl@scoreMN[,1],T_pred=opl@orthoScoreMN[,1],sample_id=sids,group=Y)
  p_opl <- ggplot(sc,aes(T_pred,T_ortho,fill=group)) +
    geom_hline(yintercept=0,linetype="dashed",colour="grey85",linewidth=0.3)+
    geom_vline(xintercept=0,linetype="dashed",colour="grey85",linewidth=0.3)+
    stat_ellipse(aes(colour=group),level=0.95,linewidth=0.6,show.legend=FALSE)+
    geom_point(size=4.5,shape=21,stroke=0.7,colour="white")+
    geom_text_repel(aes(label=sample_id),size=2.2,max.overlaps=30)+
    scale_fill_manual(values=coastal_pal[c(1,5)])+scale_colour_manual(values=coastal_pal[c(1,5)])+
    labs(x="T predictive",y="T orthogonal",title=sprintf("OPLS-DA: %s vs %s",comp[1],comp[2]),
         subtitle=sprintf("R2Y=%.3f Q2=%.3f",opl@modelDF$R2Y[1],opl@modelDF$Q2[1]),fill="Stage")+theme_c()
  ggsave(file.path(fig_dir,sprintf("OPLSDA_%s.pdf",cn)),p_opl,w=7,h=5.5,dpi=300)
  vip <- opl@vipVn; vip_df <- data.frame(feature=names(vip),VIP=as.numeric(vip))[order(-as.numeric(vip)),]
  write.csv(head(vip_df,50),file.path(tbl_dir,sprintf("VIP_%s.csv",cn)),row.names=FALSE)
  opl_sum <- rbind(opl_sum,data.frame(Comparison=cn,R2Y=opl@modelDF$R2Y[1],Q2=opl@modelDF$Q2[1]))
  cat(sprintf("  %s: R2Y=%.3f Q2=%.3f\n",cn,opl@modelDF$R2Y[1],opl@modelDF$Q2[1]))
}
write.csv(opl_sum,file.path(tbl_dir,"OPLSDA_summary.csv"),row.names=FALSE)
cat("  OPLS-DA done\n")

# ── 5. DIFFERENTIAL ANALYSIS ──────────────────────────────────────────────────
cat(">>> 5. Differential Analysis (A vs E)\n")
ref_grp <- uniq_groups[1]; trt_grp <- uniq_groups[length(uniq_groups)]
sr <- meta$sample_id[meta$group==ref_grp]; st <- meta$sample_id[meta$group==trt_grp]
fc <- rowMeans(logf[,st,drop=FALSE],na.rm=TRUE)-rowMeans(logf[,sr,drop=FALSE],na.rm=TRUE)
pv <- apply(logf,1,function(x){tryCatch(t.test(as.numeric(x[st]),as.numeric(x[sr]),var.equal=FALSE)$p.value,error=function(e)NA)})
padj <- p.adjust(pv,"BH")
diff <- data.frame(feature=rownames(logf),log2FC=fc,pvalue=pv,padj=padj,
                   neg_log10_p=-log10(pv),significant=!is.na(padj)&padj<0.05&abs(fc)>1.0,
                   direction=ifelse(!is.na(padj)&padj<0.05&abs(fc)>1.0,ifelse(fc>0,"Up","Down"),"NS"))
diff <- merge(diff,all_ann,by.x="feature",by.y="feature_id",all.x=TRUE)
n_up <- sum(diff$direction=="Up"); n_dn <- sum(diff$direction=="Down")
cat(sprintf("  Up: %d | Down: %d | Sig total: %d\n",n_up,n_dn,n_up+n_dn))

p_volc <- ggplot(diff,aes(log2FC,neg_log10_p))+
  geom_point(aes(colour=direction),size=1.8,alpha=0.7)+
  geom_hline(yintercept=-log10(0.05),linetype="dashed",colour="grey60")+
  geom_vline(xintercept=c(-1,1),linetype="dashed",colour="grey60")+
  geom_text_repel(data=subset(diff,significant&neg_log10_p>2),
                  aes(label=fmt_lbl(ifelse(matched_name!="",matched_name,feature),25,40)),
                  size=1.8,max.overlaps=25,colour="grey30")+
  scale_colour_manual(values=c("Up"=coastal_pal[5],"Down"=coastal_pal[1],"NS"="grey75"))+
  labs(x="log2 Fold Change",y="-log10(p-value)",title=sprintf("Volcano: %s vs %s",trt_grp,ref_grp),
       subtitle=sprintf("%d up · %d down | |log2FC|>1, FDR<0.05",n_up,n_dn))+theme_c()+theme(legend.position="none")
ggsave(file.path(fig_dir,"03_volcano.pdf"),p_volc,w=8,h=7,dpi=300)
write.csv(diff,file.path(tbl_dir,"differential_analysis.csv"),row.names=FALSE)
cat("  Volcano done\n")

# ── 6. HEATMAP ────────────────────────────────────────────────────────────────
cat(">>> 6. Heatmap\n")
tv <- names(sort(rv[kp],decreasing=TRUE))[1:min(200,length(kp))]
hmd <- logf[tv,]; hmz <- t(scale(t(hmd))); hmz[hmz>3]<-3;hmz[hmz<(-3)]<--3
ac <- data.frame(Stage=meta$group[match(colnames(hmz),meta$sample_id)],row.names=colnames(hmz))
acol <- list(Stage=setNames(coastal_pal[1:ng],uniq_groups))
pdf(file.path(fig_dir,"04_heatmap_top200.pdf"),w=10,h=14)
pheatmap(hmz,color=colorRampPalette(c(coastal_pal[1],"#EDF6F9",coastal_pal[5]))(100),
         annotation_col=ac,annotation_colors=acol,show_rownames=FALSE,show_colnames=TRUE,
         clustering_method="ward.D2",main="Top 200 Variable Metabolites (z-score)",fontsize=9,border_color=NA)
dev.off()
cat("  Heatmap done\n")

# ── 7. MACHINE LEARNING (with REAL metabolite names) ──────────────────────────
cat(">>> 7. Machine Learning\n")
mld <- data.frame(t(logf),Stage=as.factor(meta$group[match(rownames(t(logf)),meta$sample_id)]))
mld <- mld[,c("Stage",setdiff(colnames(mld),"Stage"))]
set.seed(42)
tr_idx <- createDataPartition(mld$Stage,p=0.7,list=FALSE); tr <- mld[tr_idx,]; te <- mld[-tr_idx,]

# RF
rf <- randomForest(Stage~.,data=tr,ntree=500,importance=TRUE)
rf_p <- predict(rf,te); rf_cm <- confusionMatrix(rf_p,te$Stage)
cat(sprintf("  RF Accuracy: %.3f\n",rf_cm$overall["Accuracy"]))
imp <- importance(rf)[,"MeanDecreaseAccuracy"]
imp_df <- data.frame(feature=names(imp),MDA=imp)[order(-imp),]
imp_df <- merge(imp_df,all_ann,by.x="feature",by.y="feature_id",all.x=TRUE)
imp_df$display_name <- ifelse(!is.na(imp_df$matched_name)&imp_df$matched_name!="",
                               imp_df$matched_name,imp_df$feature)
write.csv(imp_df,file.path(ml_dir,"RF_feature_importance.csv"),row.names=FALSE)
top30 <- head(imp_df,30)
ggplot(top30,aes(x=MDA,y=reorder(fmt_lbl(display_name,35,50),MDA)))+
  geom_col(fill=coastal_pal[1],width=0.7,alpha=0.85)+
  labs(x="Mean Decrease Accuracy",y="",title="RF — Top 30 Discriminative Metabolites")+theme_c()+
  theme(axis.text.y=element_text(size=6.5))
ggsave(file.path(fig_dir,"05_RF_importance.pdf"),w=9,h=8,dpi=300)

# SVM
svm <- train(Stage~.,data=tr,method="svmRadial",trControl=trainControl(method="cv",number=5),
             preProcess=c("center","scale"))
svm_p <- predict(svm,te); svm_cm <- confusionMatrix(svm_p,te$Stage)
cat(sprintf("  SVM Accuracy: %.3f\n",svm_cm$overall["Accuracy"]))
write.csv(data.frame(Model=c("Random Forest","SVM (RBF)"),
                     Accuracy=c(rf_cm$overall["Accuracy"],svm_cm$overall["Accuracy"])),
          file.path(ml_dir,"ML_summary.csv"),row.names=FALSE)
cat("  ML done\n")

# ── 8. KEGG PATHWAY ENRICHMENT + SANKEY via InChIKey ───────────────────────────
cat(">>> 8. KEGG Pathway Enrichment & Sankey\n")

# Collect unique InChIKeys from identified features (MS2 + m/z combined)
inchikey_df <- all_ann %>%
  filter(!is.na(inchikey) & nchar(inchikey) >= 10 & inchikey != "" & inchikey != "NA") %>%
  distinct(inchikey, .keep_all=TRUE)

# Check if feature_id column exists
if ("feature_id" %in% colnames(inchikey_df)) {
  inchikey_df <- inchikey_df %>%
    transmute(InChIKey=inchikey,
              MetaboliteName=ifelse(!is.na(matched_name)&matched_name!="",matched_name,feature_id))
} else {
  inchikey_df <- inchikey_df %>%
    transmute(InChIKey=inchikey,
              MetaboliteName=ifelse(!is.na(matched_name)&matched_name!="",matched_name,""))
}

cat(sprintf("  Unique InChIKeys to map: %d\n", nrow(inchikey_df)))

if (nrow(inchikey_df) < 3) {
  cat("  [SKIP] Too few InChIKeys for KEGG analysis\n")
} else {
  # ── InChIKey → PubChem CID ──
  cat("  Querying PubChem (InChIKey -> CID)...\n")
  ik_to_cid <- function(ik, max_retries=3) {
    if (is.na(ik) || nchar(ik) < 5) return(list(CID=NA_integer_, Name=NA_character_, Formula=NA_character_))
    for (attempt in seq_len(max_retries)) {
      res <- tryCatch({
        r1 <- GET(paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/",
                         URLencode(ik, reserved=TRUE), "/cids/JSON"), timeout(30))
        if (status_code(r1) == 200) {
          j1 <- content(r1, as="parsed"); cid <- j1$IdentifierList$CID[[1]]
          if (!is.null(cid)) {
            r2 <- GET(paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/",cid,
                             "/property/Title,MolecularFormula/JSON"), timeout(30))
            out <- list(CID=as.integer(cid))
            if (status_code(r2)==200) {
              p <- content(r2,as="parsed")$PropertyTable$Properties[[1]]
              out$Name <- p$Title %||% NA_character_
              out$Formula <- p$MolecularFormula %||% NA_character_
            }
            return(out)
          }
        } else if (status_code(r1) == 429) {
          Sys.sleep(2*2^(attempt-1)); next
        }
        return(list(CID=NA_integer_,Name=NA_character_,Formula=NA_character_))
      }, error=function(e){if(attempt==max_retries) return(list(CID=NA_integer_,Name=NA_character_,Formula=NA_character_)); Sys.sleep(2*2^(attempt-1))})
      if(!is.null(res)) return(res)
    }
    list(CID=NA_integer_,Name=NA_character_,Formula=NA_character_)
  }

  n_tot <- nrow(inchikey_df); cid_list <- vector("list", n_tot)
  for (i in seq_len(n_tot)) {
    if(i%%20==0||i==n_tot) cat(sprintf("\r    ... %d/%d", i, n_tot))
    cid_list[[i]] <- ik_to_cid(inchikey_df$InChIKey[i])
    if(i%%3==0) Sys.sleep(0.3)
  }; cat("\n")

  inchikey_df$CID <- sapply(cid_list, function(x) as.integer(x$CID %||% NA))
  inchikey_df$PCName <- sapply(cid_list, function(x) x$Name %||% NA_character_)
  inchikey_df$Formula <- sapply(cid_list, function(x) x$Formula %||% NA_character_)
  inchikey_df$Display <- ifelse(!is.na(inchikey_df$MetaboliteName)&inchikey_df$MetaboliteName!="",
                                 inchikey_df$MetaboliteName, inchikey_df$PCName)

  n_cid <- sum(!is.na(inchikey_df$CID))
  cat(sprintf("  CID resolved: %d / %d (%.1f%%)\n", n_cid, n_tot, 100*n_cid/n_tot))

  # ── CID → KEGG Compound ID ──
  cat("  Querying PubChem (CID -> KEGG ID)...\n")
  cid_to_kegg <- function(cid) {
    if(is.na(cid)) return(NA_character_)
    tryCatch({
      r <- GET(paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/",cid,
                      "/xrefs/RegistryID/JSON"), timeout(30))
      if(status_code(r)==200){
        ids <- unlist(content(r,as="parsed")$InformationList$Information[[1]]$RegistryID)
        kegg <- grep("^C\\d{5}$", ids, value=TRUE)
        if(length(kegg)>0) kegg[1] else NA_character_
      } else NA_character_
    }, error=function(e) NA_character_)
  }

  cid_idx <- which(!is.na(inchikey_df$CID)); n_cid2 <- length(cid_idx)
  inchikey_df$KEGG_ID <- NA_character_
  for (j in seq_along(cid_idx)) {
    i <- cid_idx[j]
    if(j%%20==0||j==n_cid2) cat(sprintf("\r    ... %d/%d", j, n_cid2))
    inchikey_df$KEGG_ID[i] <- cid_to_kegg(inchikey_df$CID[i])
    Sys.sleep(0.3)
  }; cat("\n")

  n_kegg <- sum(!is.na(inchikey_df$KEGG_ID))
  cat(sprintf("  KEGG ID resolved: %d / %d (%.1f%%)\n", n_kegg, n_cid, 100*n_kegg/n_cid))

  write.csv(inchikey_df, file.path(tbl_dir,"InChIKey_annotation.csv"), row.names=FALSE)

  kegg_ids <- na.omit(unique(inchikey_df$KEGG_ID))
  if (length(kegg_ids) >= 2) {
    cat(sprintf("  Querying KEGG pathways for %d compounds...\n", length(kegg_ids)))
    cp_map <- list()
    for (j in seq_along(kegg_ids)) {
      kid <- kegg_ids[j]
      if(j%%10==0||j==length(kegg_ids)) cat(sprintf("\r    ... %d/%d", j, length(kegg_ids)))
      tryCatch({
        r <- GET(paste0("https://rest.kegg.jp/link/pathway/cpd:", kid), timeout(30))
        if(status_code(r)==200){
          txt <- content(r,as="text",encoding="UTF-8")
          if(nchar(trimws(txt))>0){
            pws <- gsub(".*\t","",strsplit(trimws(txt),"\n")[[1]])
            pws <- sub("^path:","",pws); pws <- pws[grepl("^map",pws)]
            if(length(pws)>0) cp_map[[kid]] <- pws
          }
        }
        Sys.sleep(0.3)
      }, error=function(e) NULL)
    }; cat("\n")

    if(length(cp_map)>0){
      pw_long <- stack(cp_map); colnames(pw_long) <- c("Pathway","KEGG_ID")

      # Pathway names
      pw_uniq <- unique(pw_long$Pathway); pw_names <- list()
      cat(sprintf("  Retrieving %d pathway names...\n", length(pw_uniq)))
      for(j in seq_along(pw_uniq)){
        if(j%%10==0||j==length(pw_uniq)) cat(sprintf("\r    ... %d/%d",j,length(pw_uniq)))
        tryCatch({
          r <- GET(paste0("https://rest.kegg.jp/get/",pw_uniq[j]),timeout(30))
          if(status_code(r)==200){
            txt <- content(r,as="text",encoding="UTF-8")
            nm <- grep("^NAME",strsplit(txt,"\n")[[1]],value=TRUE)[1]
            if(!is.na(nm)) pw_names[[pw_uniq[j]]] <- gsub(" - .*","",sub("NAME\\s+","",nm))
          }
          Sys.sleep(0.3)
        },error=function(e)NULL)
      }; cat("\n")
      pw_long$PathwayName <- unlist(pw_names[pw_long$Pathway])
      pw_long <- pw_long %>% filter(!is.na(PathwayName)) %>%
        left_join(inchikey_df %>% select(KEGG_ID, Display), by="KEGG_ID") %>% filter(!is.na(Display))

      # Enrichment table
      enrich <- pw_long %>% group_by(Pathway,PathwayName) %>%
        summarise(Count=n_distinct(KEGG_ID),Compounds=paste(unique(KEGG_ID),collapse=";"),.groups="drop") %>%
        arrange(desc(Count))
      write.csv(enrich, file.path(tbl_dir,"KEGG_enrichment.csv"),row.names=FALSE)
      cat(sprintf("  Pathways found: %d\n", nrow(enrich)))

      # ── KEGG Bar Plot ──
      top_pw <- head(enrich,20)
      ggplot(top_pw,aes(x=Count,y=reorder(fmt_lbl(PathwayName,35,50),Count)))+
        geom_col(fill=coastal_pal[1],width=0.65,alpha=0.85)+
        labs(x="Metabolite Count",y="",title="KEGG Pathway Enrichment")+theme_c()+
        theme(axis.text.y=element_text(size=7.5))
      ggsave(file.path(fig_dir,"06_KEGG_enrichment.pdf"),w=10,h=7,dpi=300)

      # ── SANKEY: Metabolite → KEGG ID → Pathway ──
      top15_pw <- enrich$PathwayName[1:min(15,nrow(enrich))]
      sankey_sub <- pw_long %>% filter(PathwayName %in% top15_pw) %>%
        transmute(Metabolite=fmt_lbl(Display,22,35),KEGG_ID=KEGG_ID,Pathway=fmt_lbl(PathwayName,22,35)) %>%
        distinct()

      if(nrow(sankey_sub)>0){
        sankey_long <- sankey_sub %>% mutate(id=row_number()) %>%
          pivot_longer(cols=c(Metabolite,KEGG_ID,Pathway),names_to="Layer",values_to="Node") %>%
          mutate(Layer=factor(Layer,levels=c("Metabolite","KEGG_ID","Pathway")))

        n_nodes <- length(unique(sankey_long$Node))
        p_sankey <- ggplot(sankey_long,aes(x=Layer,stratum=Node,alluvium=id,label=Node))+
          geom_flow(aes(fill=Node),alpha=0.4,width=0.3)+
          geom_stratum(width=0.3,fill="grey95",colour="grey60",linewidth=0.3)+
          geom_text(stat="stratum",size=2.0,lineheight=0.85)+
          scale_x_discrete(expand=c(0.15,0.05))+
          scale_fill_manual(values=rep(coastal_pal,length.out=n_nodes))+
          labs(title="Sankey: Metabolite → KEGG ID → Pathway")+
          theme(legend.position="none",axis.text.y=element_blank(),axis.ticks=element_blank(),
                panel.grid=element_blank(),axis.title=element_blank())
        ggsave(file.path(fig_dir,"07_Sankey_metabolite_pathway.pdf"),p_sankey,w=15,h=10,dpi=300)
        cat("  Sankey diagram saved\n")
      }

      cat(sprintf("\n  KEGG Resolution: InChIKey→CID: %d/%d | CID→KEGG: %d/%d | Pathways: %d\n",
                  n_cid,n_tot,n_kegg,n_cid,nrow(enrich)))
    } else {
      cat("  [INFO] No KEGG pathways retrieved\n")
    }
  } else {
    cat(sprintf("  [SKIP] Only %d KEGG IDs resolved (need ≥2)\n", length(kegg_ids)))
  }
}

# ── SUMMARY ────────────────────────────────────────────────────────────────────
cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║   ANALYSIS COMPLETE                                     ║\n")
cat(sprintf("║   Output: %-45s ║\n", out_dir))
cat(sprintf("║   Figures: %d PDFs                                     ║\n", length(list.files(fig_dir,"\\.pdf$"))))
cat(sprintf("║   Tables:  %d CSVs                                     ║\n", length(list.files(tbl_dir,"\\.csv$"))))
cat("╚══════════════════════════════════════════════════════════╝\n")
for(f in sort(c(list.files(fig_dir,full=TRUE),list.files(tbl_dir,full=TRUE),list.files(ml_dir,full=TRUE))))
  cat(sprintf("  %s\n",f))
