## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# resize Manhattan plot and modify details
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()
rm(list = ls())

######################################################################################################
################################# plot GEMMA association analysis ####################################
######################################################################################################

################################# data for models with snp and covariates  ############################
filedir = c("./output/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
#pheno = c("skincarotenoid")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "log2_Serumcryptoxanthin",
          "skincarotenoid")
mod = c("covar2")
      #   "covar",
      #   "covar_mds",
      #   "covar_mds_c1",
      #   "covar_mds_c2",
      #   "snps")
assoc = c(".lmm.assoc.txt")
server = c("MIS")

# # get the significant associated SNPs
# for (i in pheno) {
#   data.sig.pheno = data.frame()
#   for (j in mod) {
#     data.sig = data.frame()
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     data$pheno = i
#     data$cov = j
#     data.s = data[(data$p_wald < 10E-7 | data$p_lrt < 10E-7 | data$p_score < 10E-7),]
#     data.sig = rbind(data.sig, data.s)
#     data.sig = na.omit(data.sig)
#     data.sig.pheno = rbind(data.sig.pheno, data.sig)
#   } 
#   write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".GEMMA.sig.txt"), 
#               sep = "\t", quote = F, row.names = F, col.names = T)
#   print(paste0("Finding significant SNPs is DONE: ", server, " - ", i, " - ", j, "!!!"))
# }

# # calculate the Genomic Inflation Rate
# # Ref: https://www.biostars.org/p/320282/
# for (i in pheno) {
#   for (j in mod){
#   data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
  
#   # Wald
#   chisq = qchisq(data$p_wald, 1, lower.tail = FALSE)
#   lambda = median(chisq) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA Wald - ", server, " - ", i, " - ", j, ": ", lambda))
#   write(paste0("Genomic Inflation Factor - GEMMA Wald - ", server, " - ", i, " - ", j, ": ", lambda), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
  
#   # Likelihood Ratio Test
#   chisq2 = qchisq(data$p_lrt, 1, lower.tail = FALSE)
#   lambda2 = median(chisq2) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA LRT - ", server, " - ", i, " - ", j, ": ", lambda2))
#   write(paste0("Genomic Inflation Factor - GEMMA LRT - ", server, " - ", i, " - ", j, ": ", lambda2), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
  
#   # p_score
#   chisq3 = qchisq(data$p_score, 1, lower.tail = FALSE)
#   lambda3 = median(chisq3) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA score - ", server, " - ", i, " - ", j, ": ", lambda3))
#   write(paste0("Genomic Inflation Factor - GEMMA score - ", server, " - ", i, " - ", j, ": ", lambda3), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
#   }
#   print(paste0("Calculating the Genomic Inflation Rate is DONE: ", server, " - ", i, " - ", j, "!!!"))
# }


# plot
library(qqman) 
colorz = c("hotpink","yellow","firebrick2","lawngreen","sienna1","cadetblue2","gold","mediumpurple1","chartreuse4","lightpink","blue","orange","purple3")

open_pdf <- function(file, width_in = 6, height_in = 6) {
  if ("cairo_pdf" %in% ls(getNamespace("grDevices"))) {
    grDevices::cairo_pdf(filename = file, width = width_in, height = height_in, family = "Helvetica")
  } else {
    grDevices::pdf(file = file, width = width_in, height = height_in, family = "Helvetica")
  }
}

for (i in pheno) {
  for (j in mod){
  data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
  data.omit = na.omit(data)
  data.omit$CHR = data.omit$chr
  data.omit$SNP = data.omit$rs
  data.omit$BP = data.omit$ps
  
  # QQ plot
  # Wald
  open_pdf(paste0("./plots_pdf/QQplot_", server, "_GEMMA_Wald_", i, ".", j, ".pdf"), width_in = 6, height_in = 6)
  par(mar=c(5.1,5.1,5.1,4.1))
  qq(data$p_wald, main="QQ plot of linear regression")
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Wald"), cex=1.3, line=0.5)
  dev.off()
  
  # Likelihood Ratio Test
  open_pdf(paste0("./plots_pdf/QQplot_", server, "_GEMMA_LRT_", i, ".", j, ".pdf"), width_in = 6, height_in = 6)
  par(mar=c(5.1,5.1,5.1,4.1))
  qq(data$p_lrt, main="QQ plot of linear regression")
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - LRT"), cex=1.3, line=0.5)
  dev.off()
  
  # p_score
  open_pdf(paste0("./plots_pdf/QQplot_", server, "_GEMMA_score_", i, ".", j, ".pdf"), width_in = 6, height_in = 6)
  par(mar=c(5.1,5.1,5.1,4.1))
  qq(data$p_score, main="QQ plot of linear regression")
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Score"), cex=1.3, line=0.5)
  dev.off()

  # Manhattan plot
  # Wald
  data.omit$P = data.omit$p_wald

  open_pdf(paste0("./plots_pdf/Manhattanplot_", server, "_GEMMA_Wald_", i, ".", j, ".pdf"), width_in = 8, height_in = 4)
  par(mar=c(5.1,5.1,5.1,4.1))
  # minimal change here: replace annotatePval=TRUE with annotateTop = FALSE
  manhattan(data.omit, col=colorz, logp=TRUE, annotateTop=FALSE,
            genomewideline = -log10(5e-08), suggestiveline=-log10(1e-6), 
            #annotatePval=1e-06, # Label SNPs only above suggestiveline (left as comment)
            ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
  title("Manhattan plot of linear regression", cex.main=1.3, line=2)
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Wald"), cex=1.3, line=0.5)
  dev.off()
  
  # Likelihood Ratio Test
  data.omit$P = data.omit$p_lrt
  
  open_pdf(paste0("./plots_pdf/Manhattanplot_", server, "_GEMMA_LRT_", i, ".", j, ".pdf"), width_in = 8, height_in = 4)
  par(mar=c(5.1,5.1,5.1,4.1))
  manhattan(data.omit, col=colorz, logp=TRUE, annotateTop=FALSE,
            genomewideline = -log10(5e-08), suggestiveline=-log10(1e-6), 
            # annotatePval=1e-06, # Label SNPs only above suggestiveline
            ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
  title("Manhattan plot of linear regression", cex.main=1.3, line=2)
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - LRT"), cex=1.3, line=0.5)
  dev.off()

  
  # p_score
  data.omit$P = data.omit$p_score
  
  open_pdf(paste0("./plots_pdf/Manhattanplot_", server, "_GEMMA_score_", i, ".", j, ".pdf"), width_in = 8, height_in = 4)
  par(mar=c(5.1,5.1,5.1,4.1))
  manhattan(data.omit, col=colorz, logp=TRUE, annotateTop=FALSE,
            genomewideline = -log10(5e-08), suggestiveline=-log10(1e-6), 
            # annotatePval=1e-06, # Label SNPs only above suggestiveline
            ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
  title("Manhattan plot of linear regression", cex.main=1.3, line=2)
  mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Score"), cex=1.3, line=0.5)
  dev.off()
 }
 print(paste0("Plotting QQ and Manhanttan are DONE: ", server, " - ", i, " - ", j, "!!!"))
}

################################# data for models with snp and covariates  ############################

# update for manuscript in 2024-10
# submit jobs by:
# sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_plot_association_imputation_gemma_MIS.sh

# for skin carotanoid submit jobs by:
# module load R
# Rscript $PROJECT_DIR/scripts/13_plot_association_gemma_MIS_v2.R

# ################################## data for uptakecarotenoid model ##############################
# filedir = c("./output/")
# name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
# pheno = c("uptakecarotenoid")
# mod = c("snps")
# assoc = c(".lmm.assoc.txt")

# # get the significant associated SNPs
# for (i in pheno) {
#   data.sig.pheno = data.frame()
#   for (j in mod) {
#     data.sig = data.frame()
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     data$pheno = i
#     data$cov = j
#     data.s = data[(data$p_wald < 10E-7 | data$p_lrt < 10E-7 | data$p_score < 10E-7),]
#     data.sig = rbind(data.sig, data.s)
#     data.sig = na.omit(data.sig)
#     data.sig.pheno = rbind(data.sig.pheno, data.sig)
#   } 
#   write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".GEMMA.sig.txt"), 
#               sep = "\t", quote = F, row.names = F, col.names = T)
#   print(paste0("Finding significant SNPs is DONE: ", server, " - ", i, " - ", j, "!!!"))
# }

# # calculate the Genomic Inflation Rate
# # Ref: https://www.biostars.org/p/320282/
# for (i in pheno) {
#   for (j in mod){
#   data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
  
#   # Wald
#   chisq = qchisq(data$p_wald, 1, lower.tail = FALSE)
#   lambda = median(chisq) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA Wald - ", server, " - ", i, " - ", j, ": ", lambda))
#   write(paste0("Genomic Inflation Factor - GEMMA Wald - ", server, " - ", i, " - ", j, ": ", lambda), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
  
#   # Likelihood Ratio Test
#   chisq2 = qchisq(data$p_lrt, 1, lower.tail = FALSE)
#   lambda2 = median(chisq2) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA LRT - ", server, " - ", i, " - ", j, ": ", lambda2))
#   write(paste0("Genomic Inflation Factor - GEMMA LRT - ", server, " - ", i, " - ", j, ": ", lambda2), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
  
#   # p_score
#   chisq3 = qchisq(data$p_score, 1, lower.tail = FALSE)
#   lambda3 = median(chisq3) / qchisq(0.5, 1)
#   print(paste0("Genomic Inflation Factor - GEMMA score - ", server, " - ", i, " - ", j, ": ", lambda3))
#   write(paste0("Genomic Inflation Factor - GEMMA score - ", server, " - ", i, " - ", j, ": ", lambda3), 
#         file = paste0(filedir, name, ".", i, ".GEMMA.gif.txt"), append = TRUE)
#   }
#   print(paste0("Calculating the Genomic Inflation Rate is DONE: ", server, " - ", i, " - ", j, "!!!"))
# }


# # plot
# library(qqman) 
# colorz = c("hotpink","yellow","firebrick2","lawngreen","sienna1","cadetblue2","gold","mediumpurple1","chartreuse4","lightpink","blue","orange","purple3")

# for (i in pheno) {
#   for (j in mod){
#   data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#   data.omit = na.omit(data)
#   data.omit$CHR = data.omit$chr
#   data.omit$SNP = data.omit$rs
#   data.omit$BP = data.omit$ps
  
#   # QQ plot
#   # Wald
#   png(paste0("./plots_suggestive5/QQplot_", server, "_GEMMA_Wald_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   qq(data$p_wald, main="QQ plot of linear regression")
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Wald"), cex=1.3, line=0.5)
#   dev.off()
  
#   # Likelihood Ratio Test
#   png(paste0("./plots_suggestive5/QQplot_", server, "_GEMMA_LRT_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   qq(data$p_lrt, main="QQ plot of linear regression")
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - LRT"), cex=1.3, line=0.5)
#   dev.off()
  
#   # p_score
#   png(paste0("./plots_suggestive5/QQplot_", server, "_GEMMA_score_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   qq(data$p_score, main="QQ plot of linear regression")
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Score"), cex=1.3, line=0.5)
#   dev.off()

#   # Manhattan plot
#   # Wald
#   data.omit$P = data.omit$p_wald
  
#   png(paste0("./plots_suggestive5/Manhattanplot_", server, "_GEMMA_Wald_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   manhattan(data.omit, col=colorz, logp=TRUE, annotatePval=TRUE, 
#             genomewideline = -log10(5e-08), suggestiveline=-log10(1e-5), 
#             ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
#   title("Manhattan plot of linear regression", cex.main=1.3, line=2)
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Wald"), cex=1.3, line=0.5)
#   dev.off()
  
#   # Likelihood Ratio Test
#   data.omit$P = data.omit$p_lrt
  
#   png(paste0("./plots_suggestive5/Manhattanplot_", server, "_GEMMA_LRT_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   manhattan(data.omit, col=colorz, logp=TRUE, annotatePval=TRUE, 
#             genomewideline = -log10(5e-08), suggestiveline=-log10(1e-5), 
#             ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
#   title("Manhattan plot of linear regression", cex.main=1.3, line=2)
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - LRT"), cex=1.3, line=0.5)
#   dev.off()
  
#   # p_score
#   data.omit$P = data.omit$p_score
  
#   png(paste0("./plots_suggestive5/Manhattanplot_", server, "_GEMMA_score_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#   par(mar=c(5.1,5.1,5.1,4.1))
#   manhattan(data.omit, col=colorz, logp=TRUE, annotatePval=TRUE, 
#             genomewideline = -log10(5e-08), suggestiveline=-log10(1e-5), 
#             ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
#   title("Manhattan plot of linear regression", cex.main=1.3, line=2)
#   mtext(paste(server, " - ", i, " - ", j, " - GEMMA - Score"), cex=1.3, line=0.5)
#   dev.off()
#  }
#  print(paste0("Plotting QQ and Manhanttan are DONE: ", server, " - ", i, " - ", j, "!!!"))
# }

# ################################## data for uptakecarotenoid model ##############################
