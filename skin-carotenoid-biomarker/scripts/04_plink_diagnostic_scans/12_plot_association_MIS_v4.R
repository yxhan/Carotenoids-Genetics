## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

######################################################################################################
################################# plot PLINK association analysis ####################################
######################################################################################################

################################## data for models with snp and covariates  ##############################
filedir = c("./plinkout/MIS/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("skincarotenoid",
          "log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene")
# pheno = c("skincarotenoid")
# mod = c("covar2",
#         "covar_mds")
mod = c("covar",
        "covar2",
        "covar_mds",
        "covar_mds_c1",
        "covar_mds_c2",
        "snps")
assoc = c(".assoc.linear")

# write the data_add table and get the significant SNPs
for (i in pheno) {
  data.sig.pheno = data.frame()
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]
    
    data.s = data_add[(data_add$P < 10E-7),]
    data.sig = rbind(data.sig, data.s)
    data.sig = na.omit(data.sig)
    data.sig.pheno = rbind(data.sig.pheno, data.sig)
  }
  write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".PLINK.sig10e-7.txt"), 
            sep = "\t", quote = F, row.names = F, col.names = T)
}

# # write the race_ethn/Component table
# for (i in pheno) {
#   data.sig.pheno.race = data.frame()
#   for (j in mod) {
#     data.race.sig = data.frame()
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     data$pheno = i
#     data$cov = j
    
#     data_race = data[grep("RACE_ETHN|C", data$TEST),]
    
#     data.race.s = data_race[(data_race$P < 10E-7),]
#     data.race.sig = rbind(data.race.sig, data.race.s)
#     data.race.sig = na.omit(data.race.sig)
#     data.sig.pheno.race = rbind(data.sig.pheno.race, data.race.sig)
#   }
#   write.table(data.sig.pheno.race, paste0(filedir, name, ".", i, ".PLINK.RACE.sig.txt"), 
#                 sep = "\t", quote = F, row.names = F, col.names = T)
# }

# plot
library(qqman)
colorz = c("hotpink","yellow","firebrick2","lawngreen","sienna1","cadetblue2","gold","mediumpurple1","chartreuse4","lightpink","blue","orange","purple3")

# open_pdf <- function(file, width_in = 6, height_in = 6) {
#   if ("cairo_pdf" %in% ls(getNamespace("grDevices"))) {
#     grDevices::cairo_pdf(filename = file, width = width_in, height = height_in, family = "Helvetica")
#   } else {
#     grDevices::pdf(file = file, width = width_in, height = height_in, family = "Helvetica")
#   }
# }

open_pdf <- function(file, width_in = 6, height_in = 6) {
  if (!dir.exists(dirname(file))) {
    dir.create(dirname(file), recursive = TRUE)
  }
  grDevices::pdf(file = file, width = width_in, height = height_in, useDingbats = FALSE)
}

# for (i in pheno){
#   for (j in mod) {
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     obs = -log10(sort(data[data$TEST == "ADD", ]$P))
#     exp = -log10(c(1:length(obs))/(length(obs) + 1))
  
#     # QQ plot
#     png(paste0("./plots_wide/QQplot_MIS_PLINK_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#     par(mar=c(5.1,5.1,5.1,4.1))
#     plot(exp, obs, ylab="Observed(-logP)", xlab="Expected(-logP)",pch=16, cex.axis=1.3, cex.lab=1.3) 
#     title("QQ plot of linear regression", cex.main=1.3, line=2)
#     mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
#     abline(a=0, b=1, col=1, lwd=1.5, lty=2)
#     dev.off()
    
#     # Manhattan plot
#     data_add = data[grep("ADD", data$TEST),]
#     png(paste0("./plots_wide/Manhattanplot_MIS_PLINK_", i, ".", j, ".png"), height=800, width=1600, res=200)
#     par(mar=c(5.1,5.1,5.1,4.1))
#     manhattan(data_add, col=colorz, logp=TRUE, annotatePval=TRUE, 
#               genomewideline = -log10(5e-08), suggestiveline=-log10(1e-6), 
#               ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
#     title("Manhattan plot of linear regression", cex.main=1.3, line=2)
#     mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
#     dev.off()
#   }
# }
#############################
for (i in pheno){
  for (j in mod) {
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    # obs = -log10(sort(data[data$TEST == "ADD", ]$P))
    # exp = -log10(c(1:length(obs))/(length(obs) + 1))

    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)

    data_add = data[grep("ADD", data$TEST),]
    data_add = data_add[!is.na(data_add$P) & data_add$P > 0,]

    obs = -log10(sort(data_add$P))
    exp = -log10(c(1:length(obs))/(length(obs) + 1))
  
    # QQ plot
    open_pdf(paste0("./plots_pdf/QQplot_MIS_PLINK_", i, ".", j,  ".pdf"), width_in = 6, height_in = 6)
    par(mar=c(5.1,5.1,5.1,4.1))
    plot(exp, obs, ylab="Observed(-logP)", xlab="Expected(-logP)", pch=16, cex.axis=1.3, cex.lab=1.3) 
    title("QQ plot of linear regression", cex.main=1.3, line=2)
    mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
    abline(a=0, b=1, col=1, lwd=1.5, lty=2)
    dev.off()
    
    # Manhattan plot
    open_pdf(paste0("./plots_pdf/Manhattanplot_MIS_PLINK_", i, ".", j, "_nolabel.pdf"), width_in = 8, height_in = 4)
    par(mar=c(5.1,5.1,5.1,4.1))
    # minimal change here: replace annotatePval=TRUE with annotateTop = FALSE
    manhattan(data_add, col=colorz, logp=TRUE,
              genomewideline = -log10(5e-08), suggestiveline=-log10(1e-6), 
              ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
    title("Manhattan plot of linear regression", cex.main=1.3, line=2)
    mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
    dev.off()

  }
}

#############################

################################## data for models with snp and covariates ##############################
# update for manuscript in 2024-10
# submit jobs by:
# module load R
# Rscript $PROJECT_DIR/scripts/12_plot_association_MIS_v2.R

# ################################## data for uptakecarotenoid model ##############################
# filedir = c("./plinkout/MIS/")
# name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
# pheno = c("uptakecarotenoid")
# mod = c("snps")
# assoc = c(".assoc.linear")

# # write the data_add table and get the significant SNPs
# for (i in pheno) {
#   data.sig.pheno = data.frame()
#   for (j in mod) {
#     data.sig = data.frame()
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     data$pheno = i
#     data$cov = j
    
#     data_add = data[grep("ADD", data$TEST),]
    
#     data.s = data_add[(data_add$P < 10E-7),]
#     data.sig = rbind(data.sig, data.s)
#     data.sig = na.omit(data.sig)
#     data.sig.pheno = rbind(data.sig.pheno, data.sig)
#   }
#   write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".PLINK.sig.txt"), 
#                 sep = "\t", quote = F, row.names = F, col.names = T)
# }

# # plot
# library(qqman)
# colorz = c("hotpink","yellow","firebrick2","lawngreen","sienna1","cadetblue2","gold","mediumpurple1","chartreuse4","lightpink","blue","orange","purple3")

# for (i in pheno){
#   for (j in mod) {
#     data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
#     obs = -log10(sort(data[data$TEST == "ADD", ]$P))
#     exp = -log10(c(1:length(obs))/(length(obs) + 1))
  
#     # QQ plot
#     png(paste0("./plots_suggestive5/QQplot_MIS_PLINK_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#     par(mar=c(5.1,5.1,5.1,4.1))
#     plot(exp, obs, ylab="Observed(-logP)", xlab="Expected(-logP)",pch=16, cex.axis=1.3, cex.lab=1.3) 
#     title("QQ plot of linear regression", cex.main=1.3, line=2)
#     mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
#     abline(a=0, b=1, col=1, lwd=1.5, lty=2)
#     dev.off()
    
#     # Manhattan plot
#     data_add = data[grep("ADD", data$TEST),]
#     png(paste0("./plots_suggestive5/Manhattanplot_MIS_PLINK_", i, ".", j, ".png"), height=1600, width=1600, res=200)
#     par(mar=c(5.1,5.1,5.1,4.1))
#     manhattan(data_add, col=colorz, logp=TRUE, annotatePval=TRUE, 
#               genomewideline = -log10(5e-08), suggestiveline=-log10(1e-5), 
#               ylim=c(0,10), cex.axis=1.3, cex.lab=1.3)
#     title("Manhattan plot of linear regression", cex.main=1.3, line=2)
#     mtext(paste("MIS - ", i, " - ", j, " - PLINK"), cex=1.3, line=0.5)
#     dev.off()
#   }
# }
# ################################## data for uptakecarotenoid model ##############################
# sinteractive --mem=100g --cpus-per-task=24 --time=12:00:00
# Rscript $PROJECT_DIR/scripts/12_plot_association_MIS_v4.R
# [shell command, not R] nohup Rscript $PROJECT_DIR/scripts/12_plot_association_MIS_v4.R > output.log 2>&1 &
# sbatch --cpus-per-task=12 --mem=100g --gres=lscratch:100 --time=24:00:00 $PROJECT_DIR/scripts/12_run_plot_association_MIS_v4.sh 
