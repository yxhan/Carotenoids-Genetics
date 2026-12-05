## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# this is the script for plotting target sequencing QC results

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./", all.files = T)

library(ggplot2)

cov = read.table("./bamCoverage.txt", sep = "", header = F)
head(cov)
names(cov) = c("sample","rep", "sorted_bam", "mean_coverage", "stdev")

ggplot(cov, aes(mean_coverage)) +
  geom_histogram(bins = 200, color = "black", fill = "light grey") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  ylab("Count") +
  xlab("Mean Coverage") +
  ggtitle("Target Sequencing Data Coverage")

ggsave("./plots/TargetSequencingDataCoverage_hist.png")


ggplot(cov, aes(sample, mean_coverage, fill = rep)) +
  geom_bar(stat="identity", width = 0.5, position = "stack") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_fill_viridis_d() +
  xlab("sample") +
  ylab("Mean Coverage") +
  ggtitle("Target Sequencing Data Coverage") 

ggsave("./plots/TargetSequencingDataCoverage_bar.png")
