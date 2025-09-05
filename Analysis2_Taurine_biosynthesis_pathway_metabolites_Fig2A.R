#------------------------------------------------------------

# Analyze taurine biosynthesis pathway metabolites across frailty status groups (applicable to figure 2)

#------------------------------------------------------------

#------------------------------------------------------------
# To import libraries

library(data.table)
library(ggplot2)
library(ggpubr)
library(ggsignif)

#------------------------------------------------------------

# Function definitions

#------------------------------------------------------------

# Three-group comparison plot function for older adults only
# Creates boxplot comparing Robust, Prefrail, and Frail groups with pairwise significance testing
# Uses Kruskal-Wallis test followed by pairwise Wilcoxon tests with multiple comparisons correction
plot_3groups_metabolite <- function(df, metabolite){
  
  df$FrailtyStatus <- factor(df$FrailtyStatus, levels = c("Robust", "Prefrail", "Frail"))
  
  # Rename metabolite column for generic function use
  names(df)[names(df) == metabolite] <- "Metabolite"
  
  # Kruskal-Wallis test: tests null hypothesis that all groups have identical distributions
  kruskal_test <- kruskal.test(Metabolite ~ FrailtyStatus, data = df)
  
  # Pairwise comparisons with Benjamini-Hochberg FDR correction
  pairwise_wilcox <- pairwise.wilcox.test(df$Metabolite, df$FrailtyStatus, p.adjust.method = "BH")
  
  # Extract and format p-values for significance annotations
  pairwise_p.value <- cbind(c(signif(pairwise_wilcox$p.value[1:2], digits=2)),
                            c(round(pairwise_wilcox$p.value[3:4], digits=2)))
  
  # Create boxplot with significance annotations
  p <- ggplot(df, aes(x=FrailtyStatus, y=Metabolite)) + 
    geom_boxplot(outlier.shape = NA, aes(color = FrailtyStatus), width = 0.5) +
    geom_jitter(width = 0.1, aes(color = FrailtyStatus), alpha = 0.7) + 
    geom_signif(y_position = c(max(df$Metabolite, na.rm = T) + 0.2),
                xmin = c(1), xmax = c(2), tip_length = 0,
                annotations = pairwise_p.value[1]) +
    geom_signif(y_position = c(max(df$Metabolite, na.rm = T) + (2*0.2)),
                xmin = c(1), xmax = c(3), tip_length = 0,
                annotations = pairwise_p.value[2,1]) +
    geom_signif(y_position = c(max(df$Metabolite, na.rm = T) + (3*0.2)),
                xmin = c(2), xmax = c(3), tip_length = 0,
                annotations = pairwise_p.value[2,2]) +
    scale_color_manual(values=c("#e0c470", "#AF7E56","#289484")) +
    ylab(paste0("Adjusted ", metabolite)) +
    ggtitle(paste("Kruskal-Wallis p-value =", signif(kruskal_test$p.value, digits = 3))) +
    theme_classic(base_size = 10) +
    guides(color="none") + 
    theme(axis.title.x=element_blank(),
          axis.title.y=element_text(size=10))
  
  return(p)
}

#------------------------------------------------------------

# Load pathway metabolites dataset
df <- fread("fig2_pathway_metabolites_old_only.txt")

#------------------------------------------------------------

# Create individual metabolite plots for pathway visualization
# 
# Methionine -> S-Adenosyl-Homocysteine -> Homocysteine -> Cysteine -> Taurine
#                                                             |
#                                                             v
#                                                          Cystine
#

# Methionine
methionine_plot <- plot_3groups_metabolite(df, "Methionine")

# S-Adenosyl-Homocysteine
s_adenosyl_homocysteine_plot <- plot_3groups_metabolite(df, "S-Adenosyl_Homocysteine")

# Homocysteine
homocysteine_plot <- plot_3groups_metabolite(df, "Homocysteine")

# Cysteine
cysteine_plot <- plot_3groups_metabolite(df, "Cysteine")

# Cystine
cystine_plot <- plot_3groups_metabolite(df, "Cystine")

# Taurine
taurine_plot <- plot_3groups_metabolite(df, "Taurine")

#------------------------------------------------------------

# Combine plots

# Top row: Methionine, S-Adenosyl-Homocysteine
# Middle row: Homocysteine, Cysteine
# Bottom row: Cystine, Taurine
ggarrange(methionine_plot, s_adenosyl_homocysteine_plot, 
                            homocysteine_plot, cysteine_plot, 
                            cystine_plot, taurine_plot, 
                            ncol = 2, nrow = 3)

#------------------------------------------------------------