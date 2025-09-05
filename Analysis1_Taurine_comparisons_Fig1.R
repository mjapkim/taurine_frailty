#------------------------------------------------------------

# Analyze taurine levels across age and frailty status groups (applicable to figure 1)

#------------------------------------------------------------

#------------------------------------------------------------
# To import libraries

library(data.table)
library(ggplot2)
library(ggpubr)
library(ggsignif)
library(visreg)

#------------------------------------------------------------

# Function definitions

#------------------------------------------------------------

# Two-group comparison plot function
# Creates boxplot comparing Young vs Old groups with statistical significance testing
# Uses Wilcoxon rank-sum test
plot_2groups <- function(df, metabolite){
  
  # Create binary age grouping: Young vs Old (all non-young)
  df$group <- ifelse(df$FrailtyStatus == "Young", "Young", "Old")
  df$group <- factor(df$group, levels = c("Young", "Old"))
  
  # Rename metabolite column for generic function use
  names(df)[names(df) == metabolite] <- "Metabolite"
  
  # Perform Wilcoxon rank-sum test (Mann-Whitney U test)
  # to compare distributions between two independent groups
  wilcox_test <- wilcox.test(subset(df, df$group == "Young")$Metabolite, 
                             subset(df, df$group == "Old")$Metabolite)
  
  # Create boxplot with significance annotation
  p <- ggplot(df, aes(x = group, y = Metabolite)) + 
    geom_boxplot(outlier.shape = NA, aes(color = group), width = 0.6) +
    geom_jitter(width = 0.1, aes(color = group), alpha = 0.7) +
    geom_signif(textsize = 4,
                y_position = c(max(df$Metabolite, na.rm = T)+0.1), 
                xmin = c(1), xmax = c(2), tip_length = 0.01,
                annotations = round(wilcox_test$p.value, digits=2)) +
    scale_color_manual(values = c("#0067A2", "#7FA4C2")) + 
    scale_fill_manual(values = c("#0067A2", "#7FA4C2")) +
    ylab("Adjusted taurine") +
    guides(color="none") + 
    theme_bw(base_size = 12) + 
    theme(axis.title.x=element_blank(),
          axis.ticks.x=element_blank())
  
  return(p)
}

#------------------------------------------------------------

# Four-group comparison plot function
# Creates boxplot comparing all four groups (young, old, prefrail and frail) with pairwise significance testing
# Uses Kruskal-Wallis test followed by pairwise Wilcoxon tests with multiple comparisons correction
plot_4groups <- function(df, metabolite){
  
  # Set factor levels for proper ordering in plot
  df$FrailtyStatus <- factor(df$FrailtyStatus, levels = c("Young", "Robust", "Prefrail", "Frail"))
  
  # Rename metabolite column for generic function use
  names(df)[names(df) == metabolite] <- "Metabolite"
  
  # Kruskal-Wallis test
  kruskal_test <- kruskal.test(Metabolite ~ FrailtyStatus, data = df)
  print(kruskal_test)
  
  # Pairwise comparisons with Benjamini-Hochberg FDR correction
  pairwise_wilcox <- pairwise.wilcox.test(df$Metabolite, df$FrailtyStatus, p.adjust.method = "BH")
  print(pairwise_wilcox)
  
  # Extract p-values and format for significance annotations
  pairwise_p.value <- cbind(c(signif(pairwise_wilcox$p.value[1:3], digits=2)),
                            c(round(pairwise_wilcox$p.value[4:6], digits=2)),
                            c(round(pairwise_wilcox$p.value[7:9], digits=2)))
  
  # Create boxplot with all pairwise significance bars
  p <- ggplot(df, aes(x=FrailtyStatus, y=Metabolite)) + 
    geom_boxplot(outlier.shape = NA, aes(color = FrailtyStatus)) + 
    geom_jitter(width = 0.1, aes(color = FrailtyStatus), alpha = 0.7) +
    geom_signif(textsize = 5, 
                y_position = c(max(df$Metabolite, na.rm = T)+0.1), 
                xmin = c(1), xmax = c(2), tip_length = 0.01,
                annotations = pairwise_p.value[1]) +
    geom_signif(textsize = 5, 
                y_position = c(max(df$Metabolite, na.rm = T)+0.7), 
                xmin = c(1), xmax = c(3), tip_length = 0.01,
                annotations = pairwise_p.value[2,1]) +
    geom_signif(textsize = 5, 
                y_position = c(max(df$Metabolite, na.rm = T)+1), 
                xmin = c(1), xmax = c(4), tip_length = 0.01,
                annotations = pairwise_p.value[3,1]) +
    geom_signif(textsize = 5, 
                y_position = c(max(subset(df, df$FrailtyStatus == "Robust")$Metabolite, na.rm = T)+0.2), 
                xmin = c(2), xmax = c(3), annotations = pairwise_p.value[2,2], tip_length = 0.01) +
    geom_signif(textsize = 5, 
                y_position = c(max(df$Metabolite, na.rm = T)+0.4), 
                xmin = c(2), xmax = c(4), annotations = pairwise_p.value[3,2], tip_length = 0.01) +
    geom_signif(textsize = 5, 
                y_position = c(max(subset(df, df$FrailtyStatus == "Frail")$Metabolite, na.rm = T)+0.2), 
                xmin = c(3), xmax = c(4), annotations = pairwise_p.value[3,3], tip_length = 0.01) +
    scale_color_manual(values=c("#0067A2", "#e0c470", "#AF7E56", "#289A84")) + 
    ylab("Adjusted taurine") +
    guides(color="none") +  
    theme_bw(base_size = 12) + 
    theme(axis.title.x=element_blank(),
          axis.ticks.x=element_blank())
  
  return(p)
}

#------------------------------------------------------------

# Visreg matching ggplot function for interaction visualization
# Creates scatter plot showing age-frailty interaction effects using partial residuals
create_visreg_interaction_plot <- function(model, xvar, by_var) {
  
  # Extract model visualization data using visreg package
  visreg_data <- visreg(model, xvar, by = by_var, plot = FALSE, partial = TRUE)
  
  # Extract residual data
  residual_data <- data.frame(visreg_data$res)
  
  # Create ggplot using exact data from visreg to ensure consistency
  # Shows taurine partial residuals (y-axis) vs age (x-axis)
  # grouped by frailty variable (different colors/fits)
  p <- ggplot() +
    geom_point(data = residual_data, 
               aes_string(x = xvar, y = "visregRes", fill = by_var),
               shape = 21, size = 2, alpha = 0.7, colour = "black") +
    geom_smooth(data = residual_data, 
                aes_string(x = xvar, y = "visregRes", color = by_var),
                method = "lm", formula = y ~ x + I(x^2), alpha = 0.2) + 
    scale_fill_manual(values = alpha(c("#289484", "#AF7E56", "#e0c470"), 0.2)) +  
    scale_color_manual(values = alpha(c("#289484", "#AF7E56", "#e0c470"), 1)) + 
    xlab("Age (years)") +
    ylab("Adjusted taurine partial residuals") +
    theme_bw(base_size = 12) + 
    theme(axis.text = element_text(colour = "black"),
          axis.title = element_text(size = 10),
          strip.background = element_rect(fill="white"),
          legend.position = "none") 
  
  return(p)
}

#------------------------------------------------------------

# Load taurine dataset 
df <- fread("fig1_taurine_data.txt")

#------------------------------------------------------------

# Set factor levels for frailty status to ensure proper ordering in plots and models
df$FrailtyStatus <- factor(df$FrailtyStatus, levels = c("Young", "Robust", "Prefrail","Frail"))

#------------------------------------------------------------

# Panel A: Age vs taurine linear relationship plot
# Simple scatter plot with linear regression line showing overall age-taurine association
age_taurine_plot <- ggplot(df, aes(x = AgeAtVisit, y = Taurine)) +
  geom_point(size = 2, shape = 21, alpha = 0.7, fill = "#293633") + 
  geom_smooth(method = "lm") + 
  xlab("Age (years)") +
  ylab(paste0("Adjusted taurine")) +
  theme_bw(base_size = 12) + 
  theme(axis.text = element_text(colour = "black"),
        text = element_text(size=10))

# Panel B: Two-group comparison (Young vs Old)
# Simplified comparison collapsing all older adults into single "Old" category
taurine_2groups_plot <- plot_2groups(df, "Taurine")

# Panel C: Four-group comparison (Young, Robust, Prefrail, Frail)
# Detailed comparison showing progression across frailty spectrum
taurine_4groups_plot <- plot_4groups(df, "Taurine")

#------------------------------------------------------------

# Statistical modeling for older adults only

# Subset to exclude young adults for focused analysis within older population
df_old <- subset(df, df$FrailtyStatus != "Young")
df_old$FrailtyStatus <- factor(df_old$FrailtyStatus, levels = c("Frail","Prefrail", "Robust"))

# Model: Taurine ~ Age*Frailty + Age²*Frailty
taurine_age_model <- lm(Taurine ~ AgeAtVisit*FrailtyStatus + I(AgeAtVisit^2)*FrailtyStatus, data = df_old)
summary(taurine_age_model)

# Panel D: Create interaction plot showing age-frailty interaction effects
# Visualizes how the age-taurine relationship differs across frailty groups
# Uses partial residuals to show model-adjusted relationships
taurine_age_frailty_interaction_plot <- create_visreg_interaction_plot(taurine_age_model, "AgeAtVisit", "FrailtyStatus")

#------------------------------------------------------------

# Combine plots

ggarrange(
  ggarrange(age_taurine_plot, taurine_2groups_plot,
            labels = c("A", "B"), ncol = 2, widths = c(0.65, 0.35)),    # Top row
  ggarrange(taurine_4groups_plot, taurine_age_frailty_interaction_plot,
            labels = c("C", "D"), ncol = 2, widths = c(0.4, 0.6)),      # Bottom row
  nrow = 2)

#------------------------------------------------------------