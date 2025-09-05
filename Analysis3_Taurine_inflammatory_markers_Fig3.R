#------------------------------------------------------------

# Examine taurine-frailty interactions on inflammatory markers (applicable to figure 3)
# by testing whether the relationship between taurine and inflammatory markers
# differs across frailty status groups, controlling for demographic and anthropometric factors.
# Inflammatory markers: TNF-alpha, TNF-alpha R1 (receptor 1), and IL-6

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

# Three-group inflammatory marker comparison plot function
# Creates boxplot comparing inflammatory markers across Robust, Prefrail, and Frail groups
# Uses Kruskal-Wallis test followed by pairwise Wilcoxon tests with multiple comparisons correction
plot_3groups_inflammatory <- function(df, inflammatory_marker){
  
  df$FrailtyStatus <- factor(df$FrailtyStatus, levels = c("Robust", "Prefrail", "Frail"))
  
  # Rename inflammatory marker column for generic function use
  names(df)[names(df) == inflammatory_marker] <- "Marker"
  
  # Kruskal-Wallis test
  kruskal_test <- kruskal.test(Marker ~ FrailtyStatus, data = df)
  
  # Pairwise comparisons with Benjamini-Hochberg FDR correction
  pairwise_wilcox <- pairwise.wilcox.test(df$Marker, df$FrailtyStatus, p.adjust.method = "BH")
  
  # Extract and format p-values for significance annotations
  pairwise_p.value <- cbind(c(signif(c(pairwise_wilcox$p.value[1], pairwise_wilcox$p.value[2]), digits=2)),
                            c(pairwise_wilcox$p.value[3], signif(pairwise_wilcox$p.value[4], digits=2)))
  
  # Create boxplot with significance annotations
  p <- ggplot(df, aes(x=FrailtyStatus, y=Marker)) + 
    geom_boxplot(outlier.shape = NA, aes(color = FrailtyStatus), width = 0.5) +
    geom_jitter(width = 0.1, aes(color = FrailtyStatus), alpha = 0.7) + 
    geom_signif(y_position = c(max(df$Marker, na.rm = T) + 0.1), 
                xmin = c(1), xmax = c(2), tip_length = 0,
                annotations = pairwise_p.value[1]) +
    geom_signif(y_position = c(max(df$Marker, na.rm = T) + 0.3),
                xmin = c(1), xmax = c(3), tip_length = 0,
                annotations = pairwise_p.value[2,1]) +
    geom_signif(y_position = c(max(df$Marker, na.rm = T) + 0.5), 
                xmin = c(2), xmax = c(3), tip_length = 0,
                annotations = pairwise_p.value[2,2]) +
    scale_color_manual(values=c("#e0c470", "#AF7E56","#289484")) +
    ylab(paste0("log2 ", inflammatory_marker)) +
    theme_classic(base_size = 10) + 
    guides(color="none") +
    theme(axis.title.x=element_blank(),
          axis.title.y=element_text(size=10))
  
  return(p)
}

#------------------------------------------------------------

# Function to extract interaction p-values from regression models
# Systematically extracts FrailtyStatus:Taurine interaction terms for multiple testing correction
extract_interaction_pvalues <- function(model, model_name) {
  
  # Extract coefficient summary table from linear model
  coef_summary <- summary(model)$coefficients
  
  # Identify interaction terms using pattern matching
  # Looking for terms that contain both "FrailtyStatus" and "Taurine" separated by ":"
  interaction_terms <- rownames(coef_summary)[grepl("FrailtyStatus.*:.*Taurine", rownames(coef_summary))]
  
  # Extract p-values for interaction terms if they exist
  if(length(interaction_terms) > 0) {
    p_values <- coef_summary[interaction_terms, "Pr(>|t|)"]
    
    results <- data.frame(
      Model = model_name,
      Term = interaction_terms,
      P_Value = p_values,
      row.names = NULL
    )
    return(results)
  }
}

#------------------------------------------------------------

# Visreg matching ggplot function for taurine-frailty interaction visualization
# Creates faceted scatter plots showing how taurine-inflammatory marker relationships
# differ across frailty status groups using partial residuals
create_taurine_interaction_plot <- function(model, xvar, by_var, title) {
  
  # Extract model visualization data using visreg package
  visreg_data <- visreg(model, xvar, by = by_var, plot = FALSE, partial = TRUE)
  
  # Extract residual data
  residual_data <- data.frame(visreg_data$res)

  # Create ggplot using exact data from visreg to ensure consistency
  # Shows partial residuals (y-axis) vs taurine (x-axis) faceted by frailty status
  p <- ggplot() +
    geom_point(data = residual_data,
               aes_string(x = xvar, y = "visregRes", fill = by_var),
               shape = 21, size = 2, alpha = 0.7, colour = "black") +
    geom_smooth(data = residual_data,
                aes_string(x = xvar, y = "visregRes", color = by_var),
                method = "lm", alpha = 0.2) +
    scale_fill_manual(values = alpha(c("#e0c470", "#AF7E56", "#289484"), 0.2)) + 
    scale_color_manual(values = alpha(c("#e0c470", "#AF7E56", "#289484"), 1)) +
    # Facet by frailty status 
    facet_wrap(as.formula(paste("~", by_var)), scales = "free") +
    labs(x = "Adjusted Taurine",
         y = paste(title, "\npartial residuals")) +
    theme_bw(base_size = 10) + 
    theme(axis.text = element_text(colour = "black"),
          axis.title = element_text(size = 10),
          strip.background = element_rect(fill="white"),
          legend.position = "none") 
  
  return(p)
}

#------------------------------------------------------------

# Load inflammatory markers and covariates data
# Expected columns: FrailtyStatus, Taurine, Serum_TNF_alpha, Serum_TNF_alpha_R1, 
#                   Serum_IL_6, BMI, AgeAtVisit, Sex
df <- fread("fig3_inflammatory_markers.txt", header = T)
df$FrailtyStatus <- factor(df$FrailtyStatus, levels = c("Robust","Prefrail","Frail"))

#------------------------------------------------------------

# Create inflammatory marker comparison plots

tnfa_plot <- plot_3groups_inflammatory(df, "Serum_TNF_alpha")
tnfa_r1_plot <- plot_3groups_inflammatory(df, "Serum_TNF_alpha_R1")
il6_plot <- plot_3groups_inflammatory(df, "Serum_IL_6")

#------------------------------------------------------------

# Statistical modeling: Taurine-Frailty interactions on inflammatory markers

# Fit interaction models testing whether taurine's anti-inflammatory effects
# differ across frailty groups, controlling for key confounders
# Model: Inflammatory_Marker ~ FrailtyStatus*Taurine + BMI + Age + Sex

tnfa_model <- lm(Serum_TNF_alpha ~ FrailtyStatus*Taurine + BMI + AgeAtVisit + Sex, data = df)
il6_model <- lm(Serum_IL_6 ~ FrailtyStatus*Taurine + BMI + AgeAtVisit + Sex, data = df)
tnfa_r1_model <- lm(Serum_TNF_alpha_R1 ~ FrailtyStatus*Taurine + BMI + AgeAtVisit + Sex, data = df)

summary(il6_model)
summary(tnfa_model)
summary(tnfa_r1_model)

#------------------------------------------------------------

# Multiple testing correction for interaction terms

all_interaction_pvals <- rbind(
  extract_interaction_pvalues(tnfa_model, "Serum_TNF_alpha"), 
  extract_interaction_pvalues(tnfa_r1_model, "Serum_TNF_alpha_R1"), 
  extract_interaction_pvalues(il6_model, "Serum_IL_6")
)

# Apply Benjamini-Hochberg FDR correction across all interaction terms
all_interaction_pvals$BH_adjusted_P_Value <- p.adjust(all_interaction_pvals$P_Value, method = "BH")

# Flag significant interactions using relaxed alpha (0.1) given exploratory nature
# and relatively small sample size for interaction detection
all_interaction_pvals$significant <- ifelse(all_interaction_pvals$BH_adjusted_P_Value <= 0.1, "*", "")
print(all_interaction_pvals)

#------------------------------------------------------------

# Create interaction visualization plots

# Panel A: TNF-alpha interaction plot
taurine_tnfa_plot <- create_taurine_interaction_plot(tnfa_model, "Taurine", "FrailtyStatus", "Serum TNF-alpha")
# Panel B: TNF-alpha R1 interaction plot  
taurine_tnfa_r1_plot <- create_taurine_interaction_plot(tnfa_r1_model, "Taurine", "FrailtyStatus", "Serum TNF-alpha R1")
# Panel C: IL-6 interaction plot
taurine_il6_plot <- create_taurine_interaction_plot(il6_model, "Taurine", "FrailtyStatus", "Serum IL-6")

#------------------------------------------------------------

# Combine plots 

ggarrange(taurine_tnfa_plot, taurine_tnfa_r1_plot, taurine_il6_plot, 
                                labels = c("A","B","C"), nrow = 3)

#------------------------------------------------------------