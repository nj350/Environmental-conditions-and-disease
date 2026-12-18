##the following code is for analyzing the immunological data associated with the 2025 FDEP multi-stressor experiment##
##last code update- 10/12/2026 LEF; last annotation update- 12/16/2026 LEF##

## Design: Temp (Ambient/Heat) x Nutrients (None/Mid/High) x Immune
##         (Control/Bacteria) with Genet as a blocking/random factor.
## Responses: SYMB_DENS (symbiont density), CAT, POX, PO, TPO, MEL, AB_DT

## Script outline
##   0. Packages
##   1. Data import + missing-value imputation (mice)
##   2. Symbiont density: assumptions, LMM, plot
##   3. Multivariate: dbRDA on all scaled responses
##        3a. model fit + permutation tests
##        3b. scores, centroids, colour keys
##        3c. ordination plots and figure panels
##        3d. response loadings + LMMs on each dbRDA axis
##   4. Univariate LMMs for each response (CAT, POX, TPO, PO, MEL, AB_DT)

###############################################
######Section 0. Packages#########
###############################################

  ##start by loading packages needed##
  ##make sure to load lmerTest AFTER lme4##
  library(ggplot2)
  library(rstatix)
  library(vegan)
  library(mice)
  library(ggpubr)
  library(emmeans)
  library(lme4)
  library(lmerTest)
  library(ggrepel)
  library(dplyr)
  library(performance)

  ##output R version##
  getRversion() 

###############################################
######Section 1. Date Import, Imputation, model setting#########
###############################################

  # read in data
  Data <- read.csv("immunedat_final.csv")
  ##impute a single missing catalase value using the mice package, pull the first set##
  test_data=mice(Data,m=5,maxit=50,meth='pmm',seed=500)
  completedData <- complete(test_data,1)
  #set contrasts for downstream models##
  options(contrasts = c("contr.sum", "contr.poly")) ##set this for all downstream interaction models##
  
######################################################################
######Section 2. Symbiont Density Models#########
######################################################################

  ##start by just looking at symb density##
  completedData$SYMB_DENS
  ##first test for assumptions##
  completedData %>%
    identify_outliers(SYMB_DENS)##no extreme outliers##
  ##test normality
  completedData%>%
    shapiro_test(SYMB_DENS)##no##
  ##try a sqrt transformation
  completedData$sqrtSymb=sqrt(completedData$SYMB_DENS)
  completedData%>%
    shapiro_test(sqrtSymb)##now normal##
  
  ##run a linear mixed model to test how symb density is impacted by the interaction of nutrients and temp##
  model <- lmer(sqrtSymb ~ Nutrients*Temp + (1 | Genet), data = completedData)
  anova(model)##temp high sig, nutrients*temp near sig
  
  ##set order of nutrient levels for all downstream functions and plotting##
  completedData$Nutrients <- factor(completedData$Nutrients, levels = c("None", "Mid", "High"))
  
  # NOTE: Boxplot of sqrt symbiont density by Nutrients x Temp, with jittered points.
  #       This plot is printed but not saved to an object.
  ggplot(completedData, aes(x=Nutrients, y=sqrtSymb,fill=Temp)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Symbiont Density \n sqrt(cells/cm2)") +
    scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
    theme_classic() +
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  
######################################################################
######Section 3. Multivariate Modeling (dbRDA)#########
######################################################################
  ######################################################################################################
  #3a. To start, build your response matrix, fit the dbRDA, and test significance with permutation tests
  ######################################################################################################
  
  ##Important note: all 7 continuous responses are z-scored with equal weight
  ##scale data here##
  data_scale <- completedData
  continuous_cols <- c("AB_DT","PO","TPO","MEL","CAT","POX","SYMB_DENS")
  data_scale[continuous_cols] <- scale(completedData[continuous_cols])

  # now create an object with only the standardized  metrics
  completedData_dbRDA <- data_scale[,c(9:14,16)] # change based on positions to pull standardized metrics
  assay_meta <-data_scale[,c(2,4:14,16)] ##pull predictor columns: Immune, Temp, Nutrients, NutInf AND Treatment##
  set.seed(37)
  
  ##run the dbRDA- 3 way factorial
  ##NOTE: Condition(Genet) partials out genet variance before testing treatment effects
  dbrda_model_blocked <- dbrda(completedData_dbRDA ~ Temp * Nutrients * Immune + Condition(Genet), 
                               data = assay_meta, 
                               distance = "euclidean")
  
  summary(dbrda_model_blocked)
  #Partitioning of mean squared Euclidean distance:
  #               Inertia Proportion
  #Total           7.000     1.0000
  #Conditioned     1.583     0.2261
  #Constrained     1.562     0.2231
  #Unconstrained   3.856     0.5508
  
  #Importance of components:
  #                       dbRDA1 dbRDA2 dbRDA3  dbRDA4  dbRDA5  dbRDA6   dbRDA7
  #Eigenvalue            0.7069 0.3722 0.3423 0.06576 0.03981 0.02689 0.007858
  #Proportion Explained  0.4526 0.2383 0.2192 0.04211 0.02549 0.01722 0.005031
  #Cumulative Proportion 0.4526 0.6910 0.9101 0.95226 0.97775 0.99497 1.000000
  
  
  ##test to see if full model is better than randomness
  anova(dbrda_model_blocked)
  #                      Df   Variance    F       Pr(>F)    
  #Model                 11   1.5618      2.4304  0.001 ***
  
  # Then test for significance (by term)
  anova(dbrda_model_blocked, by = "terms", permutations = 999) ##temp, nut, temp*nut, and nut*immune are significant
  
  ##Model: dbrda(formula = completedData_dbRDA ~ Temp * Nutrients * Immune + Condition(Genet), data = assay_meta, distance = "euclidean")
  #                      Df Variance       F Pr(>F)    
  #Temp                   1   0.6541 11.1968  0.001 ***
  #Nutrients              2   0.2685  2.2979  0.011 *  
  #Immune                 1   0.0545  0.9328  0.433    
  #Temp:Nutrients         2   0.2821  2.4145  0.006 ** 
  #Temp:Immune            1   0.0479  0.8193  0.547    
  #Nutrients:Immune       2   0.2189  1.8735  0.036 *  
  #Temp:Nutrients:Immune  2   0.0359  0.3069  0.990 
  
  ##also test the axes for significance (in order0##
  anova(dbrda_model_blocked, by = "axis", permutations = 999) ##first three##
  #Model: dbrda(formula = completedData_dbRDA ~ Temp * Nutrients * Immune + Condition(Genet), data = assay_meta, distance = "euclidean")
  #         Df Variance      F Pr(>F)    
  #dbRDA1    1   0.7069 12.1013  0.001 ***
  #dbRDA2    1   0.3722  6.8539  0.002 ** 
  #dbRDA3    1   0.3423  6.3926  0.002 ** 
  #dbRDA4    1   0.0658  1.2452  0.942    
  #dbRDA5    1   0.0398  0.7641  0.981    
  #dbRDA6    1   0.0269  0.5232  0.981    
  #dbRDA7    1   0.0079  0.1549  0.981  
  
  ##only axes 1-3 are significant and will be used downstream##
  
  
  ######################################################################################################
  #3b. Now we're going to pull loadings and prep for visualizations
  ######################################################################################################
  
  ##need to add the species scores back in so response arrows can be drawn
  sppscores(dbrda_model_blocked) <- completedData_dbRDA
  
  # Extract Site & Response coordinates for Axes 1, 2, and 3
  site_scores <- as.data.frame(scores(dbrda_model_blocked, display = "sites", choices = 1:3))
  resp_scores <- as.data.frame(scores(dbrda_model_blocked, display = "species", choices = 1:3))
  resp_scores$variable <- rownames(resp_scores)
  
  # Add your grouping vector/factor to the site scores data frame
  # rows of site_scores are in the same order as assay_meta, which is why this is fine##
  site_scores$Immune <- as.factor(assay_meta$Immune) 
  site_scores$Temp <- as.factor(assay_meta$Temp) 
  site_scores$Nutrients <- as.factor(assay_meta$Nutrients) 
  site_scores$NutInf <- as.factor(assay_meta$NutInf) 
  site_scores$Treatment <- as.factor(assay_meta$Treatment) 
  
  ##ok now we want to get centroids for plotting##
  ##we use group means +/- SE on axes 1-3, ignoring genet for this bit.
  # create a helper function: mean, SE, and n for each axis within groups
  get_centroids <- function(df, groups) {
    df %>%
      group_by(across(all_of(groups))) %>%
      summarise(
        n = n(),
        across(c(dbRDA1, dbRDA2, dbRDA3),
               list(mean = mean, se = ~ sd(.x) / sqrt(n())),
               .names = "{.col}_{.fn}"),
        .groups = "drop"
      )
  }
  
  ##calculate each centroid we might need##
  cent_Temp      <- get_centroids(site_scores, "Temp")
  cent_Nutrients <- get_centroids(site_scores, "Nutrients")
  cent_Immune    <- get_centroids(site_scores, "Immune")
  cent_TxN <- get_centroids(site_scores, c("Temp", "Nutrients"))
  cent_NxI <- get_centroids(site_scores, c("Nutrients", "Immune"))
  
  # create a combined label column for plotting/legends- make sure this matches how its coded in your csv##
  cent_TxN$group <- paste0(substr(cent_TxN$Temp, 1, 1),
                           substr(cent_TxN$Nutrients, 1, 1))
  
  cent_NxI$group <- paste0(substr(cent_NxI$Nutrients, 1, 1),
                           substr(cent_NxI$Immune, 1, 1))
  
  ##set color palettes for the visualization##
  temp_colors <- c("Ambient" = "#00AFBB", "Heat" = "#FC4E07")
  nut_colors <- c("None"="grey", "Mid"="#6dd29c","High" = "#1c7344")
  NutInf_colors <- c("NB" = "#A6A6A6",   # bacteria none (grey)
                     "MB" = "#A99BD0",   # light purple
                     "HB" = "#7261A3",   # your purple
                     "NC" = "#FFE58A",   # light yellow
                     "MC" = "#F5B921",   # gold
                     "HC" = "#C47A0C")   # amber
  treat_colors <- c("AN"="#d1e5f0","AM"="#92c5de","AH"="#2166ac","HN"="#f4a582","HM"="#d6604d","HH"="#b2182b")
  
  ######################################################################################################
  #3c. Now we'll make our ordination plots; each plot has 95% ellipses, sample points and centroids +/- SE
  #    They also have response arrows
  #    Plots are made for axes 1&2 and 1&3 separately
  ######################################################################################################

  ##start by plotting Temp across the axes combos##
  Temp1=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA2, color = Temp, fill=Temp), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA2, fill = Temp, color = Temp), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_Temp,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA2_mean, yend = dbRDA2_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_Temp,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA2_mean - dbRDA2_se, yend = dbRDA2_mean + dbRDA2_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_Temp, aes(dbRDA1_mean, dbRDA2_mean, fill = Temp),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA2*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA2, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=temp_colors) + scale_color_manual(values=temp_colors)
  
  
  Temp2=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA3, color = Temp, fill=Temp), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA3, fill = Temp, color = Temp), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_Temp,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA3_mean, yend = dbRDA3_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_Temp,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA3_mean - dbRDA3_se, yend = dbRDA3_mean + dbRDA3_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_Temp, aes(dbRDA1_mean, dbRDA3_mean, fill = Temp),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA3*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA3, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=temp_colors) + scale_color_manual(values=temp_colors)
  
  
  
  ##then plot nutrients across the axes combos##
  Nut1=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA2, color = Nutrients, fill=Nutrients), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA2, fill = Nutrients, color = Nutrients), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_Nutrients,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA2_mean, yend = dbRDA2_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_Nutrients,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA2_mean - dbRDA2_se, yend = dbRDA2_mean + dbRDA2_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_Nutrients, aes(dbRDA1_mean, dbRDA2_mean, fill = Nutrients),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA2*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA2, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=nut_colors) + scale_color_manual(values=nut_colors)
  
  
  Nut2=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA3, color = Nutrients, fill=Nutrients), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA3, fill = Nutrients, color = Nutrients), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_Nutrients,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA3_mean, yend = dbRDA3_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_Nutrients,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA3_mean - dbRDA3_se, yend = dbRDA3_mean + dbRDA3_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_Nutrients, aes(dbRDA1_mean, dbRDA3_mean, fill = Nutrients),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA3*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA3, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=nut_colors) + scale_color_manual(values=nut_colors)
  
  ##then plot nut*temp across the axes combos##
  NutTemp1=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA2, color = Treatment, fill=Treatment), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA2, fill = Treatment, color = Treatment), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_TxN,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA2_mean, yend = dbRDA2_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_TxN,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA2_mean - dbRDA2_se, yend = dbRDA2_mean + dbRDA2_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_TxN, aes(dbRDA1_mean, dbRDA2_mean, fill = group),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA2*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA2, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=treat_colors) + scale_color_manual(values=treat_colors)
  
  
  NutTemp2=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA3, color = Treatment, fill=Treatment), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA3, fill = Treatment, color = Treatment), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_TxN,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA3_mean, yend = dbRDA3_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_TxN,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA3_mean - dbRDA3_se, yend = dbRDA3_mean + dbRDA3_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_TxN, aes(dbRDA1_mean, dbRDA3_mean, fill = group),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA3*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA3, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=treat_colors) + scale_color_manual(values=treat_colors)
  
  
  ##then plot nut*inf across the axes combos##
  site_scores$NutInf <- factor(site_scores$NutInf,
                                  levels = c("NC", "MC", "HC", "NB", "MB", "HB")) ##relevel so it shows correctly##
  
  NutInf1=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA2, color = NutInf, fill=NutInf), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA2, fill = NutInf, color = NutInf), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_NxI,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA2_mean, yend = dbRDA2_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_NxI,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA2_mean - dbRDA2_se, yend = dbRDA2_mean + dbRDA2_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_NxI, aes(dbRDA1_mean, dbRDA2_mean, fill = group),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA2*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA2, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=NutInf_colors) + scale_color_manual(values=NutInf_colors)
  
  NutInf2=ggplot() +
    stat_ellipse(data = site_scores, aes(x = dbRDA1, y = dbRDA3, color = NutInf, fill=NutInf), 
                 geom="polygon", alpha = 0.15) +
    geom_point(data = site_scores, aes(x = dbRDA1, y = dbRDA3, fill = NutInf, color = NutInf), 
               shape = 21, size = 3, alpha = 0.5) +
    geom_segment(data = cent_NxI,
                 aes(x = dbRDA1_mean - dbRDA1_se, xend = dbRDA1_mean + dbRDA1_se,
                     y = dbRDA3_mean, yend = dbRDA3_mean),
                 linewidth = 0.8, color = "black") +
    geom_segment(data = cent_NxI,
                 aes(x = dbRDA1_mean, xend = dbRDA1_mean,
                     y = dbRDA3_mean - dbRDA3_se, yend = dbRDA3_mean + dbRDA3_se),
                 linewidth = 0.8, color = "black")+
    geom_point(data = cent_NxI, aes(dbRDA1_mean, dbRDA3_mean, fill = group),
               shape = 23, size = 4, stroke = 1.2, color="black", alpha=.75) +
    geom_segment(data = resp_scores, 
                 aes(x = 0, y = 0, xend = dbRDA1*1.5, yend = dbRDA3*1.5),
                 arrow = arrow(length = unit(0.2, "cm")),
                 linewidth=.8, color = "black", alpha = 0.7) +
    geom_text_repel(data = resp_scores, 
                    aes(x = dbRDA1, y = dbRDA3, label = variable), 
                    color = "grey20", 
                    size = 3.5,
                    box.padding = 0.1, 
                    point.padding = 0.1) +
    coord_fixed() +
    theme_classic() +
    scale_fill_manual(values=NutInf_colors) + scale_color_manual(values=NutInf_colors)
  
  ##Finally output for the manuscript
  ##main fig (fig 60)
  ggarrange(Temp1, Nut1, ncol = 2, nrow = 1,
            common.legend = FALSE,
            labels = c("a)", "b)"),
            align = "hv")
  ##RDA 1/3 for temp and nut (supp)
  ggarrange(Temp2, Nut2, ncol = 2, nrow = 1,
            common.legend = FALSE,
            labels = c("a)", "b)"),
            align = "hv")
  ##TempNut (supp)
  ggarrange(NutTemp1, NutTemp2, ncol = 2, nrow = 1,
            common.legend = TRUE, legend = "right",
            labels = c("a)", "b)"),
            align = "hv")
  ##NutInf (supp)
  ggarrange(NutInf1, NutInf2, ncol = 2, nrow = 1,
            common.legend = TRUE, legend = "right",
            labels = c("a)", "b)"),
            align = "hv")
  
  ######################################################################################################
  #3d. Next were going to check axes loadings and how samples vary on each axis using LMMs
  ######################################################################################################
  
  
  
  ##now lets make some plots and do stats looking at how dbRDAs align to factors##
  # NOTE: merged_data = axis scores + factors + Genet.
  merged_data=cbind(site_scores,completedData)
  merged_data=merged_data[,c(1:6,10)]
  
  
  ##check loadings then run GLMMs##
  ##dbRDA1- significant across temp (see below)
    resp_scores %>%
      arrange(desc(abs(dbRDA1))) ##most strongly - associated with SymbDensity and POX (+); moderately pos with all other immmune except cat (mild neg)
    #       dbRDA1      dbRDA2     dbRDA3   variable
    #SYMB_DENS  0.9571968  0.2148450  0.181861598 SYMB_DENS
    #POX        0.9157316  0.2588583 -0.307344611       POX
    #TPO        0.4467262  0.1939945  0.432786279       TPO
    #AB_DT      0.4012928 -0.2201946 -0.508703871     AB_DT
    #MEL        0.3980050 -0.7653843  0.620879287       MEL
    #PO         0.2938605  0.1694391 -0.004735505        PO
    #CAT       -0.2721764  0.6839616  0.468635010       CAT
    
    ##run model##
    model <- lmer(dbRDA1 ~ Nutrients*Temp*Immune + (1 | Genet), data = merged_data)
    anova(model)##temp highly sig
    #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F)    
    #Nutrients              0.0871  0.0436     2    72  0.1249   0.8828    
    #Temp                  22.1026 22.1026     1    72 63.3440 1.83e-11 ***
    #Immune                 0.2624  0.2624     1    72  0.7521   0.3887    
    #Nutrients:Temp         0.8506  0.4253     2    72  1.2188   0.3016    
    #Nutrients:Immune       0.7491  0.3746     2    72  1.0734   0.3472    
    #Temp:Immune            0.0000  0.0000     1    72  0.0001   0.9912    
    #Nutrients:Temp:Immune  0.0521  0.0260     2    72  0.0746   0.9282    
    
    ##plot (7a)##
    p1=ggplot(merged_data, aes(x=Temp, y=dbRDA1, fill=Temp))+
      geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
      geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
                 position = position_jitterdodge(jitter.width = 0.15,
                                                 dodge.width = 0.75))+
      theme_classic()+
      theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  
  ##dbRDA2- nutrients
    resp_scores %>%
      arrange(desc(abs(dbRDA2))) ##most strongly - associated with MEL and + associated with CAT; weakly + with POX, sym, TPO, PO, weakly - with AB
    #       dbRDA1      dbRDA2     dbRDA3         variable
    #MEL        0.3980050 -0.7653843  0.620879287       MEL
    #CAT       -0.2721764  0.6839616  0.468635010       CAT
    #POX        0.9157316  0.2588583 -0.307344611       POX
    #AB_DT      0.4012928 -0.2201946 -0.508703871     AB_DT
    #SYMB_DENS  0.9571968  0.2148450  0.181861598 SYMB_DENS
    #TPO        0.4467262  0.1939945  0.432786279       TPO
    #PO         0.2938605  0.1694391 -0.004735505        PO
    
    ##run model
    model <- lmer(dbRDA2 ~ Nutrients*Temp*Immune + (1 | Genet), data = merged_data)
    anova(model)##nutrients, and nut*immune sig
    #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
    #Nutrients             13.7257  6.8629     2    72 12.5966 2.037e-05 ***
    #Temp                   0.1014  0.1014     1    72  0.1861  0.667441    
    #Immune                 0.6134  0.6134     1    72  1.1258  0.292210    
    #Nutrients:Temp         0.4873  0.2437     2    72  0.4472  0.641166    
    #Nutrients:Immune       7.3031  3.6515     2    72  6.7023  0.002141 ** 
    #Temp:Immune            1.1604  1.1604     1    72  2.1300  0.148794    
    #Nutrients:Temp:Immune  0.7126  0.3563     2    72  0.6540  0.523033    
    
    ##run pairwise, note second pairwise is most important due to interaction terms##
    emmeans(model, list(pairwise ~ Nutrients), adjust = "tukey")##High sig dif from none and mid##
    emmeans(model, list(pairwise ~ Nutrients:Immune), adjust = "tukey")##NB-MB, MB-HB, MB-HC, HB-NC, HB-MC sig dif##
    
    ##plot (7b)##
    p2=ggplot(merged_data, aes(x=Nutrients, y=dbRDA2, fill=Nutrients))+
      geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      scale_fill_manual(values = c("None"="grey", "Mid"="#6dd29c","High" = "#1c7344"))+
      geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
                 position = position_jitterdodge(jitter.width = 0.15,
                                                 dodge.width = 0.75))+
      theme_classic()+
      theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
    
    ##plot (7c)##
    merged_data$Immune =factor(merged_data$Immune,
                               levels = c("Control","Bacteria"))
    p3=ggplot(merged_data, aes(x=Nutrients, y=dbRDA2, fill=Immune))+
      geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
                 position = position_jitterdodge(jitter.width = 0.15,
                                                 dodge.width = 0.75))+
      scale_fill_manual(values = c("Control" = "#F5B921", "Bacteria" = "#A99BD0"))+
      theme_classic()+
      theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  
  ##dbRDA3
    resp_scores %>%
      arrange(desc(abs(dbRDA3))) ##most strongly + associated with MEL and - associated with AB; + associated with CAT/TPO, - with POX; weak + with Symb, - with PO
    #       dbRDA1      dbRDA2     dbRDA3     variable
    #MEL        0.3980050 -0.7653843  0.620879287       MEL
    #AB_DT      0.4012928 -0.2201946 -0.508703871     AB_DT
    #CAT       -0.2721764  0.6839616  0.468635010       CAT
    #TPO        0.4467262  0.1939945  0.432786279       TPO
    #POX        0.9157316  0.2588583 -0.307344611       POX
    #SYMB_DENS  0.9571968  0.2148450  0.181861598 SYMB_DENS
    #PO         0.2938605  0.1694391 -0.004735505        PO
    
    ##model it##
    model <- lmer(dbRDA3 ~ Nutrients*Temp*Immune + (1 | Genet), data = merged_data)
    anova(model)##Nut*Temp sig ##
    #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
    #Nutrients              2.5215  1.2607     2    72  2.2415   0.11367    
    #Temp                   0.2372  0.2372     1    72  0.4218   0.51813    
    #Immune                 0.8858  0.8858     1    72  1.5748   0.21356    
    #Nutrients:Temp        15.5307  7.7653     2    72 13.8060 8.409e-06 ***
    #Nutrients:Immune       3.4121  1.7061     2    72  3.0332   0.05436 .  
    #Temp:Immune            0.8754  0.8754     1    72  1.5564   0.21624    
    #Nutrients:Temp:Immune  0.6413  0.3206     2    72  0.5700   0.56803   
    
    ##run posthoc tests
    emmeans(model, list(pairwise ~ Nutrients:Temp), adjust = "tukey")##NA-MH, MA-MH, HA-HH, MH-HH sig dif
    
    ##plot (7d)##
    p4=ggplot(merged_data, aes(x=Nutrients, y=dbRDA3, fill=Temp))+
      geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
                 position = position_jitterdodge(jitter.width = 0.15,
                                                 dodge.width = 0.75)) +
      scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d"))+
      theme_classic()+
      theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))

  ##create a merged plot (fig 7)##
  ggarrange(p1,p2,p3,p4, ncol = 2, nrow = 2,common.legend = FALSE,
            labels = c("a)","b)","c)","d)"))
  
  
######################################################################
######Section 4. Univariate Stats on each immune parameter#########
######################################################################
##for each one we will do the following: subset -> outlier check -> normality -> transform
##then run the following lmm: Nutrients*Temp*Immune + (1|Genet)
##finally do a heteroscedasticity check -> Type III ANOVA (Satterthwaite) -> Tukey post hocs -> plot
  
  #################################### CAT ##############################
  ##select data- sampleID, genet, predictors, response
  CAT=completedData[,c(1:2,5:7,9)]
  ##first test for assumptions##
  CAT %>%
    identify_outliers(CAT)##no extreme outliers##
  ##test normality
  CAT%>%
    shapiro_test(CAT)##no##
  ##log transformed
  CAT$logCAT=log(CAT$CAT)
  CAT%>%
    shapiro_test(logCAT)##now normal (barely)##
  
  ##lmm##
  model <- lmer(logCAT ~ Nutrients*Temp*Immune + (1 | Genet), data = CAT)
  
  ##homoscedasticity##
  check_heteroscedasticity(model) ##ok##
  plot(model, which = 3)
  
  ##see results##
  anova(model)##nutrients and nutrients*Immune
  #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
  #Nutrients             7.6006  3.8003     2    66  5.3694 0.006910 **
  #Temp                  0.5121  0.5121     1    66  0.7235 0.398061   
  #Immune                0.0957  0.0957     1    66  0.1352 0.714245   
  #Nutrients:Temp        0.2789  0.1395     2    66  0.1970 0.821637   
  #Nutrients:Immune      7.6981  3.8490     2    66  5.4382 0.006513 **
  #Temp:Immune           0.8987  0.8987     1    66  1.2698 0.263891   
  #Nutrients:Temp:Immune 2.6623  1.3311     2    66  1.8808 0.160557  
  
  ##posthoc, note that the most important is the first (second is confounded by interaction##)
  emmeans(model, list(pairwise ~ Nutrients:Immune), adjust = "tukey")##MB-HB;NC-HB;
  emmeans(model, list(pairwise ~ Nutrients), adjust = "tukey")##mid-high
  
  
  ## Catalase plot (8a)
  ##format the input
  CAT$Immune=as.factor(CAT$Immune)
  CAT$Immune <- relevel(CAT$Immune, ref = "Control")
  CAT$Nutrients=as.factor(CAT$Nutrients)
  CAT$Nutrients <- factor(CAT$Nutrients, levels = c("None", "Mid", "High")) ##releveled for plotting only##
  
  ##plot it##
  plot_cat <- ggplot(CAT, aes(x=Nutrients, y=logCAT, fill=Immune)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Log Catalase Activity\n(H2O2 scavenged/min/mg protein)") +
    scale_fill_manual(values = c("Control" = "#F5B921", "Bacteria" = "#A99BD0"))+
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_cat ##check##
  
  
  
  
  #################################### POX ##############################
  ##select data- sampleID, genet, predictors, response
  POX=completedData[,c(1:2,5:7,10)]
  ##first test for assumptions##
  POX %>%
    identify_outliers(POX)##no extreme outliers##
  ##test normality
  POX%>%
    shapiro_test(POX)##no##
  ##log transform
  POX$logPOX=log(POX$POX)
  POX%>%
    shapiro_test(logPOX)##now normal (barely)##
  
  ##lmm##
  model <- lmer(logPOX ~ Nutrients*Temp*Immune + (1 | Genet), data = POX)
  
  ##homoscedasticity##
  check_heteroscedasticity(model)##ok
  plot(model, which = 3)
  
  ##see results##
  anova(model)##temp sig
  #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
  #Nutrients             0.1691  0.0846     2    66  0.5460   0.58184    
  #Temp                  5.2218  5.2218     1    66 33.7139 1.997e-07 ***
  #Immune                0.2276  0.2276     1    66  1.4693   0.22978    
  #Nutrients:Temp        0.8561  0.4280     2    66  2.7635   0.07038 .  
  #Nutrients:Immune      0.1896  0.0948     2    66  0.6121   0.54528    
  #Temp:Immune           0.0084  0.0084     1    66  0.0541   0.81684    
  #Nutrients:Temp:Immune 0.1674  0.0837     2    66  0.5405   0.58501 
  
  
  ## POX plot (8b)
  plot_pox <- ggplot(POX, aes(x=Temp, y=logPOX, fill=Temp)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Log Peroxidase Activity\n(activity/min/mg protein)") +
    scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_pox ##check##
  
  
  
  
  #################################### TPO ##############################
  ##select data- sampleID, genet, predictors, response
  TPO=completedData[,c(1:2,5:7,12)]
  ##first test for assumptions##
  TPO %>%
    identify_outliers(TPO)##no extreme outliers##
  ##test normality
  TPO%>%
    shapiro_test(TPO)##no##
  ##log transform
  TPO$logTPO=log(TPO$TPO)
  TPO%>%
    shapiro_test(logTPO)##now normal (barely)##
  
  ##lmm##
  model <- lmer(logTPO ~ Nutrients*Temp*Immune + (1 | Genet), data = TPO)
  
  ##homoscedasticity##
  check_heteroscedasticity(model) ##ok
  plot(model, which = 3)
  
  ##see results##
  anova(model)##temp sig
  #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
  #Nutrients             0.77875 0.38938     2    66  2.1614 0.12325  
  #Temp                  0.94612 0.94612     1    66  5.2518 0.02512 *
  #Immune                0.08632 0.08632     1    66  0.4792 0.49123  
  #Nutrients:Temp        0.34454 0.17227     2    66  0.9562 0.38959  
  #Nutrients:Immune      0.35469 0.17734     2    66  0.9844 0.37908  
  #Temp:Immune           0.01202 0.01202     1    66  0.0667 0.79695  
  #Nutrients:Temp:Immune 0.04533 0.02267     2    66  0.1258 0.88199
  
  
  ## TPO plot (8c)
  plot_tpo <- ggplot(TPO, aes(x=Temp, y=logTPO, fill=Temp)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Log Total Phenoloxidase Activity\n(activity/min/mg protein)") +
    scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_tpo
  
  #################################### PO ##############################
  ##select data- sampleID, genet, predictors, response
  PO=completedData[,c(1:2,5:7,11)]
  ##first test for assumptions##
  PO %>%
    identify_outliers(PO)##no extreme outliers##
  ##test normality
  PO%>%
    shapiro_test(PO)##no##
  ##sqrt transform for heteroscedasticity
  PO$sqrtPO=sqrt(PO$PO)
  PO%>%
    shapiro_test(sqrtPO)##still normal
  
  ##lmm##
  model <- lmer(sqrtPO ~ Nutrients*Temp*Immune + (1 | Genet), data = PO)
  
  ##homoscedasticity##
  check_heteroscedasticity(model) ##
  plot(model, which = 3)
  
  ##see results##
  anova(model)##nothing sig; no plot##
  #                       um Sq Mean Sq NumDF DenDF F value Pr(>F)
  #Nutrients             1.18149 0.59074     2    66  1.0930 0.3412
  #Temp                  1.44986 1.44986     1    66  2.6826 0.1062
  #Immune                0.26890 0.26890     1    66  0.4975 0.4831
  #Nutrients:Temp        0.48277 0.24139     2    66  0.4466 0.6417
  #Nutrients:Immune      0.45604 0.22802     2    66  0.4219 0.6576
  #Temp:Immune           0.14062 0.14062     1    66  0.2602 0.6117
  #Nutrients:Temp:Immune 0.25243 0.12621     2    66  0.2335 0.7924
  
  #################################### MEL ##############################
  ##select data- sampleID, genet, predictors, response
  MEL=completedData[,c(1:2,5:7,13)]
  ##first test for assumptions##

  ##test normality
  MEL%>%
    shapiro_test(MEL)##no##
  
  ##log transform
  MEL$logMEL=log(MEL$MEL)
  MEL%>%
    shapiro_test(logMEL)##now normal (barely)##
  
  ##outliers (checked after due to skew##
  MEL %>%
    identify_outliers(logMEL)##no extreme outliers after transformation
  
  ##lmm##
  model <- lmer(logMEL ~ Nutrients*Temp*Immune + (1 | Genet), data =MEL)
  
  ##homoscedasticity##
  check_heteroscedasticity(model)##all good##
  plot(model, which = 3)
  
  ##see results
  anova(model)##nutrients:temp sig
  #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
  #Nutrients             1.5725 0.78623     2    66  2.3791 0.100535   
  #Temp                  0.0458 0.04580     1    66  0.1386 0.710878   
  #Immune                0.0072 0.00720     1    66  0.0218 0.883112   
  #Nutrients:Temp        3.6856 1.84280     2    66  5.5762 0.005787 **
  #Nutrients:Immune      1.9803 0.99014     2    66  2.9961 0.056825 . 
  #Temp:Immune           0.9555 0.95550     1    66  2.8913 0.093768 . 
  #Nutrients:Temp:Immune 0.2729 0.13644     2    66  0.4129 0.663452  
  
  ##posthoc on interaction##
  emmeans(model, list(pairwise ~ Nutrients:Temp), adjust = "tukey")##NA-HA; MA-HA;
  
  
  ##MEL plot (8d)
  plot_MEL <- ggplot(MEL, aes(x=Nutrients, y=logMEL,fill=Temp)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Log Melanin Concentration \n (mg melanin/mg tissue)") +
    scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_MEL ##check##
  
  
  #################################### AB- bacterial doubling time ##############################
  ##select data- sampleID, genet, predictors, response
  AB=completedData[,c(1:2,5:7,14)]
  
  ##first test for assumptions##
  AB %>%
    identify_outliers(AB_DT)##extreme outliers##
  ABnoout <- AB[-which(AB$AB_DT > 4.9),]
  ABnoout %>%
    identify_outliers(AB_DT)##noextreme outliers##
  
  ##test normality
  ABnoout%>%
    shapiro_test(AB_DT)##yes##
  
  ##lmm##
  model <- lmer(AB_DT ~ Nutrients*Temp*Immune + (1 | Genet), data = ABnoout)
  
  ##homoscedasticity##
  check_heteroscedasticity(model)##ok
  plot(model, which = 3)
  
  ##see results
  anova(model)##temp and Immune
  #                       Sum Sq Mean Sq NumDF DenDF F value   Pr(>F) 
  #Nutrients             0.66324 0.33162     2 64.017  1.4671 0.2382432    
  #Temp                  2.79447 2.79447     1 63.977 12.3627 0.0008109 ***
  #Immune                1.01481 1.01481     1 63.977  4.4895 0.0379913 *  
  #Nutrients:Temp        0.54019 0.27009     2 64.092  1.1949 0.3093912    
  #Nutrients:Immune      0.18718 0.09359     2 64.092  0.4140 0.6627297    
  #Temp:Immune           0.03566 0.03566     1 64.133  0.1578 0.6925332    
  #Nutrients:Temp:Immune 0.16662 0.08331     2 64.017  0.3686 0.6931914   
  
  
  ## AB plot
  plot_ab <- ggplot(ABnoout, aes(x=Temp, y=AB_DT, fill=Temp)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Bacterial doubling time \n (hours)") +
    scale_fill_manual(values = c("Ambient" = "#92c5de", "Heat" = "#d6604d")) +
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_ab ##check
  
  ## AB plot
  ABnoout$Immune <- factor(ABnoout$Immune, levels = c("Control","Bacteria"))
  plot_ab_immune <- ggplot(ABnoout, aes(x=Immune, y=AB_DT,fill=Immune)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, ) +
    geom_point(shape = 21, color = "black", alpha = 0.6, size=3,
               position = position_jitterdodge(jitter.width = 0.15,
                                               dodge.width = 0.75))+ 
    ylab("Bacterial doubling time \n (hours)") +
    scale_fill_manual(values = c("Control" = "#F5B921", "Bacteria" = "#A99BD0"))+
    theme_classic() +
    #  theme(plot.background = element_blank()) + # plot.background line makes background transparent
    guides(fill=guide_legend(title="Treatment"))+
    theme(legend.position="bottom")+ guides(colour = guide_legend(nrow = 1))
  plot_ab_immune ##check
  
  
  ##put it all in one plot##
  ggarrange(plot_cat, plot_pox, plot_tpo,plot_MEL,plot_ab,plot_ab_immune, ncol = 2, nrow = 3,common.legend = FALSE,
            labels = c("a)","b)","c)","d)","e)","f)"))
  
  
  

  '
      