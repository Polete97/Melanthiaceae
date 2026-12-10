# ==============================================================================
# PHYLOGENETICALLY-CORRECTED LOG-TRANSFORMED REGRESSION ANALYSIS
# ==============================================================================
# This script performs phylogenetic regression analysis of genome size vs genomic elements
# comparing LINEAR, QUADRATIC, and CUBIC relationships using log-transformed data with phylogenetic correction.
#
# Using log-transformation to handle positive percentage data:
# - Linear model: log(y) ~ x
# - Quadratic model: log(y) ~ x + x²
# - Cubic model: log(y) ~ x + x² + x³
#
# Log transformation is appropriate for positive continuous data (percentages > 0)
# and approximates Gamma regression with log link
# Phylogenetic correction via Pagel's lambda using phylolm
# Model selection based on AICc - lower is better
# Required packages: ape, geiger, phytools, nlme, MuMIn, MASS, phylolm
# ==============================================================================


# ------------------------------------------------------------------------------
# Extract p-values from phylolm models
# ------------------------------------------------------------------------------

extract_pvalues <- function(model) {
  if(is.null(model)) {
    return(list(p_x = NA, p_x2 = NA, p_x3 = NA, p_global = NA))
  }
  
  coefs <- summary(model)$coefficients
  
  # ✅ Detect correct p-value column automatically
  p_col <- NULL
  if("Pr(>|t|)" %in% colnames(coefs)) {
    p_col <- "Pr(>|t|)"
  } else if("p.value" %in% colnames(coefs)) {
    p_col <- "p.value"
  } else if("Pr(>t)" %in% colnames(coefs)) {
    p_col <- "Pr(>t)"
  } else {
    warning("No p-value column found in model summary")
    return(list(p_x = NA, p_x2 = NA, p_x3 = NA, p_global = NA))
  }
  
  # ✅ Extract safely
  get_p <- function(term) {
    if(term %in% rownames(coefs)) {
      return(coefs[term, p_col])
    } else {
      return(NA)
    }
  }
  
  p_x  <- get_p("x")
  p_x2 <- get_p("x2")
  p_x3 <- get_p("x3")
  
  # GLOBAL test (simpler + more robust)
  p_global <- NA
  tryCatch({
    # likelihood ratio vs intercept-only
    ll_full <- model$logLik
    
    null_model <- phylolm(model$y ~ 1,
                          data = model$data,
                          phy = model$phy,
                          model = "lambda")
    
    ll_null <- null_model$logLik
    
    # Likelihood ratio test
    LR <- 2 * (ll_full - ll_null)
    df <- length(coef(model)) - 1
    
    p_global <- pchisq(LR, df = df, lower.tail = FALSE)
  }, error = function(e) {
    p_global <- NA
  })
  
  return(list(p_x = p_x, p_x2 = p_x2, p_x3 = p_x3, p_global = p_global))
}



# Install packages if not already installed
required_packages <- c("ape", "geiger", "phytools", "nlme", "MuMIn", "MASS", "phylolm")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

library(ape)
library(geiger)
library(phytools)
library(nlme)
library(MuMIn)
library(MASS)  # For mvrnorm function
library(phylolm)  # For phylogenetic GLM with Gamma family

setwd("C:/Users/Jaume/Nextcloud/Documents/Pol/Meliantheaceae")

tree <- ape::read.nexus(file="plastid_phylogeny.nex") #cronogram

plot(tree)

new_tiplabels <- c("T_cernum", "T_erectum", "T_flexipes", "T_ovatum", "T_undulatum", "P_thibetica", "P_lancifolia", "P_polyphylla", "P_quadrifolia", "P_incompleta", "Pseudotrillium_rivale", "Txerophyllum_tenax")
tree$tip.label <- new_tiplabels
tips <- tree$tip.label
tips
plot(tree)

library(readr)
data <- read.csv("data.csv", row.names = 1)

obj <- name.check(tree, data)
obj

cvalues2 <- setNames((data$GS), rownames(data))

fitted <- fastAnc(tree, log(cvalues2))
cMap <- contMap(tree, cvalues2, plot = FALSE, method="user", anc.states=exp(fitted), res=1000)
library(viridis)
library(colorspace)
library(RColorBrewer)

# Red-to-green gradient for extreme genome size values
# Red = Large genome sizes, Green = Small genome sizes  
# Maximum differentiation for wide data ranges
genome_size_colors <- colorRampPalette(c("#4ECDC4", "#6C7B7F", "#8E44AD", "#9B59B6", 
                                         "#8E4EC6", "#7B68EE", "#483D8B", 
                                          "#301934"))(1001)
cMap$cols[] <- genome_size_colors

obj <- plotTree.barplot(tree, cvalues2, args.plotTree=list(fsize=0.8))

## split plotting area for four panels (tree + 3 barplots)
layout(matrix(c(1,2,3,4),1,4),widths=c(0.4,0.2,0.2,0.2))
par(mar=c(5.1,4.1,2.1,1.1)) # Adjust margins

# Main phylogenetic tree with color mapping
plot(cMap$tree,cMap$cols,fsize=1.5,
     mar=c(4.1,1.1,2.1,0),tips=obj,
     lwd=3,outline=FALSE,ylim=range(obj),
     ftype="i")

# Add elegant color bar
add.color.bar(0.025,cMap$cols,title="Genome Size (Gb/1C)",
              lims=cMap$lims,digits=2,prompt=FALSE,x=0,y=0.85,
              subtitle="",lwd=2,fsize=1.3)

# Define beautiful vibrant colors for barplots
vibrant_palette <- c(
  satellite = "#9B59B6",    # Bright pink
  gypsy = "#6A5ACD",        # Bright teal  
  single = "#301934"        # Bright purple
)


# First barplot - Satellite elements
satellite <- setNames(data$Satellite, rownames(data))
plotTree.barplot(tree, satellite[tree$tip.label],
                 args.plotTree=list(plot=FALSE),
                 args.barplot=list(xlab="Satellite (%)", col=vibrant_palette["satellite"],
                                   border=NA, las=1, xlim=c(0, max(satellite, na.rm=TRUE)*1.1)),
                 add=TRUE, ylim=range(obj), cex.lab=1.4, cex.axis=1.2)

# Second barplot - Gypsy elements  
gypsy <- setNames(data$Ty3.gypsy, rownames(data))
plotTree.barplot(tree, gypsy[tree$tip.label],
                 args.plotTree=list(plot=FALSE),
                 args.barplot=list(xlab="Ty3/Gypsy (%)", col=vibrant_palette["gypsy"],
                                   border=NA, las=1, xlim=c(0, max(gypsy, na.rm=TRUE)*1.1)),
                 add=TRUE, ylim=range(obj), cex.lab=1.4, cex.axis=1.2)

# Third barplot - Single elements
single <- setNames(data$Single, rownames(data))
plotTree.barplot(tree, single[tree$tip.label],
                 args.plotTree=list(plot=FALSE),
                 args.barplot=list(xlab="Single Copy (%)", col=vibrant_palette["single"],
                                   border=NA, las=1, xlim=c(0, max(single, na.rm=TRUE)*1.1)),
                 add=TRUE, ylim=range(obj), cex.lab=1.4, cex.axis=1.2)



# ==============================================================================
# PHYLOGENETIC MODEL COMPARISON AND STATISTICS TABLE (using nlme)
# ==============================================================================

# Load required libraries for phylogenetic models
# Additional libraries loaded at top: nlme, MuMIn

# Function to calculate R² for phylolm models (log-transformed)
calculate_r2_phylolm <- function(phylolm_model) {
  if(is.null(phylolm_model)) return(list(marginal = NA, conditional = NA))
  
  # For phylolm, calculate R² based on fitted vs observed values
  tryCatch({
    # Get fitted and observed values
    fitted_vals <- fitted(phylolm_model)
    observed_vals <- phylolm_model$y
    
    # Calculate correlation-based R²
    if(var(fitted_vals) > 0 && var(observed_vals) > 0) {
      r2_corr <- cor(fitted_vals, observed_vals, use = "complete.obs")^2
      
      # For phylolm, marginal and conditional R² are similar
      # since phylogeny is integrated into the model
      list(
        marginal = max(0, min(1, r2_corr)),
        conditional = max(0, min(1, r2_corr))
      )
    } else {
      list(marginal = 0, conditional = 0)
    }
  }, error = function(e) {
    # Fallback: try alternative calculation
    tryCatch({
      # Calculate based on residual sum of squares
      residuals_val <- residuals(phylolm_model)
      observed_vals <- phylolm_model$y
      
      if(length(residuals_val) > 0 && length(observed_vals) > 0) {
        ss_res <- sum(residuals_val^2, na.rm = TRUE)
        ss_tot <- sum((observed_vals - mean(observed_vals, na.rm = TRUE))^2, na.rm = TRUE)
        
        if(ss_tot > 0) {
          r2 <- 1 - (ss_res / ss_tot)
          r2 <- max(0, min(1, r2))
          return(list(marginal = r2, conditional = r2))
        }
      }
    }, error = function(e2) {
      return(list(marginal = NA, conditional = NA))
    })
    
    return(list(marginal = NA, conditional = NA))
  })
}

# Function to compare phylogenetically corrected Gamma regression models (LINEAR vs QUADRATIC vs CUBIC)
compare_models_gamma <- function(x, y, element_name, tree, data_rownames) {
  # Handle zeros in percentage data (Gamma distribution requires y > 0)
  min_positive <- min(y[y > 0], na.rm = TRUE)
  y_adjusted <- ifelse(y <= 0, min_positive * 0.01, y)  # Replace zeros with small positive value
  
  if(sum(y <= 0) > 0) {
    cat("Warning: Found", sum(y <= 0), "zero/negative values in", element_name, "- adjusted to small positive values\n")
  }
  
  # Create data frame for modeling
  model_data <- data.frame(
    x = x, 
    y = y_adjusted,  # Use adjusted y values
    x2 = x^2, 
    x3 = x^3,  # Add cubic term
    species = data_rownames
  )
  
  cat("Data ranges for", element_name, ":\n")
  cat("  x:", round(range(x), 3), "\n")
  cat("  x2:", round(range(x^2), 3), "\n")
  cat("  x3:", round(range(x^3), 3), "\n")
  cat("  y (adjusted):", round(range(y_adjusted), 3), "\n")
  
  # Ensure species names match between data and tree
  common_species <- intersect(data_rownames, tree$tip.label)
  if(length(common_species) < length(data_rownames)) {
    warning(paste("Some species not found in phylogeny for", element_name))
  }
  
  # Subset data to common species and ensure proper ordering
  idx <- match(common_species, data_rownames)
  model_data_phylo <- model_data[idx, ]
  
  # Set row names to species names for phylolm compatibility
  rownames(model_data_phylo) <- model_data_phylo$species
  
  # Subset and order tree to match data
  tree_subset <- keep.tip(tree, common_species)
  
  # Ensure tree tip order matches data row order
  tree_subset <- keep.tip(tree_subset, rownames(model_data_phylo))
  
  # Check for problematic data that might cause model fitting issues
  if(any(is.na(model_data_phylo$x)) || any(is.na(model_data_phylo$y))) {
    cat("Warning: NA values detected in data for", element_name, "\n")
  }
  if(var(model_data_phylo$y, na.rm = TRUE) == 0) {
    cat("Warning: No variance in y variable for", element_name, "- models may fail\n")
  }
  if(length(unique(model_data_phylo$y)) < 3) {
    cat("Warning: Very few unique y values for", element_name, "- models may be unstable\n")
    cat("Unique y values:", unique(model_data_phylo$y), "\n")
  }
  
  # Additional diagnostics for model fitting issues
  cat("Summary statistics for", element_name, ":\n")
  cat("  Y variable (", element_name, ") - mean:", round(mean(model_data_phylo$y), 3), 
      "sd:", round(sd(model_data_phylo$y), 3), 
      "min:", round(min(model_data_phylo$y), 3), 
      "max:", round(max(model_data_phylo$y), 3), "\n")
  cat("  X variable (GS) - mean:", round(mean(model_data_phylo$x), 3), 
      "sd:", round(sd(model_data_phylo$x), 3), "\n")
  
  # Debug: Check data quality
  cat("Analyzing", element_name, "- N species:", length(common_species), "\n")
  cat("Data range: x =", round(range(model_data_phylo$x), 2), "y =", round(range(model_data_phylo$y), 2), "\n")
  
  # ==============================================================================
  # PHYLOGENETICALLY CORRECTED LOG-TRANSFORMED MODELS (approximating Gamma)
  # ==============================================================================
  
  # Transform data to approximate Gamma distribution behavior
  # Log transformation handles positive data and approximates log-link
  y_log <- log(model_data_phylo$y)
  model_data_phylo$y_log <- y_log
  
  # 1. Linear model on log scale: log(y) ~ x
  gamma_linear <- NULL
  cat("Fitting phylogenetic log-Linear for", element_name, "...\n")
  gamma_linear <- tryCatch({
    phylolm(y_log ~ x, 
            data = model_data_phylo,
            phy = tree_subset,
            model = "lambda")  # Pagel's lambda model
  }, error = function(e) {
    cat("Error fitting linear model:", e$message, "\n")
    NULL
  })
  if(!is.null(gamma_linear)) cat("Linear log-transformed model fitted successfully\n")
  
  # 2. Quadratic model on log scale: log(y) ~ x + x²
  gamma_quadratic <- NULL
  cat("Fitting phylogenetic log-Quadratic for", element_name, "...\n")
  gamma_quadratic <- tryCatch({
    phylolm(y_log ~ x + x2, 
            data = model_data_phylo,
            phy = tree_subset,
            model = "lambda")
  }, error = function(e) {
    cat("Error fitting quadratic model:", e$message, "\n")
    NULL
  })
  if(!is.null(gamma_quadratic)) cat("Quadratic log-transformed model fitted successfully\n")
  
  # 3. Cubic model on log scale: log(y) ~ x + x² + x³
  gamma_cubic <- NULL
  cat("Fitting phylogenetic log-Cubic for", element_name, "...\n")
  gamma_cubic <- tryCatch({
    phylolm(y_log ~ x + x2 + x3, 
            data = model_data_phylo,
            phy = tree_subset,
            model = "lambda")
  }, error = function(e) {
    cat("Error fitting cubic model:", e$message, "\n")
    NULL
  })
  if(!is.null(gamma_cubic)) cat("Cubic log-transformed model fitted successfully\n")
  
  # ==============================================================================
  # MODEL SELECTION AND R² CALCULATION FOR LOG-TRANSFORMED MODELS
  # ==============================================================================
  
  # Collect all successfully fitted models
  fitted_models <- list()
  model_names <- character()
  
  if(!is.null(gamma_linear)) {
    fitted_models[["Linear"]] <- gamma_linear
    model_names <- c(model_names, "Linear")
  }
  if(!is.null(gamma_quadratic)) {
    fitted_models[["Quadratic"]] <- gamma_quadratic  
    model_names <- c(model_names, "Quadratic")
  }
  if(!is.null(gamma_cubic)) {
    fitted_models[["Cubic"]] <- gamma_cubic  
    model_names <- c(model_names, "Cubic")
  }
  
  
  model_results <- data.frame(
    Model = c("Linear", "Quadratic", "Cubic"),
    Marginal_R2 = NA,
    Conditional_R2 = NA,
    AICc = NA,
    Delta_AICc = NA,
    AICc_Weight = NA,
    LogLik = NA,
    Lambda = NA,
    p_x = NA,
    p_x2 = NA,
    p_x3 = NA,
    p_global = NA,
    
    Fitted = c(!is.null(gamma_linear), !is.null(gamma_quadratic), !is.null(gamma_cubic))
  )
  
  
  # Calculate R² and model statistics for each fitted model
  for(i in 1:3) {
    model_name <- model_results$Model[i]
    if(!is.na(model_results$Fitted[i]) && model_results$Fitted[i]) {
      current_model <- fitted_models[[model_name]]
      
      # Calculate R² for log-transformed models
      r2_vals <- calculate_r2_phylolm(current_model)
      model_results$Marginal_R2[i] <- r2_vals$marginal
      model_results$Conditional_R2[i] <- r2_vals$conditional
      
      # Extract model statistics
      model_results$LogLik[i] <- current_model$logLik
      
      # Extract p-values
      pvals <- extract_pvalues(current_model)
      
      model_results$p_x[i]  <- pvals$p_x
      model_results$p_x2[i] <- pvals$p_x2
      model_results$p_x3[i] <- pvals$p_x3
      model_results$p_global[i] <- pvals$p_global
      
      # Calculate AICc manually for phylolm
      n <- length(current_model$y)
      k <- length(current_model$coefficients) + 1  # +1 for sigma
      aic <- -2 * current_model$logLik + 2 * k
      aicc <- aic + (2 * k * (k + 1)) / (n - k - 1)
      model_results$AICc[i] <- aicc
      
      # Extract Pagel's lambda
      if(!is.null(current_model$optpar)) {
        model_results$Lambda[i] <- current_model$optpar  # lambda in phylolm
      } else {
        model_results$Lambda[i] <- 0  # Default if not available
      }
    }
  }
  
  # Manual AICc-based model selection (more reliable than MuMIn for phylolm)
  if(length(fitted_models) > 0) {
    # Calculate AICc weights manually
    aicc_values <- model_results$AICc[model_results$Fitted]
    if(any(!is.na(aicc_values))) {
      min_aicc <- min(aicc_values, na.rm = TRUE)
      delta_aicc <- aicc_values - min_aicc
      weights_aicc <- exp(-0.5 * delta_aicc)
      weights_aicc <- weights_aicc / sum(weights_aicc, na.rm = TRUE)
      
      # Fill in values
      valid_idx <- which(model_results$Fitted & !is.na(model_results$AICc))
      model_results$Delta_AICc[valid_idx] <- delta_aicc
      model_results$AICc_Weight[valid_idx] <- weights_aicc
    }
  } else {
    cat("Warning: No models fitted successfully for", element_name, "\n")
  }
  
  # Select best model based on AICc
  valid_models <- which(model_results$Fitted & !is.na(model_results$AICc))
  
  if(length(valid_models) > 0) {
    best_idx <- valid_models[which.min(model_results$AICc[valid_models])]
    best_model <- fitted_models[[model_results$Model[best_idx]]]
    best_type <- model_results$Model[best_idx]
    best_marginal_r2 <- model_results$Marginal_R2[best_idx]
    best_conditional_r2 <- model_results$Conditional_R2[best_idx]
    best_aicc <- model_results$AICc[best_idx]
    best_weight <- model_results$AICc_Weight[best_idx]
    best_lambda <- model_results$Lambda[best_idx]
  } else {
    best_model <- NULL
    best_type <- "No_Valid_Model"
    best_marginal_r2 <- NA
    best_conditional_r2 <- NA
    best_aicc <- NA
    best_weight <- NA
    best_lambda <- NA
  }
  
  # Debug: Report model comparison results
  cat("Model comparison results using MuMIn:\n")
  for(i in 1:3) {  # Changed from 1:2 to 1:3
    status <- ifelse(!is.na(model_results$Fitted[i]) && model_results$Fitted[i], "fitted", "failed")
    cat(sprintf("  %s: %s", model_results$Model[i], status))
    if(!is.na(model_results$Fitted[i]) && model_results$Fitted[i]) {
      cat(sprintf(" - Marginal R²=%.3f, Conditional R²=%.3f, AICc=%.1f, Weight=%.3f, λ=%.3f", 
                  model_results$Marginal_R2[i], model_results$Conditional_R2[i], 
                  model_results$AICc[i], model_results$AICc_Weight[i], model_results$Lambda[i]))
    }
    cat("\n")
  }
  cat(sprintf("Best model: %s (AICc=%.1f, Weight=%.3f, λ=%.3f)\n\n", best_type, best_aicc, best_weight, best_lambda))
  
  # Create comprehensive statistics row with MuMIn results
  
  stats_row <- data.frame(
    Element = element_name,
    Best_Model = best_type,
    
    # BEST MODEL metrics
    Best_Marginal_R2 = round(best_marginal_r2, 4),
    Best_AICc = round(best_aicc, 2),
    Best_Weight = round(best_weight, 4),
    Best_Lambda = round(best_lambda, 4),
    
    # BEST MODEL p-values
    Best_p_value_x = round(model_results$p_x[best_idx], 5),
    Best_p_global = round(model_results$p_global[best_idx], 5),
    
    # Linear model
    Linear_R2 = round(model_results$Marginal_R2[1], 4),
    Linear_AICc = round(model_results$AICc[1], 2),
    Linear_p = round(model_results$p_x[1], 5),
    Linear_p_global = round(model_results$p_global[1], 5),
    
    # Quadratic model
    Quadratic_R2 = round(model_results$Marginal_R2[2], 4),
    Quadratic_AICc = round(model_results$AICc[2], 2),
    Quadratic_p = round(model_results$p_x[2], 5),
    Quadratic_p2 = round(model_results$p_x2[2], 5),
    Quadratic_p_global = round(model_results$p_global[2], 5),
    
    # Cubic model
    Cubic_R2 = round(model_results$Marginal_R2[3], 4),
    Cubic_AICc = round(model_results$AICc[3], 2),
    Cubic_p = round(model_results$p_x[3], 5),
    Cubic_p2 = round(model_results$p_x2[3], 5),
    Cubic_p3 = round(model_results$p_x3[3], 5),
    Cubic_p_global = round(model_results$p_global[3], 5),
    
    N_Species = length(common_species)
  )
  
  
  return(list(
    model = best_model,  # Best model
    type = best_type,
    stats = stats_row,
    marginal_r2 = best_marginal_r2,    # Pseudo-R² for Gamma models
    conditional_r2 = best_conditional_r2, # Same as marginal for phyloglm
    aicc = best_aicc,
    weight = best_weight,
    lambda = best_lambda,
    
    # Store all models for plotting
    gamma_linear = gamma_linear,
    gamma_quadratic = gamma_quadratic,
    gamma_cubic = gamma_cubic,
    
    model_data_phylo = model_data_phylo
  ))
}

# Analyze all genomic elements
elements_data <- list(
  "Ty3_Gypsy" = data$Ty3.gypsy,
  "Ty1_Copia" = data$Ty1.copia,
  "Satellite" = data$Satellite,
  "Single_Copy" = data$Single,
  "DNA_Transposons" = data$DNA.transp.,
  "Unclassified" = data$Unclass
)

# Create comprehensive statistics table
all_stats <- data.frame()
best_models <- list()

for(element_name in names(elements_data)) {
  result <- compare_models_gamma(data$GS, elements_data[[element_name]], element_name, tree, rownames(data))
  best_models[[element_name]] <- result
  all_stats <- rbind(all_stats, result$stats)
}

# Save statistics table to CSV
write.csv(all_stats, "genome_size_regression_statistics_gamma.csv", row.names = FALSE)

# Print comprehensive summary with Gamma regression model selection
cat("Phylogenetically-Corrected Gamma Regression Model Comparison (Linear vs Quadratic vs Cubic):\n")
cat("================================================================================================\n")

# Sort results by best AICc (lower is better)
all_stats$AICc_rank <- rank(all_stats$Best_AICc, na.last = TRUE)
sorted_stats <- all_stats[order(all_stats$Best_AICc), ]

cat("Elements ranked by best model AICc (lower AICc = better fit):\n")
for(i in seq_len(nrow(sorted_stats))) {
  cat(sprintf("%d. %s: %s model (AICc=%.1f, Weight=%.3f, Marginal R²=%.3f, λ=%.3f)\n", 
              i, sorted_stats$Element[i], sorted_stats$Best_Model[i],
              sorted_stats$Best_AICc[i], sorted_stats$Best_Weight[i],
              sorted_stats$Best_Marginal_R2[i], sorted_stats$Best_Lambda[i]))
}

cat("\n--- Detailed Model Comparison ---\n")
cat("Note: AICc = Akaike Information Criterion corrected for small samples (lower = better fit)\n")
cat("      Weight = AICc weight (probability that model is the best among candidates)\n")
cat("      Marginal R² = variance explained by genome size (fixed effects only)\n")
cat("      Conditional R² = variance explained by genome size + phylogeny\n")
cat("      λ = Pagel's lambda (phylogenetic signal: 0=no signal, 1=strong Brownian motion)\n\n")

for(i in seq_len(nrow(sorted_stats))) {
  element <- sorted_stats$Element[i]
  cat(sprintf("%s (Overall Rank #%d):\n", element, i))
  
  # Show all model results with MuMIn metrics
  cat(sprintf("  Linear:      Marginal R²=%.3f, AICc=%.1f, Weight=%.3f, λ=%.3f\n", 
              sorted_stats$Linear_Marginal_R2[i], sorted_stats$Linear_AICc[i], 
              sorted_stats$Linear_Weight[i], sorted_stats$Linear_Lambda[i]))
  cat(sprintf("  Quadratic:   Marginal R²=%.3f, AICc=%.1f, Weight=%.3f, λ=%.3f\n", 
              sorted_stats$Quadratic_Marginal_R2[i], sorted_stats$Quadratic_AICc[i],
              sorted_stats$Quadratic_Weight[i], sorted_stats$Quadratic_Lambda[i]))
  cat(sprintf("  Cubic:       Marginal R²=%.3f, AICc=%.1f, Weight=%.3f, λ=%.3f\n", 
              sorted_stats$Cubic_Marginal_R2[i], sorted_stats$Cubic_AICc[i],
              sorted_stats$Cubic_Weight[i], sorted_stats$Cubic_Lambda[i]))
  
  cat(sprintf("  → Best: %s (AICc=%.1f, Weight=%.3f, Marginal R²=%.3f, λ=%.3f)\n", 
              sorted_stats$Best_Model[i], sorted_stats$Best_AICc[i], 
              sorted_stats$Best_Weight[i], sorted_stats$Best_Marginal_R2[i], sorted_stats$Best_Lambda[i]))
  
  # Interpretation based on marginal R² (genome size effect)
  r2_val <- sorted_stats$Best_Marginal_R2[i]
  if(is.na(r2_val)) {
    interpretation <- "Model fitting failed - no valid relationship"
  } else if(r2_val >= 0.5) {
    interpretation <- "Strong relationship"
  } else if(r2_val >= 0.3) {
    interpretation <- "Moderate relationship"
  } else if(r2_val >= 0.1) {
    interpretation <- "Weak relationship"
  } else {
    interpretation <- "Very weak relationship"
  }
  cat(sprintf("  Interpretation: %s with genome size\n", interpretation))
  
  # Interpretation of lambda
  lambda_val <- sorted_stats$Best_Lambda[i]
  if(is.na(lambda_val)) {
    cat(sprintf("  Phylogeny: Model fitting failed - no phylogenetic signal estimated\n"))
  } else {
    if(lambda_val >= 0.8) {
      phylo_interp <- "Strong phylogenetic signal"
    } else if(lambda_val >= 0.5) {
      phylo_interp <- "Moderate phylogenetic signal"
    } else if(lambda_val >= 0.2) {
      phylo_interp <- "Weak phylogenetic signal"
    } else {
      phylo_interp <- "Little phylogenetic signal"
    }
    cat(sprintf("  Phylogeny: %s (λ=%.3f)\n", phylo_interp, lambda_val))
  }
  cat("\n")
}

cat("\n--- Model Type Summary ---\n")
model_wins <- table(sorted_stats$Best_Model)
for(model_type in names(model_wins)) {
  cat(sprintf("%s models: %d elements\n", model_type, model_wins[model_type]))
}

cat("Full statistics saved to: genome_size_regression_statistics_gamma.csv\n\n")

# ==============================================================================
# REGRESSION PLOTS: Genome Size vs Genomic Elements (Gamma models)
# ==============================================================================

# Create a new plot layout for regression analysis
par(mfrow=c(2,3), mar=c(4,4,3,2), oma=c(2,2,2,2))

# Define colors for different element types (matching your beautiful palette)
regression_colors <- c(
  "Ty3_Gypsy" = "#9B59B6",
  "Ty1_Copia" = "#6A5ACD", 
  "Satellite" = "#8E44AD",
  "Single_Copy" = "#301934",
  "DNA_Transposons" = "#7B68EE",
  "Unclassified" = "#483D8B"
)

# Function to add best-fit curve with parametric bootstrap 95% confidence intervals
add_model_curve_nlme <- function(x, y, model, model_type, color, result) {
  # Safety check
  if(is.null(model)) {
    cat("Warning: Model is NULL for", model_type, "\n")
    return()
  }
  
  # Use original x values for prediction
  x_seq <- seq(min(x), max(x), length.out = 100)
  
  # Get the appropriate model (these are now phylolm models with log-transformed y)
  current_model <- NULL
  if(model_type == "Linear" && !is.null(result$gamma_linear)) {
    current_model <- result$gamma_linear
    cat("Using Linear model for plotting\n")
  } else if(model_type == "Quadratic" && !is.null(result$gamma_quadratic)) {
    current_model <- result$gamma_quadratic
    cat("Using Quadratic model for plotting\n")
  } else if(model_type == "Cubic" && !is.null(result$gamma_cubic)) {
    current_model <- result$gamma_cubic
    cat("Using Cubic model for plotting\n")
  } else {
    cat("Warning: No valid model found for", model_type, "\n")
    return()
  }
  
  # Make predictions on log scale first
  coefs <- coef(current_model)
  if(model_type == "Linear") {
    y_pred <- coefs[1] + coefs[2] * x_seq
  } else if(model_type == "Quadratic") {
    y_pred <- coefs[1] + coefs[2] * x_seq + coefs[3] * x_seq^2
  } else if(model_type == "Cubic") {
    y_pred <- coefs[1] + coefs[2] * x_seq + coefs[3] * x_seq^2 + coefs[4] * x_seq^3
  } else {
    return()
  }
  
  # PARAMETRIC BOOTSTRAP for 95% confidence intervals
  cat("Calculating bootstrap confidence intervals for", model_type, "model...")
  
  # Extract coefficient estimates and their variance-covariance matrix
  # For phylolm models
  coefs <- coef(current_model)
  vcov_matrix <- vcov(current_model)
  
  # Number of bootstrap samples
  n_boot <- 500  # Reduced for faster computation with phylolm
  
  # Generate bootstrap coefficient samples from multivariate normal distribution
  boot_coefs <- MASS::mvrnorm(n_boot, coefs, vcov_matrix)
  
  # Calculate predictions for each bootstrap sample (on log scale)
  boot_preds <- matrix(NA, nrow = n_boot, ncol = length(x_seq))
  
  for(i in 1:n_boot) {
    if(model_type == "Linear") {
      boot_preds[i, ] <- boot_coefs[i, 1] + boot_coefs[i, 2] * x_seq
    } else if(model_type == "Quadratic") {
      boot_preds[i, ] <- boot_coefs[i, 1] + boot_coefs[i, 2] * x_seq + boot_coefs[i, 3] * x_seq^2
    } else if(model_type == "Cubic") {
      boot_preds[i, ] <- boot_coefs[i, 1] + boot_coefs[i, 2] * x_seq + boot_coefs[i, 3] * x_seq^2 + boot_coefs[i, 4] * x_seq^3
    }
  }
  
  # Back-transform from log scale to original scale
  boot_preds_orig <- exp(boot_preds)
  y_pred_orig <- exp(y_pred)  # Also back-transform main prediction
  
  # Calculate 95% confidence intervals from bootstrap distribution (original scale)
  y_lower <- apply(boot_preds_orig, 2, quantile, 0.025, na.rm = TRUE)
  y_upper <- apply(boot_preds_orig, 2, quantile, 0.975, na.rm = TRUE)
  
  cat(" Done!\n")
  
  # Plot confidence interval band (on original scale)
  if(length(y_lower) == length(x_seq) && length(y_upper) == length(x_seq)) {
    # Create polygon for confidence band
    polygon(c(x_seq, rev(x_seq)), c(y_lower, rev(y_upper)), 
            col = adjustcolor("lightblue", alpha.f = 0.2), border = NA)
  }
  
  # Plot main curve (on original scale)
  if(length(y_pred_orig) == length(x_seq)) {
    lines(x_seq, y_pred_orig, col = color, lwd = 3)
  }
}

# Plot labels mapping
plot_labels <- c(
  "Ty3_Gypsy" = "Ty3/Gypsy (%)",
  "Ty1_Copia" = "Ty1/Copia (%)",
  "Satellite" = "Satellite (%)",
  "Single_Copy" = "Single Copy (%)",
  "DNA_Transposons" = "DNA Transposons (%)",
  "Unclassified" = "Unclassified (%)"
)

# Generate plots with best-fitting nlme models
for(element_name in names(elements_data)) {
  y_data <- elements_data[[element_name]]
  model_result <- best_models[[element_name]]
  
  # Create scatter plot with raw GS on x-axis
  plot(data$GS, y_data,
       xlab="Genome Size (Gb/1C)", ylab=plot_labels[element_name],
       col=regression_colors[element_name], pch=16, cex=1.2,
       cex.lab=1.2, cex.axis=1.1)
  
  # Add best-fit curve with confidence intervals (only if model fitted successfully)
  if(!is.null(model_result$model) && model_result$type != "No_Valid_Model") {
    add_model_curve_nlme(data$GS, y_data, model_result$model, model_result$type, "black", model_result)
  }
  
  # Add model info text with nlme results
  if(!is.null(model_result$model) && model_result$type != "No_Valid_Model") {
    model_text <- paste0(model_result$type, " nlme\nMarginal R² = ", round(model_result$marginal_r2, 3),
                        "\nWeight = ", round(model_result$weight, 3),
                        "\nλ = ", round(model_result$lambda, 3))
  } else {
    model_text <- "No valid model\nfitted"
  }
  
  text(min(data$GS) + 0.2*(max(data$GS)-min(data$GS)), 
       max(y_data) - 0.1*(max(y_data)-min(y_data)), 
       model_text, cex=1.0, font=1)
  
  # Add confidence interval explanation (only on first plot)
  if(element_name == names(elements_data)[1]) {
    legend("bottomright", legend = c("Best fit", "95% Confidence Interval"), 
           lty = c(1, 1), col = c("black", adjustcolor("lightblue", alpha.f = 0.3)), 
           lwd = c(3, 10), cex = 0.9, bty = "n")
  }
}
