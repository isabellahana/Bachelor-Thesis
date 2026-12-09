
#############################################
# Data loading and checks
#############################################
#packages
library(bgms)
library(easybgm)
library(dplyr)
library(tidyr)
library(tidyverse)
library(psych)
library(ggplot2)
library(pheatmap)
library(ggrepel)
#load the Dataset
data <- readRDS("decoy_data_2.RDS")                    #CORRECT FILENAME
#data <- readRDS(choose.files())
#check:
items <- data %>%
  select(R1:R5, A1:A2, N1:N5, DA1:DA3, AA1:AA2) #select items
str(items) #check structure
summary(items) #check structure
describe(items) #item-level descriptives
colSums(is.na(items)) #confirm no missing data

lapply(items, function(x) sort(unique(x)))
all(unlist(items) %in% 1:5)

#nr of possible edges
n_symptoms <- ncol(items)
n_possible_edges  <- n_symptoms * (n_symptoms - 1) / 2

#############################################
# Fit SBM model 
#############################################

fit_sbm <- easybgm( 
  data = items, 
  type = "ordinal", 
  package = "bgms", 
  edge_prior = sbm_prior( 
    alpha = 3, 
    beta = 1, 
    alpha_between = 1, 
    beta_between = 3,                                       
    dirichlet_alpha = 1, 
    lambda = 2 
  ), 
  iter = 25000, 
  warmup= 5000, 
  seed = 1,
  update_method = "adaptive-metropolis"
)
#############################################
# Check Model (w. BGM package) 
#############################################
## check convergence: 

check_convergence <- function(fit) {     #function checking parameter and allocation convergence
  bgms_fit <- fit$packagefit #bgms model object
  rhat <- extract_rhat(bgms_fit) #r values for each parameter class
  max_rhat <- sapply(rhat, max, na.rm = TRUE) # max r for each parameter class
  allocation_diagnostics <- summary(bgms_fit)$allocations #symptom allocation diagnostics
  max_allocation_rhat <- max(         #max r across symptom allocations
    allocation_diagnostics$Rhat,
    na.rm = TRUE
  )
  results <- list(parameter_rhat = max_rhat, allocation_rhat = max_allocation_rhat)
  return(results)
}
check_convergence(fit_sbm) #ensure that both parameter and allocation rhat<1.01

saveRDS(fit_sbm, "fit_sbm_primary.rds")        #to save model                                           
#############################################
# Network + General Summary 
#############################################
#plot network
plot_network(fit_sbm, evidence_thresh_strong = 10, dashed=TRUE, legend = F) 
#model summary
model_summary <- summary(fit_sbm)

#Proportion of edges with evidence for absence/presence
n_absence <- model_summary$n_exclu_edges + model_summary$n_weakexclu_edges
n_presence <- model_summary$n_inclu_edges + model_summary$n_weakinclu_edges 
proportion_evidence_exclusion <- n_absence / n_possible_edges 
proportion_evidence_inclusion  <- n_presence / n_possible_edges

#plot edge evidence split
par(mfrow = c(1,2))
plot_edgeevidence(fit_sbm,  evidence_thresh_strong = 10, evidence_thresh_weak = 3, split = T, legend =F)
#############################################
# H1: Posterior Distribution of # of Clusters   
#############################################

#Clustering Output
## overview
model_summary
##SBM output 
fit_sbm$sbm
##posterior distribution of number of blocks (K) 
posterior_B <- fit_sbm$sbm$posterior_num_blocks #posterior dist. of available blocks

# cluster probability ---------------------------------clusters(T) 
source("T_functions.R")              #see separate file
posterior_T <- occupied_cluster_summary(fit_sbm) 
posterior_T$table      # prior and posterior probability of each count
posterior_T$bf_clustering       # BF for more than one cluster vs one/none (new, T)
posterior_T$bf_clustering_old   # the same BF computed on K (old)

#visualise T
ggplot(posterior_T$table,
       aes(x = clusters, y = posterior)) +
  geom_col(fill = "grey40", width = 0.8) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    title = "Posterior Distribution of Occupied Symptom Clusters",
    x = "Number of occupied clusters (T)",
    y = "Posterior probability"
  ) +
  theme_minimal()

#-------------------------------------------------------

#Visualise posterior blocks
posterior_B_df <- as.data.frame(posterior_B)  #Blocks K
posterior_B_df$Clusters <- as.numeric(rownames(posterior_B_df))
names(posterior_B_df) <- c("Posterior Prob.","No. of Clusters (K)")
#plot
ggplot(posterior_B_df,
       aes(x = `No. of Clusters (K)`,
           y = `Posterior Prob.`)) +
  geom_col() +
  scale_x_continuous(breaks = 1:17) +
  labs(
    title = "Posterior Distribution of the Number of Blocks",
    x = "Number of available blocks (K)",
    y = "Posterior probability"
  ) +
  theme_minimal()
#############################################
# H1: Evidence for Clustering: Clustering Bayes factor
#############################################
#Bayes Factor for Blocks (K)
BF_clustering <- clusterBayesfactor(fit_sbm, type = "complement") #first clustering BF, comparing H1: B>1 to H0: B=1

##BF: evidence for Blocks (K)
cat("Bayes factor (BF10) in favor of H1:\n")
BF_clustering
##Inverse BF: evidence for no clustering¨
cat("Bayes factor in favor of H0:\n")
1 / BF_clustering

##BF: Evidence for Clusters (T)
t_summary <- occupied_cluster_summary(fit_sbm)  
t_summary$bf_clustering
1/t_summary$bf_clustering
#############################################
# H1: Bayes factor different # of cluster (T, then K) 
#############################################

#Comparison Bayes Factor for # of Clusters (T) -----------------------------------------
tBF_3vs1 <- bf_num_clusters(posterior_T, 3, 1)
tBF_3vs2 <- bf_num_clusters(posterior_T, 3, 2)  
tBF_3vs4 <-bf_num_clusters(posterior_T, 3, 4)  
tBF_3vs5 <-bf_num_clusters(posterior_T, 3, 5)  
#----------------------------------------------------------------------
## Bayes factor for Blocks (K) 
BF_3vs1 <- clusterBayesfactor(fit_sbm, type = "point", b1 = 3, b2 = 1) #B=3 vs B=1 clusters (k)
BF_3vs2 <- clusterBayesfactor(fit_sbm, type = "point", b1 = 3, b2 = 2) #B=3 vs B=2 clusters (k)
BF_3vs4 <- clusterBayesfactor(fit_sbm, type = "point", b1 = 3, b2 = 4) #B=3 vs B=4 clusters (k)
BF_3vs5 <- clusterBayesfactor(fit_sbm, type = "point", b1 = 3, b2 = 5) #B=3 vs B=5 clusters (k)
##BF Table
H1_BFs <- data.frame(
  Comparison = c("3 vs 1","3 vs 2","3 vs 4","3 vs 5"),
  BF_Blocks = c(BF_3vs1, BF_3vs2, BF_3vs4, BF_3vs5)
)
H1_BFs <- data.frame(
  Comparison = c("3 vs 1","3 vs 2","3 vs 4","3 vs 5"),
  BF_Blocks = c(BF_3vs1, BF_3vs2, BF_3vs4, BF_3vs5),
  BF_Clusters = c(tBF_3vs1,tBF_3vs2,tBF_3vs4,tBF_3vs5)
)
#############################################
# H2: Symptom-cluster allocations
#############################################
## H2: Mean and Mode posterior allocation
#posterior allocation means
alloc_mean <- fit_sbm$sbm$posterior_mean_allocations
#posterior allocation mode
alloc_mode <- fit_sbm$sbm$posterior_mode_allocations
#table of posterior allocations
symptom_allocations <- data.frame(Symptom = colnames(items),
                                  Posterior_Mean = alloc_mean,
                                  Posterior_Mode = alloc_mode)

## H2: Posterior co-clustering matrix 
coclustering <- fit_sbm$sbm$posterior_mean_coclustering_matrix
round(coclustering, 3)
##check the matrix
dim(coclustering) #dimensions 17::17
rownames(coclustering)#names   symptoms
colnames(coclustering)#names
isTRUE(all.equal(coclustering, t(coclustering))) #symmetry
coclustering_df <- as.data.frame(as.table(coclustering)) #long format
colnames(coclustering_df) <- c("Symptom1", "Symptom2", "Probability")
# Plot co-cluster heatmap
coclustering_heatmap <- ggplot(coclustering_df,
       aes(x = Symptom1,
           y = Symptom2,
           fill = Probability)) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    limits = c(0, 1)
  ) +
  coord_equal() +
  labs(
    title = "Posterior Co-clustering Probabilities",
    x = "PTSD symptom",
    y = "PTSD symptom",
    fill = "P(same cluster)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

#smilar plot but using pheatmap
pheatmap(fit_sbm$sbm$posterior_mean_coclustering_matrix, 
         cluster_rows = FALSE, 
         cluster_cols = FALSE,
         color = colorRampPalette(c("#B8860B", "#009E73"))(100))

#############################################
#H3: Symptom-specific posterior co-clustering
#############################################
#H3a: DA1:DA3 grouping
##primary: co-clustering matrix
coclustering_heatmap
## secondary: 
#symptom groups
DA <- c("DA1", "DA2", "DA3")             #preliminary groupings 
AA <- c("AA1", "AA2")                      #preliminary groupings 
NDA_other <- c("N2", "N3", "N4", "N5")        #preliminary groupings 
#function for co-clust. prob between groups
mean_coclustering <- function(matrix, group1, group2) {
  mean(matrix[group1, group2, drop= FALSE])
}
#function for co-clust. prob within group
mean_within_coclustering <- function(matrix, group) {
  if (length(group) < 2) return(NA_real_)
  mean(matrix[group, group][upper.tri(matrix[group, group])]) #only upper triangle
}
#probability calculations and table
DA_results <- data.frame(
  Comparison = c(
    "Within DA group",
    "Within AA group",
    "DA with AA",
    "DA with remaining N-DA symptoms"
  ),
  Mean_co_clustering = c(
    mean_within_coclustering(coclustering, DA),
    mean_within_coclustering(coclustering, AA),
    mean_coclustering(coclustering, DA, AA),
    mean_coclustering(coclustering, DA, NDA_other)
  )
)
DA_results
#H3b: N1 co-clust. prob. with different groups
##primary: coclustering heatmap
coclustering_heatmap
##secondary: 
#groups    // manually assign based on assortment PV
avoidance_amnesia <- c("A1", "A2")
reexperiencing_arousal <- c("R1","R2", "R3", "R4", "R5","AA1","AA2")
numbing_dysphoric <- c("N2", "N3", "N4","N5","DA1", "DA2", "DA3")
#avg. co-clustering of N1 for each group
N1_results <- data.frame(
  Comparison = c(
    "N1 with avoidance",
    "N1 with re-experiencing/anxious arousal",
    "N1 with numbing/dysphoric arousal"
  ),
  Mean_co_clustering = c(
    mean(coclustering["N1", avoidance_amnesia]),
    mean(coclustering["N1", reexperiencing_arousal]),
    mean(coclustering["N1", numbing_dysphoric])
  )
)
#############################################
# H4: Theoretical Uncertainty via Entropy 
#############################################
alloc_raw <- fit_sbm$packagefit$raw_samples$allocations #per chain
lapply(alloc_raw, dim)  #if 25000 :: 17, remove warmup:
#A: Prep
## removing warmup
warmup<- 5000
warmup_included <- TRUE  # Change if warmup is already excluded
# Remove warm up iterations from each chain
if (warmup_included) {
  alloc_processed <- lapply(alloc_raw, function(x) {
    x[(warmup + 1):nrow(x), , drop = FALSE]
  })
} 
lapply(alloc_processed, dim) #should be 20000 :: 17
##
#combine all chains into one matrix
alloc_draws <- do.call(rbind, alloc_processed) 
dim(alloc_draws) #should be 80000 :: 17 
n_symptoms <- ncol(alloc_draws)
symptom_names <- colnames(items)
# Create an empty matrix
C <- matrix(NA_real_,nrow = n_symptoms, ncol = n_symptoms)
#rows and columns = symptom names
rownames(C) <- colnames(items)
colnames(C) <- colnames(items)

#B: pairwise co-clustering probabilities
for (i in 1:n_symptoms) {
  for (j in 1:n_symptoms) {
    C[i, j] <- mean(alloc_draws[, i] == alloc_draws[, j])
  }
}
round(C, 3)

# C: calculate pairwise Shannon entropy
# binary entropy

binary_entropy <- function(p) {
  result <- numeric(length(p))
  valid <- p > 0 & p < 1
  result[valid] <- -(
    p[valid] * log(p[valid]) +
      (1 - p[valid]) * log(1 - p[valid])
  )
  result
}
# normalised pairwise entropy
pairwise_entropy <- matrix(
  binary_entropy(C) / log(2),
  nrow = nrow(C),
  ncol = ncol(C),
  dimnames = dimnames(C)
)
# remove diagonal
diag(pairwise_entropy) <- NA
round(pairwise_entropy, 3)

#sd in pairwise entropy
symptom_uncertainty_sd <- apply(
  pairwise_entropy,
  1,
  sd,
  na.rm = TRUE
)


# D: calculate one uncertainty score per symptom
rownames(pairwise_entropy) <- colnames(items)
colnames(pairwise_entropy) <- colnames(items)
#Recalculate symptom-level uncertainty
symptom_uncertainty <- rowMeans(pairwise_entropy,na.rm = TRUE)
#results table
entropy_results <- data.frame(symptom = symptom_names,
                              pairwise_uncertainty = as.numeric(symptom_uncertainty)
)
# sorted by uncertainty 
entropy_results <- entropy_results[ 
  order(-entropy_results$pairwise_uncertainty), 
]
# D: visualise entropies 
 
# Convert entropy matrix into long format
entropy_long <- as.data.frame(as.table(pairwise_entropy))
colnames(entropy_long) <- c(
  "symptom_1",
  "symptom_2",
  "entropy"
)
# 1: Plot heatmap: which specific pairs of symptoms have uncertain community relationships.
ggplot(
  entropy_long,
  aes(x = symptom_2, y = symptom_1, fill = entropy)
) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    name = "Normalised\nentropy",
    limits = c(0, 1),
    na.value = "grey90"
  ) +
  coord_fixed() +
  labs(
    title = "Pairwise uncertainty in symptom community relationships",
    x = "Symptom",
    y = "Symptom"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )
#2: Distribution of pairwise entropy for each symptom
#shows how uncertainty varies across the 16 relationships associated with each symptom.
# Remove diagonal entries 
pairwise_long <- entropy_long[
  !is.na(entropy_long$entropy),
]
# Rename the columns 
colnames(pairwise_long) <- c("symptom","other_symptom","entropy")
# plot +  symptoms ordered by their mean pairwise entropy
ggplot(
  pairwise_long,
  aes(
    x = reorder(symptom, entropy, FUN = mean),
    y = entropy
  )
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Distribution of pairwise uncertainty by symptom",
    x = "Symptom",
    y = "Normalised pairwise entropy"
  ) +
  theme_minimal()

##Each point = one relationshibetween the symptom and another symptom. 
#this summarises the distribution of those 16 values.
##
# E: analysis at symptom-specfic level
##

# Select a symptom
selected_symptom <- "N1"                                     ##variable
# extract pairwise entropy values
selected_results <- data.frame(other_symptom = colnames(pairwise_entropy),
  entropy = pairwise_entropy[selected_symptom, ]
)
# no self-comparison
selected_results <- selected_results[!is.na(selected_results$entropy),]
# Plot
ggplot(
  selected_results,
  aes(
    x = reorder(other_symptom, entropy),
    y = entropy
  )
) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = paste("Pairwise uncertainty for", selected_symptom),
    x = "Other symptom",
    y = "Normalised pairwise entropy"
  ) +
  theme_minimal()

# F: Compare with theoretical entropy 
#coding scheme
symptom_coding <- data.frame(
  symptom = c(
    paste0("R", 1:5),
    paste0("A", 1:2),
    paste0("N", 1:5),
    paste0("DA", 1:3),
    paste0("AA", 1:2)
  ),
  DSM_IV = c(
    rep("Re-experiencing", 5),
    rep("Avoidance/Numbing", 7),
    rep("Hyperarousal", 5)
  ),
  King = c(
    rep("Re-experiencing", 5),
    rep("Avoidance", 2),
    rep("Emotional Numbing", 5),
    rep("Hyperarousal", 5)
  ),
  Simms = c(
    rep("Re-experiencing", 5),
    rep("Avoidance", 2),
    rep("Dysphoria", 8),
    rep("Hyperarousal", 2)
  ),
  Elhai = c(
    rep("Re-experiencing", 5),
    rep("Avoidance", 2),
    rep("Emotional Numbing", 5),
    rep("Dysphoric Arousal", 3),
    rep("Anxious Arousal", 2)
  )
)

# function to calculate Shannon entropy
shannon_entropy <- function(x) {
  p <- prop.table(table(x))
  -sum(p * log(p))
}
# entropy across the four frameworks
theoretical_entropy <- apply(
  symptom_coding[, c("DSM_IV", "King", "Simms", "Elhai")],
  1,
  shannon_entropy
)
# Normalise 
symptom_coding$theoretical_entropy <- theoretical_entropy / log(4)
# results
symptom_coding[
  order(-symptom_coding$theoretical_entropy),]
plot(symptom_coding$theoretical_entropy, ylab="Entropy", xlab="Symptom")
# Example structure 
theory_entropy <- data.frame(symptom = symptom_coding$symptom,theoretical_entropy = symptom_coding$theoretical_entropy)

#visualise theoretical 
library(ggplot2)
ggplot(
  symptom_coding,
  aes(
    x = reorder(symptom, theoretical_entropy),
    y = theoretical_entropy
  )
) +
  geom_col() +
  geom_text(
    aes(label = round(theoretical_entropy, 2)),
    hjust = -0.2
  ) +
  coord_flip() +
  scale_y_continuous(
    limits = c(0, 1.08),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    title = "Theoretical disagreement in PTSD symptom classification",
    x = "PTSD symptom",
    y = "Normalised Shannon entropy"
  ) +
  theme_minimal()

#merge with empirical
entropy_comparison <- merge(
  theory_entropy,
  entropy_results,
  by = "symptom"
)

# Spearman correlation ceof.
cor.test(
  entropy_comparison$theoretical_entropy,
  entropy_comparison$pairwise_uncertainty,
  method = "spearman",
  exact = FALSE
)

#visualise: theoretical x pairwise
plot(
  entropy_comparison$theoretical_entropy,
  entropy_comparison$pairwise_uncertainty,
  xlab = "Theoretical entropy",
  ylab = "Posterior pairwise uncertainty",
  main = "Theoretical disagreement and posterior uncertainty",
  pch = 19
)
text(
  entropy_comparison$theoretical_entropy,
  entropy_comparison$pairwise_uncertainty,
  labels = entropy_comparison$symptom,
  pos = 3
)
abline(
  lm(pairwise_uncertainty ~ theoretical_entropy,
     data = entropy_comparison),
  lty = 2
)

#visualisation 1
entropy_comparison <- entropy_comparison %>%
  mutate(
    symptom = reorder(symptom, theoretical_entropy)
  )

entropy_long <- entropy_comparison %>%
  pivot_longer(
    cols = c(theoretical_entropy, pairwise_uncertainty),
    names_to = "Type",
    values_to = "Entropy"
  ) %>%
  mutate(
    Type = recode(
      Type,
      theoretical_entropy = "Theoretical",
      pairwise_uncertainty = "Posterior"
    )
  )

ggplot(
  entropy_long,
  aes(
    x = Entropy,
    y = symptom,
    colour = Type
  )
) +
  geom_line(
    aes(group = symptom),
    colour = "grey75",
    linewidth = 0.6
  ) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      "Theoretical" = "#527C91",
      "Posterior" = "#C17C54"
    )
  ) +
  labs(
    title = "Theoretical and Posterior Uncertainty by Symptom",
    x = "Normalised entropy",
    y = NULL,
    colour = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

#visualisation 2

x_mid <- median(entropy_comparison$theoretical_entropy)
y_mid <- median(entropy_comparison$pairwise_uncertainty)

ggplot(
  entropy_comparison,
  aes(theoretical_entropy, pairwise_uncertainty)
) +
  geom_vline(xintercept = x_mid, linetype = "dashed",
             colour = "grey60") +
  geom_hline(yintercept = y_mid, linetype = "dashed",
             colour = "grey60") +
  geom_point(size = 3, colour = "#31566B") +
  geom_text_repel(aes(label = symptom), size = 3) +
  annotate("text", x = Inf, y = Inf,
           label = "High theoretical\nHigh posterior",
           hjust = 1.1, vjust = 1.3, size = 3) +
  annotate("text", x = 0.05, y = Inf,
           label = "Low theoretical\nHigh posterior",
           hjust = -0.1, vjust = 1.3, size = 3) +
  annotate("text", x = Inf, y = -Inf,
           label = "High theoretical\nLow posterior",
           hjust = 1.1, vjust = -0.5, size = 3) +
  annotate("text", x = -Inf, y = -Inf,
           label = "Low theoretical\nLow posterior",
           hjust = -0.1, vjust = -0.5, size = 3) +
  labs(
    title = "Theoretical Disagreement and Posterior Uncertainty",
    x = "Theoretical entropy",
    y = "Posterior pairwise uncertainty"
  ) +
  theme_classic()

##

#############################################
# Prior Sensitivity Analsyis
#############################################

#function fitting SBM model with prior specifations
fit_sbm_sensitivity <- function(alpha, beta, alpha_between, beta_between,lambda,seed = 1) {
  easybgm(
    data = items,
    type = "ordinal",
    package = "bgms",
    edge_prior = sbm_prior(
      alpha = alpha,
      beta = beta,
      alpha_between = alpha_between,
      beta_between = beta_between,
      dirichlet_alpha = 1,
      lambda = lambda
    ),
    iter = 25000,
    warmup= 5000,
    seed = seed,
    update_method = "adaptive-metropolis"
  )
}
## A: Uninformed Edge Prior (vary w/b alpha beta)
SAfit_uninformed <- fit_sbm_sensitivity(alpha = 1,beta = 1,alpha_between = 1,beta_between = 1,lambda = 2,seed = 1)
## B: Prior with fewer clusters (vary clustering para.)
SAfit_lambda1 <- fit_sbm_sensitivity(alpha = 3,beta = 1,alpha_between = 1,beta_between = 3,lambda = 1,seed = 1)
## C: Prior with more clusters (vary clustering para.) 
SAfit_lambda3 <- fit_sbm_sensitivity(alpha = 3,beta = 1,alpha_between = 1,beta_between = 3,lambda = 3,seed = 1)
# Weaker clustering prior (2,1) (1,2)
fit_weak <- fit_sbm_sensitivity(alpha = 2,beta = 1,alpha_between = 1,beta_between = 2,lambda = 2,seed = 1)
# Strong clustering prior (8,1) (1,8)
fit_strong <- fit_sbm_sensitivity(alpha = 8, beta = 1,alpha_between = 1,beta_between = 8,lambda = 2,seed = 1)

check_convergence(SAfit_uninformed) 
check_convergence(SAfit_lambda1)
check_convergence(SAfit_lambda3)
check_convergence(fit_weak)
check_convergence(fit_strong)

##############

## Comparison cluster number
fits_sensitivity <- list(Primary = fit_sbm, Uninformed = SAfit_uninformed, Lambda1 = SAfit_lambda1, Lambda3 = SAfit_lambda3, WeakPrior =fit_weak, StrongPrior=fit_strong)
#posterior cluster-number distributions
posterior_B_sensitivity <- lapply(
  fits_sensitivity,
  function(x) as.data.frame(x$sbm$posterior_num_blocks)
)

posterior_T_sensitivity <- lapply(        #for number of clusters (T)
  fits_sensitivity,
  occupied_cluster_summary
)

#summaries SA 
summary(SAfit_uninformed)
summary(SAfit_lambda1)
summary(SAfit_lambda3)
summary(fit_weak)
summary(fit_strong)

#BFs SA (K)
clusterBayesfactor(SAfit_uninformed, type = "complement")
clusterBayesfactor(SAfit_lambda1, type = "complement")
clusterBayesfactor(SAfit_lambda3, type = "complement")
clusterBayesfactor(fit_weak, type = "complement")
clusterBayesfactor(fit_strong, type = "complement")

#BFs SA (T)
posterior_T_sensitivity$Uninformed$bf_clustering
posterior_T_sensitivity$Lambda1$bf_clustering
posterior_T_sensitivity$Lambda3$bf_clustering
posterior_T_sensitivity$StrongPrior$bf_clustering
posterior_T_sensitivity$WeakPrior$bf_clustering


posterior_B_sensitivity <- bind_rows(                        #K
  lapply(names(posterior_B_sensitivity), function(model) {
    posterior_B_sensitivity[[model]] %>%
      mutate(Model = model)
  })
)
posterior_B_sensitivity <- posterior_B_sensitivity %>%           #K
  group_by(Model) %>%
  mutate(clusters = row_number()) %>%
  ungroup()

#plot!                    
ggplot(                                                         #K
  posterior_B_sensitivity,
  aes(
    x = clusters,
    y = probability,
    colour = Model,
    group= Model
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 1:17) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Sensitivity of Cluster-Number Posterior to Prior Specification",
    x = "Number of clusters (k)",
    y = "Posterior probability",
    colour = "Prior specification"
  ) +
  theme_minimal()

# comparison to 3 clusters
posterior_B_summary <- posterior_B_sensitivity %>%
  group_by(Model) %>%
  summarise(
    Most_probable_B = clusters[which.max(probability)],
    Posterior_prob_3 = sum(probability[clusters == 3]),
    .groups = "drop"
  )


#####################
##comparison symptom co-clustering

coclustering_sensitivity <- lapply(fits_sensitivity,
                                   function(x) x$sbm$posterior_mean_coclustering_matrix)
# Primary co-clustering matrix
coclustering_primary <- coclustering_sensitivity$Primary
# Function to comparing main and prior-sens.anal. matrices
compare_coclustering <- function(matrix1, matrix2) {
  differences <- abs(matrix1 - matrix2)
  c(
    Mean_absolute_difference = mean(differences[upper.tri(differences)]),
    Maximum_absolute_difference = max(differences[upper.tri(differences)])
  )
}
#Compare each SA model to the primary model
coclustering_comparison <- do.call(
  rbind,
  lapply(names(coclustering_sensitivity), function(model) {
    comparison <- compare_coclustering(
      coclustering_primary,
      coclustering_sensitivity[[model]]
    )
    data.frame(
      Model = model,
      Mean_absolute_difference = comparison[1],  
      Maximum_absolute_difference = comparison[2]
    )
  })
) 
# change in co-cluster probabilities
#Diff. between primary and SA co-clustering matrices
coclustering_difference_df <- bind_rows(
  lapply(names(coclustering_sensitivity), function(model) {
    difference <- coclustering_primary - coclustering_sensitivity[[model]]
    difference_df <- as.data.frame(as.table(difference))
    colnames(difference_df) <- c(
      "Symptom1",
      "Symptom2",
      "Difference"
    )
    difference_df$Model <- model
    difference_df
  })
)
#plot!
ggplot(
  coclustering_difference_df,
  aes(x = Symptom1, y = Symptom2, fill = Difference)
) +
  geom_tile(color = "white") +
  facet_wrap(~ Model) +
  scale_fill_gradient2(
    low = "blue",      #blue=the alternative prior has a higher co-clustering probability.
    mid = "white",      #near 0= stability.
    high = "red",       #red= primary prior has higher co-clustering probability.
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_equal() +
  labs(
    title = "Sensitivity of Symptom Co-clustering to Prior Different Specification Analyses",
    subtitle = "Differences relative to the Primary model",
    x = "Symptom",
    y = "Symptom",
    fill = "Difference"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )