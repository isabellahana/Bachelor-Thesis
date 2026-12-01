
##
# Data loading and checks
##

#packages
library(bgms)
library(easybgm)
library(dplyr)
library(tidyr)
library(psych)
library(ggplot2)

#load the Dataset
data <- readRDS("decoy_data_2.RDS") 
data <- readRDS(choose.files())

#select items
items <- data %>%
  select(R1:R5, A1:A2, N1:N5, DA1:DA3, AA1:AA2)

#check structure
str(items)
summary(items)

#check valid response categories 
colSums(is.na(items))

#item-level descriptives
describe(items)

#nr of possible edges
p <- ncol(items)
p * (p - 1) / 2


## 
# Fit SBM model 
##

fit_sbm <- easybgm( 
  data = items, 
  type = "ordinal", 
  package = "bgms", 
  
  edge_prior = sbm_prior( 
    alpha = 2, 
    beta = 1, 
    
    alpha_between = 1, 
    beta_between = 2,
    
    dirichlet_alpha = 1, 
    lambda = 2 
  ), 
  
  iter = 25000, 
  warmup = 5000, 
  seed = 1 
)

##
# Check Model (w. BGM package) 
##

##convergence: 
bgms_fit <- fit_sbm$packagefit
rhat <- extract_rhat(bgms_fit)
#maximum Rhat for each parameter class
sapply(rhat, max, na.rm = TRUE) 
#symptom co-clustering
allocation_diagnostics <- summary(bgms_fit)$allocations
#maximum Rhat across pairs of symptoms 
max(allocation_diagnostics$Rhat, na.rm = TRUE)

##
# Network + General Summary 
##

#plot network
plot_network(fit_sbm, exc_prob = 0.5, legend = F) ##what exc_prob posterior prob threshold be?

#model summary
summary(fit_sbm)

#matrix of unique posterior edge inc. BF
inc_BF <- fit_sbm$inc_BF
edges <- inc_BF[upper.tri(inc_BF)] #only inc. upper triangle

#classification
edge_classification <- data.frame(
  BF = edges,
  Evidence = dplyr::case_when(
    is.na(edges) ~ "Missing",
    edges <= 0.1 ~ "Strong exclusion",
    edges <= 1/3 ~ "Weak exclusion",
    edges < 3 ~ "Inconclusive",
    edges < 10 ~ "Weak inclusion",
    edges >= 10 ~ "Strong inclusion"
  )
)
#count in each category
counts <- table(edge_classification$Evidence)

#counts reported by summary
n_presence <- sum(edge_classification$Evidence %in%
                    c("Weak inclusion", "Strong inclusion"))
n_absence <- sum(edge_classification$Evidence %in%
                   c("Weak exclusion","Strong exclusion"))
n_inconclusive <- sum(edge_classification$Evidence =="Inconclusive")
n_missing <- sum(edge_classification$Evidence =="Missing")

#n possible edges
n_possible_edges <- ncol(items) * (ncol(items) - 1) / 2
sum(n_presence, n_absence, n_inconclusive) #confirm equal

#general summary: percentage of all possible symptom connections evidence
edge_summary <- data.frame(
  Category = c(
    "Evidence for presence",
    "Evidence for absence",
    "Inconclusive evidence",
    "Missing BF"
  ),
  N = c(n_presence, n_absence, n_inconclusive, n_missing),
  Total_possible = n_possible_edges
)
edge_summary$Percentage <- round(edge_summary$N / n_possible_edges * 100, 2)

#sparsity: proportion of edges with evidence for absence/presence
network_sparsity <- n_absence / n_possible_edges #evidence based sparsity
proportion_present <- n_presence / n_possible_edges #evidence for presence

## Plot edge evidence using evidence thresholds
plot_edgeevidence(
  fit_sbm,
  evidence_thresh_weak = 3,
  evidence_thresh_strong = 10
)

##
# H1: Posterior Distribution of Clusters  
##

#Clustering Output
## overview
summary(fit_sbm)
##SBM output 
fit_sbm$sbm
##posterior distribution over number of blocks 
posterior_B <- fit_sbm$sbm$posterior_num_blocks #occupied clusters of available blocks(?)

#Visualise posterior
##convert to dataframe
posterior_B_df <- as.data.frame(posterior_B)

posterior_B_df$Clusters <- as.numeric(
  rownames(posterior_B_df)
)

names(posterior_B_df) <- c(
  "Posterior Prob.",
  "No. of Clusters"
)


#plot
ggplot(posterior_B_df,
       aes(x = `No. of Clusters`,
           y = `Posterior Prob.`)) +
  geom_col() +
  scale_x_continuous(breaks = 1:17) +
  labs(
    title = "Posterior Distribution of the Number of Clusters",
    x = "Number of (occupied) clusters",
    y = "Posterior probability"
  ) +
  theme_minimal()

##
# H1: Evidence for Clustering: Clustering Bayes factor
##

#Bayes Factor for Clustering
BF_clustering <- clusterBayesfactor(
  fit_sbm,
  type = "complement"
)
##BF: evidence for clustering
BF_clustering
##Inverse BF: evidence for no clustering
1 / BF_clustering

##
# H1: Bayes factor different cluster quantities 
##

## Bayes factor for B=3 vs B=1 clusters 
BF_3vs1 <- clusterBayesfactor(
  fit_sbm, 
  type = "point", 
  b1 = 3, 
  b2 = 1
) 
## Bayes factor for B=3 vs B=2 clusters 
BF_3vs2 <- clusterBayesfactor(
  fit_sbm, 
  type = "point", 
  b1 = 3, 
  b2 = 2
) 
## Bayes factor for B=3 vs B=4 clusters 
BF_3vs4 <- clusterBayesfactor(
  fit_sbm, 
  type = "point", 
  b1 = 3, 
  b2 = 4
) 
## Bayes factor for B=3 vs B=5 clusters 
BF_3vs5 <- clusterBayesfactor(
  fit_sbm, 
  type = "point", 
  b1 = 3, 
  b2 = 5
) 

##BF Table
H1_BFs <- data.frame(
  Comparison = c(
    "3 vs 1",
    "3 vs 2",
    "3 vs 4",
    "3 vs 5"
  ),
  BF = c(
    BF_3vs1,
    BF_3vs2,
    BF_3vs4,
    BF_3vs5
  )
)

##
# H2: Symptom-cluster allocations
##

## H2: Mean and Mode posterior allocation
#posterior allocation means
alloc_mean <- fit_sbm$sbm$posterior_mean_allocations
#posterior allocation mode
alloc_mode <- fit_sbm$sbm$posterior_mode_allocations
#table of posterior allocations
symptom_allocations <- data.frame(
  Symptom = colnames(items),
  Posterior_Mean = alloc_mean,
  Posterior_Mode = alloc_mode
)

## H2: Posterior co-clustering matrix 
##make the matrix
coclustering <- fit_sbm$sbm$posterior_mean_coclustering_matrix
round(coclustering, 3)
##check the matrix
#dimensions
dim(coclustering)
#names
rownames(coclustering)
colnames(coclustering)
#symmetry
isTRUE(all.equal(coclustering, t(coclustering)))
#diagonal
diag(coclustering)

##plot the matrix
library(ggplot2)
# Convert matrix into long format
coclustering_df <- as.data.frame(as.table(coclustering))

colnames(coclustering_df) <- c(
  "Symptom1",
  "Symptom2",
  "Probability"
)

# Plot heatmap
ggplot(coclustering_df,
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


####
#H3: Symptom-specific posterior co-clustering
##

#H3a: DA1:DA3 grouping

#symptom groups
DA <- c("DA1", "DA2", "DA3")
AA <- c("AA1", "AA2")
NDA_other <- c("N2", "N3", "N4", "N5")

#function for co-clust. prob between groups
mean_coclustering <- function(matrix, group1, group2) {
  mean(matrix[group1, group2, drop = FALSE])
}

#function for co-clust. prob within group
mean_within_coclustering <- function(matrix, group) {
  if (length(group) < 2) return(NA_real_)
  mean(matrix[group, group][upper.tri(matrix[group, group])])
}

#probability calculatons and table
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

#H3b: N1 co-clust. prob. with different groups

#groups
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



##
# Prior Sensitivity Analsyis
##

#function fitting SBM model with prior specifations

fit_sbm_sensitivity <- function(
    alpha,
    beta,
    alpha_between,
    beta_between,
    lambda,
    seed = 1
) {
  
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
    warmup = 5000,
    seed = seed
  )
}

## A: Uninformed Edge Prior (vary w/b alpha beta)
SAfit_uninformed <- fit_sbm_sensitivity(
  alpha = 1,
  beta = 1,
  alpha_between = 1,
  beta_between = 1,
  lambda = 2,
  seed = 1
)

## B: Prior with fewer clusters (vary clustering p.)
SAfit_lambda1 <- fit_sbm_sensitivity(
  alpha = 2,
  beta = 1,
  alpha_between = 1,
  beta_between = 2,
  lambda = 1,
  seed = 1
)

## C: Prior with more clusters (vary clustering p.) 
SAfit_lambda3 <- fit_sbm_sensitivity(
  alpha = 2,
  beta = 1,
  alpha_between = 1,
  beta_between = 2,
  lambda = 3,
  seed = 1
)

#######3##Maybe: weak + strong within/between alpha/beta prior sens.?

# Weak clustering prior
fit_weak <- fit_sbm_sensitivity(
  alpha = 2,
  beta = 1.5,
  alpha_between = 1.5,
  beta_between = 2,
  lambda = 2,
  seed = 5
)

# Strong clustering prior
fit_strong <- fit_sbm_sensitivity(
  alpha = 4,
  beta = 2,
  alpha_between = 2,
  beta_between = 4,
  lambda = 2,
  seed = 6
)

##############

## Comparison cluster number
fits_sensitivity <- list(Primary = fit_sbm, Uninformed = SAfit_uninformed, Lambda1 = SAfit_lambda1, Lambda3 = SAfit_lambda3)

#posterior cluster-number distributions
posterior_B_sensitivity <- lapply(
  fits_sensitivity,
  function(x) as.data.frame(x$sbm$posterior_num_blocks)
)

#labels
posterior_B_sensitivity <- bind_rows(
  lapply(names(posterior_B_sensitivity), function(model) {
    
    posterior_B_sensitivity[[model]] %>%
      mutate(Model = model)
    
  })
)

#plot!
ggplot(
  posterior_B_sensitivity,
  aes(
    x = `No. of Clusters`,
    y = `Posterior Prob.`,
    colour = Model,
    group = Model
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 1:17) +
  labs(
    title = "Sensitivity of Cluster-Number Posterior to Prior Specification",
    x = "Number of clusters",
    y = "Posterior probability",
    colour = "Prior specification"
  ) +
  theme_minimal()

#clearer comparison to 3 clusters
posterior_B_summary <- posterior_B_sensitivity %>%
  group_by(Model) %>%
  summarise(
    Most_probable_B = `No. of Clusters`[
      which.max(`Posterior Prob.`)
    ],
    Posterior_prob_3 = sum(
      `Posterior Prob.`[`No. of Clusters` == 3]
    ),
    .groups = "drop"
  )

posterior_B_summary

##comprison symptom membership

coclustering_sensitivity <- lapply(fits_sensitivity,
  function(x) x$sbm$posterior_mean_coclustering_matrix)

#####################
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

# Compare each sensitivity model to the primary model
coclustering_comparison <- data.frame(
  Model = names(coclustering_sensitivity),
  Mean_absolute_difference = NA, ##on average, how much co-clus. probs. change across symptoms
  Maximum_absolute_difference = NA ##ids largest change for any symptom pair
)

for (i in seq_along(coclustering_sensitivity)) {
  
  comparison <- compare_coclustering(
    coclustering_primary,
    coclustering_sensitivity[[i]]
  )
  
  coclustering_comparison[i, 2:3] <- comparison
}
coclustering_comparison

#visualise change in co-cluster probabilities

#Diff. between primary and uninformed co-clustering matrices
coclustering_difference <- coclustering_primary - coclustering_sensitivity$Uninformed #change here to try w different SA matrix

#convert to long 
coclustering_difference_df <- as.data.frame(
  as.table(coclustering_difference)
)

colnames(coclustering_difference_df) <- c(
  "Symptom1",
  "Symptom2",
  "Difference"
)

#plot
ggplot(
  coclustering_difference_df,
  aes(x = Symptom1, y = Symptom2, fill = Difference)
) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  coord_equal() +
  labs(
    title = "Change in Co-clustering Probabilities: Primary vs Uninformed Prior",
    x = "Symptom",
    y = "Symptom",
    fill = "Difference"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

#red= primary prior yielded a higher co-clustering probability.
#blue=the uninformed prior yielded a higher co-clustering probability.
#near 0= stability across those prior specifications.


################
##### THE ENTROPY THING tbd
###################

