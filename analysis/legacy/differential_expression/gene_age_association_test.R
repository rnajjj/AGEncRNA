#Statistical analysis of the relationship between a single gene and age

# Load required packages ----------------------------------------------------------------
library(Seurat)        # single-cell data processing
library(ggplot2)       # visualization
library(nlme)          # alternative for mixed-effects models (core replacement package)
library(ggpubr)        # enhanced figure layout
library(Matrix)        # sparse matrix support
library(GLMMadaptive)  # zero-inflated models (unaffected by the replacement)
library(glmmTMB)
library(dplyr)
# 1. Data preparation --------------------------------------------------------------
# Read the Seurat object (note: the file path must be changed to fit your setup)
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# Extract the B cell subpopulation
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# 2. Create the analysis data frame --------------------------------------------------------
df <- data.frame(
  TALAM1 = FetchData(seurat_obj, "TALAM1")[, 1],  # extract TALAM1 expression
  Age = as.numeric(seurat_obj@meta.data$age),     # convert to numeric age
  Donor = factor(seurat_obj@meta.data$personid)   # convert donor ID to factor
) %>% na.omit()                                   # remove missing values

# 3. Mixed-effects models ----------------------------------------------------------
# Model 1: random intercept only (donor effect)
lme_intercept <- lme(
  fixed = TALAM1 ~ Age,          # fixed-effects formula
  random = ~1|Donor,             # random intercept: baseline differences between donors
  data = df,                     # use the data frame
  method = "REML",               # use restricted maximum likelihood estimation
  control = lmeControl(opt = "optim") # choice of optimization algorithm
)

# Model 2: random intercept and random slope (age effect varies by donor)
lme_slope <- lme(
  fixed = TALAM1 ~ Age,
  random = ~Age|Donor,           # random-effects structure: allow the age slope to vary
  data = df,
  method = "REML",
  control = lmeControl(opt = "optim", msMaxIter = 100) # increase the maximum number of iterations
)

# 4. Model comparison --------------------------------------------------------------
# Compare model complexity with a likelihood ratio test
model_compare <- anova(lme_intercept, lme_slope)

# Print the comparison results
cat("Model comparison results:\n")
print(model_compare)

# 5. Zero-inflated mixed model (the original GLMMadaptive code must be kept) -----------------------------
# Note: nlme cannot handle zero-inflated models, so this part of the code is kept as is
zip_model <- mixed_model(
  fixed = TALAM1 ~ Age,
  random = ~1|Donor,
  zi_fixed = ~Age,               # zero-inflation fixed effects
  zi_random = ~1|Donor,          # zero-inflation random effects
  data = df,
  family = zi.negative.binomial()
)


# Fit a zero-inflated negative binomial mixed-effects model
zinb_mixed <- glmmTMB(
  TALAM1 ~ Age + (1 | Donor),
  ziformula = ~ Age,
  family = nbinom2,  # negative binomial distribution, suitable for overdispersed data
  data = df
)


# Fit a quadratic polynomial ___ best for TALAM1
lme_poly <- lme(
  fixed = TALAM1 ~ Age + I(Age^2),
  random = ~1 | Donor,
  data = df,
  method = "REML",
  control = lmeControl(opt = "optim")
)

summary(lme_poly)

#Best so far: regression by age segment
# 50 years
df$age_old <- ifelse(df$Age >65, 1, 0)  # define threshold variable (1 if age > 65, 0 otherwise)

lme_segment <- lme(
  fixed = TALAM1 ~ age_old,     # fixed effect: older group vs non-older group
  random = ~1 | Donor,          # random effect: intercept differences between donors
  data = df, 
  method = "REML"
)
summary(lme_segment)






#  3-segment regression test

df$age_segment <- cut(
  df$Age,
  breaks = c(0, 45, 75, 100),
  labels = c("Young", "Middle", "Old"),
  right = FALSE
)

df$age_segment <- relevel(df$age_segment, ref="Middle")

lme_3seg <- lme(
  fixed = TALAM1 ~ age_segment,
  random = ~1 | Donor,
  data = df,
  method = "REML"
)












# Fit a generalized additive mixed model
gam_model <- gamm(
  TALAM1 ~ s(Age),
  random = list(Donor = ~1),
  data = df
)

summary(gam_model$gam)

# Visualization
plot(gam_model$gam, residuals = TRUE, se = TRUE)

# 6. Summary of model results ----------------------------------------------------------

# Mixed-effects model 1 (random intercept)
summary(lme_intercept)

# Mixed-effects model 2 (random intercept and random slope)
summary(lme_slope)

# Zero-inflated mixed model
summary(zip_model)







# Create a data frame, including AgeGroup
df2 <- data.frame(
  TALAM1 = FetchData(seurat_obj, "TALAM1")[, 1],
  Age = as.numeric(seurat_obj@meta.data$age),
  Donor = factor(seurat_obj@meta.data$personid),
  AgeGroup = factor(seurat_obj@meta.data$agegroup)
) %>% na.omit()  # remove rows with missing values

# Compute the mean expression, standard deviation, sample size, and standard error for each age group
df2_grouped <- df2 %>%
  group_by(AgeGroup) %>%
  summarize(
    Mean_TALAM1 = mean(TALAM1),
    SD_TALAM1 = sd(TALAM1),
    N = n(),
    SE_TALAM1 = SD_TALAM1 / sqrt(N)
  )

# Draw the trend plot
ggplot(df2_grouped, aes(x = AgeGroup, y = Mean_TALAM1)) +
  geom_point(size = 3, color = "blue") +  # draw data points
  geom_line(aes(group = 1), color = "blue") +  # line connecting the data points
  geom_errorbar(aes(ymin = Mean_TALAM1 - SE_TALAM1, ymax = Mean_TALAM1 + SE_TALAM1), width = 0.2, color = "blue") +  # add error bars
  labs(
    title = "Mean TALAM1 expression by age group",
    x = "Age group",
    y = "Mean TALAM1 expression"
  ) +
  theme_minimal()  # use a clean theme





# Center Age
df3 <- df %>%
  mutate(
    Age_centered = Age - mean(Age, na.rm = TRUE),
    Age2_centered = Age_centered^2,
    Age3_centered = Age_centered^3
  )

# Fit a cubic polynomial model
lme_poly3 <- lme(
  fixed = TALAM1 ~ Age_centered + Age2_centered + Age3_centered,
  random = ~1 | Donor,
  data = df3,
  method = "REML",
  control = lmeControl(opt = "optim")
)

summary(lme_poly3)


