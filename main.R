## Library
# Data Cleaning and Visualisation
library(ggplot2)
library(tidyverse)
library(dplyr)
library(stringr)
library(purrr)
# Maths Operation
library(geometry)
# KPSS Test
library(urca)

## Read the data-set
dfL <- read.csv("L.csv", header = TRUE)
dfK <- read.csv("K.csv", header = TRUE)
dfY <- read.csv("Y.csv", header = TRUE)

## Exact country codes from 3 different data-sets
LCOUNTRIES <- unique(dfL$REF_AREA)
KCOUNTRIES <- unique(dfK$REF_AREA)
YCOUNTRIES <- unique(dfY$Country.Code)

# Perform intersection between labour and capital data-set
OCED_Countries <- intersect(LCOUNTRIES, KCOUNTRIES)

# Exact OECD countries from World Bank Data-set
COUNTRIES_CODE <- intersect(OCED_Countries, YCOUNTRIES)

## Variables
# Labour Variable
dfL <- dfL %>% 
  filter(REF_AREA %in% COUNTRIES_CODE & 
           MEASURE == "HRSAV" & 
           OBS_VALUE > 10) %>%
  select(Reference.area, REF_AREA, TIME_PERIOD, OBS_VALUE) %>%
  rename(COUNTRY_NAME = Reference.area) %>%
  mutate(OBS_VALUE = log(OBS_VALUE))

# Capital Variable
dfK <- dfK %>% 
  filter(REF_AREA %in% COUNTRIES_CODE & 
           MEASURE == "LE_N11N") %>% 
  select(Reference.area, REF_AREA, TIME_PERIOD, OBS_VALUE) %>%
  rename(COUNTRY_NAME = Reference.area) %>%
  mutate(OBS_VALUE = log(OBS_VALUE))

# GDP Variable
dfY <- dfY %>% 
  filter(
    Country.Code %in% COUNTRIES_CODE,
    Series.Name == "GDP (current US$)"
  ) %>%
  pivot_longer(
    cols = -c(Series.Name, Series.Code, Country.Name, Country.Code),
    names_to = "TIME_PERIOD",
    values_to = "OBS_VALUE"
  ) %>%
  rename(
    REF_AREA = Country.Code,
    COUNTRY_NAME = Country.Name
  ) %>%
  mutate(
    TIME_PERIOD = as.integer(stringr::str_extract(TIME_PERIOD, "\\d+")),
    OBS_VALUE = as.double(OBS_VALUE),
    OBS_VALUE = log(OBS_VALUE)
  ) %>%
  select(COUNTRY_NAME, REF_AREA, TIME_PERIOD, OBS_VALUE)

# Mapping
countries_data <- map(COUNTRIES_CODE, function(code) {
  L <- dfL %>% filter(REF_AREA == code)
  K <- dfK %>% filter(REF_AREA == code)
  
  dfY %>%
    filter(REF_AREA == code) %>%
    left_join(L, by = c("COUNTRY_NAME", "REF_AREA", "TIME_PERIOD")) %>%
    left_join(K, by = c("COUNTRY_NAME", "REF_AREA", "TIME_PERIOD")) %>%
    rename(
      Y = OBS_VALUE.x,
      L = OBS_VALUE.y,
      K = OBS_VALUE
    ) %>%
    drop_na(Y, L, K)
}
)

## KPSS Test

# alpha value option for urcla library: 0.1, 0.05, 0.025, 0.01
a <- c(1,2,3,4)
# Order of Integration Vector
I <- numeric(length(COUNTRIES_CODE))

# Performing KPSS Test twice
for (i in 1:2) {
  # Perform KPSS Test for each country
  KPSS_TABLE <- lapply(countries_data, function(df) {
    sapply(3:5, function(j) { # Checking Y, L, K for each country
      testStat = ur.kpss(df[[j]])@teststat
      testCrit = ur.kpss(df[[j]])@cval[a[1]] # alpha = 0.05
      testStat > testCrit
    })
  })
  
  # Create boolean table for our test decision
  KPSS_TABLE <- do.call(rbind, KPSS_TABLE)
  
  # Check for null and remove the entire data set
  nullIndex <- which(
    apply(KPSS_TABLE, 1, function(x)
      any(is.na(x))
    )
  )
  
  if (length(nullIndex) > 0) {
    countries_data <- countries_data[-nullIndex]
    COUNTRIES_CODE <- COUNTRIES_CODE[-nullIndex]
    I <- I[-nullIndex]
    KPSS_TABLE <- KPSS_TABLE[-nullIndex, ]
  }
  
  # Update Order of Integration information
  rowDiff <- apply(KPSS_TABLE, 1, any)
  I[rowDiff] <- I[rowDiff] + 1
  
  # Create deep copy to remap countries_data
  countries_data_copy <- countries_data
  countries_data_isNotStationary <- countries_data_copy[!rowDiff]
  countries_data_isNotStationary <- lapply(countries_data_isNotStationary,
                                           function(df) {
                                             df %>% # differentiate data
                                               mutate(
                                                 Y = Y - lag(Y),
                                                 L = L - lag(L),
                                                 K = K - lag(K)
                                               ) %>%
                                               slice(-1) # Remove the first row
                                           })
  
  countries_data <- countries_data_copy
  countries_data[!rowDiff] <- countries_data_isNotStationary
  
}

# Join Order of Integration information to data set
for (i in seq_along(countries_data)) {
  countries_data[[i]]$I <- I[i]
}

## Regression Analysis
a <- 0.05 # alpha value
for (i in seq_along(countries_data)) {
  # Get country
  country <- countries_data[[i]]
  
  # Transform variables into matrices
  X <- cbind(1, country$L, country$K)
  Y <- as.matrix(country$Y)
  B <- solve(t(X) %*% X) %*% t(X) %*% Y
  
  # --- Find info for tests ---
  # Define constants
  n <- length(Y)
  k <- 2
  p <- k + 1
  df1 <- k
  df2 <- n - k - 1
  
  # Compute C, H, In, and J Matrices
  C <- solve(t(X) %*% X)
  H <- X %*% solve(t(X) %*% X) %*% t(X)
  In <- diag(n)
  J <- matrix(1, n, n)
  
  # Compute Y
  YHat <- H %*% Y
  
  # Compute variables needed for significant test
  SST <- t(Y) %*% (In - J / n) %*% Y
  SSR <- t(Y) %*% (H - J / n) %*% Y
  SSE <- SST - SSR

  MSR <- SSR / df1
  
  # ---  Estimator of prediction error ---
  R <- SSR / SST
  R_ADJUSTED <- 1 - ((n-1) / (n-p)) * (1 - R)
  MSE <- SSE / df2
  AIC <- n * log(SSE / n) + (2 * p)
  BIC <- n * log(SSE / n) + (log(n) * p)
  
  # --- Tests ---
  # Full Model Test
  FSTAT_MODEL <- MSR / MSE
  CRIT_MODEL <- qf(a, df1, df2, lower.tail = FALSE)
  
  # Labour Significant Test
  TSTAT_LABOUR <- B[2] / sqrt(C[5])
  CRIT_LABOUR <- qt(a/2, n-2)
  
  # Capital Significant Test
  TSTAT_CAPITAL <- B[3] / sqrt(C[9])
  CRIT_CAPITAL <- qt(a/2, n-2)
  
  # Correlation Test
  TSTAT_COR <- R * sqrt((n-2) / (1-R))
  CRIT_COR <- qt(a/2, n-2, lower.tail = FALSE)
  
  # --- Append Information ---
  countries_data[[i]] <- countries_data[[i]] %>%
    mutate(
      # Cobb–Douglas Coefficient
      TECHNOLOGY = B[1],
      LABOUR_ELASTICITY = B[2],
      CAPITAL_ELASTICITY = B[3],
      # Test of Significant and Correlation
      DECISION_MODEL = as.vector(FSTAT_MODEL > CRIT_MODEL),
      DECISION_LABOUR = abs(TSTAT_LABOUR) > abs(CRIT_LABOUR),
      DECISION_CAPITAL = abs(TSTAT_CAPITAL) > abs(CRIT_CAPITAL),
      DECISION_COR = as.vector(TSTAT_COR > CRIT_COR),
      # Regression Diagnostic
      R = as.vector(R),
      R_ADJUSTED = as.vector(R_ADJUSTED),
      MSE = as.vector(MSE),
      AIC = as.vector(AIC),
      BIC = as.vector(BIC),
      VIF_LABOUR= C[5] / solve(t(country$L) %*% country$L),
      VIF_CAPITAL = C[9] / solve(t(country$K) %*% country$K)
    )

}

## Significant Tests
countries_df <- do.call(rbind, countries_data)

# Create Dataframe for Decision Heatmap
DECISION_MAP <- countries_df %>%
  select(COUNTRY_NAME, starts_with("DECISION")) %>%
  distinct() %>%
  pivot_longer(
    cols = starts_with("DECISION"),
    names_to = "TEST_NAME",
    values_to = "decision"
  ) %>%
  mutate(COUNTRY_NAME = 
           factor(COUNTRY_NAME, 
                  levels = rev(sort(unique(COUNTRY_NAME)))
           )
  )
# Rearrange Tests Type
DECISION_MAP <- DECISION_MAP %>%
  mutate(
    TEST_NAME = factor(TEST_NAME,
                       levels = c("DECISION_MODEL", "DECISION_COR", "DECISION_LABOUR", "DECISION_CAPITAL"),
                       labels = c("Model", "Correlation", "Labour", "Capital")
    )
  )

decisionPlot <- ggplot(DECISION_MAP, aes(x = TEST_NAME, y = COUNTRY_NAME, fill = decision)) +
  geom_tile(color='white') +
  labs(
    title = "Decision Map for 28 Countries",
    subtitle = "True means reject H0, False means fail to reject H0",
    x = "Test Goal",
    y = "Country",
    fill = "Decision"
  ) +
  theme_minimal()

## Model Selection
# R-squared Histogram
R_HIST <- countries_df %>%
  select(R, R_ADJUSTED) %>%
  distinct() %>%
  pivot_longer(
    cols = c(R, R_ADJUSTED),
    names_to = "Metric",
    values_to = "value"
  )

R2Plot <- ggplot(R_HIST, aes(x = value, fill = Metric)) +
  geom_histogram(alpha = 0.5, bins = 15) +
  labs(
    x = "Value",
    y = "Count",
    fill = "Metric",
    title = "Distribution of R vs Adjusted R"
  ) +
  theme_minimal()

# Information Histogram
INFO_HIST <- countries_df %>%
  select(MSE, AIC, BIC) %>%
  distinct() %>%
  pivot_longer(
    cols = c(MSE, AIC, BIC),
    names_to = "Metric",
    values_to = "value"
  ) %>%
  mutate(
    group = ifelse(Metric == "MSE", "MSE", "AIC & BIC")
  )

informationPlot <- ggplot(INFO_HIST, aes(x = value, fill = Metric)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 15) +
  facet_wrap(~group, scales = "free") +
  scale_fill_manual(values = c(
    "MSE" = "#1b9e77",
    "AIC" = "#d95f02",
    "BIC" = "#7570b3"
  )) +
  labs(
    x = "Value",
    y = "Count",
    fill = "Metric",
    title = "Distribution of MSE & Distribution of AIC and BIC"
  ) +
  theme_minimal()

# Variance inflation factor
VIF_DATA <- countries_df %>%
  select(COUNTRY_NAME, VIF_LABOUR, VIF_CAPITAL, DECISION_COR) %>%
  distinct()

vifLabourPlot <- ggplot(VIF_DATA, aes(x = VIF_LABOUR)) +
  geom_histogram(bins = 25, fill = "blue", color = "white", alpha = 0.7) +
  labs(
    x = "Return to Scale",
    y = "Count",
    title = "Distribution of Return to Scale",
    subtitle = "Constant Return at Red Line"
  ) +
  theme_minimal()

vifCapitalPlot <- ggplot(VIF_DATA, aes(x = VIF_CAPITAL)) +
  geom_histogram(bins = 25, fill = "purple", color = "white", alpha = 0.7) +
  labs(
    x = "Return to Scale",
    y = "Count",
    title = "Distribution of Return to Scale",
    subtitle = "Constant Return at Red Line"
  ) +
  theme_minimal()

vifCapitalPlot <- ggplot(VIF_DATA, aes(x = VIF_CAPITAL)) +
  geom_histogram(bins = 25, fill = "purple", color = "white", alpha = 0.7) +
  labs(
    x = "Return to Scale",
    y = "Count",
    title = "Distribution of Return to Scale",
    subtitle = "Constant Return at Red Line"
  ) +
  theme_minimal()

## Data Analysis
# Technology Plot
TECHNOLOGY_RANK <- countries_df %>%
  select(COUNTRY_NAME, TECHNOLOGY, DECISION_COR) %>%
  distinct() %>%
  arrange(desc(TECHNOLOGY)) %>%
  mutate(rank = row_number())

techPlot <- ggplot(TECHNOLOGY_RANK, 
                   aes(x = reorder(COUNTRY_NAME, TECHNOLOGY), 
                       y = TECHNOLOGY,
                       fill = DECISION_COR)) +
  geom_col(alpha=0.75) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_text(aes(label = rank), hjust = -0.2, size = 3) +
  coord_flip() +
  scale_fill_manual(values = c(
    "TRUE" = "#2c7fb8",   # reject → blue
    "FALSE" = "#d73027"   # fail → red
  )) +
  labs(
    title = "Technology Ranking by Country",
    subtitle = "Blue: Reject p=0; Red: Do not reject p=0",
    x = "Country",
    y = "Technology"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# Return of Scale Plot and Histogram
RETURN_RANK <- countries_df %>%
  select(COUNTRY_NAME, LABOUR_ELASTICITY, CAPITAL_ELASTICITY, DECISION_COR) %>%
  distinct() %>%
  mutate(RETURN_TO_SCALE = LABOUR_ELASTICITY + CAPITAL_ELASTICITY) %>%
  arrange(desc(RETURN_TO_SCALE)) %>%
  mutate(rank = row_number())

returnPlot <- ggplot(RETURN_RANK, 
                     aes(x = reorder(COUNTRY_NAME, RETURN_TO_SCALE), 
                         y = RETURN_TO_SCALE,
                         fill = DECISION_COR)) +
  geom_col(alpha=0.75) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  geom_text(aes(label = rank), hjust = -0.2, size = 3) +
  coord_flip() +
  scale_fill_manual(values = c(
    "TRUE" = "#1b9e77",   # reject → green
    "FALSE" = "#d73027"   # fail → red
  )) +
  labs(
    x = "Country",
    y = "Return to Scale",
    title = "Returns to Scale by Country",
    subtitle = "Blue: Reject p=0; Red: Do not reject p=0",
  ) +
  theme_minimal() +
  theme(legend.position = "none")

returnHist <- ggplot(RETURN_RANK, aes(x = RETURN_TO_SCALE)) +
  geom_histogram(bins = 15, fill = "#1b9e77", color = "white", alpha = 0.9) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  labs(
    x = "Return to Scale",
    y = "Count",
    title = "Distribution of Return to Scale",
    subtitle = "Constant Return at Red Line"
  ) +
  theme_minimal()

# Technology VS Return of Scale
SCATTER_TECH_RETURN <- countries_df %>%
  select(COUNTRY_NAME, Y, DECISION_COR,
         TECHNOLOGY, LABOUR_ELASTICITY, CAPITAL_ELASTICITY) %>%
  distinct() %>%
  mutate(
    RETURN_TO_SCALE = LABOUR_ELASTICITY + CAPITAL_ELASTICITY
  )

returnScatter <- ggplot(SCATTER_TECH_RETURN, 
                        aes(x = TECHNOLOGY, 
                            y = RETURN_TO_SCALE,
                            size = Y,
                            color = DECISION_COR)) +
  geom_point(alpha = 0.1) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  scale_color_manual(values = c(
    "TRUE" = "#2c7fb8",   # reject → blue
    "FALSE" = "#d73027"   # fail → red
  )) +
  labs(
    x = "Technology",
    y = "Return to Scale",
    title = "Technology vs Returns to Scale"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
