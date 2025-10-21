library(tidyverse)
library(emmeans)
library(multcomp)
library(stringr)

source("C:/Users/kotte007/OneDrive - Wageningen University & Research/PhD/2024/Papers/Weed suppression/Agron Sustain Devel/Draft/WSFTreatments.R")


calcArithmeticHarmonic <- function(data, dataSC, all = FALSE) {  
  dataComb <- lapply(data, function(dat) {
    # Get the intercrop treatment from 'dat'
    intercropTreatment <- dat$Treatment[1]
    
    # 1. Check for a numeric suffix such as "-375" at the end.
    numSuffix <- if (grepl("-\\d+$", intercropTreatment)) {
      sub(".*(-\\d+)$", "\\1", intercropTreatment)
    } else {
      ""
    }
    
    # 2. Remove the numeric suffix from the treatment string.
    treatment_temp <- sub("-\\d+$", "", intercropTreatment)
    
    # 3. Remove the "-M" part if present, so that "1T:1F-M" becomes "1T:1F"
    treatment_clean <- gsub("-M", "", treatment_temp)
    
    # 4. Extract sole crop codes using regex.
    # The expected pattern here is something like: digit, letter, colon, digit, letter.
    # For example, "1T:1F" or "1B:1L".
    # The regex groups are:
    #   Group 1: the digit before the first letter (ignored here)
    #   Group 2: the letter for the cereal treatment
    #   Group 3: the digit before the legume letter (ignored here)
    #   Group 4: the letter for the legume treatment.
    matches <- str_match(treatment_clean, "^(\\d)([A-Z]):(\\d)([A-Z])")
    # Extract the letter groups.
    soleC <- matches[, 3]  # e.g., "T" or "B"
    soleL <- matches[, 5]  # e.g., "F" or "L"
    
    # 5. Append the numeric suffix (if any) to both sole crop codes.
    soleC <- paste0(soleC, numSuffix)
    soleL <- paste0(soleL, numSuffix)
    
    # Subset dataSC to get the sole crop measurements (W values) by matching both Treatment and Block.
    cerealsSC <- dataSC %>% filter(Treatment == soleC)
    legumesSC <- dataSC %>% filter(Treatment == soleL)
    
    # Join the sole crop values by matching Block.
    dat <- dat %>%
      left_join(cerealsSC %>% dplyr::select(Block, W) %>% rename(SCC = W), by = "Block") %>%
      left_join(legumesSC %>% dplyr::select(Block, W) %>% rename(SCL = W), by = "Block")
    
    # Fill in any missing values with the mean.
    dat <- dat %>% 
      mutate(SCC = ifelse(is.na(SCC), mean(SCC, na.rm = TRUE), SCC),
             SCL = ifelse(is.na(SCL), mean(SCL, na.rm = TRUE), SCL))
    
    # Calculate the Arithmetic and Harmonic means.
    # Here we use treatment_clean (without suffixes) for deciding the weighting.
    if (grepl("^1.:1.", treatment_clean)) {
      dat <- dat %>%
        mutate(
          Arithmetic = (SCC + SCL) / 2,
          Harmonic = 1 / (0.5 * (1 / SCC) + 0.5 * (1 / SCL))
        )
    } else if (intercropTreatment == "1T:3F") {
      dat <- dat %>%
        mutate(
          Arithmetic = (0.5 * SCC + 1.5 * SCL) / 2,
          Harmonic = 1 / (0.25 * (1 / SCC) + 0.75 * (1 / SCL))
        )
    } else {
      dat <- dat %>%
        mutate(
          Arithmetic = (0.5 * SCL + 1.5 * SCC) / 2,
          Harmonic = 1 / (0.25 * (1 / SCL) + 0.75 * (1 / SCC))
        )
    }
    
    return(dat)
  })
  
  return(dataComb)
}


calcWeeds <- function(data, decreasing = FALSE){
  modWeeds <- lmer(W ~ Treatment + (1|Block), data = data)

  nonNormal <- shapiro.test(residuals(modWeeds))$p.value < 0.05
  unequalVariance <- bartlett.test(residuals(modWeeds) ~ data$Treatment)$p.value < 0.05
  
  newDat <- data
  if(nonNormal | unequalVariance){
    bc <- boxcox(data$W ~ data$Treatment, lambda = seq(-5, 5, 1/10))
    lambda <- bc$x[which.max(bc$y)]
    if(lambda > -0.3 & lambda < 0.3){
      newDat$W <- log(newDat$W)
    }else{
      newDat$W <- newDat$W^(lambda)  
    }
    
    modWeeds <- lmer(newDat$W ~ (1|Block) + Treatment, data = newDat)
    nonNormal <- shapiro.test(residuals(modWeeds))$p.value < 0.05
    unequalVariance <- bartlett.test(residuals(modWeeds) ~ newDat$Treatment)$p.value < 0.05
    if(nonNormal | unequalVariance){
      cat("Cannot guarantee normal distribution and/or equal variances. Please manually check for these assumptions. \n")
    }
  }
  
  cat(paste("p-value = ", summary(aov(newDat$W ~ (1|Block) + Treatment, data = newDat))[[1]]$`Pr(>F)`[1], "\n", sep = ""))
  
  PHWeeds <- emmeans(modWeeds, list(pairwise ~ Treatment), adjust = "tukey")
  CLDWeeds <- cld(PHWeeds$emmeans,
                    Letters = letters,
                    decreasing = decreasing)
  
  return(CLDWeeds)
  
  
}

calcWeedsGrouped <- function(data){
  modWeeds <- lmer(W ~ Group + (1|Block), data = data)
  nonNormal <- shapiro.test(residuals(modWeeds))$p.value < 0.05
  unequalVariance <- bartlett.test(residuals(modWeeds) ~ data$Group)$p.value < 0.05
  
  newDat <- data
  if(nonNormal | unequalVariance){
    bc <- boxcox(data$W ~ data$Group, lambda = seq(-5, 5, 1/10))
    newDat$WeedBiomass <- newDat$W^(bc$x[which.max(bc$y)])
    modWeeds <- lmer(newDat$W ~ (1|Block) + Group, data = newDat)
    nonNormal <- shapiro.test(residuals(modWeeds))$p.value < 0.05
    unequalVariance <- bartlett.test(residuals(modWeeds) ~ newDat$Group)$p.value < 0.05
    if(nonNormal | unequalVariance){
      cat("Cannot guarantee normal distribution and/or equal variances. Please manually check for these assumptions. \n")
    }
  }
  
  cat(paste("p-value = ", summary(aov(newDat$W ~ (1|Block) + Group, data = newDat))[[1]]$`Pr(>F)`[1], "\n", sep = ""))
  
  PHWeeds <- emmeans(modWeeds, list(pairwise ~ Group), adjust = "tukey")
  CLDWeeds <- cld(PHWeeds$emmeans,
                  Letters = letters,
                  decreasing = TRUE)
  return(CLDWeeds)
}

predictWeeds <- function(dataWeeds, all = FALSE){
  sole2022 <- c("B", "R", "T", "W", "L", "P", "F")
  sole2023A <- c("T", "T+", "F", "F+")
  sole2023B <- c("T", "T-25", "T-375", "F", "F-25", "F-375")
  sole2024 <- c("T", "F")
  dataWeedsSC <- dataWeeds %>% 
    filter(Treatment %in% c(sole2022, sole2023A, sole2023B, sole2024))
  dataWeedsIC <- dataWeeds %>% 
    filter(!Treatment %in% c(sole2022, sole2023A, sole2023B, sole2024))

  dataWeedsICSplit <- split(dataWeedsIC, dataWeedsIC$Treatment)
  dataWeedsICSplitPred <- calcArithmeticHarmonic(dataWeedsICSplit, dataWeedsSC, all)
  dataWeedsICPred <- bind_rows(dataWeedsICSplitPred)

  lmArithmetic <- lm(W ~ Arithmetic, data = dataWeedsICPred)
  lmHarmonic <- lm(W ~ Harmonic, data = dataWeedsICPred)
  
  dataWeedsICPredLong <- dataWeedsICPred %>% 
  pivot_longer(cols = c(Arithmetic, Harmonic), names_to = "Model", values_to = "Predicted")
  dataWeedsICPredLong <- mutate(dataWeedsICPredLong, Treatment = factor(Treatment))
  plotWeedPred <- ggplot(data = dataWeedsICPredLong, aes(x = Predicted, y = W, group_by = Model, color = Model)) +
    geom_point(size = 6, shape = 1, stroke = 2) + 
    geom_abline(intercept = 0, slope = 1,
                size = 2, 
                linetype = "dashed") +
    geom_function(fun = function(x)return(summary(lmArithmetic)$coefficients[1,1] + summary(lmArithmetic)$coefficients[2,1] * x),
                  col = "#F8766D",
                  size = 2) +
    geom_function(fun = function(x)return(summary(lmHarmonic)$coefficients[1,1] + summary(lmHarmonic)$coefficients[2,1] * x),
                  col = "#00BFC4",
                  size = 2) +
    theme_bw(base_size = 30) +
    labs(y = bquote("Observed weed biomass (g "~m^-2~")"),
         x = bquote("Predicted weed biomass (g "~m^-2~")"),
         title = "Predicted and observed weed biomass") +
    scale_shape_manual(values = 1:nlevels(dataWeedsICPredLong$Treatment))
  
  predWeeds2022Long <- dataWeedsICPred %>% 
    pivot_longer(cols = c("W", "Arithmetic", "Harmonic"), names_to = "Type", values_to = "WeedBiomass")
  
  predWeeds2022Long2 <- na.omit(predWeeds2022Long)
  modWeedPred <- lmer(WeedBiomass ~ Type + (1|Block), data = predWeeds2022Long2)
  #browser()
  nonNormal <- shapiro.test(residuals(modWeedPred))$p.value < 0.05
  unequalVariance <- bartlett.test(residuals(modWeedPred) ~ predWeeds2022Long2$Type)$p.value < 0.05
  
  newDat <- predWeeds2022Long
  if(nonNormal | unequalVariance){
    bc <- boxcox(predWeeds2022Long$WeedBiomass ~ predWeeds2022Long$Type, lambda = seq(-5, 5, 1/10))
    modVal <- bc$x[which.max(bc$y)]
    if(modVal < 0.2 & modVal > -0.2){
      newDat$WeedBiomass <- log(newDat$WeedBiomass)
    }else{
      newDat$WeedBiomass <- newDat$WeedBiomass^(bc$x[which.max(bc$y)])
    }
    newDat2 <- na.omit(newDat)
    modWeedPred <- lmer(WeedBiomass ~ (1|Block) + Type, data = newDat2)
    nonNormal <- shapiro.test(residuals(modWeedPred))$p.value < 0.05
    unequalVariance <- bartlett.test(residuals(modWeedPred) ~ newDat2$Type)$p.value < 0.05
    if(nonNormal | unequalVariance){
      cat("Cannot guarantee normal distribution and/or equal variances. Please manually check for these assumptions. \n")
    }
  }

  
    return(list(dataWeedsICPred, plotWeedPred))
}
