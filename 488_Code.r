library(runjags)
library(ggplot2)
library(dplyr)

msk_data <- read.delim("~/Desktop/MATH-488S/Project/msk_impact_2017_clinical_data.tsv")
msk_data


##### Data Cleaning

msk_data$Study.ID <- NULL
msk_data$Sample.ID <- NULL
msk_data$Metastatic.Site <- NULL
msk_data$Patient.ID <- NULL
msk_data$Patient.s.Vital.Status <- NULL

msk_data <- na.omit(msk_data)
table(msk_data$Cancer.Type)

breast <- msk_data %>%
  filter(msk_data$Cancer.Type=="Breast Cancer")

breast$Cancer.Type <- NULL
breast$Primary.Tumor.Site<- NULL

breast$Cancer.Type.Detailed <- as.numeric(as.factor(breast$Cancer.Type.Detailed))
breast$Matched.Status <- as.numeric(as.factor(breast$Matched.Status))
breast$Oncotree.Code <- as.numeric(as.factor(breast$Oncotree.Code))
breast$Overall.Survival.Status <- as.numeric(as.factor(breast$Overall.Survival.Status))
breast$Sample.Class <- as.numeric(as.factor(breast$Sample.Class))
breast$Sample.Collection.Source <- as.numeric(as.factor(breast$Sample.Collection.Source))
breast$Sample.Type <- as.numeric(as.factor(breast$Sample.Type))
breast$Sex <- as.numeric(as.factor(breast$Sex))
breast$Smoking.History <- as.numeric(as.factor(breast$Smoking.History))
breast$Somatic.Status <- as.numeric(as.factor(breast$Somatic.Status))
breast$Specimen.Preservation.Type <- as.numeric(as.factor(breast$Specimen.Preservation.Type))
breast$Specimen.Type <- as.numeric(as.factor(breast$Specimen.Type))

breast$Overall.Survival..Months. <- log(breast$Overall.Survival..Months.)

# Simple Linear Regression

modelString <- "
model {
  ## sampling
  for (i in 1:N){
    y[i] ~ dnorm(beta0 + beta1*Cancer.Type.Detailed[i] + beta2*DNA.Input[i] +
                   beta3*Fraction.Genome.Altered[i] + beta4*Matched.Status[i] +
                   beta5*Mutation.Count[i] + beta6*Oncotree.Code[i] +
                   beta7*Overall.Survival.Status[i], beta8*Sample.Class[i] +
                   beta9*Sample.Collection.Source[i], beta10*Number.of.Samples.Per.Patient[i] +
                   beta11*Sample.coverage[i], beta12*Sample.Type[i], beta12*Sex[i] +
                   beta13*Smoking.History[i], beta14*Somatic.Status[i], beta15*Specimen.Preservation.Type[i] +
                   beta16*Specimen.Type[i], beta17*TMB..nonsynonymous.[i], beta18*Tumor.Purity[i], invsigma2)
  }
  ## priors
  beta0 ~ dnorm(mu0, g0)
  beta1 ~ dnorm(mu1, g1)
  beta2 ~ dnorm(mu2, g2)
  beta3 ~ dnorm(mu3, g3)
  beta4 ~ dnorm(mu4, g4)
  beta5 ~ dnorm(mu5, g5)
  beta6 ~ dnorm(mu6, g6)
  beta7 ~ dnorm(mu7, g7)
  beta8 ~ dnorm(mu8, g8)
  beta9 ~ dnorm(mu9, g9)
  beta10 ~ dnorm(mu10, g10)
  beta11 ~ dnorm(mu11, g11)
  beta12 ~ dnorm(mu12, g12)
  beta13 ~ dnorm(mu13, g13)
  beta14 ~ dnorm(mu14, g14)
  beta15 ~ dnorm(mu15, g15)
  beta16 ~ dnorm(mu16, g16)
  beta17 ~ dnorm(mu17, g17)
  beta18 ~ dnorm(mu18, g18)
  invsigma2 ~ dgamma(a, b)
  sigma <- sqrt(pow(invsigma2, -1))
}
"

y = as.vector(breast$Overall.Survival.Months)
x_cancer_type_detailed = as.vector(breast$Cancer.Type.Detailed)
x_data_input = as.vector(breast$DNA.Input)
x_fraction_genome_altered = as.vector(breast$Fraction.Genome.Altered)
x_matched_status = as.vector(breast$Matched.Status)
x_mutation_count = as.vector(breast$Mutation.Count)
x_oncotree_code = as.vector(breast$Oncotree.Code)
x_overall_survival_status = as.vector(breast$Overall.Survival.Status)
x_sample_class = as.vector(breast$Samples.Class)
x_sample_collection_source = as.vector(breast$Sample.Collection.Source)
x_per_patient = as.vector(breast$Number.of.Samples.Per.Patient)
x_sample_coverage = as.vector(breast$Sample.coverage)
x_sample_type = as.vector(breast$Sample.Type)
x_sex = as.vector(breast$Sex)
x_history = as.vector(breast$Smoking.History)
x_somatic_status = as.vector(breast$Somatic.Status)
x_specimen_type = as.vector(breast$Specimen.Preservation.Type)
x_type = as.vector(breast$Specimen.Type)
x_tmb_nonsymonymous = as.vector(breast$TMB..nonsynonymous.)
x_tumor_purity = as.vector(breast$Tumor.Purity)
N = length(y)


the_data <- list("y" = y, "Cancer.Type.Detailed" = x_cancer_type_detailed,
                 "DNA.Input" = x_data_input, "Fraction.Genome.Altered" = x_fraction_genome_altered,
                 "Matched.Status" = x_matched_status, "Mutation.Count" = x_mutation_count,
                 "Oncotree.Code" = x_oncotree_code, "Overall.Survival.Status" = x_overall_survival_status,
                 "Sample.Class" = x_sample_class, "Sample.Collection.Source" = x_sample_collection_source,
                 "Number.of.Samples.Per.Patient" = x_per_patient, "Sample.coverage" = x_sample_coverage,
                 "Sample.Type" = x_sample_type , "Sex" = x_sex, "Smoking.History" = x_history,
                 "Somatic.Status" = x_somatic_status, "Specimen.Preservation.Type" = x_specimen_preservation_type, 
                 "Specimen.Type" = x_specimen_type, "TMB..nonsynonymous." = x_tmb_nonsymonymous,
                 "Tumor.Purity" = x_tumor_purity, "N" = N,
                 "mu0" = 0, "g0" = 1, "mu1" = 0, "g1" = 1,
                 "mu2" = 0, "g2" = 1, "mu3" = 0, "g3" = 1,
                 "mu4" = 0, "g4" = 1, "mu5" = 0, "g5" = 1,
                 "mu6" = 0, "g6" = 1, "mu7" = 0, "g7" = 1,
                 "mu8" = 0, "g8" = 1, "mu9" = 0, "g9" = 1,
                 "mu10" = 0, "g10" = 1, "mu11" = 0, "g11" = 1,
                 "mu12" = 0, "g12" = 1, "mu13" = 0, "g13" = 1, 
                 "mu14" = 0, "g14" = 1, "mu15" = 0, "g15" = 1,
                 "mu16" = 0, "g16" = 1, "mu17" = 0, "g17" = 1,
                 "mu18" = 0, "g18" = 1, 
                 "a" = 1, "b" = 1)


initsfunction <- function(chain){
  .RNG.seed <- c(1,2)[chain]
  .RNG.name <- c("base::Super-Duper",
                 "base::Wichmann-Hill")[chain]
  return(list(.RNG.seed=.RNG.seed,
              .RNG.name=.RNG.name))
}


posterior_MLR <- run.jags(modelString,
                          n.chains = 2,
                          data = the_data,
                          monitor = c("beta0", "beta1", "beta2",
                                      "beta3", "beta4", "beta5",
                                      "beta6", "beta7", "beta8",
                                      "beta9", "beta10", "beta11",
                                      "beta12", "beta13", "beta14",
                                      "beta15", "beta16", "beta17",
                                      "beta18", "sigma"),
                          adapt = 1000,
                          burnin = 5000,
                          sample = 5000,
                          thin = 1,
                          inits = initsfunction)

summary(posterior_MLR)

