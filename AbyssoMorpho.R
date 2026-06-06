###################################
#Title: Abyssochrysos Morphological Analysis & Figure Making
#Author: Melissa Betters
###################################

#Set working directory
setwd(choose.dir())
#Select Abyssochrysos Project
morph_csv <- read.csv("Abysso_morphometrics_Github.csv", header = TRUE, na.strings = "NA")
#Check:
summary(morph_csv)
is.data.frame(morph_csv)

colnames(morph_csv)
#[1] "sp"        "sampleid"  "location"  "L_shell"   "L_3"       "W_shell"   "L_ap"      "W_ap"     
#[9] "suture"    "angle"     "wl_shell"  "wl_ap"     "rel_sut"   "ave_whorl" "LoverW"    "Wap_wbody"

#Column Definitions:
#sp = species
#sampleid = arbitrary identification code
#location = country from which specimen was sampled
#L_shell: Raw length measurement of whole shell
#L_3: Length from the bottom of aperture to the top of the third teleoconch whorl (last 3 whorls of shell)
#W_shell: Shell length from aperture suture to opposite body whorl keel
#L_ap: Length of the aperture from tip to tip
#W_ap: Width of the aperture at widest point
#suture: Raw measurement of suture depth
#angle: Apical angle of the shell
#wl_shell: Width-over-length ratio of shell (calculated from L_3 and W_shell)
#rel_sut: Relative suture depth, calculated by dividing suture by W_shell
#ave_whorl: L_3 divided by 3
#LoverW: Length-over-width ratio of shell (calculated form L_3 and W_shell)
#Wap_wbody: Width of aperture divided by the width of the shell (to give a proxy measure of how large or small the aperture is)


install.packages("car")
install.packages("vegan")
install.packages("ggplot2")
install.packages("devtools")
install.packages("ggcorrplot")
install.packages("ade4")
install.packages("multcompView")
install.packages("gclus")
install.packages("ape")
install.packages("lattice")
install.packages("GGally")
install.packages("gsw")
install.packages("dplyr")
install.packages("gridExtra")
install.packages("RColorBrewer")
install.packages("ggpubr")
install.packages("ISLR")
install.packages("pals")
install.packages("tidyverse")
install.packages("svglite")

library(car)
library(vegan)
library(tidyverse)
library(devtools)
library(ggcorrplot)
library(ade4)
library(multcompView)
library(gclus)
library(ape)
library(lattice)
library(GGally)
library(gsw)
library(dplyr)
library(gridExtra)
library(RColorBrewer)
library(ggpubr)
library(ISLR)
library(pals)
library(svglite)


###################################
#Data Cleaning
###################################

#Change columns to correct object types for analyses
morph_csv$sp <- as.factor(morph_csv$sp)
morph_csv$location <- as.factor(morph_csv$location)

#Check
summary(morph_csv)
summary(morph_csv$sp)

#############################################################################
#Comparison Box Plots
#############################################################################

#Remove missing data 
colnames(morph_csv)
morph.na <- drop_na(morph_csv, sp)
#select variables of interest:
morph.na <- morph.na[,c(1,5,6,7,8,10,11,12,13)]
summary(morph.na)
numeric.na <- morph.na[, sapply(morph.na, is.numeric)]

#Calculate average across all specimens
morph_l3 <- morph.na[,c(1,2)]
morph_l3 <- na.omit(morph_l3)
mean(morph_l3$L_3)
#14.14557

#Shell Length (3 whorls)
ggplot(data = morph.na) +
  geom_boxplot(aes(x = L_3, y = sp, fill = sp)) +
  scale_size_continuous(c(0,17))+
  geom_vline(xintercept=14.14557, linetype="dashed") +
  coord_flip() +
  xlab("Shell Length (3 whorls, mm)") +
  ylab("Species") +
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust= 1, size = 12),
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA),
    panel.background = element_rect(fill = "white"))


#Calculate average across all specimens
colnames(morph.na)
morph_swl <- morph.na[,c(1,7)]
morph_swl <- na.omit(morph_swl)
mean(morph_swl$wl_shell)
#0.4713514

#W/L Shell
ggplot(data = morph.na) +
  geom_boxplot(aes(x = wl_shell, y = sp, fill = sp)) +
  geom_vline(xintercept=0.4713514, linetype="dashed") +
  coord_flip() +
  xlab("Shell Width / Length (3 whorls)") +
  ylab("Species") +
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust= 1, size = 12),
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA),
    panel.background = element_rect(fill = "white"))


#Calculate average across all specimens
morph_awl <- morph.na[,c(1,8)]
morph_awl <- na.omit(morph_awl)
summary(morph_awl)
mean(morph_awl$wl_ap)
#0.6608928

#W/L Aperture
ggplot(data = morph.na) +
  geom_boxplot(aes(x = wl_ap, y = sp, fill = sp)) +
  geom_vline(xintercept=0.6577841, linetype="dashed") +
  coord_flip() +
  xlab("Aperture Width / Length") +
  ylab("Species") +
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust= 1, size = 12),
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA),
    panel.background = element_rect(fill = "white"))

#Calculate average across all specimens
colnames(morph.na)
morph_relsut <- morph.na[,c(1,9)]
morph_relsut <- na.omit(morph_relsut)
mean(morph_relsut$rel_sut)
#0.04550637

#Relative suture depth
ggplot(data = morph.na) +
  geom_boxplot(aes(x = rel_sut, y = sp, fill = sp)) +
  geom_vline(xintercept=0.04550637, linetype="dashed") +
  coord_flip() +
  xlab("Suture Depth (% of width)") +
  ylab("Species") +
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust= 1, size = 12),
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA),
    panel.background = element_rect(fill = "white"))

#Calculate average across all specimens
colnames(morph.na)
morph_angle <- morph.na[,c(1,6)]
morph_angle <- na.omit(morph_angle)
morph_angle$angle <- as.numeric(morph_angle$angle)
summary(morph_angle)
mean(morph_angle$angle)
#15.16279

#Shell Angle
ggplot(data = morph.na) +
  geom_boxplot(aes(x = angle, y = sp, fill = sp)) +
  geom_vline(xintercept=15.16279, linetype="dashed") +
  coord_flip() +
  xlab("Shell Angle") +
  ylab("Species") +
  theme(
    legend.title = element_blank(),
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust= 1, size = 12),
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 12),
    panel.border = element_rect(colour = "black", fill = NA),
    panel.background = element_rect(fill = "white"))

#----------------
#END
#----------------