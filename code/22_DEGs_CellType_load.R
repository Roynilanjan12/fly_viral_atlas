# Before running, set your working directory to the folder where your data is stored
# with setwd("..."). The file paths below use file names only, so keep the data files there.
library(tidyverse)

# Load each tissue's cell-type DEG table and add a readable tissue label.
antenna_ct <- read_csv("data/DEGs/DEGs_CT_antenna.csv")
antenna_ct$tissue <- "Antenna"
bodywall_ct <- read_csv("data/DEGs/DEGs_CT_bodywall.csv")
bodywall_ct$tissue <- "Bodywall"
fatbody_ct <- read_csv("data/DEGs/DEGs_CT_fatbody.csv")
fatbody_ct$tissue <- "Fatbody"
gut_ct <- read_csv("data/DEGs/DEGs_CT_gut.csv")
gut_ct$tissue <- "Gut"
haltere_ct <- read_csv("data/DEGs/DEGs_CT_haltere.csv")
haltere_ct$tissue <- "Haltere"
head_ct <- read_csv("data/DEGs/DEGs_CT_head.csv")
head_ct$tissue <- "Head"
heart_ct <- read_csv("data/DEGs/DEGs_CT_heart.csv")
heart_ct$tissue <- "Heart"
leg_ct <- read_csv("data/DEGs/DEGs_CT_leg.csv")
leg_ct$tissue <- "Leg"
malpighiantubule_ct <- read_csv("data/DEGs/DEGs_CT_malpighiantubule.csv")
malpighiantubule_ct$tissue <- "Malpighian tubule"
oenocyte_ct <- read_csv("data/DEGs/DEGs_CT_oenocyte.csv")
oenocyte_ct$tissue <- "Oenocyte"
ovary_ct <- read_csv("data/DEGs/DEGs_CT_ovary.csv")
ovary_ct$tissue <- "Ovary"
proboscis_ct <- read_csv("data/DEGs/DEGs_CT_proboscis.csv")
proboscis_ct$tissue <- "Proboscis"
wholebody_ct <- read_csv("data/DEGs/DEGs_CT_wholebody.csv")
wholebody_ct$tissue <- "Body"
wing_ct <- read_csv("data/DEGs/DEGs_CT_wing.csv")
wing_ct$tissue <- "Wing"

# Combine the tissue tables so downstream scripts can filter one shared CT object.
CT <- rbind(antenna_ct,bodywall_ct,fatbody_ct,gut_ct,haltere_ct,head_ct,heart_ct,leg_ct,malpighiantubule_ct,oenocyte_ct,ovary_ct,proboscis_ct,wholebody_ct,wing_ct)
#CT <- rbind(antenna_ct,bodywall_ct,fatbody_ct,gut_ct,haltere_ct,head_ct,heart_ct,leg_ct,malpighiantubule_ct,oenocyte_ct,proboscis_ct,wholebody_ct,wing_ct)


