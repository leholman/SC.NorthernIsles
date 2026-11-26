setwd("C:/Users/je391/OneDrive - University of Exeter/PhD/Data/Northern Isles/Bacon") 

library(rbacon)

############### GEOCRONR version ###############################################################

#geochron R version - In this lipd file, the UCIAMS date at 667.5 is not present because it throws off the age model
#As such, the age model is produced manually for the plots, and that date is added in. 

Bacon(PC012_lpd_foram_storeg_new_DR_no_UCAIMS_reworked, 
                          chron.num = 1,
                          lab.id.var = "laboratory ID",  
                          age.14c.var = "age",
                          age.14c.uncertainty.var = "ageerror", 
                          reservoir.age.14c.var = "deltar",
                          reservoir.age.14c.uncertainty.var = "deltarerror",
                          rejected.ages.var = NULL,
                          age.var=NULL,
                          age.uncertainty.var = NULL,
                          depth.var = "depth",
                          bacon.thick=30, 
                          ssize=1.2e6,
                          slump = c(222,228), 
                          d.by=0.5, 
                          d.max = 765)

########################### BACON VERSION ########################################################################

#bacon version (for producing age model as you cant add points manually on the geochronR version).
#This version adds the UCAIMS date at 667.5 manually, and uses a DR of 152+- 157


### UCAMS removed and added manually (storeg included), 30 thick, 12 million itterations, 326+-166 DR for Zurich, 152+-157 for UCAMS
Bacon("fbapc012baconstoregga_9", rotate.axes=TRUE, title.location="topright", thick = 30, ssize=1.2e6, slump = c(228,222),remember=FALSE, d.by=0.5)

agedepth(rotate.axes=TRUE, title.location="topright", xaxs="i", prior.fontsize=0.6)

add.dates(12320, 52, 667.5, cc=2, delta.R = 152, delta.STD =157, rotate.axes=TRUE, pch = 4)
      
#######################################################################################################################
###### accumulation rate plots #######################################################################################
#######################################################################################################################

#accrate ghost graph
### mean median range etc
par(mfrow=c(1,1))
accrate.age.ghost(cmyr=TRUE, plot.median = FALSE, acc.lim = c(0,0.1), mean.lty = 1, age.lim = c(0,14881))      




?accrate.age
#, acc.lim = c(0,3.8)