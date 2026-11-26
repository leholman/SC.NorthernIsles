library(rbacon)
setwd("C:/Users/jearland/OneDrive - Maynooth University/PhD_onedrive_copy/PhD/Data/Northern Isles/GC017 DATASETS/GeochronR outputs/Bacon")

Bacon("Scapa_Flow_GC017_august_2025_holocene_corrections", thick=5, mem.strength=30, d.by=0.1, d.min = 0, d.max = 291, ssize=50000, acc.shape=2, acc.mean=50, cc=2)


########## plotting the ghost graph - THIS IS WHAT IS PUT ON TOP OF THE AGE MODEL

par(mfrow=c(1,1))
accrate.age.ghost(cmyr=TRUE, plot.median = FALSE, acc.lim = c(0,0.23), mean.lty = 1, age.lim = c(0,13379))      




#### extract accumulation rates in cm/yr against depth ###########
mydepths <- seq(0, 291, by=1)
means <- c()
medians <- c()
min95 <- c()
max95 <- c()

for(i in 1:length(mydepths)) {
  
  ages <- accrate.depth(mydepths[i], cmyr = TRUE)
  means[i] <- mean(ages)
  
  qu <- quantile(ages, c(.025, .5, .975))
  
  min95[i] <- qu[1]
  medians[i] <- qu[2]
  
  max95[i] <- qu[3]
}

savethis <- cbind(mydepths, min95, max95, medians, means)


write.table(savethis, "GC017_accrates_holocene_corrections_cmyr.txt")


#MANUAL PLOT--- NOT USED IN PUBLICATION -------------------------------------------------------------------
########## plot the mm/year dates against depth #######

library(readxl)
library(ggplot2)

### manually converted cm/yr to mm/yr in excel by multiplying cmyr by 10

#read in data
GC017_acc_rate_mm_yr <- read_excel("C:/Users/jearland/OneDrive - Maynooth University/PhD_onedrive_copy/PhD/Data/Northern Isles/GC017 DATASETS/GeochronR outputs/GC017_acc_rate_mm_yr.xlsx")

#
ggplot(GC017_acc_rate_mm_yr, aes(x = median_mm_yr, y = depth_cm)) +
  geom_ribbonh(aes(xmin = min95_mm_yr, xmax = max95_mm_yr), fill = "lightgrey", alpha = 0.5) +
  geom_lineh(color = "red", size = 1) +
  scale_x_continuous(limits=c(0,6), breaks=seq(0,6, by=1), expand=c(0,0))+
  scale_y_reverse(limits=c(300,0), breaks = seq(0, 300, by = 20), expand = c(0,0)) +  # Depth increases downward
  labs(
    x = "Accumulation Rate (mm/year)",
    y = "Depth (cm)",
  )

p<-ggplot(GC017_acc_rate_mm_yr) +
  geom_ribbonh(aes(y= depth_cm, xmin = min95_mm_yr, xmax = max95_mm_yr), fill = "lightgrey", alpha = 0.5) +
  geom_lineh(aes(x = min95_mm_yr, y = depth_cm),color = "black", size = 0.5, linetype="dashed") +
  geom_lineh(aes(x = max95_mm_yr, y = depth_cm),color = "black", size = 0.5, linetype="dashed") +
  geom_lineh(aes(x = median_mm_yr, y = depth_cm),color = "red", size = 1) +
  scale_x_continuous(limits=c(0,6), breaks=seq(0,6, by=1), expand=c(0,0))+
  scale_y_reverse(limits=c(300,0), breaks = seq(0, 300, by = 20), expand = c(0,0)) +  # Depth increases downward
  labs(
    x = "Accumulation Rate (mm/year)",
    y = "Depth (cm)",
  )

print(p)


# Save as PDF, 7.8" x 5.5"
ggsave("GC017_accumulation_rate_plot.pdf", plot = p, width = 2, height = 7.8, units = "in")