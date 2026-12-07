
library(dplyr)

load("./Results/PacNWBpTracks_1-500.RData")

# do the whales travel a reasonable distance?

df$Speed <- df$Displacement/((df$Dive.Dur + df$Surface.Dur)/(60*60))

for (i in 1:500){
  
  wdf <- df[df$ID == i, ]

  speeds <- wdf$Displacement/(wdf$Dive.Dur + wdf$Surface.Dur)
  
  print(max(na.omit(speeds)))
#  print(which(na.omit(speeds)>5))
  
 # hist(speeds)
#  abline(v=5, col = "red")
  
  }

# does the distribution of locations match the underlying density surface?

ggplot(df) +
  geom_bin2d(aes(x=X,y=Y))

