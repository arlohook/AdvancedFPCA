# read in Gait 120
library(readxl)
library(tidyverse)

setwd("./Claude Copy")


fld.tags = c("001_to_010", "011_to_020", "0021_to_030", "031_to_040", "041_to_050", "051_to_060",
             "061_to_070", "071_to_080", "081_to_090", "091_to_100", "101_to_110", "111_to_120")
folders = paste0("Gait120_", fld.tags)
sub.folders = paste0("S",sprintf("%03d", 1:120))

full.dir = paste0("./Gait120/", rep(folders, each = 10),"/", sub.folders, "/JointAngle/LevelWalking")


fnames = unlist(lapply(sapply(full.dir, function(i){list.dirs(i)[-1]}), function(n){unlist(sapply(n, function(t){list.files(t, full.names = T)}))}))

hmm = read.table(fnames[1], skip = 10, header = T)


meta = data.frame(Subject = factor(stringr::str_extract(fnames, "S\\d{3}")),
                  Trial   = as.numeric(stringr::str_extract(fnames, "(?<=Trial)\\d+")),
                  Step    = as.numeric(stringr::str_extract(fnames, "(?<=step)\\d+")),
                  Ind = 1:length(fnames))

rownames(meta) = NULL


demogs <- read_excel("Gait120/Subject_Demographics.xlsx")
demogs$Subject = factor(demogs$Subject)

meta = left_join(meta, demogs, by = "Subject")
meta$Subject = droplevels(meta$Subject)

Data = lapply(fnames, function(i){read.table(i, skip = 10, header = T)})


# create meta data
meta$Stride_Time = sapply(Data, function(x){max(x$time) - min(x$time)})

# get hip knee and ankle flexion

hip_flex_r <- do.call(cbind, lapply(Data, function(x){
  
  approx(x$time, y = x$hip_flexion_r, n = 101)$y
}))

knee_angle_r <- do.call(cbind, lapply(Data, function(x){
  
  approx(x$time, y = x$knee_angle_r, n = 101)$y*-1
}))

ankle_angle_r <- do.call(cbind, lapply(Data, function(x){
  
  approx(x$time, y = x$ankle_angle_r, n = 101)$y
}))

par(mfrow = c(1,3))
matplot(hip_flex_r, type = 'l')
matplot(knee_angle_r, type = 'l')
matplot(ankle_angle_r, type = 'l')

Gait120 = list("Meta" = meta,
               "Data" = list("Hip" = hip_flex_r, "Knee" = knee_angle_r, "Ankle" = ankle_angle_r))

saveRDS(Gait120, "Gait120.rds")

