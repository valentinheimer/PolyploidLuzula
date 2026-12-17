# # Pophelper
# # install dependencies
# install.packages(c("ggplot2","gridExtra","label.switching","tidyr","remotes"),repos="https://cloud.r-project.org")
# # install pophelper package from GitHub
# remotes::install_github('royfrancis/pophelper')
# load library for use
library(pophelper)
library(gridExtra)

# check version
packageDescription("pophelper", fields="Version")

setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/STRUCTURE/ALL")
export_path = "./out_Pophelper"
# read STRUCTURE files
sfiles <- list.files("out_STR/", full.names=T)
slist <- readQ(files=sfiles, indlabfromfile=T)


# check imported files
# check class of ouput
class(slist)
# view head of first converted file
head(slist[[1]])
# qlist attributes
attributes(slist)
# dataframe attributes
attributes(slist[[1]])

# produce summar/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/STRUCTURE/R70y table and export to wd
tr1 = tabulateQ(slist)
sr1 <- summariseQ(tr1)
summariseQ(tr1, writetable=TRUE, exportpath = export_path)



# produce Evanno plot
p <- evannoMethodStructure(data=sr1,exportplot=T,returnplot=T,writetable=T,exportpath = export_path, width = 8, height = 8, basesize = 5,xaxisbreaks = c(2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18), imgtype = "pdf")



# produce Evanno plot without K2 (sometmes clearer if K2 has way higher deltaK than the other K)
sr1_noK2 = sr1[sr1$k != 1, ]
p <- evannoMethodStructure(data=sr1_noK2,exportplot=T,returnplot=T,writetable=T,exportpath = export_path, outputfilename = "evannoMethodStructure_noK2", width = 8, height = 8, basesize = 5,xaxisbreaks = c(3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18), imgtype = "pdf")


