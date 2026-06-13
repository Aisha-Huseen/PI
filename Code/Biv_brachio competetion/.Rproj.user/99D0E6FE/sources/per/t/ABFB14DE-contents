#libraries

library(dplyr)
library(divDyn)
library(stringr)
library(fossilbrush)
library(car) #for regression lines
data(stages)
data(keys)



#set work directory 

setwd("C:/Users/aisha/Desktop/paleobiology FAU/SECONDE SEMESTER/project implementation")




#read  Brachiopods data set

Brach <- read.csv("Data/pbdb_data brach.csv" , header = TRUE)

#view Brach

View(Brach)

#read bivalve data set

Biv <- read.csv("Data/pbdb_data biv.csv" , header = TRUE)

#view Biv

View(Biv)



#data cleaning, delete subgenus names and occurences cannot be assigned to stages

unique(Brach$identified_rank) #what ranks do we have
 unique(Biv$identified_rank)


 unique(Brach$accepted_rank) #what ranks do we have
 unique(Biv$accepted_rank)

#Omit subgenus coloums from both


Biv <- Biv[, -c(26,27)]
Brach <- Brach[, -c(26,27)]

#omit terrestrial Bivalves
unique(Biv$taxon_environment)


#explanatin environment of the taxa
Biv <- Biv[!grepl("freshwater", Biv$taxon_environment), ]

#check uncertainty of taxonomy in primary resolution column

unique(Biv$primary_reso)


#delete the " in the primary resolution and ? and other ones.
#for Biv
Biv <- Biv[!Biv$primary_reso %in% c("?", "aff.", "cf.", "ex gr.", "informal"), ] 

#for Brach
Brach <- Brach[!Brach$primary_reso %in% c("?", "aff.", "cf.", "ex gr.", "informal"), ]



#entries of genus

unique(Biv$genus)
unique(Brach$genus)

#omit subgenus name from genus  column using word function 

Biv$genus <- word(Biv$genus, 1)
Brach$genus <- word(Brach$genus, 1)

#omit empty entries

Biv <- Biv[Biv$genus != "", ]
Brach<- Brach[Brach$genus != "", ]



#see what is in the life_habit column in Biv

unique(Biv$life_habit)

#correct entries for epifaunal

Biv[which(Biv$life_habit == "low-level epifaunal"),"life_habit"]<-"epifaunal"

Biv[which(Biv$life_habit == "epifaunal"),"life_habit"]<-"epifaunal"  #correct this aaa

Biv[which(Biv$life_habit == "epifaunal, solitary"),"life_habit"]<-"epifaunal"


Biv[which(Biv$life_habit == "epifaunal, gregarious"),"life_habit"]<-"epifaunal"

Biv[which(Biv$life_habit == "intermediate-level epifaunal, gregarious"),"life_habit"]<-"epifaunal"

Biv[which(Biv$life_habit == "nektobenthic"),"life_habit"]<-"epifaunal"

Biv[which(Biv$life_habit == "intermediate-level epifaunal"),"life_habit"]<-"epifaunal"

#correct entries for infaunal

Biv[which(Biv$life_habit == "boring"),"life_habit"]<-"infaunal"

Biv[which(Biv$life_habit == "semi-infaunal"),"life_habit"]<-"infaunal"

Biv[which(Biv$life_habit == "deep infaunal"),"life_habit"]<-"infaunal"

Biv[which(Biv$life_habit == "shallow infaunal"),"life_habit"]<-"infaunal"

Biv[which(Biv$life_habit == "infaunal, depth=deep"),"life_habit"]<-"infaunal"

Biv[which(Biv$life_habit == "semi-infaunal, gregarious"),"life_habit"]<-"infaunal"


#check again what we have in the life_habit
unique(Biv$life_habit) #"infaunal"  "epifaunal"



#see what is in the life_habit column in Brach
unique(Brach$life_habit)


Brach[which(Brach$life_habit == "semi-infaunal"),"life_habit"]<-"infaunal"


Brach[which(Brach$life_habit == "low-level epifaunal"),"life_habit"]<-"epifaunal"


Brach[which(Brach$life_habit == "epifaunal, gregarious"),"life_habit"]<-"epifaunal"



#now using fossilbrush to clean occurrences

#pacmacro_ranges these are for deleting unreliable occurrences

#this one to search for the rows corresponds to epifaunal 

#for Biv
prangesBiv <- pacmacro_ranges(Biv,rank="genus",srt="max_ma",end="min_ma",method="kernel") #data set of genera and max date and min dat (range), FAD LAD 

prangesBiv$FAD[which(prangesBiv$tflag0.35== 1)] <- prangesBiv$FAD95[which(prangesBiv$tflag0.35==1)]

prangesBiv$LAD[which(prangesBiv$tflag0.35== 1)] <- prangesBiv$LAD95[which(prangesBiv$tflag0.35==1)]

prangesBiv <- cbind.data.frame(genus=rownames(prangesBiv),max_ma=prangesBiv$FAD,min_ma=prangesBiv$LAD)

pflagsBiv <- flag_ranges(Biv,prangesBiv,verbose = FALSE)

Biv$fad_flag.5 <- pflagsBiv$occurrence$fad_flag.5

Biv$lad_flag.5 <- pflagsBiv$occurrence$lad_flag.5

Biv <- Biv[-which(Biv$fad_flag.5==1 | Biv$lad_flag.5==1),]

Biv <- Biv[,-which(colnames(Biv) %in% c("fad_flag.5","lad_flag.5"))]


#for Brach

prangesBrach <- pacmacro_ranges(Brach,rank="genus",srt="max_ma",end="min_ma",method="kernel")

prangesBrach$FAD[which(prangesBrach$tflag0.35== 1)] <- prangesBrach$FAD95[which(prangesBrach$tflag0.35==1)]

prangesBrach$LAD[which(prangesBrach$tflag0.35== 1)] <- prangesBrach$LAD95[which(prangesBrach$tflag0.35==1)]

prangesBrach <- cbind.data.frame(genus=rownames(prangesBrach),max_ma=prangesBrach$FAD,min_ma=prangesBrach$LAD)

pflagsBrach <- flag_ranges(Brach,prangesBrach,verbose = FALSE)

Brach$fad_flag.5 <- pflagsBrach$occurrence$fad_flag.5

Brach$lad_flag.5 <- pflagsBrach$occurrence$lad_flag.5

Brach <- Brach[-which(Brach$fad_flag.5==1 | Brach$lad_flag.5==1),]
Brach <- Brach[,-which(colnames(Brach) %in% c("fad_flag.5","lad_flag.5"))]



# assign occurrences to stages using keys
# if the late interval is empty, copy from early interval
# for Biv
Biv[which(Biv$late_interval==""),"late_interval"] <- Biv[which(Biv$late_interval==""),"early_interval"]  #If late is missing, assume it equals early

# assign early stage
Biv$early_stage <- categorize(Biv$early_interval,keys$stgInt) #It takes each value in early_interval and:
  
#Looks it up in keys$stgInt
#Finds the corresponding stage
#Returns that stage
# assign late stage

Biv$late_stage<-categorize(Biv$late_interval,keys$stgInt)


# if it cannot be assigned to a stage, or if the early and late intervals belong to two stages, delete it
Biv$early_stage[is.na(Biv$early_stage) | Biv$early_stage!=Biv$late_stage] <- NA


# delete unneeded columns and rename columns
Biv <- Biv[,-which(colnames(Biv) %in% c("late_interval","early_interval"))]

colnames(Biv)[which(colnames(Biv)=="early_stage")] <- "stage"

# convert to numeric
Biv$stage <- as.numeric(Biv$stage)






# pacmacro for Brach


Brach[which(Brach$late_interval==""),"late_interval"] <- Brach[which(Brach$late_interval==""),"early_interval"]  #If late is missing, assume it equals early

# assign early stage
Brach$early_stage <- categorize(Brach$early_interval,keys$stgInt) #It takes each value in early_interval and:

#Looks it up in keys$stgInt
#Finds the corresponding stage
#Returns that stage
# assign late stage

Brach$late_stage <- categorize(Brach$late_interval,keys$stgInt)


# if it cannot be assigned to a stage, or if the early and late intervals belong to two stages, delete it
Brach$early_stage[is.na(Brach$early_stage) | Brach$early_stage!=Brach$late_stage] <- NA


# delete unneeded columns and rename columns
Brach <- Brach[,-which(colnames(Brach) %in% c("late_interval","early_interval"))]

colnames(Brach)[which(colnames(Brach)=="early_stage")] <- "stage"

# convert to numeric
Brach$stage <- as.numeric(Brach$stage)


# save the cleaned dataset
saveRDS(Biv,"Data/Biv_pbdb.rdata")
# save the cleaned dataset
saveRDS(Brach,"Data/Brach_pbdb.rdata")




Biv$life_habit
colnames(Biv)
"life_habit" %in% colnames(Biv)


#to work with data sets
a <- Biv # bivalve dataset
b <- Brach # brachiopod dataset
c <- Brach[!Brach$order %in% c("Craniida", "Lingulida", "Terebratulida", "Rhynchonellida", "Thecideida"), ] # EXTINCT ORDERS
d <- Biv[which(Biv$class=="Bivalvia" & Biv$life_habit =="epifaunal"),] # epifaunal bivalves
e <- Biv[which(Biv$class=="Bivalvia" & Biv$life_habit =="infaunal"),] #infaunal Biv
f <- Brach[Brach$order %in% c("Craniida", "Lingulida", "Terebratulida", "Rhynchonellida", "Thecideida"), ] #extant brach







# then, use the divDyn function of the divDyn package to do calculation (Diversity dynamics metrics)

#for a,  Biv


result.a <- divDyn(a,tax="genus",bin="stage")

View(result.a)

colnames(result.a)





#for b _Brach_

result.b <- divDyn(b,tax="genus",bin="stage") 



#for c _Extinct Brach_

result.c <- divDyn(c,tax="genus",bin="stage")


#for d _epifaunal Biv_

result.d <- divDyn(d,tax="genus",bin="stage")


#for e _infaunal Biv_ just to see

result.e <- divDyn(e,tax="genus",bin="stage")


#for f , extant Brach

result.f<-divDyn(f,tax="genus",bin="stage")







#plot all brach and biv a & b


tsplot(stages, boxes=c("sys"), shading="sys" ,boxes.col=c("systemCol"),xlim=c(14:94), ylim=c(0, 600), ylab="Diversity")

 #colors suit color blind people 
 lines(stages[result.b$stage,"mid"],result.b$divRT,col="#D55E00", lwd = 2)
 lines(stages[result.a$stage,"mid"],result.a$divRT,col="#009E73", lwd = 2)

 legend("topright", legend = c("Brachiopods", "Bivalves"), col = c("#D55E00", "#009E73"),
        lwd = 2,  lty = 1,  bty = "n")

 
 
 #create the plot with regression lines
 
 
 # Define groups
 StageG <- ifelse(result.a$stage >= 14 & result.a$stage <= 51,
                  "Paleozoic", "Post-Paleozoic")
 
 StageG <- as.factor(StageG)
 
 # Define colors
 colorsStageG <- ifelse(StageG == "Paleozoic", "#1b9e77", "#d95f02")
 
 # Plot points
 plot(result.a$divRT, result.b$divRT,
      pch = 16,
      col = colorsStageG,
      xlab = "Bivalves (Diversity)",
      ylab = "Brachiopods (Diversity)")
 
 # Paleozoic data
 paleo_x <- result.a$divRT[StageG == "Paleozoic"]
 paleo_y <- result.b$divRT[StageG == "Paleozoic"]
 
 # Post-Paleozoic data
 post_x <- result.a$divRT[StageG == "Post-Paleozoic"]
 post_y <- result.b$divRT[StageG == "Post-Paleozoic"]
 
 # Fit CLEAN models
 lm_paleo <- lm(paleo_y ~ paleo_x)
 lm_post  <- lm(post_y ~ post_x)
 
 # Paleozoic regression line
 x_seq_paleo <- seq(min(paleo_x, na.rm = TRUE),
                max(paleo_x, na.rm = TRUE),
                length.out = 100)
 
 y_pred_paleo <- predict(lm_paleo, newdata = data.frame(paleo_x = x_seq_paleo))
 
 lines(x_seq_paleo, y_pred_paleo, col = "#1b9e77", lwd = 2)
 
 # Post-Paleozoic regression line
 x_seq_post <- seq(min(post_x, na.rm = TRUE),
                   max(post_x, na.rm = TRUE),
                   length.out = 100)
 
 y_pred_post <- predict(lm_post, newdata = data.frame(post_x = x_seq_post))
 
 lines(x_seq_post, y_pred_post, col = "#d95f02", lwd = 2)
 
 
 
 
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#1b9e77", "#d95f02"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 #detrended data b and a divRT detrended
 
 result.aA<- diff(result.a$divRT) #Bivalves
 result.bB<- diff(result.b$divRT) #Brachiopods
 

 plot(result.aA, result.bB,
           pch = 16,
      col = colorsStageG,
      xlab = "Bivalves (Diversity)",
      ylab = "Brachiopods (Diversity)")

 # Legend
 legend("topleft",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#1b9e77", "#d95f02"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 
 
 #fit regression line
 regressionbrachbiv <- lm(result.aA ~ result.bB)
 
 abline(  regressionbrachbiv, col = "darkgrey", lwd = 2)
 

 
 
 
 #line plot for detrened diversity
 
 time <- stages[result.a$stage[-1], "mid"]
 
 # Plot first line
 
    #check data
 any(!is.finite(result.aA))
 any(!is.finite(result.bB))
 
 
   # validation 
   valid <- is.finite(result.aA) & is.finite(result.bB)
 
     result.aA_clean <- result.aA[valid]
     result.bB_clean <- result.bB[valid]
    time_clean <- time[valid]
    
    
    
    plot(time, result.aA,
         type = "l",
         lwd = 2,
         col = "#009E73",
         xlab = "Time",
         ylab = "Detrended diversity",
         ylim = range(c(result.aA, result.bB), na.rm = TRUE),
         xlim = rev(range(time, na.rm = TRUE)))  
    
    
 # Add second line
 lines(time, result.bB,
       lwd = 2,
       col = "#D55E00")
 
 
 
 
 
 
 
 
 
 
 
 
#combine both plots together, diversity and detrended diversity of all Biv & Brach
 # Layout settings
 
 par(mfrow = c(2, 1), mar = c(4, 4, 2, 1), oma = c(0, 0, 0, 0),  
     cex = 1.1)      #adjusting the plot       
 
 # Consistent colors
 col_biv  <- "#1b9e77"
 col_brach <- "#d95f02"
 
 ######
 
 # Scatter plot
 plot(result.bB, result.aA,
      pch = 16,
      col = colorsStageG,
      xlab = "Bivalves (Diversity)",
      ylab = "Brachiopods (Diversity)",
      cex = 1.2)
 
 # Regression line 
 regressionbrachbiv <- lm(result.aA ~ result.bB)
 abline(regressionbrachbiv, col = "grey30", lwd = 2)
 
 # Panel label
 mtext("A", side = 3, adj = 0, line = 0.5, font = 2)
 
 # legend
 legend("bottomleft",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#1b9e77", "#d95f02"),
        pch = 16,
        pt.cex = 1.2,
        bty = "n",
        cex = 0.9)
 
 ####
 # Line plot 
 plot(time, result.aA,
      type = "l",
      lwd = 2.5,
      col = col_biv,
      xlab = "Time (Ma)",
      ylab = "Detrended diversity",
      ylim = range(c(result.aA, result.bB), na.rm = TRUE),
      xlim = rev(range(time, na.rm = TRUE)))
 
 # Add second line
 lines(time, result.bB,
       lwd = 2.5,
       col = col_brach)
 
 # Panel label
 mtext("B", side = 3, adj = 0, line = 0.5, font = 2)
 
 # legend 
 legend("bottomleft",
        legend = c("Bivalves", "Brachiopods"),
        col = c(col_biv, col_brach),
        lwd = 2.5,
        bty = "n",
        cex = 0.9)
 
 
 
 

 
 
 
 #for Brach extinct vs extant , c and f
 
 #line plot
 par(mfrow = c(1, 1)) #create one panel plot
 
 tsplot(stages, boxes=c("sys"),shading="sys", xlim=c(17:94), ylim=c(0, 500), ylab="Diversity")
 
 lines(stages[result.c$stage,"mid"],result.c$divRT,col="#00429D", lwd = 2)
 lines(stages[result.f$stage,"mid"],result.f$divRT,col="#CC79A7", lwd = 2)
 
 legend("topright", legend = c("Extinct brachiopods", "Extant brachiopods"), col = c("#00429D", "#CC79A7"),
        lwd = 2,  lty = 1,  bty = "n")
 
 
 
 
 
 
 
 
 #for Biv epifaunal vs infaunal d and e
 
 #line plot
 tsplot(stages, boxes=c("sys"),shading="sys", xlim=c(14:94), ylim=c(0, 400), ylab="Diversity")
 
 lines(stages[result.d$stage,"mid"],result.d$divRT,col="#E69F00", lwd = 2) #epifaunal
 lines(stages[result.e$stage,"mid"],result.e$divRT,col="#003366", lwd = 2) #infaunal
 
 legend("topleft", legend = c("Epifaunal bivalves", "Infaunal bivalves"), col = c("#E69F00", "#003366"),
        lwd = 2,  lty = 1,  bty = "n")
 
 
 
 
 
 
 
 
 
 # 2 plots (line and cross) epifaunal Biv vs extant Brach, d and f
 
 par(mfrow = c(1, 1)) #adjust the panel for one figure
 
 tsplot(stages, boxes=c("sys"),shading="sys", xlim=c(14:94), ylim=c(0, 200), ylab="Diversity")
 
 lines(stages[result.d$stage,"mid"],result.d$divRT,col="#007C7C", lwd = 2) #epifaunal
 lines(stages[result.f$stage,"mid"],result.f$divRT,col="#C77CFF", lwd = 2) #extant Brach 
 
 
 mtext("A", side = 3, adj = 0, line = 0.5, font = 2)
 
 
 legend("topleft", legend = c("Epifaunal bivalves", "Extant brachiopods"), col = c("#007C7C", "#C77CFF"),
        lwd = 2,  lty = 1,  bty = "n")
 
 
 
 

 #scatter plot 
 
 #to adjust colors for Paleozoic and Post-Paleozoic
 
 StageEpiEx <- ifelse(result.d$stage >= 14 & result.f$stage <= 51,
                  "Paleozoic", "Post-Paleozoic")
 
 StageEpiEx <- as.factor(StageEpiEx )
 
 # 2. Define colors, suit color blind people
 colorsStageEpiEx <- ifelse(StageEpiEx  == "Paleozoic", "#4c78a8", "#f58518")
 
 # 3. Plot points
 plot(result.d$divRT, result.f$divRT,
      pch = 16,
      col =  colorsStageEpiEx,
      xlab = "Epifaunal bivalves (Diversity)",
      ylab = "Extant brachiopods (Diversity)")
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#4c78a8", "#f58518"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 #fit the regression line
 
 regression <- lm(result.f$divRT ~ result.d$divRT)
 
 #line
 
 abline( regression, col = "darkgrey", lwd = 2)
 
 
 
 
 
 
 #detrended diversities scatter plot
 
 #detrend epifaunal bivalve diversity
 

 #for diversities
 
 result.dD<- diff(result.d$divRT) #for bivalves
 
 result.fF<- diff(result.f$divRT) #extant brachiopods
 
 cor.test(result.dD,  result.fF, method = "spearman")
 
 #data:  result.dD and result.fF
 #S = 51493, p-value = 0.0001008 significant positive 
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
#   rho 
 #0.4185528 
 
 
 #plot
 plot(result.dD, result.fF,
      pch = 16,
      col = c("#2c3e50", "#f4a261"),
      xlab = "Epifaunal bivalves (Detrended diversity)",
      ylab = "Extant brachiopods (Detrended diversity)",
      cex.lab = 0.8)
 
 
 mtext("B", side = 3, adj = 0, line = 0.5, font = 2)
 
 # Legend
 legend("topleft",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#2c3e50", "#f4a261"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 #fit regression line
 
 RegressionFfDd <- lm(result.fF ~ result.dD)
 
 #line
 
 abline(RegressionFfDd, col = "darkgrey", lwd = 2)
 
 
 
 
 
 
 
 
 
 
 
 
 
 
 
 # Diversity epifaunal Biv vs Origination rate Extant Brach , d and f
 

 #to adjust colors for Paleozoic and Post-Paleozoic
 
 par(mfrow = c(2, 1)) #create 2 panel plot
 
 
 StageEpiOri <- ifelse(result.d$stage >= 14 & result.f$stage <= 51,
                      "Paleozoic", "Post-Paleozoic")
 
 StageEpiOri <- as.factor(StageEpiOri)
 
 # 2. Define colors, suit color blind people
 colorsStageEpiOri <- ifelse(StageEpiOri == "Paleozoic", "#2c3e50", "#f4a261")
 
 # 3. Plot points
 plot(result.d$divRT, result.f$oriPC,
      pch = 16,
      col =  colorsStageEpiOri,
      xlab = "Epifaunal bivalves (Diversity)",
      ylab = "Extant Brachiopods (Origination rate)",
      cex.lab = 0.8)
 
 
 mtext("A", side = 3, adj = 0, line = 0.5, font = 2) #to adjust panel number
 
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#2c3e50", "#f4a261"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 
 
 # fit regression line
 DIVepiOriBrach <- lm(result.f$oriPC ~ result.d$divRT)
 
 # Line
 abline(DIVepiOriBrach, col = "grey", lwd = 2)
 
 
 
 
 
 #detrend extant brachiopods origination rate
 
 result.fFori<- diff(result.f$oriPC)
 
 #correlation test for the above detrended data
 cor.test(result.dD,  result.fFori, method = "spearman")
 
 #plot
 plot(result.dD, result.fFori,
      pch = 16,
      col = c("#2c3e50", "#f4a261"),
      xlab = "Epifaunal Bivalve (Detrended diversity)",
            ylab = "Extant brachiopods (Detrended origination rate)",
      cex.lab = 0.8)
 mtext("B", side = 3, adj = 0, line = 0.5, font = 2)
 
 
 #fit regression line
 
 RegressionFfDd <- lm(result.fFori ~ result.dD)
 
 #line
 abline(RegressionFfDd, col = "darkgrey", lwd = 2)
 
 
 
 
 
 
 
 
 # Extinction epifaunal Biv vs Extinction rate Extant Brach , d and f
 
 
 #friendly colors for color blind people
 
 
 
 par(mfrow = c(1, 1)) #to adjust the panel for only one figure
 
 #to adjust colors for Paleozoic and Post-Paleozoic
 
 StageEpiEx <- ifelse(result.d$stage >= 14 & result.f$stage <= 51,
                       "Paleozoic", "Post-Paleozoic")
 
 StageEpiEx <- as.factor(StageEpiEx)
 
 # Define colors, suit color blind people
 colorsStageEpiEx <- ifelse(StageEpiEx == "Paleozoic", "#7b2cbf", "#E66100")
 
 # Plot points
 plot(result.d$extPC, result.f$extPC,
      pch = 16,
      col =   colorsStageEpiEx,
      xlab = "Epifaunal bivalves (Extinction rate)",
      ylab = "Extant brachiopods (Extinction rate)")
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#7b2cbf", "#E66100"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 #fit regression line
 
 ExtBivExtBrach <- lm(result.f$extPC ~ result.d$extPC)
 
 
 # Line
 abline( ExtBivExtBrach, col = "grey", lwd = 2)
 
 
 
 
 
 
 #diversity epifaunal Biv vs Extinction rate Extant Brach , d and f
 
 par(mfrow = c(1, 1)) #to adjust the panel for only one figure
 
 #to adjust colors for Paleozoic and Post-Paleozoic
 StageEpiEx <- ifelse(result.d$stage >= 14 & result.f$stage <= 51,
                      "Paleozoic", "Post-Paleozoic")
 
 StageEpiEx <- as.factor(StageEpiEx)
 
 # 2. Define colors, suit color blind people
 colorsStageEpiEx <- ifelse(StageEpiEx == "Paleozoic", "#c08552", "#8d5a97")
 
 # 3. Plot points
 plot(result.d$divRT, result.f$extPC,
      pch = 16,
      col =   colorsStageEpiEx,
      xlab = "Epifaunal bivalves (Diversity)",
      ylab = "Extant brachiopods (Extinction rate)")
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("#c08552", "#8d5a97"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 
 
 
 # fit regression line
 DIVepiExtBrach <- lm(result.f$extPC ~ result.d$divRT)
 
 # Line
 abline( DIVepiExtBrach, col = "grey", lwd = 2)
 
 

 
 
 
 
 #origination epifaunal Biv vs Extinction rate Extant Brach , d and f
 
 
 #to adjust colors for Paleozoic and Post-Paleozoic
 
 StageEpiBrachori <- ifelse(result.d$stage >= 14 & result.f$stage <= 51,
                      "Paleozoic", "Post-Paleozoic")
 
 StageEpiBrachori <- as.factor(StageEpiBrachori)
 
 # Define colors, suit color blind people
 colorsStageEpiBrachori <- ifelse(StageEpiBrachori == "Paleozoic", "yellow4", "pink3")
 
 # Plot points
 plot(result.d$oriPC, result.f$extPC,
      pch = 16,
      col =   colorsStageEpiBrachori,
      xlab = "Epifaunal Bivalve (Origination rate)",
      ylab = "Extant Brachiopods (Extinction rate)")
 
 # Legend
 legend("topright",
        legend = c("Paleozoic", "Post-Paleozoic"),
        col = c("yellow4", "pink3"),
        pch = 16,
        lwd = 2,
        bty = "n")
 
 
 
 
 
 

 
 
 #correlation test for all 
 
 
 
 #all brach and biv a and b diversities
 
 
 cor.test(result.a$divRT, result.b$divRT, method = "spearman") 
 #data:  result.a$divRT and result.b$divRT
 #S = 156665, p-value = 1.423e-13 significant negative
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
#   rho 
# -0.7050845
 
 
 
 #extant brach origination rate vs epifaunal bivalves extinction
 
 
 cor.test(result.d$extPC, result.f$oriPC, method = "spearman") 
 
 #data:  result.d$extPC and result.f$oriPC
 #S = 88559, p-value = 0.4951
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
 #  rho 
 #-0.07787906 
 
 
 
 
 cor.test(result.a$divRT, result.b$divRT, method = "spearman") #data:  result.d$divSIB and result.e$divSIB
# Spearman's rank correlation rho

#data:  result.a$divRT and result.b$divRT
#S = 156665, p-value = 1.423e-13
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
 #  rho -0.7050845 

 
 
 
 
 
 
 #cor for epifaunal Biv vs infaunal, e and d

 
 cor.test(result.d$divRT, result.e$divRT, method = "spearman") #data:  result.d$divSIB and result.e$divSIB
# S = 11078, p-value < 2.2e-16 significant correlation
#alternative hypothesis: true rho is not equal to 0
# sample estimates:
 #  rho  0.8794345
 
 
 
 #cor for epifaunal Biv vs Extant Brach, f and d
 
 
 cor.test(result.d$divRT, result.f$divRT, method = "spearman") 
 #S = 52828, p-value = 6.884e-05
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
  # rho  0.4250381 
 
 
 
 
 
 
 
 
 #cor for epifaunal Biv vs origination Extant Brach, f and d
 
 
 cor.test(result.d$divRT, result.f$oriPC, method = "spearman") #data:  result.d$divSIB and result.f$tOri
 #S = 105110, p-value = 0.03842
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
   #rho  -0.3751939  very very weak negative correlation
 
 
 

 
 
 
 #cor for epifaunal Biv vs extinction Extant Brach, f and d
 
 
 cor.test(result.d$divSIB, result.f$extPC, method = "spearman") #data:  result.d$divSIB and result.f$tExt
#S = 73931, p-value = 0.2378
# alternative hypothesis: true rho is not equal to 0
 #sample estimates:
 #   rho 
 # 0.1334893  very very weak positive correlation
 
 
 
 #Origination Biv vs Extinxtion Brach
 
 cor.test(result.d$oriPC, result.f$extPC, method = "spearman")
 #data:  result.d$oriPC and result.f$extPC
 #S = 68791, p-value = 0.1519 no significant correlation
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
 # rho 
 #0.1627223 
 
 
 
 
 
 
 
 #extinction Biv vs Extinction brach
 cor.test(result.d$extPC, result.f$extPC, method = "spearman")
 
 #Spearman's rank correlation rho

#data:  result.d$extPC and result.f$extPC
#S = 42095, p-value = 5.16e-06 significant correlation
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
 #     rho 
#0.4876491 
 
 
 #origination rate vs diversity of epifaunal bivalves d
 
 cor.test(result.d$divRT, result.d$oriPC, method = "spearman")
 
 #data:  result.d$divRT and result.d$oriPC
 #S = 88687, p-value = 0.4865 NO CORRELATION
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
  # rho 
 #-0.0794398
 
 
 
 #detrended diversities Biv Brach
 
 cor.test(result.aA, result.bB, method = "spearman")
 #data:  result.aA and result.bB
 #S = 43168, p-value = 9.99e-07
 #alternative hypothesis: true rho is not equal to 0
 #sample estimates:
 #   rho 
 # 0.5125604 
 
 
 
 
 
# how to cite packages
 
  citation("divDyn")
  citation("fossilbrush")
  