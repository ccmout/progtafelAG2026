rm(list=ls(all=TRUE))

library(writexl)
library(openxlsx)
library(openxlsx2)
library(readxl)
library(here)
library(dplyr)
library(tidyr)

dir_file_inp <- c(here("Runs","deelopdracht_1a. excl UK, excl startpunt, excl Covid","Fri Nov 27 15:30:05 2026","EU19NL19_zonderUK_"),
                  here("Runs","deelopdracht_1b. excl UK, excl startpunt, excl Covid","Fri Nov 27 15:18:46 2026","EU23NL24_zonderUK_"),
                  here("Runs","deelopdracht_1c. excl UK, excl startpunt, excl Covid","Fri Nov 27 15:01:05 2026","EU23NL24_zonderUK_filt_"))

AoI <- c(0,25,45,65,85)
#
# verzamelde sterftekansen van de drie onderdelen van deelopdracht 1, de specifieke gemaakte excel uitvoer
#
sheetnames <- c("NLMale","EUMale","NLFemale","EUFemale")
for(k in sheetnames){
  for(i in dir_file_inp){
    if(i == dir_file_inp[1]){
      df <- openxlsx::read.xlsx(paste0(i,"BE_proj_all.xlsx"), sheet = k, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df)[names(df) == "X1"] <- "Leeftijd"
      df$tabel <- substr(i,162,nchar(i)-1)
      df <- df %>% relocate(tabel, .after = "Leeftijd")
    } else {
      df_temp <- openxlsx::read.xlsx(paste0(i,"BE_proj_all.xlsx"), sheet = k, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df_temp)[names(df_temp) == "X1"] <- "Leeftijd"
      df_temp$tabel <- substr(i,162,nchar(i)-1)
      df_temp <- df_temp %>% relocate(tabel, .after = "Leeftijd")
      df_temp <- df_temp[,1:ncol(df)]
      df <- rbind(df, df_temp)
    }
  }
  df <- df %>% filter(Leeftijd %in% AoI) %>% arrange(Leeftijd,tabel)
  write.xlsx(x=df,file=here("Runs",paste0(k,".xlsx")),sheetName = k,colNames=TRUE)
}

#
# verzamelde levensverwachtingen van de drie onderdelen van deelopdracht 1, de specifieke gemaakte excel uitvoer
#
sheetnames <- c("Male_P","Male_C","Female_P","Female_C")
for(k in sheetnames){
  for(i in dir_file_inp){
    if(i == dir_file_inp[1]){
      df <- openxlsx::read.xlsx(paste0(i,"LE.xlsx"), sheet = k, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df)[names(df) == "X1"] <- "Leeftijd"
      df$tabel <- substr(i,162,nchar(i)-1)
      df <- df %>% relocate(tabel, .after = "Leeftijd")
    } else {
      df_temp <- openxlsx::read.xlsx(paste0(i,"LE.xlsx"), sheet = k, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df_temp)[names(df_temp) == "X1"] <- "Leeftijd"
      df_temp$tabel <- substr(i,162,nchar(i)-1)
      df_temp <- df_temp %>% relocate(tabel, .after = "Leeftijd")
      df_temp <- df_temp[,1:ncol(df)]
      df <- rbind(df, df_temp)
    }
  }
  df <- df %>% filter(Leeftijd %in% AoI) %>% arrange(Leeftijd,tabel)
  write.xlsx(x=df,file=here("Runs",paste0(k,"_LE.xlsx")),sheetName = k,colNames=TRUE)
}

#
# verzamelde leeftijdsafhankelijke parameters van de drie onderdelen van deelopdracht 1, de specifieke gemaakte excel uitvoer
#
sheetnames <- c("Age effects")
parnames <- c("A_M","B_M","alpha_M","beta_M","A_F","B_F","alpha_F","beta_F")
for(k in parnames){
  for(i in dir_file_inp){
    if(i == dir_file_inp[1]){
      df <- openxlsx::read.xlsx(paste0(i,"pars.xlsx"), sheet = sheetnames, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df)[names(df) == ""] <- "Leeftijd"
      df$tabel <- paste0(k, "_", substr(i,162,nchar(i)-1))
      df <- df %>% relocate(tabel, .after = "Leeftijd")
    } else {
      df_temp <- openxlsx::read.xlsx(paste0(i,"pars.xlsx"), sheet = sheetnames, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df_temp)[names(df_temp) == ""] <- "Leeftijd"
      df_temp$tabel <- paste0(k, "_", substr(i,162,nchar(i)-1))
      df_temp <- df_temp %>% relocate(tabel, .after = "Leeftijd")
      df_temp <- df_temp[,1:ncol(df)]
      df <- rbind(df, df_temp)
    }
  }
  gewenste_kolommen <- c("Leeftijd","tabel",k)
  df <- df %>% select(all_of(gewenste_kolommen)) %>% pivot_wider(names_from = tabel, values_from = k)
  write.xlsx(x=df,file=here("Runs",paste0(k,".xlsx")),sheetName = k,colNames=TRUE)
}

#
# verzamelde tijdsafhankelijke parameters van de drie onderdelen van deelopdracht 1, de specifieke gemaakte excel uitvoer
#
sheetnames <- c("Period effects")
parnames <- c("K_M","kappa_M","K_F","kappa_F")
for(k in parnames){
  for(i in dir_file_inp){
    if(i == dir_file_inp[1]){
      df <- openxlsx::read.xlsx(paste0(i,"pars.xlsx"), sheet = sheetnames, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df)[names(df) == ""] <- "Jaar"
      df$tabel <- paste0(k, "_", substr(i,162,nchar(i)-1))
      df <- df %>% relocate(tabel, .after = "Jaar")
      nrow_df_eerste <- nrow(df)
    } else {
      df_temp <- openxlsx::read.xlsx(paste0(i,"pars.xlsx"), sheet = sheetnames, colNames=TRUE, rowNames = FALSE, cols = NULL, rows = NULL)
      names(df_temp)[names(df_temp) == ""] <- "Jaar"
      df_temp$tabel <- paste0(k, "_", substr(i,162,nchar(i)-1))
      df_temp <- df_temp %>% relocate(tabel, .after = "Jaar")
      df_temp <- df_temp[1:nrow_df_eerste,1:ncol(df)]
      df <- rbind(df, df_temp)
    }  
  }
  gewenste_kolommen <- c("Jaar","tabel",k)
  df <- df %>% select(all_of(gewenste_kolommen)) %>% pivot_wider(names_from = tabel, values_from = k)
  write.xlsx(x=df,file=here("Runs",paste0(k,".xlsx")),sheetName = k,colNames=TRUE)
}