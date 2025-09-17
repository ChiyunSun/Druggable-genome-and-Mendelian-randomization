###KOA###

library(data.table)

library(stringr)

library(data.table)

library(magrittr)
setwd("D:/eqtlgen(5900)/关节炎")
# download Rtools

# https://cran.r-project.org/bin/windows/Rtools/rtools43/rtools.html

# download SNPlocs.Hsapiens.dbSNP155.GRCh37和SNPlocs.Hsapiens.dbSNP155.GRCh38

# http://bioconductor.org/packages/release/data/annotation/html/SNPlocs.Hsapiens.dbSNP155.GRCh37.html

# http://bioconductor.org/packages/release/data/annotation/html/SNPlocs.Hsapiens.dbSNP155.GRCh38.html

SNP_LOC_DATA <- SNPlocs.Hsapiens.dbSNP155.GRCh37::SNPlocs.Hsapiens.dbSNP155.GRCh37

# 获取数据

data <- fread("D:/eqtlgen(5900)/关节炎/KP.Format.GO.FILTER.GW.TKR.FULL.09052019.txt.gz") %>%
  
  dplyr::rename(CHR = `Chromosome`, # 对应染色体
                
                BP = Position) # 对应pos

gc()

data$CHR<-as.character(data$CHR)

data$BP<-as.character(data$BP)

gc()

data <- data[complete.cases(data[, c("CHR", "BP"), with = FALSE])]

gc()

data$CHR<-ifelse(data$CHR%in%c("23","X","x"),"X",data$CHR)

gc()

data<-split(data,data$CHR)

gc()

sapply(data, function(dat){
  
  data.table::fwrite(dat,file = paste0(nrow(dat),".csv"),row.names = F)
  
})

file_name<-paste0(sapply(data,nrow),".csv")

rm(list = c('data'))

gc()

# 转换数据

sapply(file_name,function(file){
  
  data<-data.table::fread(file,data.table = F)
  
  rsids<-data%>%
    
    GenomicRanges::makeGRangesFromDataFrame(.,keep.extra.columns = TRUE,seqnames.field = "CHR",start.field = "BP",end.field = "BP")
  
  rsids<-data.table::setDT(data.frame(BSgenome::snpsByOverlaps(SNP_LOC_DATA,ranges = rsids)))
  
  gc()
  
  rsids<-rsids%>%dplyr::filter(!duplicated(paste0(rsids$seqnames,rsids$pos)))%>%
    
    dplyr::select(seqnames,pos,RefSNP_id)%>%
    
    dplyr::rename(CHR=seqnames,BP=pos,SNP=RefSNP_id)
  
  rsids$CHR<-as.character(rsids$CHR)
  
  rsids$BP<-as.character(rsids$BP)
  
  data$CHR<-as.character(data$CHR)
  
  data$BP<-as.character(data$BP)
  
  dplyr::left_join(data,rsids,by=c("CHR","BP"))%T>%data.table::fwrite(file,row.names = F)
  
  gc()
  
  return(NULL)
  
})

# 合并数据

data<-lapply(file_name,function(file){
  
  data<-data.table::fread(file)
  
})%>%data.table::rbindlist()

file.remove(file_name)
save(data,file="TKR.rda")

load("D:/eqtlgen(5900)/关节炎/Knee OA.rda")


c=data
colnames(data)
outcome = c[,c(2,3,4,5,6,10,11)]
colnames(outcome)
colnames(outcome) = c("effect_allele","other_allele","eaf","beta","pval","OR","SNP")
a=outcome
a$OR<-as.numeric(a$OR)
a$beta=log(a$OR)
a$se=abs(log(a$OR)/qnorm(a$pval/2))
c=a
colnames(c)
outcome = c[,c(1,2,3,4,5,6,7,8)]
colnames(outcome)
colnames(outcome) = c("effect_allele","other_allele","eaf","beta","pval","OR","SNP","se")
outcome <- data.frame(outcome)
outcome<-format_data(outcome,type="outcome")


setwd("D:/eqtlgen(5900)")
drug_eqtl_blood_final<-vroom('drug_eqtl_blood_final.csv',col_names = TRUE)
setwd("D:/eqtlgen(5900)/关节炎")
dat<-harmonise_data(drug_eqtl_blood_final,outcome,action = 2) 
dat<-dat[dat$mr_keep,]

dat$samplesize.exposure=31684

dat$ncase.outcome=62497

dat$ncontrol.outcome=333557

dat$prevalence.outcome=0.1###默认0.1

dat$units.outcome='log odds'##二分类变量填这列，连续变量不需要这列

steiger<-steiger_filtering(dat)
write.csv(steiger,'steiger(knee_OA eqtlgen).csv')

dat$`F`<-((dat$beta.exposure)^2)/((dat$se.exposure)^2)
write.csv(dat,'knee_OA eqtlgen dat.csv')
dat<-vroom('knee_OA eqtlgen dat.csv',col_names = TRUE)
results<-mr(dat)
#results<-mr(dat,method_list = c("mr_ivw","mr_egger_regression",
#                                "mr_weighted_median"))
OR <-generate_odds_ratios(results) 
write.csv(OR,'knee_OA eqtlgen result.csv')
