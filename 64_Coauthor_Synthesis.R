library(tidyverse)
library(coda) # register as.matrix.mcmc.list before reading the primary RDS
base <- "DataAudits"
out <- file.path(base,"Coauthor_Synthesis")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dirs <- list.dirs(base,recursive=FALSE,full.names=TRUE)
effect_files <- file.path(dirs,"EffectRatios.csv")
effect_files <- effect_files[grepl("^Coauthor_",basename(dirs)) & file.exists(effect_files)]
stopifnot(length(effect_files)>0)
effects <- bind_rows(lapply(effect_files,read_csv,show_col_types=FALSE))
primary <- readRDS("Model_Final_IndivDetect_Audited_3CHAINS_COMPLETE.rds")
m <- as.matrix(primary$samples)
required <- c("betaFEED", "betaSEX[1]", "betaSEX[2]")
if (!is.matrix(m) || is.null(colnames(m)) || !all(required %in% colnames(m))) {
  stop("Primary posterior matrix is missing required named parameter columns. Samples class: ",
       paste(class(primary$samples), collapse=", "))
}
summ <- function(x,effect) tibble(model="PRIMARY",effect=effect,age=NA_real_,sex=NA_character_,taxon=NA_character_,
  median=median(x),low=unname(quantile(x,.025)),high=unname(quantile(x,.975)),Pr_gt_1=mean(x>1))
effects <- bind_rows(summ(exp(m[,"betaFEED"]),"Provisioning hazard ratio at age 10") %>% mutate(age=10,sex="Female",taxon="inornata"),
  summ(exp(m[,"betaSEX[1]"]),"Male:female age-10 HR"),summ(exp(m[,"betaSEX[2]"]),"Male:female Gompertz-rate ratio"),effects)
write_csv(effects,file.path(out,"Coauthor_Effects_AllFits.csv"))
diagfiles <- file.path(dirs,"AllMonitored.csv")
diagfiles <- diagfiles[grepl("^Coauthor_",basename(dirs)) & file.exists(diagfiles)]
diagnostics <- bind_rows(lapply(diagfiles,function(f) {
  d <- read_csv(f,show_col_types=FALSE)
  tibble(model=sub("^Coauthor_","",basename(dirname(f))),max_Rhat=max(d$Rhat,na.rm=TRUE),
    n_Rhat_above_1_05=sum(d$Rhat>1.05,na.rm=TRUE),
    n_constant_nodes=sum(d$sd==0,na.rm=TRUE),
    min_ESS_nonconstant=min(d$n.eff[is.finite(d$sd) & d$sd>0],na.rm=TRUE))
}))
write_csv(diagnostics,file.path(out,"Coauthor_Diagnostics.csv"))
p <- effects %>% filter(effect %in% c("Provisioning hazard ratio at age 10",
    "Provisioning Gompertz-rate ratio","Provisioning detection odds ratio",
    "Male:female Gompertz-rate ratio")) %>%
  ggplot(aes(median,model,xmin=low,xmax=high))+geom_vline(xintercept=1,linetype=2)+
  geom_pointrange(orientation="y")+facet_wrap(~effect,scales="free_y")+
  scale_x_log10()+theme_bw()+labs(x="Posterior ratio (95% CrI)",y=NULL)
ggsave(file.path(out,"Coauthor_Effects.pdf"),p,width=11,height=7)
print(effects,n=Inf); print(diagnostics,n=Inf)
