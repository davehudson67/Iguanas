library(tidyverse)
library(coda)
library(MCMCvis)
variant <- toupper(Sys.getenv("MODEL_VARIANT"))
stopifnot(variant %in% c("NO_MNA","FEED_DETECTION","FEED_RATE","TAXON","AGE_SITE",
                        "FEED_SEX","FEED_RATE_DETECTION","TAXON_SEX",
                        "FEED_DETECTION_REFIT","FEED_RATE_DETECTION_REFIT"))
refit <- grepl("_REFIT$",variant)
expected_niter <- if(refit) 300000L else 150000L
expected_nburnin <- if(refit) 100000L else 50000L
expected_thin <- if(refit) 20L else 10L
run_dir <- file.path("ModelRuns",paste0("Coauthor_",variant,"_LONG"))
files <- file.path(run_dir,paste0("Model_Coauthor_",variant,"_LONG_CHAIN",1:3,".rds"))
stopifnot(all(file.exists(files)))
objs <- lapply(files,readRDS)
stopifnot(identical(vapply(objs,function(x) as.integer(x$chain_id),integer(1)),1:3))
for(x in objs) {
  stopifnot(identical(x$model_variant,variant), identical(x$analysis_hashes,objs[[1]]$analysis_hashes),
    identical(x$active,objs[[1]]$active), x$niter==expected_niter,x$nburnin==expected_nburnin,x$thin==expected_thin,
    identical(x$birth_windows,objs[[1]]$birth_windows),
    identical(x$density_eligible,objs[[1]]$density_eligible))
}
stopifnot(length(unique(vapply(objs,function(x) as.integer(x$chain_seed),integer(1))))==3)
chains <- lapply(objs,function(x) {
  y <- x$fit$samples
  if(inherits(y,"mcmc.list")) {stopifnot(length(y)==1); y<-y[[1]]}
  as.mcmc(y)
})
stopifnot(all(vapply(chains,nrow,integer(1))==10000),
          all(vapply(chains,function(y) identical(colnames(y),colnames(chains[[1]])),logical(1))))
samples <- mcmc.list(chains)
mat <- as.matrix(samples)
summary_all <- MCMCsummary(samples) %>% as.data.frame() %>% rownames_to_column("parameter") %>% as_tibble()
summary_primary <- summary_all %>% filter(!grepl("^(sex|island_a|island_p|site_period)\\[",parameter))
out <- file.path("DataAudits",paste0("Coauthor_",variant))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write_csv(summary_all,file.path(out,"AllMonitored.csv"))
write_csv(summary_primary,file.path(out,"PrimaryParameters.csv"))
write_csv(filter(summary_all,!is.na(Rhat),Rhat>1.05),file.path(out,"RhatAbove1.05.csv"))
get <- function(k) if(k %in% colnames(mat)) mat[,k] else rep(0,nrow(mat))
ratio <- function(x,effect,age=NA_real_,sex=NA_character_,taxon=NA_character_) tibble(
  model=variant,effect=effect,age=age,sex=sex,taxon=taxon,
  median=median(x),low=unname(quantile(x,.025)),high=unname(quantile(x,.975)),Pr_gt_1=mean(x>1))
effects <- bind_rows(ratio(exp(get("betaFEED")),"Provisioning hazard ratio at age 10",10,"Female","inornata"),
  ratio(exp(get("betaFEED_RATE")),"Provisioning Gompertz-rate ratio"),
  ratio(exp(get("betaP_FEED")),"Provisioning detection odds ratio"),
  ratio(exp(get("betaFEED_SEX")),"Male:female provisioning HR ratio"),
  ratio(exp(get("betaSEX[1]")),"Male:female age-10 HR"),
  ratio(exp(get("betaSEX[2]")),"Male:female Gompertz-rate ratio"),
  ratio(exp(get("betaTAX_a")),"figginsi:inornata female age-10 HR"),
  ratio(exp(get("betaTAX_b")),"figginsi:inornata female rate ratio"),
  ratio(exp(get("betaTAX_SEX_a")),"Taxon by sex age-10 ratio of HRs"),
  ratio(exp(get("betaTAX_SEX_b")),"Taxon by sex ratio of rate ratios"))
# Fixed coefficients are not evidence: remove rows for effects not estimated.
key <- c("betaFEED","betaFEED_RATE","betaP_FEED","betaFEED_SEX","betaSEX[1]","betaSEX[2]",
         "betaTAX_a","betaTAX_b","betaTAX_SEX_a","betaTAX_SEX_b")
effects <- effects[key %in% colnames(mat),]
write_csv(effects,file.path(out,"EffectRatios.csv"))
# Draw-wise matched prediction at zero MNA/cohort/site. Current calendar state only.
pred <- bind_rows(lapply(0:1,function(s) bind_rows(lapply(
  if("betaTAX_b" %in% colnames(mat)) 0:1 else 0L,function(t) {
    b <- exp(get("log_b")+get("betaSEX[2]")*s+get("betaTAX_b")*t+get("betaTAX_SEX_b")*s*t)
    a <- exp(get("log_a10")+get("betaSEX[1]")*s+get("betaTAX_a")*t+get("betaTAX_SEX_a")*s*t)
    bind_rows(lapply(3:26,function(age) {
      loghr <- get("betaFEED")+get("betaFEED_SEX")*s+b*(exp(get("betaFEED_RATE"))-1)*(age-10)
      ratio(exp(loghr),"Current provisioning HR",age,c("Female","Male")[s+1],c("inornata","figginsi")[t+1])
    }))
  }))))
write_csv(pred,file.path(out,"AgeSpecificProvisioningHR.csv"))
p <- ggplot(pred,aes(age,median,ymin=low,ymax=high,colour=sex,fill=sex))+
  geom_hline(yintercept=1,linetype=2)+geom_ribbon(alpha=.16,colour=NA)+geom_line()+
  facet_wrap(~taxon)+scale_y_log10()+theme_bw()+labs(y="Current provisioning hazard ratio (95% CrI)",x="Age (years)")
ggsave(file.path(out,"AgeSpecificProvisioningHR.pdf"),p,width=7,height=4)
fit <- objs[[1]]
fit$fit <- NULL
fit$summary <- summary_primary
fit$summary_all <- summary_all
fit$samples <- samples
fit$chain_settings <- bind_rows(lapply(objs,function(x) tibble(chain_id=x$chain_id,niter=x$niter,nburnin=x$nburnin,thin=x$thin,seed=x$chain_seed)))
dest <- paste0("Model_Coauthor_",variant,"_LONG_3CHAINS_COMPLETE.rds")
tmp <- paste0(dest,".tmp.",Sys.getpid())
saveRDS(fit,tmp)
stopifnot(file.rename(tmp,dest))
print(summary_primary,n=Inf)
print(effects,n=Inf)
cat("COMBINATION COMPLETE: ",dest,"\n")
