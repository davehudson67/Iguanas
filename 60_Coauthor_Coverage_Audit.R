# Sourced after reconstruction by 61_Model_Coauthor_LONG_1CHAIN.R (AUDIT).
out <- "DataAudits/Coauthor_Coverage"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
display_site <- function(x) ifelse(x=="FFRC","FRRC",x)
ind <- growth_info %>%
  mutate(known_birth=known_age_consistent & !is.na(known_birth_low) & !is.na(known_birth_high),
         age_entry_mid=tF_cal-rowMeans(cintB_cal), age_last_mid=tL_cal-rowMeans(cintB_cal),
         recapture_span=tL_cal-tF_cal, birth_width=cintB_cal[,2]-cintB_cal[,1],
         confirmed_death=!is.na(tD_cal), site=display_site(island)) 
live <- AllData %>% filter(alive_encounter) %>% distinct(ID,Island,CalYear,CapDate)
summarise_ind <- function(x) x %>% summarise(individuals=n(), known_birth=sum(known_birth),
  unknown_birth=sum(!known_birth), confirmed_deaths=sum(confirmed_death),
  latent_sex=sum(is.na(sex_clean)), first_year=floor(min(tF_cal)), last_year=floor(max(tL_cal)),
  median_birth_width=median(birth_width), median_entry_age_mid=median(age_entry_mid),
  median_last_age_mid=median(age_last_mid), median_recapture_span=median(recapture_span),
  span_5=sum(recapture_span>=5), span_10=sum(recapture_span>=10), .groups="drop")
write_csv(summarise_ind(group_by(ind,species,site)),file.path(out,"Coverage_ByTaxonSite.csv"))
write_csv(summarise_ind(group_by(ind,species)),file.path(out,"Coverage_ByTaxon.csv"))
pairs <- encounter_pairs %>% mutate(feed=obs_feed, species=ind$species[ID],
  known_birth=ind$known_birth[ID], sex=ind$sex_clean[ID],
  age_mid=event_time_cal_pair-rowMeans(cintB_cal)[ID], site=display_site(Island),
  age_band=cut(age_mid,c(-Inf,5,10,15,20,25,Inf),right=FALSE))
pair_summary <- pairs %>% group_by(species,site,feed,known_birth,sex,age_band) %>%
  summarise(individuals=n_distinct(ID),visits=n_distinct(event_id),pairs=n(),
    detections=sum(detected),.groups="drop")
write_csv(pair_summary,file.path(out,"EncounterSupport_ByTaxonSiteFeedAgeSex.csv"))
write_csv(pairs %>% group_by(species,site,feed) %>% summarise(individuals=n_distinct(ID),
  known_individuals=n_distinct(ID[known_birth]),visits=n_distinct(event_id),
  pairs=n(),detections=sum(detected),.groups="drop"),file.path(out,"ExposureSupport_ByTaxonSite.csv"))
cal <- calibration_data %>% group_by(Species,Island) %>%
  summarise(records=n(),individuals=n_distinct(ID),min_svl=min(svl),max_svl=max(svl),.groups="drop")
write_csv(cal,file.path(out,"CalibrationSupport.csv"))
# Raw histories for descriptive exploration only; no abundance/recruitment inference.
years <- expand_grid(Island=ordered_islands,CalYear=seq(min(live$CalYear),max(live$CalYear)))
counts <- live %>% group_by(Island,CalYear) %>% summarise(captured=n_distinct(ID),
  capture_dates=n_distinct(CapDate),.groups="drop")
new <- live %>% group_by(ID,Island) %>% summarise(CalYear=min(CalYear),.groups="drop") %>%
  count(Island,CalYear,name="first_recorded")
vis <- survey_events_all %>% count(Island,CalYear,name="reconstructed_visits")
hist <- years %>% left_join(counts,by=c("Island","CalYear")) %>%
  left_join(new,by=c("Island","CalYear")) %>% left_join(vis,by=c("Island","CalYear")) %>%
  mutate(surveyed=!is.na(captured),
    first_recorded=if_else(surveyed,coalesce(first_recorded,0L),NA_integer_),
    known_alive=vapply(seq_len(n()),function(k) sum(ind$island==Island[k] &
      floor(ind$tF_cal)<=CalYear[k] & floor(ind$tL_cal)>=CalYear[k]),integer(1)),
    feed=feeding_high_matrix[cbind(match(Island,ordered_islands),CalYear-Origin+1L)],
    any_feed=exposure_obj$feeding_any_matrix[cbind(match(Island,ordered_islands),CalYear-cov_obj$Origin+1L)],
    exposure=case_when(feed==1~"High/regular",any_feed==1~"Low/intermittent",TRUE~"Other/none coded"),
    site=display_site(Island))
write_csv(hist,file.path(out,"PopulationHistory_Descriptive.csv"))
long <- hist %>% select(site,CalYear,surveyed,exposure,known_alive,captured,first_recorded,reconstructed_visits) %>%
  pivot_longer(c(known_alive,captured,first_recorded,reconstructed_visits),names_to="metric",values_to="count")
p <- ggplot(long,aes(CalYear,count))+
  geom_line(data=filter(long,metric=="known_alive"),colour="#3C7770")+
  geom_point(data=filter(long,surveyed),aes(colour=exposure),size=0.8,na.rm=TRUE)+
  facet_grid(metric~site,scales="free_y")+theme_bw(base_size=9)+
  labs(x="Calendar year",y="Descriptive count (not abundance)",colour="Provisioning")
ggsave(file.path(out,"PopulationHistory_Descriptive.pdf"),p,width=15,height=8)
cat("AUDIT COMPLETE:",out,"\n")
