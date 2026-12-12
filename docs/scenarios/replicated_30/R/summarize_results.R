# Performance and Monte Carlo uncertainty from 30 independent, paired replicates.
source("config.R")
source("R/load_case.R")
simulation <- readRDS("data/simulation.rds")
intervals <- read.csv("output/total_intervals.csv")
stopifnot(nrow(intervals)==30L*4L*3L*47L,all(intervals$valid))
total_parts <- regional_parts <- endpoint_parts <- list()
for (r in seq_len(config$n_replicates)) for (s in scenarios$scenario_id) {
  case <- load_case(simulation,s,r)
  native <- readRDS(file.path("output/fits",paste0(case$id,"_native.rds")))$fit
  joint <- readRDS(file.path("output/fits",paste0(case$id,"_covariance.rds")))$fit
  stopifnot(all(native$diagnostics$finite),all(native$diagnostics$method_numerical_valid),
            all(joint$diagnostics$valid_fit))
  regional_points <- list(A=exp(native$regional$mean),C=exp(joint$mean))
  total_points <- list(A=rowSums(regional_points$A),B=exp(native$combined$mean),
                       C=rowSums(regional_points$C))
  for (m in names(total_points)) {
    d <- data.frame(scenario_id=s,scenario=case$scenario$scenario,replicate=r,
      method=m,year=case$years,estimate=total_points[[m]],truth=case$total_truth)
    d$error_pct <- 100*(d$estimate/d$truth-1)
    total_parts[[paste(case$id,m)]] <- d
  }
  for (m in names(regional_points)) {
    d <- expand.grid(year=case$years,area=case$areas,KEEP.OUT.ATTRS=FALSE,
      stringsAsFactors=FALSE)
    d$scenario_id<-s;d$scenario<-case$scenario$scenario;d$replicate<-r;d$method<-m
    d$estimate<-as.vector(regional_points[[m]]);d$truth<-as.vector(case$truth)
    d$error_pct<-100*(d$estimate/d$truth-1)
    regional_parts[[paste(case$id,m)]] <- d
    start <- match(case$scenario$change_start,case$years)
    end <- match(case$scenario$change_end,case$years)
    e <- data.frame(scenario_id=s,scenario=case$scenario$scenario,replicate=r,
      method=m,area=case$areas,year_start=case$years[start],year_end=case$years[end],
      truth_start=case$truth[start,],truth_end=case$truth[end,],
      estimate_start=regional_points[[m]][start,],estimate_end=regional_points[[m]][end,])
    e$true_change<-e$truth_end-e$truth_start
    e$estimated_change<-e$estimate_end-e$estimate_start
    e$change_error_pct_initial<-100*(e$estimated_change-e$true_change)/e$truth_start
    e$stable<-abs(e$true_change)<1e-12
    endpoint_parts[[paste(case$id,m)]] <- e
  }
}
total <- do.call(rbind,total_parts);regional<-do.call(rbind,regional_parts)
endpoints <- do.call(rbind,endpoint_parts)
total <- merge(total,intervals,by=c("scenario_id","scenario","replicate","method","year","truth"))
stopifnot(nrow(total)==16920L,nrow(regional)==33840L,nrow(endpoints)==720L)
total$relative_width_pct <- 100*total$width/total$truth
key <- function(x) interaction(x$scenario_id,x$method,x$replicate,drop=TRUE)
rmse <- function(x) sqrt(mean(x^2))
replicate_total <- do.call(rbind,lapply(split(total,key(total)),function(d) {
  terminal <- d[d$year==max(config$years),]
  data.frame(scenario_id=d$scenario_id[1],scenario=d$scenario[1],method=d$method[1],
    replicate=d$replicate[1],rmspe_pct=rmse(d$error_pct),
    mean_error_pct=mean(d$error_pct),terminal_error_pct=terminal$error_pct,
    raw_rmse=rmse(d$estimate-d$truth),max_abs_error_pct=max(abs(d$error_pct)),
    coverage=mean(d$covered),mean_relative_width_pct=mean(d$relative_width_pct),
    terminal_covered=terminal$covered)
}))
replicate_regional <- do.call(rbind,lapply(split(regional,key(regional)),function(d) {
  data.frame(scenario_id=d$scenario_id[1],scenario=d$scenario[1],method=d$method[1],
    replicate=d$replicate[1],regional_rmspe_pct=rmse(d$error_pct),
    regional_mean_error_pct=mean(d$error_pct))
}))
replicate_endpoint <- do.call(rbind,lapply(split(endpoints,key(endpoints)),function(d) {
  stable <- d[d$stable,]
  data.frame(scenario_id=d$scenario_id[1],scenario=d$scenario[1],method=d$method[1],
    replicate=d$replicate[1],endpoint_rmspe_initial=rmse(d$change_error_pct_initial),
    stable_mean_abs_change_pct=mean(abs(stable$change_error_pct_initial)),
    stable_any_change_over10pct=any(abs(stable$change_error_pct_initial)>10))
}))
replicate_regional <- merge(replicate_regional,replicate_endpoint,
  by=c("scenario_id","scenario","method","replicate"))
mc <- function(x) {
  stopifnot(length(x)==30L,all(is.finite(x)))
  se <- sd(x)/sqrt(length(x));q<-qt(.975,length(x)-1)
  c(mean=mean(x),mcse=se,lower=mean(x)-q*se,upper=mean(x)+q*se,n=length(x))
}
summarize_mc <- function(data,columns) do.call(rbind,lapply(
  split(data,interaction(data$scenario_id,data$method,drop=TRUE)),function(d) {
    do.call(rbind,lapply(columns,function(metric) {
      z<-mc(d[[metric]])
      interval_method <- "Approximate t Monte Carlo interval"
      if (metric=="stable_any_change_over10pct") {
        n<-length(d[[metric]]);p<-mean(d[[metric]]);q<-qnorm(.975)
        denominator<-1+q^2/n;center<-(p+q^2/(2*n))/denominator
        width<-q*sqrt(p*(1-p)/n+q^2/(4*n^2))/denominator
        z[c('lower','upper')]<-center+c(-1,1)*width
        interval_method <- "Wilson binomial interval for replicate event probability"
      }
      data.frame(scenario_id=d$scenario_id[1],scenario=d$scenario[1],
        method=d$method[1],metric=metric,mean=z['mean'],mcse=z['mcse'],
        lower=z['lower'],upper=z['upper'],n=z['n'],interval_method=interval_method,row.names=NULL)
    }))
  }))
total_summary <- summarize_mc(replicate_total,c("rmspe_pct","mean_error_pct",
  "terminal_error_pct","raw_rmse","max_abs_error_pct","coverage","mean_relative_width_pct"))
regional_summary <- summarize_mc(replicate_regional,c("regional_rmspe_pct",
  "regional_mean_error_pct","endpoint_rmspe_initial","stable_mean_abs_change_pct",
  "stable_any_change_over10pct"))

# Methods use the same observations; differences are paired by replicate.
paired <- list()
for (s in scenarios$scenario_id) for (pair in list(c("A","B"),c("C","A"),c("C","B"))) {
  for (metric in c("rmspe_pct","mean_error_pct","terminal_error_pct","coverage")) {
    a<-subset(replicate_total,scenario_id==s & method==pair[1])
    b<-subset(replicate_total,scenario_id==s & method==pair[2])
    a<-a[order(a$replicate),];b<-b[order(b$replicate),]
    stopifnot(identical(a$replicate,b$replicate))
    difference<-a[[metric]]-b[[metric]];z<-mc(difference)
    paired[[paste(s,paste(pair,collapse="-"),metric)]]<-data.frame(
      scenario_id=s,scenario=scenarios$scenario[scenarios$scenario_id==s],
      contrast=paste(pair,collapse=" minus "),metric=metric,
      mean_difference=z['mean'],mcse=z['mcse'],lower=z['lower'],upper=z['upper'],
      first_lower_count=sum(difference < -1e-10),ties=sum(abs(difference)<=1e-10),
      n=length(difference),row.names=NULL)
  }
}
paired <- do.call(rbind,paired)

# Equal weighting of operating hypotheses is an explicit descriptive choice.
# Resample whole replicate vectors so pairing across methods/scenarios is retained.
set.seed(20260920L)
draws <- replicate(5000L,sample.int(30L,30L,replace=TRUE))
boot <- array(NA_real_,c(ncol(draws),3L,2L),
              dimnames=list(NULL,c("A","B","C"),c("average","worst")))
robustness <- list()
for (m in c("A","B","C")) {
  x <- matrix(NA_real_,30,4)
  for (s in 1:4) {
    d<-subset(replicate_total,method==m & scenario_id==s)
    x[d$replicate,s]<-d$rmspe_pct
  }
  scenario_mean<-colMeans(x)
  for (b in seq_len(ncol(draws))) {
    mu<-colMeans(x[draws[,b],,drop=FALSE])
    boot[b,m,]<-c(mean(mu),max(mu))
  }
  robustness[[m]]<-data.frame(method=m,average_score=mean(scenario_mean),
    average_lower=quantile(boot[,m,"average"],.025),
    average_upper=quantile(boot[,m,"average"],.975),
    worst_mean_score=max(scenario_mean),
    worst_lower=quantile(boot[,m,"worst"],.025),worst_upper=quantile(boot[,m,"worst"],.975),
    worst_scenario=scenarios$scenario[which.max(scenario_mean)],
    n_scenarios=4,n_replicates=30,bootstrap_draws=5000,row.names=NULL)
}
robustness<-do.call(rbind,robustness)
robust_pairs<-do.call(rbind,lapply(list(c("A","B"),c("C","A"),c("C","B")),function(pair) {
  do.call(rbind,lapply(c("average","worst"),function(metric) {
    x<-boot[,pair[1],metric]-boot[,pair[2],metric]
    col<-if(metric=="average") "average_score" else "worst_mean_score"
    data.frame(contrast=paste(pair,collapse=" minus "),metric=metric,
      difference=robustness[robustness$method==pair[1],col]-robustness[robustness$method==pair[2],col],
      lower=quantile(x,.025),upper=quantile(x,.975),row.names=NULL)
  }))
}))
outputs<-list(total_annual=total,regional_annual=regional,endpoint_changes=endpoints,
  replicate_total=replicate_total,replicate_regional=replicate_regional,
  total_summary=total_summary,regional_summary=regional_summary,
  paired_differences=paired,robustness_summary=robustness,robustness_paired=robust_pairs)
for (name in names(outputs)) write.csv(outputs[[name]],file.path("output",paste0(name,".csv")),row.names=FALSE)
saveRDS(list(draws=draws,bootstrap_statistics=boot,seed=20260920L),"output/robustness_bootstrap.rds")
print(subset(total_summary,metric=="rmspe_pct"),row.names=FALSE)
print(robustness,row.names=FALSE)
print(robust_pairs,row.names=FALSE)
cat("Summarized360 method-realizations, paired differences and replicate-level Monte Carlo uncertainty.\n")
