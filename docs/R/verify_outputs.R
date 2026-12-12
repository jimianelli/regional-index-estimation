# Run from the study directory: Rscript R/verify_outputs.R
# Independent verification only: no optimizer, no REMA fits, no modified data.
# Exact Gaussian calculations below verify the saved native REMA model states.
# Native initial-state distribution and fixed extra CV checked against official
# source https://raw.githubusercontent.com/afsc-assessments/rema/master/src/rema.cpp
# (accessed 2026-09-18) and independently against all saved likelihoods/states.
root <- "."
s <- readRDS(file.path(root, 'data/simulation.rds'))
r <- readRDS(file.path(root, 'output/results.rds'))
checks <- list()
checks$rows <- c(truth=nrow(s$truth), observations=nrow(s$observations), combined=nrow(s$combined), diagnostics=nrow(r$diagnostics), estimates=nrow(r$estimates), totals=nrow(r$totals), metrics=nrow(r$metrics))
stopifnot(identical(s$config$years, 1980:2026),s$config$n_replicates==5L,all(s$truth$biomass==1),all(s$combined$true_biomass==3))
stopifnot(!anyDuplicated(s$observations[,c('replicate','year','area')]),all(table(s$observations$replicate,s$observations$area)==47))
RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(s$config$seed)
stopifnot(identical(rnorm(705), s$observations$normal_deviate))
stopifnot(max(abs(s$observations$observation - exp(sqrt(log1p(.3^2))*s$observations$normal_deviate-log1p(.3^2)/2)))<1e-14)
a <- aggregate(cbind(observation,generating_variance,true_biomass)~replicate+year,s$observations,sum)
stopifnot(isTRUE(all.equal(a[,names(a)],s$combined[,names(a)],tolerance=0)))
stopifnot(max(abs(s$combined$generating_variance-.27))<1e-14, max(abs(s$combined$rema_cv-.3/sqrt(3)))<1e-14)
# Exact Gaussian random-walk likelihood and conditional state mode at an ALREADY fitted q.
# This is an independent numerical evaluation, with no optimization or new simulation.
kalman <- function(y,s2,q,m0=10,p0=1e6) {
 n<-length(y); am<-ap<-fm<-fp<-numeric(n); nll<-0
 for(i in seq_len(n)) {
  am[i]<-if(i==1)m0 else fm[i-1]; ap[i]<-if(i==1)p0 else fp[i-1]+q^2
  innovation<-y[i]-am[i]; v<-ap[i]+s2[i]
  nll<-nll+0.5*(log(2*pi)+log(v)+innovation^2/v)
  fm[i]<-am[i]+(ap[i]/v)*innovation
  fp[i]<-s2[i]*ap[i]/v
 }
 sm<-fm; sp<-fp
 for(i in rev(seq_len(n-1))) {
  gain<-fp[i]/ap[i+1]
  sm[i]<-fm[i]+gain*(sm[i+1]-am[i+1])
  sp[i]<-fp[i]+gain^2*(sp[i+1]-ap[i+1])
 }
 list(nll=nll,sm=sm,sp=sp)
}
files<-list.files(file.path(root,'output/fits'),pattern='rds$',full.names=TRUE)
audit<-do.call(rbind,lapply(files,function(file){
 f<-readRDS(file); id<-f$diagnostics$fit_id; diag<-f$diagnostics
 obs<-f$input$biomass_dat
 expected<-if(diag$series=='combined')subset(s$combined,replicate==diag$replicate) else subset(s$observations,replicate==diag$replicate & area==diag$series)
 expected<-expected[order(expected$year),]
 stopifnot(identical(obs$year,1980:2026),max(abs(obs$biomass-expected$observation))==0,max(abs(obs$cv-expected$rema_cv))==0)
 stopifnot(f$input$data$multi_survey==0,f$input$data$PE_penalty_type==0,all(is.na(f$input$map$log_tau_biomass)))
 stopifnot(max(abs(f$estimates$estimate-exp(f$report$log_biomass_pred)))==0)
 logsd2<-log1p((obs$cv+exp(f$input$par$log_tau_biomass))^2)
 q<-exp(f$optimizer$par['log_PE']); y<-log(obs$biomass)
 exact<-kalman(y,logsd2,q)
 boundary<-kalman(y,logsd2,0)
 data.frame(fit_id=id,q=q,native_nll=f$optimizer$objective,exact_nll=exact$nll,nll_difference=f$optimizer$objective-exact$nll,constant_nll=boundary$nll,native_minus_constant=f$optimizer$objective-boundary$nll,max_log_state_difference=max(abs(exact$sm-f$estimates$log_estimate)),max_biomass_difference=max(abs(exp(exact$sm)-f$estimates$estimate)),max_distance_from_constant=max(abs(f$estimates$estimate-exp(boundary$sm))),boundary_biomass=exp(boundary$sm[1]),reported_biomass_min=min(f$estimates$estimate),reported_biomass_max=max(f$estimates$estimate))
}))
checks$diagnostics <- c(boundary=sum(r$diagnostics$near_boundary),optimizer_fail=sum(r$diagnostics$convergence!=0),pd_hessian_fail=sum(!r$diagnostics$sdreport_pdHess),regular=sum(r$diagnostics$uncertainty_regular),max_gradient=max(r$diagnostics$max_abs_gradient))
# Check extracted regional sums and direct combined predictions exactly.
for(rep_id in 1:5) {
 e<-subset(r$estimates,replicate==rep_id)
 regional<-aggregate(estimate~year,subset(e,series!='combined'),sum)
 tA<-subset(r$totals,replicate==rep_id & method=='A: fit areas, then sum')
 tB<-subset(r$totals,replicate==rep_id & method=='B: sum surveys, then fit')
 stopifnot(max(abs(regional$estimate-tA$estimate))==0, max(abs(subset(e,series=='combined')$estimate-tB$estimate))==0)
}
checks$mean_results <- aggregate(cbind(mean_estimate,mean_error,mean_relative_error_pct,rmse,terminal_estimate,terminal_error_pct)~method,r$metrics,mean)
names(checks$mean_results)[names(checks$mean_results)=='rmse'] <- 'mean_within_replicate_rmse'
checks$analytic_targets<-c(regional_sum=3/sqrt(1.09),combined_approx=3/sqrt(1.03))
checks$max_boundary_comparison<-sapply(audit[audit$q<1e-4,c('nll_difference','native_minus_constant','max_log_state_difference','max_biomass_difference','max_distance_from_constant')],function(x)max(abs(x)))
checks$min_profile_delta<-min(r$profiles$delta_nll_from_optimizer)
# Verify CSV exports agree with saved numeric records to export precision.
check_csv <- function(file, expected, cols) {
 got <- read.csv(file.path(root,file),stringsAsFactors=FALSE)
 stopifnot(nrow(got)==nrow(expected),all(cols %in% names(got)))
 for(nm in cols) {
  if(is.numeric(expected[[nm]])) {
   stopifnot(isTRUE(all.equal(got[[nm]],expected[[nm]],tolerance=1e-12,check.attributes=FALSE)))
  } else stopifnot(identical(got[[nm]],expected[[nm]]))
 }
}
check_csv('data/truth.csv',s$truth,c('replicate','year','area','biomass'))
check_csv('data/area_observations.csv',s$observations,c('replicate','year','area','observation','normal_deviate','generating_variance','rema_cv'))
check_csv('data/combined_observations.csv',s$combined,c('replicate','year','observation','generating_variance','rema_cv'))
check_csv('output/fit_estimates.csv',r$estimates,c('fit_id','year','log_estimate','estimate'))
check_csv('output/total_estimates.csv',r$totals,c('replicate','year','method','estimate','error'))
check_csv('output/fit_diagnostics.csv',r$diagnostics,c('fit_id','convergence','process_sd','near_boundary','sdreport_pdHess'))
stopifnot(length(files)==20L,nrow(s$truth)==705L,nrow(s$observations)==705L,nrow(s$combined)==235L)
stopifnot(nrow(r$diagnostics)==20L,sum(r$diagnostics$series=='combined')==5L,nrow(r$estimates)==940L,nrow(r$totals)==470L,nrow(r$metrics)==10L)
stopifnot(max(abs(audit$nll_difference))<1e-5,max(audit$max_log_state_difference)<1e-12)
stopifnot(max(audit$max_distance_from_constant[audit$q<1e-4])<1e-6)
checks$pooled_rmse <- aggregate(error~method,r$totals,function(x)sqrt(mean(x^2)))
names(checks$pooled_rmse)[2] <- 'pooled_rmse_235_replicate_years'
checks$verified <- c('5 replicates x 47 years x 3 areas and fixed truths',
 'fixed seed replay exactly matches all 705 saved normal deviates',
 'saved surveys recover mean-unbiased lognormal generator',
 'combined surveys equal same-replicate same-year area sums',
 'known arithmetic generating variances and fixed combined CV',
 '20 saved native input series exactly equal their source surveys',
 'estimated states equal exp(saved native log states)',
 'method A totals sum the three regional estimates; B equals combined fit',
 'CSV records agree with RDS records within numerical export precision',
 'exact Gaussian evaluation agrees with saved native marginal likelihoods and modes',
 '18 near-boundary state trajectories agree with exact constant-state limit')
write.csv(audit,file.path(root,'output/numerical_validation.csv'),row.names=FALSE)
summary_text <- c(
 'Independent numerical validation: PASS',
 'Run from study directory: Rscript R/verify_outputs.R',
 'This script performs no model fitting or optimization and alters no source data/results.',
 'Seed replay verifies the existing saved random sequence only.',
 'Native model check includes initial log state N(10,1000^2) and fixed extra CV 1e-7.',
 'The constant-process limit is a diagnostic calculation, not a replacement fitted estimator.',
 '',capture.output(print(checks)),
 '',sprintf('Maximum absolute marginal-NLL discrepancy across 20 fits: %.12g',max(abs(audit$nll_difference))),
 sprintf('Maximum absolute log-state mode discrepancy across 20 fits: %.12g',max(audit$max_log_state_difference)),
 sprintf('Maximum biomass-mode discrepancy across 20 fits: %.12g',max(audit$max_biomass_difference)),
 sprintf('Maximum biomass distance from constant limit for 18 boundary fits: %.12g',max(audit$max_distance_from_constant[audit$q<1e-4])),
 '', 'Interpretation: stable point modes do not repair nonregular process-variance uncertainty.',
 'Four optimizer flags and ten non-positive-definite Hessians remain recorded and must be reported.')
writeLines(summary_text,file.path(root,'output/validation-summary.txt'))
cat(paste(summary_text,collapse='\n'),'\n')
