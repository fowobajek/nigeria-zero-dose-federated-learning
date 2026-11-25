ensemble_predict <- function(train,test,fit,predict,seeds=SEED+seq_len(N_SEEDS)) {
 total<-numeric(nrow(test));for(s in seeds)total<-total+predict(fit(train,s),test)/length(seeds);total
}

ensemble_fit_signature <- function(configs,vars) {
 settings<-c('lr','l2','mu','rounds','h','drop')
 cfg<-lapply(configs[sort(names(configs))],function(x){
  x<-x[sort(intersect(names(x),settings))]
  lapply(x,as.numeric)
 })
 payload<-list(seed=as.numeric(SEED),variables=unique(vars),models=cfg)
 paste0('cohort-v3-20261119|fit-v2:',jsonlite::toJSON(payload,auto_unbox=TRUE,digits=NA))
}

prepare_ensemble_checkpoint <- function(path,signature,study) {
 stamp<-paste0(path,'.signature')
 recorded<-if(file.exists(stamp))readLines(stamp,warn=FALSE)else character()
 if((file.exists(path)||file.exists(stamp))&&!identical(recorded,signature)) {
  # Preserve incompatible results and their interval instead of mixing them
  # with the new specification or stopping after expensive primary fits.
  root<-file.path(BASE,'output','superseded',PROFILE,study)
  if(!dir.exists(root)&&!dir.create(root,recursive=TRUE))stop('Cannot create checkpoint archive: ',root)
  archive<-tempfile(pattern=paste0('ensemble_',format(Sys.time(),'%Y%m%dT%H%M%S'),'_'),tmpdir=root)
  if(!dir.create(archive))stop('Cannot create checkpoint archive: ',archive)
  files<-c(path,stamp,file.path(dirname(path),paste0('Table_ensemble_refit_interval.',c('csv','html','tex'))))
  for(f in files[file.exists(files)]) {
   if(!file.rename(f,file.path(archive,basename(f))))stop('Cannot archive checkpoint artifact: ',f)
  }
  log_msg(study,' archived incompatible ensemble checkpoint to ',archive,'; starting fresh bootstrap')
 }
 writeLines(signature,stamp)
 invisible(path)
}

ensemble_refits <- function(train,test,fit_predict,score,study,B=B_REFIT,cores=CORES,signature) {
 path<-file.path(OUT,study,'ensemble_refit_bootstrap.csv');signature<-paste(signature,PROFILE,N_SEEDS,B,sep='|')
 prepare_ensemble_checkpoint(path,signature,study)
 old<-if(file.exists(path))fread(path)$replicate else integer();todo<-setdiff(seq_len(B),old)
 one<-function(b){data.table::setDTthreads(1);a<-copy(train);t<-copy(test);a[,wt:=wt*rescale_mult(a,SEED+10000+b)];a<-a[wt>0];t[,wt:=wt*rescale_mult(t,SEED+20000+b)];err<-NA_character_;v<-tryCatch(score(a,t,fit_predict(a,t)),error=function(e){err<<-conditionMessage(e);NA_real_});data.table(replicate=b,estimate=v,error=err,seeds=N_SEEDS)}
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){ans<-parallel::mclapply(batch,one,mc.cores=cores,mc.set.seed=FALSE);if(any(vapply(ans,inherits,logical(1),'try-error')))stop('A bootstrap worker failed outside its model fit; retained checkpoints remain usable.');fwrite(rbindlist(ans),path,append=file.exists(path));log_msg(study,' ensemble refit ',max(batch),'/',B)}
 z<-fread(path);good<-is.finite(z$estimate);if(sum(good)<.95*B)stop('Fewer than 95% successful ensemble refits; inspect the recorded errors.')
 ci<-quantile(z$estimate[good],c(.025,.975));publication_table(data.table(lower=ci[1],upper=ci[2],successful=sum(good),requested=B,seeds=N_SEEDS,hyperparameters_retuned=FALSE),study,'Table_ensemble_refit_interval','Training and evaluation uncertainty for the seed ensemble','Rescaled PSU bootstrap refits training preprocessing and all five neural seeds in full mode, then averages predictions before scoring. Hyperparameters and seed list are fixed; this does not include hyperparameter-selection uncertainty. Evaluation and training rounds are resampled separately.')
}

run_ensemble_refits <- function() {
 d<-analytic_children;cfg<-readRDS(file.path(BASE,'cache',paste0('vaccination_',PROFILE,'_configs.rds')))
 fp<-function(a,t)lapply(c('FedProx','central'),function(method)ensemble_predict(a,t,function(x,s)fit_neural_data(x,VACC,cfg[[method]],method,s),predict_neural_data))
 ensemble_refits(d[year<2024],d[year==2024],fp,function(a,t,p)wm((t$y-p[[1]])^2-(t$y-p[[2]])^2,t$wt),'vaccination',signature=ensemble_fit_signature(cfg[c('FedProx','central')],VACC))
}

review_central_budget_fit <- function(d,vars,cfg,steps,seed) {
 pp<-fit_prep(d,vars);x<-bake(pp,d);w<-weights_round(d);m<-nn_init(ncol(x),h=cfg$h%||%32,seed=seed)
 opt<-list(m=lapply(m,function(z)z*0),v=lapply(m,function(z)z*0));used<-0L
 while(used<steps){
  ix<-sample.int(nrow(d))
  for(i in split(ix,ceiling(seq_along(ix)/64))){
   if(used>=steps)break
   g<-nn_grad(m,x[i,,drop=FALSE],d$y[i],w[i],drop=.1,l2=cfg$l2);used<-used+1L
   opt$m<-Map(function(a,b).9*a+.1*b,opt$m,g);opt$v<-Map(function(a,b).999*a+.001*b*b,opt$v,g)
   m<-Map(function(a,u,v)a-cfg$lr*(u/(1-.9^used))/(sqrt(v/(1-.999^used))+1e-8),m,opt$m,opt$v)
  }
 }
 list(prep=pp,fit=list(model=m),gradient_steps=used)
}

update_budget_sensitivity <- function(tr,te,cfgs,fed_prediction) {
 # Budget uses development population and the already selected FedProx rounds,
 # never 2024 loss. Only final-training update count is matched; not tuning.
 steps<-as.integer(sum(ceiling(table(tr$state)/64))*cfgs$FedProx$rounds)
 p<-Reduce('+',lapply(seq_len(N_SEEDS),function(s){
  m<-review_central_budget_fit(tr,VACC,cfgs$central,steps,SEED+s)
  predict_neural_data(m,te)/N_SEEDS
 }))
 publication_table(cbind(gradient_updates_per_seed=steps,paired_ci(te,fed_prediction,p)),
  'vaccination','Table_gradient_budget_sensitivity','Secondary final-training update-budget comparison',
  'FedProx minus central Brier with the central final fit stopped at the same number of minibatch gradient updates as FedProx. Five-seed predictions in full mode. Original development-selected learning rates/penalties retained. Tuning budgets, batch composition, communication and floating-point operations are not matched. Fixed-prediction uncertainty only; this is not the primary estimator.')
 publication_table(rbindlist(list(cbind(model='central_update_matched',metrics(te$y,p,te$wt)),cbind(model='FedProx',metrics(te$y,fed_prediction,te$wt)))),
  'vaccination','Table_gradient_budget_performance','Update-budget sensitivity performance')
 review_scope('vaccination','Final-training gradient-update budget sensitivity','executed_secondary','Only final update count matched; does not justify equal total-compute or equal tuning claims.')
}

run_vaccination <- function() {
 study<-'vaccination';start_analysis(study);d<-analytic_children;flow_add(study,'Eligible zero-dose cohort, all study rounds',d);tr<-d[year<2024];te<-d[year==2024];flow_add(study,'Development: 2008–2018',tr);flow_add(study,'Held-out test: 2024 (parallel branch)',te);cohort_table(d,study);review_missingness(d,VACC,study)
 clients<-d[,.(n=.N,events=sum(y),weighted_prevalence=wm(y,wt),effective_n=neff(wt)),by=.(year,state)];publication_table(clients,study,'Table_clients','State client composition');save_plot(ggplot(clients,aes(reorder(state,n),n,fill=factor(year)))+geom_col(position='dodge')+coord_flip()+labs(x=NULL,y='Eligible children',fill='Survey'),study,'Figure_client_sizes',8,10)
 cfgs<-lapply(c('central','FedProx','FedAvg','SCAFFOLD'),function(method)tune_neural(tr[year<2018],tr[year==2018],VACC,study,method));names(cfgs)<-c('central','FedProx','FedAvg','SCAFFOLD');saveRDS(cfgs,file.path(BASE,'cache',paste0(study,'_',PROFILE,'_configs.rds')))
 preds<-list();seed_results<-list();cost<-list()
 for(method in names(cfgs)){ps<-matrix(NA_real_,nrow(te),N_SEEDS);for(s in seq_len(N_SEEDS)){log_msg(study,' refit ',method,' seed ',s);m<-fit_neural_data(tr,VACC,cfgs[[method]],method,SEED+s);ps[,s]<-predict_neural_data(m,te);seed_results[[paste(method,s)]]<-cbind(model=method,seed=s,metrics(te$y,ps[,s],te$wt));cost[[paste(method,s)]]<-cbind(model=method,seed=s,tail(m$fit$history,1));saveRDS(m,file.path(BASE,'cache',paste0(study,'_',PROFILE,'_',method,'_',s,'.rds')))};preds[[method]]<-rowMeans(ps)}
 cfg<-tune_tree(tr[year<2018],tr[year==2018],VACC,study,'tree');preds$boosting<-predict_tree(train_tree(tr,VACC,cfg),te);preds$ridge<-pred_logistic(fit_logistic(tr,VACC),te)
 z<-review_report_predictions(te,preds,study);publication_table(z,study,'Table_performance','2024 predictive performance','Neural predictions average the prespecified training seeds; individual seed estimates are reported separately.');write_csv(rbindlist(seed_results),file.path(OUT,study,'seed_performance.csv'));publication_table(rbindlist(cost),study,'Table_communication','Training and communication costs','Bytes count model parameters sent and received; transport overhead is excluded. Central epochs and federated rounds are not equal computational budgets.')
 final_compare(te,preds$FedProx,preds$central,study,'FedProx minus central neural network')
 run_ensemble_refits()
 update_budget_sensitivity(tr,te,cfgs,preds$FedProx)
 review_flow_figure(study)
 mark_status(study,'executed','Temporal validation and final-update sensitivity completed')
}
