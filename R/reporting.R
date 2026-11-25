html_escape <- function(x) {x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);gsub('>','&gt;',x,fixed=TRUE)}

publication_table <- function(d,study,name,title,note='') {
 write_csv(d,file.path(OUT,study,paste0(name,'.csv')));x<-copy(as.data.table(d));for(v in names(x))if(is.numeric(x[[v]]))x[,(v):=ifelse(is.na(get(v)),'—',formatC(get(v),format='fg',digits=4))]
 h<-paste0('<!doctype html><meta charset="utf-8"><style>body{font:14px Georgia;margin:40px;max-width:1300px}table{border-collapse:collapse;width:100%;font-size:12px}th,td{padding:7px;text-align:left;vertical-align:top}th{border-top:2px solid;border-bottom:1px solid}tr:last-child td{border-bottom:2px solid}caption{text-align:left;font-weight:bold;padding:12px 0}.note{font-size:12px}</style><h1>',html_escape(title),'</h1>',if(PROFILE=='integration')'<p><b>INTEGRATION RUN — NOT FINAL INFERENCE</b></p>'else'',knitr::kable(x,format='html',escape=TRUE),'<p class="note">',html_escape(note),'</p>')
 writeLines(h,file.path(OUT,study,paste0(name,'.html')))
 writeLines(as.character(knitr::kable(x,format='latex',booktabs=TRUE,escape=TRUE,caption=title)),file.path(OUT,study,paste0(name,'.tex')))
}

cohort_table <- function(d,study) {
 a<-d[,.(children=.N,events=sum(y),PSUs=uniqueN(psu),states=uniqueN(na.omit(state)),effective_n=neff(wt),weighted_percent=100*wm(y,wt)),by=year]
 publication_table(a,study,'Table_1_cohort','Analytic cohort by survey round','Effective n is the Kish weight-only effective sample size; it does not include design effects from clustering. Counts are unweighted; proportions are survey weighted.')
}

missing_table <- function(d,vars,study) {
 z<-rbindlist(lapply(intersect(vars,names(d)),function(v)d[,.(variable=v,n=.N,missing=sum(is.na(get(v))),percent_missing=100*mean(is.na(get(v)))),by=year]));write_csv(z,file.path(OUT,study,'covariate_missingness.csv'))
}

mark_status <- function(study,status,detail) {write_csv(data.table(study=study,profile=PROFILE,status=status,detail=detail,time=as.character(Sys.time())),file.path(OUT,study,'status.csv'))}

start_analysis <- function(study) {p<-file.path(OUT,study,'cohort_flow.csv');if(file.exists(p))unlink(p);mark_status(study,'running','See run log for current stage')}

final_compare <- function(d,p1,p0,study,label) {z<-paired_ci(d,p1,p0);z[,comparison:=label];publication_table(z,study,'Table_primary_contrast','Prespecified primary contrast','Negative Brier difference favours the first model. Interval conditions on fitted models. Training-refit intervals are separate. Integration output is not suitable for submission.');z}

prediction_calibration <- function(d,preds) {
 rbindlist(lapply(names(preds),function(model_name){
  t<-copy(d[,.(y,wt,psu,strata)]);t[,p:=preds[[model_name]]]
  br<-unique(quantile(t$p,seq(0,1,.1)))
  t[,bin:=if(length(br)>1)cut(p,br,include.lowest=TRUE)else factor(1)]
  tab<-t[,.(observed=wm(y,wt),predicted=wm(p,wt),n=.N),by=bin]
  # Assign outside data.table's column scope: n is the bin count, not a model.
  set(tab,j='model',value=rep(model_name,nrow(tab)))
  tab
 }))
}

prediction_subgroups <- function(d,preds) {
 groups<-intersect(c('state','v190','v106','b4','v025'),names(d))
 rbindlist(lapply(groups,function(group_name)rbindlist(lapply(names(preds),function(model_name){
  q<-copy(d[,.(y,wt,psu)]);q[,`:=`(p=preds[[model_name]],level=as.character(d[[group_name]]))]
  tab<-q[,{z<-metrics(y,p,wt);ok<-sum(y)>=20&&sum(1-y)>=20&&uniqueN(psu)>=10
   if(!ok)for(nm in setdiff(names(z),c('n','events')))z[,(nm):=NA_real_]
   z[,reportable:=ok];z},by=level]
  set(tab,j='group',value=rep(group_name,nrow(tab)))
  set(tab,j='model',value=rep(model_name,nrow(tab)))
  tab
 }))),fill=TRUE)
}

report_predictions <- function(d,preds,study,tag='primary') {
 if(is.null(names(preds))||any(!nzchar(names(preds)))||anyDuplicated(names(preds)))stop('Predictions require unique model names')
 z<-rbindlist(lapply(names(preds),function(model_name)cbind(model=model_name,metrics(d$y,preds[[model_name]],d$wt))));write_csv(z,file.path(OUT,study,paste0(tag,'_performance.csv')))
 cal<-prediction_calibration(d,preds)
 cal[,model:=factor(model,levels=names(preds))]
 write_csv(cal,file.path(OUT,study,paste0(tag,'_calibration.csv')));save_plot(ggplot(cal,aes(predicted,observed,color=model,group=model))+geom_abline(slope=1,intercept=0,lty=2,color='grey50')+geom_line()+geom_point()+coord_equal()+labs(x='Predicted probability',y='Observed survey-weighted proportion',color='Model',title='Calibration in held-out data'),study,paste0(tag,'_calibration'))
 sg<-prediction_subgroups(d,preds);write_csv(sg,file.path(OUT,study,paste0(tag,'_subgroups.csv')))
 saveRDS(list(keys=d[,.(id,psu,strata)],predictions=preds),file.path(BASE,'cache',paste0(study,'_',tag,'_predictions.rds')));z
}

review_vectors <- function(d) setNames(lapply(names(d),function(n)d[[n]]),names(d))

review_archive <- function(files,study,reason) {
 files<-files[file.exists(files)];if(!length(files))return(invisible(NULL))
 root<-file.path(BASE,'output','superseded',PROFILE,study);dir.create(root,recursive=TRUE,showWarnings=FALSE)
 dest<-tempfile('review_',tmpdir=root);if(!dir.create(dest))stop('Cannot create review archive')
 for(f in files)if(!file.rename(f,file.path(dest,basename(f))))stop('Cannot archive ',f)
 writeLines(reason,file.path(dest,'reason.txt'));log_msg(study,' archived ',length(files),' files: ',reason)
}

review_scope <- function(study,module,status,detail) {
 path<-file.path(OUT,study,'implementation_scope.csv')
 a<-if(file.exists(path))fread(path)else data.table(module=character(),status=character(),detail=character())
 keep<-which(a$module!=module);a<-a[keep]
 a<-rbindlist(list(a,data.table(module=module,status=status,detail=detail)),use.names=TRUE,fill=TRUE)
 write_csv(a,path);invisible(a)
}

review_validate_bootstrap <- function(rows,B,targets) {
 x<-copy(as.data.table(rows));required<-c('replicate',targets,'error')
 if(!setequal(names(x),required))stop('Invalid review checkpoint columns')
 if(!is.numeric(x$replicate)||any(!is.finite(x$replicate))||any(x$replicate!=floor(x$replicate)|x$replicate<1|x$replicate>B)||anyDuplicated(x$replicate))stop('Invalid review replicate IDs')
 if(any(!vapply(x[,..targets],is.numeric,logical(1)))||any(is.infinite(as.matrix(x[,..targets]))))stop('Invalid review estimates')
 x<-x[,..required];x[,`:=`(replicate=as.integer(replicate),error=as.character(error))];setorder(x,replicate);x
}

review_bootstrap <- function(study,tag,point,one,spec,B=B_EVAL,cores=CORES) {
 stopifnot(is.numeric(point),length(point)>0L,!is.null(names(point)),!anyDuplicated(names(point)),
  !any(names(point)%in%c('replicate','error')),length(B)==1L,B>=2,B==floor(B),
  length(cores)==1L,is.finite(cores),cores>=1,cores==floor(cores))
 # Non-estimable original targets are never made reportable by resampling.
 targets<-names(point)[is.finite(point)];if(!length(targets))stop('No estimable review targets')
 signature<-refit_hash(list(version=1L,spec=spec,targets=targets,point=point,seed=SEED,B=B,profile=PROFILE,
  frame=review_vectors(survey_frame()),code=tools::md5sum(review_code_files()),R=R.version.string,
  one=deparse(one,control='keepInteger')))
 path<-file.path(OUT,study,paste0(tag,'_bootstrap.rds'));empty<-as.data.table(setNames(c(list(integer()),rep(list(numeric()),length(targets)),list(character())),c('replicate',targets,'error')))
 rows<-empty
 if(file.exists(path)){
  old<-tryCatch(readRDS(path),error=function(e)NULL)
  if(is.list(old)&&identical(old$signature,signature))rows<-tryCatch(review_validate_bootstrap(old$rows,B,targets),error=function(e)NULL)else rows<-NULL
  if(is.null(rows)){review_archive(path,study,'Review data/code/settings changed or checkpoint invalid');rows<-empty}
 }
 good<-if(nrow(rows))rowSums(is.finite(as.matrix(rows[,..targets])))==length(targets)else logical()
 todo<-setdiff(seq_len(B),rows$replicate[good]);cores<-if(.Platform$OS.type=='windows')1L else max(1L,cores)
 worker<-function(b){
  data.table::setDTthreads(1L);set.seed(SEED+700000L+b)
  err<-NA_character_;v<-tryCatch({z<-one(b);if(!is.numeric(z)||!all(targets%in%names(z)))stop('Review target schema changed');z[targets]},error=function(e){err<<-conditionMessage(e);setNames(rep(NA_real_,length(targets)),targets)})
  if(any(!is.finite(v))&&is.na(err))err<-'One or more targets non-estimable in this replicate'
  as.data.table(c(list(replicate=b),as.list(v),list(error=err)))
 }
 old_threads<-getDTthreads();on.exit(setDTthreads(old_threads),add=TRUE)
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){
  ans<-if(cores==1L)lapply(batch,worker)else parallel::mclapply(batch,worker,mc.cores=cores,mc.set.seed=FALSE)
  ans<-lapply(seq_along(ans),function(j){if(is.data.frame(ans[[j]]))return(ans[[j]]);as.data.table(c(list(replicate=batch[j]),setNames(rep(list(NA_real_),length(targets)),targets),list(error='Worker did not return a result')))})
  rows<-review_validate_bootstrap(rbindlist(c(list(rows[!replicate%in%batch]),ans),use.names=TRUE),B,targets)
  refit_atomic_write(path,function(p)saveRDS(list(signature=signature,rows=rows),p,version=2))
  if(max(batch)%%max(cores,25L)<cores||max(batch)==B)log_msg(study,' ',tag,' bootstrap ',max(batch),'/',B)
 }
 result<-rbindlist(lapply(names(point),function(k){
  v<-if(k%in%targets)rows[[k]]else numeric();v<-v[is.finite(v)];ok<-is.finite(point[[k]])&&length(v)>=ceiling(.95*B)
  data.table(target=k,estimate=point[[k]],lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,
   successful=length(v),requested=B,interval_status=if(!is.finite(point[[k]]))'point_not_estimable'else if(ok)'pointwise'else'insufficient_refits')
 }))
 write_csv(result,file.path(OUT,study,paste0(tag,'_intervals.csv')))
 write_csv(rows[,.(replicate,error)],file.path(OUT,study,paste0(tag,'_bootstrap_diagnostics.csv')))
 invisible(list(intervals=result,rows=rows))
}

review_metric_vector <- function(y,p,w) {
 if(!any(is.finite(w)&w>0))return(setNames(rep(NA_real_,7),c('brier','logloss','auroc','average_precision','prevalence','calibration_intercept','calibration_slope')))
 a<-metrics(y,p,w);unlist(a[,.(brier,logloss,auroc,average_precision,prevalence,calibration_intercept,calibration_slope)],use.names=TRUE)
}

review_prediction_intervals <- function(d,preds,study,tag='primary',B=B_EVAL,groups=c('state','v190','v106','b4','v025')) {
 groups<-intersect(groups,names(d));cells<-list(overall=seq_len(nrow(d)))
 labels<-data.table(cell='overall',group='overall',level='all')
 for(g in groups)for(v in unique(as.character(d[[g]]))){
  ix<-which(if(is.na(v))is.na(d[[g]])else !is.na(d[[g]])&as.character(d[[g]])==v)
  if(sum(d$y[ix])<20||sum(1-d$y[ix])<20||uniqueN(d$psu[ix])<10)next
  id<-paste0('cell',length(cells)+1L);cells[[id]]<-ix;labels<-rbind(labels,data.table(cell=id,group=g,level=v))
 }
 catalog<-CJ(cell=names(cells),model=names(preds),metric=names(review_metric_vector(d$y,preds[[1]],d$wt)))
 catalog[,target:=paste0('t',seq_len(.N))]
 score<-function(w){
  vals<-list()
  for(cell in names(cells))for(model in names(preds)){
   ix<-cells[[cell]];v<-review_metric_vector(d$y[ix],preds[[model]][ix],w[ix])
   vals[[paste(cell,model,sep='|')]]<-v
  }
  setNames(vapply(seq_len(nrow(catalog)),function(j)vals[[paste(catalog$cell[j],catalog$model[j],sep='|')]][[catalog$metric[j]]],numeric(1)),catalog$target)
 }
 point<-score(d$wt);ans<-review_bootstrap(study,paste0(tag,'_metric'),point,
  function(b)score(d$wt*rescale_mult(d,SEED+700000L+b)),
  spec=list(data=review_vectors(d[,.(id,year,psu,strata,wt,y)]),cells=cells,predictions=preds,catalog=as.data.frame(catalog)),B=B)
 out<-merge(merge(catalog,ans$intervals,by='target'),labels,by='cell');out[,inference:='Pointwise rescaled PSU interval conditional on fitted predictions; no multiplicity correction']
 write_csv(out,file.path(OUT,study,paste0(tag,'_metric_intervals.csv')))
 review_scope(study,paste(tag,'metric uncertainty'),if(all(out$interval_status=='pointwise'))'executed_secondary'else'executed_with_nonestimable_metrics','Pointwise fixed-prediction intervals; sparse original subgroups suppressed. No model-selection or training uncertainty.')
 invisible(out)
}

review_report_predictions <- function(d,preds,study,tag='primary') {
 z<-report_predictions(d,preds,study,tag)
 # Fail fast if a future reporting edit reintroduces the n/model scoping bug.
 cal<-fread(file.path(OUT,study,paste0(tag,'_calibration.csv')))
 sg<-fread(file.path(OUT,study,paste0(tag,'_subgroups.csv')))
 if(!setequal(cal$model,names(preds))||!setequal(sg$model,names(preds))||anyDuplicated(sg[,.(model,group,level)]))stop('Prediction reporting labels are invalid')
 if(any(cal[,.(n=sum(n)),by=model]$n!=nrow(d)))stop('Calibration denominators do not reconcile')
 review_prediction_intervals(d,preds,study,tag);z
}

review_missingness <- function(d,vars,study) {
 missing_table(d,vars,study)
 a<-rbindlist(lapply(intersect(vars,names(d)),function(v){
  x<-d[[v]];miss<-if(is.numeric(x))!is.finite(x)else is.na(x)
  structural<-if(v=='b11'&&'first_birth'%in%names(d))miss&d$first_birth%in%TRUE else rep(FALSE,nrow(d))
  data.table(year=d$year,missing=miss,structural=structural)[,.(variable=v,n=.N,missing=sum(missing),
   structural_first_birth=sum(structural),unclassified_missing=sum(missing&!structural),all_missing=all(missing)),by=year]
 }))
 a[,interpretation:=ifelse(variable%in%c('m13','m14'),'Questionnaire routing may explain missingness; unclassified is not automatically item nonresponse',
  ifelse(all_missing,'Entire round unavailable in this analytic cohort; questionnaire/design reason must be verified','First-birth interval is structural; other missingness is not assumed random'))]
 publication_table(a,study,'Table_missingness_applicability','Covariate missingness and applicability',
  'Only missing preceding intervals in identified first births are automatically classified as structural. Other routing/design causes are not guessed. Primary encoding uses training medians plus indicators or categorical missing levels; no full-cohort imputation is used.')
}

review_flow_figure <- function(study) {
 path<-file.path(OUT,study,'cohort_flow.csv');if(!file.exists(path))return(invisible(NULL));d<-fread(path);if(!nrow(d))return(invisible(NULL))
 labels<-vapply(seq_len(nrow(d)),function(i)paste(c(strwrap(sub(' (parallel branch)','',d$stage[i],fixed=TRUE),width=43),
  paste0('n = ',format(d$n[i],big.mark=','),' | PSUs = ',d$psus[i])),collapse='\n'),character(1))
 # Measure text on the same graphics system used to draw it; no separate
 # Graphviz renderer/font metrics can clip the raster export.
 grDevices::pdf(NULL);grid::grid.newpage()
 widths<-vapply(labels,function(x)grid::convertWidth(grid::grobWidth(grid::textGrob(x,gp=grid::gpar(fontsize=12))), 'inches',valueOnly=TRUE),numeric(1))+.5
 heights<-(lengths(strsplit(labels,'\n'))*.22)+.35;grDevices::dev.off()
 dev<-which(grepl('Development',d$stage));test<-which(grepl('Held-out',d$stage));branch<-length(dev)==1&&length(test)==1&&dev>1&&test==dev+1L
 level<-seq_len(nrow(d));if(branch)level[test]<-level[dev]
 width<-max(7,max(widths)+1,if(branch)2*max(widths[c(dev,test)])+1.5 else 0)
 step<-max(heights)+.55;height<-max(2,max(level)*step+.5)
 x<-rep(width/2,nrow(d));if(branch){x[dev]<-width/4;x[test]<-3*width/4}
 y<-height-.35-(level-.5)*step
 edges<-if(nrow(d)>1)cbind(seq_len(nrow(d)-1),2:nrow(d))else matrix(integer(),ncol=2)
 if(branch){edges<-edges[!(edges[,1]==dev&edges[,2]==test),,drop=FALSE];edges<-rbind(edges,c(dev-1,test))}
 for(ext in c('pdf','png','svg')){
  file<-file.path(OUT,study,paste0('Figure_cohort_flow.',ext))
  switch(ext,pdf=grDevices::pdf(file,width=width,height=height),
   png=grDevices::png(file,width=width,height=height,units='in',res=300,type=if(capabilities('cairo'))'cairo'else'quartz'),
   svg=grDevices::svg(file,width=width,height=height))
  tryCatch({grid::grid.newpage()
   if(nrow(edges))for(j in seq_len(nrow(edges))){a<-edges[j,1];b<-edges[j,2];grid::grid.lines(x=grid::unit(c(x[a],x[b]),'in'),y=grid::unit(c(y[a]-heights[a]/2,y[b]+heights[b]/2),'in'),arrow=grid::arrow(length=grid::unit(.10,'in'),type='closed'),gp=grid::gpar(col='#40545e'))}
   for(j in seq_along(labels)){grid::grid.roundrect(x=grid::unit(x[j],'in'),y=grid::unit(y[j],'in'),width=grid::unit(widths[j],'in'),height=grid::unit(heights[j],'in'),r=grid::unit(.08,'in'),gp=grid::gpar(fill='#e6f1f6',col='#263b44'));grid::grid.text(labels[j],x=grid::unit(x[j],'in'),y=grid::unit(y[j],'in'),gp=grid::gpar(fontsize=12))}
  },finally=grDevices::dev.off())
 }
 # Prior DOT is not the source of these new exports.
 old<-file.path(OUT,study,'Figure_cohort_flow.dot');review_archive(old,study,'Flow rendered with measured grid labels; former DOT superseded')
}

review_code_files <- function() list.files(file.path(ROOT,'R'),pattern='[.]R$',full.names=TRUE)
