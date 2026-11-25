fit_prep <- function(d,vars) {
 vars<-intersect(unique(vars),names(d));spec<-list();columns<-character()
 for(v in vars){x<-d[[v]]
  if(all(is.na(x)))next
  if(is.character(x)||is.factor(x)||is.logical(x)){
   z<-as.character(x);z[is.na(z)]<-'__missing__';lev<-sort(unique(z));if(length(lev)<2)next
   # Retain substantive labels; regularisation handles rare categories.
   lev<-unique(c(lev,'__missing__','__novel__'));spec[[v]]<-list(type='cat',levels=lev)
  }else{z<-as.numeric(x);med<-median(z,na.rm=TRUE);z[!is.finite(z)]<-med;s<-sd(z);if(!is.finite(s)||s==0)next;spec[[v]]<-list(type='num',median=med,mean=mean(z),sd=s)}
 };structure(list(spec=spec),class='dhs_prep')
}

bake <- function(prep,d) {
 xs<-lapply(names(prep$spec),function(v){s<-prep$spec[[v]];x<-if(v%in%names(d))d[[v]]else rep(NA,nrow(d));if(s$type=='num'){z<-as.numeric(x);miss<-!is.finite(z);z[miss]<-s$median;r<-cbind((z-s$mean)/s$sd,as.numeric(miss));colnames(r)<-c(v,paste0(v,'_missing'));r}else{z<-as.character(x);z[is.na(z)]<-'__missing__';z[!z%in%s$levels]<-'__novel__';r<-outer(z,s$levels,'==')*1;colnames(r)<-paste0(v,'=',s$levels);r}})
 if(!length(xs))stop('No usable predictors');m<-do.call(cbind,xs);storage.mode(m)<-'double';m
}

clamp <- function(p) pmin(pmax(as.numeric(p),1e-8),1-1e-8)

rescale_mult <- function(d,seed=NULL) {
 if(!is.null(seed))set.seed(seed);u<-if(all(grepl('^[12][0-9]{3}:',d$psu)))survey_frame()[year%in%as.integer(sub(':.*','',unique(d$psu)))]else unique(d[,.(psu,strata)]);stopifnot(all(d$psu%in%u$psu));u[,mult:={n<-.N;if(n==1)1 else as.numeric(tabulate(sample.int(n,n-1,replace=TRUE),nbins=n))*n/(n-1)},by=strata];u$mult[match(d$psu,u$psu)]
}

metrics <- function(y,p,w) {
 p<-clamp(p);o<-data.table(y=y,p=p,w=w)[is.finite(y)&is.finite(w)&w>0];y<-o$y;p<-o$p;w<-o$w
 z<-o[,.(pos=sum(w*y),neg=sum(w*(1-y))),by=p][order(p)];tp<-sum(z$pos);tn<-sum(z$neg)
 auc<-if(tp>0&&tn>0)sum(z$pos*(cumsum(z$neg)-z$neg/2))/(tp*tn)else NA_real_
 z<-z[order(-p)];ap<-if(tp>0)sum(z$pos/tp*cumsum(z$pos)/cumsum(z$pos+z$neg))else NA_real_
 lp<-qlogis(p);cal<-tryCatch(suppressWarnings(glm(y~lp,weights=w/mean(w),family=quasibinomial())),error=function(e)NULL)
 data.table(n=length(y),events=sum(y),effective_n=neff(w),prevalence=wm(y,w),brier=wm((y-p)^2,w),logloss=-wm(y*log(p)+(1-y)*log1p(-p),w),auroc=auc,average_precision=ap,calibration_intercept=if(is.null(cal))NA_real_ else coef(cal)[1],calibration_slope=if(is.null(cal))NA_real_ else coef(cal)[2])
}

paired_ci <- function(d,p1,p0,B=B_EVAL,seed=SEED) {
 a<-(d$y-p1)^2-(d$y-p0)^2;est<-wm(a,d$wt);r<-vapply(seq_len(B),function(b)wm(a,d$wt*rescale_mult(d,seed+b)),numeric(1));ci<-quantile(r,c(.025,.975),na.rm=TRUE);se<-sd(r,na.rm=TRUE)
 data.table(estimate=est,lower=ci[1],upper=ci[2],se=se,p=if(se>0)2*pnorm(-abs(est/se))else NA_real_,replicates=B,inference='Paired rescaled PSU bootstrap conditional on trained models')
}

tree_frame <- function(x) {
 if(is.data.frame(x))return(x);nm<-colnames(x);if(is.null(nm)){colnames(x)<-paste0('x',seq_len(ncol(x)));nm<-colnames(x)};cat<-grepl('=',nm,fixed=TRUE);groups<-unique(sub('=.*','',nm[cat]));out<-as.data.frame(x[,!cat,drop=FALSE]);for(g in groups){ix<-which(startsWith(nm,paste0(g,'=')));lev<-sub(paste0('^',g,'='),'',nm[ix]);out[[g]]<-factor(lev[max.col(x[,ix,drop=FALSE],ties.method='first')],levels=lev)};out
}

fit_tree <- function(x,y,w,cfg) {
 withCallingHandlers(gbm::gbm.fit(x=tree_frame(x),y=y,distribution='bernoulli',w=w/sum(w)*length(w),n.trees=cfg$trees,interaction.depth=cfg$depth,n.minobsinnode=cfg$leaf,shrinkage=cfg$rate,bag.fraction=1,verbose=FALSE),warning=function(w)if(grepl('has no variation',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning'))
}

pred_tree <- function(m,x) clamp(predict(m,tree_frame(x),n.trees=m$n.trees,type='response'))

tree_grid <- function() {g<-CJ(rate=c(.03,.1),depth=c(2L,4L,6L),leaf=c(20L,50L,100L));set.seed(SEED);g<-g[sample(.N,min(.N,TUNE_N))];g[,trees:=if(PROFILE=='full')1000L else 50L];g}

tune_tree <- function(tr,va,vars,study,label) {
 pp<-fit_prep(tr,vars);x<-bake(pp,tr);v<-bake(pp,va);w<-weights_round(tr);g<-tree_grid();ans<-list()
 for(j in seq_len(nrow(g))){set.seed(SEED+j);m<-fit_tree(x,tr$y,w,as.list(g[j]));ns<-if(PROFILE=='full')seq(50,1000,50)else 50L;loss<-vapply(ns,function(n)wm((va$y-predict(m,tree_frame(v),n.trees=n,type='response'))^2,va$wt),numeric(1));best<-which.min(loss);ans[[j]]<-cbind(g[j],data.table(selected_trees=ns[best],validation_brier=loss[best]));}
 a<-rbindlist(ans);write_csv(a,file.path(OUT,study,paste0('tuning_',label,'.csv')));b<-as.list(a[which.min(validation_brier)]);b$trees<-b$selected_trees;b
}

train_tree <- function(d,vars,cfg,w=NULL) {p<-fit_prep(d,vars);m<-fit_tree(bake(p,d),d$y,if(is.null(w))weights_round(d)else w,cfg);list(prep=p,model=m)}

predict_tree <- function(m,d) pred_tree(m$model,bake(m$prep,d))

fit_logistic <- function(d,vars,lambda=.01) {p<-fit_prep(d,vars);x<-bake(p,d);m<-glmnet::glmnet(x,d$y,weights=weights_round(d),family='binomial',alpha=0,lambda=lambda,standardize=FALSE);list(prep=p,model=m,lambda=lambda)}

pred_logistic <- function(m,d) clamp(predict(m$model,bake(m$prep,d),s=m$lambda,type='response'))

nn_init <- function(p,h=32,k=1,seed=SEED) {set.seed(seed);list(W1=matrix(rnorm(p*h,sd=sqrt(2/p)),p,h),b1=rep(0,h),W2=matrix(rnorm(h*k,sd=sqrt(1/h)),h,k),b2=rep(0,k))}

nn_forward <- function(m,x,drop=0) {a<-sweep(x%*%m$W1,2,m$b1,'+');h<-pmax(a,0);mask<-if(drop>0)matrix(rbinom(length(h),1,1-drop)/(1-drop),nrow(h))else matrix(1,nrow(h),ncol(h));hh<-h*mask;p<-plogis(sweep(hh%*%m$W2,2,m$b2,'+'));list(a=a,h=hh,mask=mask,p=p)}

nn_grad <- function(m,x,y,w,drop=.1,l2=0,center=NULL,mu=0,control=NULL) {
 f<-nn_forward(m,x,drop);if(is.null(dim(y)))y<-matrix(y,ncol=1);if(is.null(dim(w)))w<-matrix(w,nrow(y),ncol(y));valid<-is.finite(y)&is.finite(w);err<-f$p-y;err[!valid]<-0;w[!valid]<-0;den<-colSums(w);den[den==0]<-1;e<-sweep(err*w,2,den,'/')/ncol(y)
 g2<-crossprod(f$h,e);dh<-(e%*%t(m$W2))*f$mask*(f$a>0);g<-list(W1=crossprod(x,dh)+l2*m$W1,b1=colSums(dh),W2=g2+l2*m$W2,b2=colSums(e))
 if(!is.null(center))g<-Map(function(a,b,c)a+mu*(b-c),g,m,center)
 if(!is.null(control))g<-Map(`+`,g,control)
 g
}

nn_epoch <- function(m,x,y,w,lr=.001,l2=.0001,drop=.1,center=NULL,mu=0,control=NULL,adam=NULL,sgd=FALSE) {
 if(is.null(adam))adam<-list(m=lapply(m,function(z)z*0),v=lapply(m,function(z)z*0),t=0)
 ix<-sample.int(nrow(x));batches<-split(ix,ceiling(seq_along(ix)/64))
 for(i in batches){g<-nn_grad(m,x[i,,drop=FALSE],if(is.matrix(y))y[i,,drop=FALSE]else y[i],if(is.matrix(w))w[i,,drop=FALSE]else w[i],drop,l2,center,mu,control);adam$t<-adam$t+1
  if(sgd)m<-Map(function(a,b)a-lr*b,m,g)else{adam$m<-Map(function(a,b).9*a+.1*b,adam$m,g);adam$v<-Map(function(a,b).999*a+.001*b*b,adam$v,g);m<-Map(function(a,u,v)a-lr*(u/(1-.9^adam$t))/(sqrt(v/(1-.999^adam$t))+1e-8),m,adam$m,adam$v)}
 };list(model=m,adam=adam,steps=length(batches))
}

nn_predict <- function(m,x) nn_forward(m,x)$p

nn_train <- function(x,y,w,state,method='central',cfg=list(lr=.001,l2=.0001,mu=.01,rounds=100),val=NULL,seed=SEED,participation=1,local_epochs=1) {
 m<-nn_init(ncol(x),h=cfg$h%||%32,k=if(is.matrix(y))ncol(y)else 1,seed=seed);clients<-split(seq_len(nrow(x)),state);mass<-vapply(clients,function(i)sum(w[i]),numeric(1));mass<-mass/sum(mass);adam<-NULL;localopt<-vector('list',length(clients));names(localopt)<-names(clients)
 ctrl<-lapply(m,function(z)z*0);ci<-lapply(clients,function(i)ctrl);history<-list();best<-Inf;bestm<-m;bestr<-1;steps<-0;bytes<-0
 for(r in seq_len(cfg$rounds)){
  if(method=='central'){o<-nn_epoch(m,x,y,w,cfg$lr,cfg$l2,adam=adam);m<-o$model;adam<-o$adam;steps<-steps+o$steps}
  else{
   sel<-if(participation==1)seq_along(clients)else sample(seq_along(clients),max(1,ceiling(length(clients)*participation)));updates<-list();dc<-list()
   for(j in seq_along(sel)){k<-sel[j];i<-clients[[k]];loc<-m;op<-localopt[[k]];kk<-0
    for(e in seq_len(local_epochs)){o<-nn_epoch(loc,x[i,,drop=FALSE],if(is.matrix(y))y[i,,drop=FALSE]else y[i],if(is.matrix(w))w[i,,drop=FALSE]else w[i],cfg$lr,cfg$l2,center=if(method=='FedProx')m else NULL,mu=cfg$mu,control=if(method=='SCAFFOLD')Map(`-`,ctrl,ci[[k]])else NULL,adam=op,sgd=method=='SCAFFOLD');loc<-o$model;op<-o$adam;kk<-kk+o$steps}
    localopt[[k]]<-op;updates[[j]]<-loc;steps<-steps+kk
    if(method=='SCAFFOLD'){newc<-Map(function(a,b,g,l)a-b+(g-l)/(kk*cfg$lr),ci[[k]],ctrl,m,loc);dc[[j]]<-Map(`-`,newc,ci[[k]]);ci[[k]]<-newc}
   }
   ms<-mass[sel]/sum(mass[sel]);m<-lapply(names(m),function(n)Reduce(`+`,Map(function(up,w)up[[n]]*w,updates,ms)));names(m)<-names(ctrl)
   if(method=='SCAFFOLD')ctrl<-Map(`+`,ctrl,lapply(names(ctrl),function(n)Reduce(`+`,Map(function(up,w)up[[n]]*w,dc,mass[sel]))))
   bytes<-bytes+length(sel)*2*sum(vapply(m,length,integer(1)))*8
  }
  loss<-if(!is.null(val))wm((val$y-as.numeric(nn_predict(m,val$x)[,1]))^2,val$w)else NA_real_
  history[[r]]<-data.table(round=r,validation_brier=loss,gradient_steps=steps,communication_bytes=bytes)
  if(!is.null(val)){if(loss<best-1e-7){best<-loss;bestm<-m;bestr<-r};if(r-bestr>=30)break}else{bestm<-m;bestr<-r}
 };list(model=bestm,history=rbindlist(history),rounds=bestr,validation_brier=best,config=cfg,method=method)
}

fit_neural_data <- function(d,vars,cfg,method='central',seed=SEED) {pp<-fit_prep(d,vars);m<-nn_train(bake(pp,d),d$y,weights_round(d),d$state,method,cfg,seed=seed);list(prep=pp,fit=m)}

predict_neural_data <- function(m,d) as.numeric(nn_predict(m$fit$model,bake(m$prep,d))[,1])

tune_neural <- function(tr,va,vars,study,method='central',hidden=32) {
 pp<-fit_prep(tr,vars);x<-bake(pp,tr);vx<-bake(pp,va);g<-CJ(lr=c(.0001,.001,.01),l2=c(0,.0001,.001),mu=if(method=='FedProx')c(.001,.01,.1,1)else 0)
 set.seed(SEED);g<-g[sample(.N,min(.N,TUNE_N))];ans<-list();checkpoint<-file.path(OUT,study,paste0('tuning_',method,'_checkpoint.csv'));done<-if(file.exists(checkpoint))fread(checkpoint)else data.table()
 for(j in seq_len(nrow(g))){if(nrow(done)&&j%in%done$candidate){ans[[j]]<-done[candidate==j][,candidate:=NULL];next};log_msg(study,' tune ',method,' ',j,'/',nrow(g));cfg<-c(as.list(g[j]),list(rounds=NN_MAX,h=hidden));m<-nn_train(x,tr$y,weights_round(tr),tr$state,method,cfg,val=list(x=vx,y=va$y,w=va$wt));ans[[j]]<-cbind(g[j],data.table(rounds=m$rounds,h=hidden,validation_brier=m$validation_brier));fwrite(cbind(candidate=j,ans[[j]]),checkpoint,append=file.exists(checkpoint));}
 a<-rbindlist(ans);write_csv(a,file.path(OUT,study,paste0('tuning_',method,'.csv')));as.list(a[which.min(validation_brier)])
}
