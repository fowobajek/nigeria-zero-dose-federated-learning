numeric_features <- c('bord','b11','v201','m14','m13','hv009','hv012','hv013','hv220','hv216')
maternal_fields <- c('v106','v714','v717','v501','v201','v130','v131','v701','v705','v190','v025','v157','v158','v159','v481','v467b','v467c','v467d','v467f')
care_fields <- c('m14','m13','m1','m2a','m2b','m2c','m15','m3a','m3b','m3c')
HHV<-c('hv009','hv012','hv013','hv219','hv220','hv201','hv205','hv206','hv213','hv214','hv215','hv226','hv216')

VACC <- c('age','b4','b0','bord','b11','maternal_birth_age','first_birth','v106','v714','v717','v501','v201','v130','v131','v701','v705','v190','v025',HHV,'v157','v158','v159','v481','v467b','v467c','v467d','v467f','m14','m13','m1','m2a','m2b','m2c','m15','m3a','m3b','m3c')

`%||%` <- function(x,y) if(is.null(x))y else x

clean_feature <- function(x) {
 labs<-attr(x,'labels');bad<-labs[grepl("don't know|dont know|^dk$|missing|inconsistent|not applicable|not present|refused|flagged|out of plausible|not weighed",names(labs),ignore.case=TRUE)]
 if(is.numeric(x)){z<-num(x);z[z%in%bad]<-NA_real_}else z<-as.character(x)
 if(length(labs)>0){z<-as.character(haven::as_factor(x));z[num(x)%in%bad]<-NA_character_;z<-tolower(trimws(z))}
 if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA
 z
}

features <- function(d,vars) {
 o<-data.table(row=seq_len(nrow(d)))
 for(v in intersect(vars,names(d))){
  x<-d[[v]];z<-clean_feature(x)
  if(v%in%numeric_features){z<-num(x);labs<-attr(x,'labels');bad<-labs[grepl("don't know|^dk$|missing|inconsistent|not applicable|not weighed|flagged|not present|refused|out of plausible",names(labs),ignore.case=TRUE)];z[z%in%bad]<-NA_real_;if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA}
  if(v=='v438')z[!is.na(z)&(z<1000|z>2200)]<-NA_real_;if(v=='v445')z[!is.na(z)&(z<1200|z>6000)]<-NA_real_;o[[v]]<-z
 };o[,row:=NULL];o
}

design_fields <- function(d,y,p='v') {
 cluster<-getn(d,paste0(p,'021'));cluster[is.na(cluster)]<-getn(d,paste0(p,'001'))[is.na(cluster)]
 st<-getn(d,paste0(p,'022'));if(length(unique(na.omit(st)))<2){st<-getn(d,paste0(p,'024'))*10+getn(d,paste0(p,'025'));log_msg('Documented legacy stratum reconstruction for ',y,' ',p)}
 data.table(year=y,wt=getn(d,paste0(p,'005'))/1e6,psu=key(y,cluster),strata=key(y,st),hh=key(y,getn(d,paste0(p,'001')),getn(d,paste0(p,'002'))),state=state_name(getlab(d,if(p=='hv')'shstate' else 'sstate')),zone=tools::toTitleCase(tolower(getlab(d,paste0(p,'024')))))
}

read_recode <- function(yr, type) {
 meta<-input_fields[year==yr & recode==type]
 path<-file.path(data_dir,meta$filename[1L])
 # Users may retain the survey-specific subfolders of the original archives.
 if(!file.exists(path)){
  candidates<-all_inputs[toupper(basename(all_inputs))==toupper(meta$filename[1L])]
  if(length(candidates)!=1L)stop('Supply exactly one copy of ',meta$filename[1L])
  path<-candidates
 }
 schema<-names(haven::read_sav(path,n_max=0))
 idx<-match(meta$variable,tolower(schema))
 if(anyNA(idx))stop('Missing expected columns in ',basename(path),': ',paste(meta$variable[is.na(idx)],collapse=', '))
 z<-as.data.table(haven::read_sav(path,col_select=tidyselect::all_of(schema[idx])))
 setnames(z,tolower(names(z)))
 z
}
prepare_round <- function(yr){
 k<-read_recode(yr,'KR');ir<-read_recode(yr,'IR');hr<-read_recode(yr,'HR')
 frame<-unique(design_fields(ir,yr)[,.(year,psu,strata)])
 k[,mother:=key(yr,caseid)];ir[,mother:=key(yr,caseid)]
 cols<-c('mother',intersect(setdiff(maternal_fields,names(k)),names(ir)))
 k<-join_safe(k,ir[,..cols],'mother','respondent')
 o<-cbind(design_fields(k,yr),features(k,c(maternal_fields,care_fields,'b4','b0','bord','b11')))
 age<-getn(k,'b19');i<-is.na(age);age[i]<-getn(k,'v008')[i]-getn(k,'b3')[i]
 response<-getn(k,'h3')
 o[,`:=`(id=key(k$mother,getn(k,'bidx')),alive=getn(k,'b5')==1,age=age,
  maternal_birth_age=(getn(k,'b3')-getn(k,'v011'))/12,first_birth=getn(k,'bord')==1,
  zero=ifelse(response %in% 0:3,as.integer(response==0),NA_integer_))]
 h<-cbind(design_fields(hr,yr,'hv')[,.(hh)],features(hr,HHV))
 o<-join_safe(o,h,'hh','household')
 q<-o[alive==TRUE & is.finite(wt)&wt>0 & age>=12 & age<=23]
 flow<-data.table(year=yr,eligible_before_outcome=nrow(q),unclassifiable=sum(is.na(q$zero)),
                  included=sum(!is.na(q$zero)))
 list(records=q[!is.na(zero)][,y:=zero],frame=frame,flow=flow)
}
survey_frame <- function() design_frame
