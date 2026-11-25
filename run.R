# Run from the repository root using Rscript run.R.
ROOT<-normalizePath('.',mustWork=TRUE)
for(f in c('settings','survey','models','reporting','analysis'))source(file.path(ROOT,'R',paste0(f,'.R')))
data_dir<-normalizePath(Sys.getenv('DHS_DATA_DIR','data'),mustWork=TRUE)
input_fields<-fread(file.path(ROOT,'input_fields.csv'))
all_inputs<-list.files(data_dir,pattern='[.]sav$',recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
rounds<-lapply(YEARS,prepare_round)
analytic_children<-rbindlist(lapply(rounds,'[[','records'),fill=TRUE)
design_frame<-rbindlist(lapply(rounds,'[[','frame'))
assert_unique(analytic_children,'id','child')
assert_unique(design_frame,'psu','survey frame')
stopifnot(!anyNA(match(analytic_children$psu,design_frame$psu)))
fingerprint<-refit_hash(list(inputs=review_vectors(analytic_children),frame=review_vectors(design_frame),
 code=unname(tools::md5sum(c(review_code_files(),file.path(ROOT,'run.R')))),R=R.version.string,
 packages=vapply(c('data.table','haven','gbm','glmnet'),function(n)as.character(packageVersion(n)),character(1))))
BASE<-file.path(Sys.getenv('VACC_WORK_DIR','work'),fingerprint)
OUT<-file.path(BASE,'output',PROFILE)
dir.create(file.path(BASE,'cache'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT,'vaccination'),recursive=TRUE,showWarnings=FALSE)
write_csv(rbindlist(lapply(rounds,'[[','flow')),file.path(OUT,'vaccination','eligibility.csv'))
log_msg('Output folder: ',normalizePath(file.path(OUT,'vaccination')))
if(!'--prepare-only'%in%commandArgs(TRUE)){
 run_vaccination()
 source(file.path(ROOT,'plot_calibration.R'))
 plot_calibration(file.path(OUT,'vaccination','primary_calibration.csv'),file.path(OUT,'vaccination','Fig1.tif'))
}
