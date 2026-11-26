# Federated prediction of zero-dose vaccination status in Nigeria

This repository reproduces a temporal validation study in children aged 12–23 months. Models train on the 2008 and 2013 Nigeria Demographic and Health Surveys, use 2018 for validation and refit through 2018. The 2024 round is the independent temporal evaluation sample. An explicit H3 response of zero identifies non-receipt of the first DTP-containing dose. Centralised and federated neural networks use the same 49 candidate fields and the same held-out children. The primary contrast subtracts centralised Brier loss from FedProx Brier loss.

## Survey files and software

Request authorised access through https://dhsprogram.com/data/available-datasets.cfm. Place the SPSS child (KR), woman (IR) and household (HR) recodes for each of the four rounds under a local directory. The input manifest lists all twelve filenames and the required columns. Nested survey download folders are supported. Each filename must occur once. Participant files, individual predictions and fitted models belong in local storage.

The recorded analysis used R 4.6.1 on macOS. Install the R packages data.table, haven, tidyselect, ggplot2, jsonlite, gbm, glmnet and knitr. Graphics export uses the standard R PDF, PNG and SVG devices. The survey frame includes all responding clusters in each round, including clusters with no eligible child. The four-round input builder retains the analytic records and predictor values used for the reported comparisons.

## Run from the repository root

To check the source inputs and produce the aggregate eligibility flow without fitting any models, use

    DHS_DATA_DIR=/path/to/authorised/recodes Rscript run.R --prepare-only

To run the complete published analysis, use

    DHS_DATA_DIR=/path/to/authorised/recodes ML_PROFILE=full ML_CORES=3 Rscript run.R

The console identifies the output directory under work. VACC_WORK_DIR can specify another location on local storage. The full profile uses five initialisations per neural ensemble, 1,000 fixed-prediction evaluation draws and 200 five-seed training-and-evaluation refits. The integration profile is a software check with reduced budgets. Matching runs can resume from local checkpoints. Use one process per working directory and profile.

## Reading the outputs

Table_primary_contrast.csv contains the paired 2024 difference, its percentile interval and its normal-reference p-value. Table_performance.csv and primary_metric_intervals.csv report overall and subgroup performance. Table_communication.csv gives counts per initialisation. Table_gradient_budget_sensitivity.csv reports the comparison with matched final gradient updates. Table_ensemble_refit_interval.csv reports the additional training-refit interval. The 2008 component of that secondary analysis used 12 historical zone-by-residence strata instead of the original 74 state-by-residence strata. The primary evaluation resamples 2024 alone. Historical single-initialisation diagnostics in the article’s aggregate supplement describe a different estimator.

R/survey.R prepares the population, outcome, predictors and survey frame. R/models.R implements preprocessing, model training and performance measurement. R/analysis.R runs model selection, evaluation, ensemble refitting and the matched-update analysis. R/reporting.R writes aggregate tables and figures. The calibration figure can also be generated directly from the published aggregate primary_calibration.csv using plot_calibration.R. No survey coordinates are required because state labels define the simulated clients.

The supplementary code archive supplied with the article provides a copy independently of access to this private repository.

## Reproduce the three manuscript figures

Extract S1 Data into a directory, then run the following command from the repository root. This step uses aggregate survey results and requires ggplot2 and an R build with Cairo graphics support.

    Rscript plot_study_figures.R /path/to/extracted/S1_Data /path/to/figures

Fig1.tif shows cohort selection, Fig2.tif shows the 37 state-level client sizes in four surveys, and Fig3.tif shows grouped calibration for six models. The three files are 600 dpi LZW-compressed TIFFs. The analysis entry point also produces an earlier single-figure calibration export named Fig1.tif in its own working directory. Use a separate publication figure directory for the three numbered figures.
