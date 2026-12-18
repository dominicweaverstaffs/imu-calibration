function R = Raw_Data_Analysis_Expanded(csvFile, options)
% RAW_DATA_ANALYSIS_EXPANDED Stationary IMU thermal error investigation.
% Run with no arguments to select the CSV, as in Raw_Data_Analyis.m:
%   R = Raw_Data_Analysis_Expanded;
% Or: R = Raw_Data_Analysis_Expanded('C:/path/measurements.csv');
% Optional second argument is a struct, e.g. struct('MakePlots',false).
%
% Preserves readtable, RAW channels and original conversions (4 g, 250 dps,
% temperature_raw/132.48+25). The CSV's preconverted columns are NOT fitted.
% Error sign: Z = measured - expected; predicted measurement = expected+H*X.
% Assumes a FIXED, +Z-up stationary pose, a_ref=[0,0,9.80665], w_ref=[0,0,0].
% Tilt, gravity-reference error and constant scale error are inseparable from
% apparent bias here. This file does NOT establish a general IMU calibration.
%
% Outputs: full labelled coefficient tables, H, Xhat, singular values,
% per-term actual contributions, model comparison, plots and a MAT workspace.
% No additional toolboxes required. MATLAB R2020b or newer recommended.
% SVD/rank definitions: https://www.mathworks.com/help/matlab/ref/rank.html
% https://www.mathworks.com/help/matlab/ref/double.svd.html
%
% Two matrices are deliberately distinguished:
% Xhat: fitted 60-by-6 EFFECTIVE thermal coefficients (raw-T polynomial basis).
% Xhat_full_identifiable: physical coefficients; NaN means not identifiable.
% Xhat_full_representative: same predictions with all apparent error assigned
% to bias-like terms. Its imposed zeros DO NOT mean physical errors are zero.

if nargin < 1 || isempty(csvFile)
    [file,path] = uigetfile('*.csv','Select IMU recording');
    if isequal(file,0), R = []; return; end
    csvFile = fullfile(path,file);
end
if nargin < 2, options = struct; end
cfg = struct('BlockSeconds',2,'TrimSeconds',30,'TrainFraction',0.70, ...
    'ValidationGapSeconds',30,'MaxCondition',1e6,'LagSeconds',30, ...
    'FastLagSeconds',5,'SlowLagSeconds',120,'RateDirectionScaleCps',0.01, ...
    'RateWindowSeconds',10,'ExcludeIntervals',zeros(0,2), ...
    'MakePlots',true,'OutputDirectory','');
keys = fieldnames(options);
for k = 1:numel(keys)
    assert(isfield(cfg,keys{k}),'Unknown option: %s',keys{k});
    cfg.(keys{k}) = options.(keys{k});
end
validateattributes(cfg.BlockSeconds,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.TrimSeconds,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(cfg.MaxCondition,{'numeric'},{'scalar','>',1,'finite'});
validateattributes(cfg.LagSeconds,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.RateWindowSeconds,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.FastLagSeconds,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.SlowLagSeconds,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.RateDirectionScaleCps,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.TrainFraction,{'numeric'},{'scalar','>',0,'<',1});
validateattributes(cfg.ValidationGapSeconds,{'numeric'},{'scalar','nonnegative','finite'});
assert(size(cfg.ExcludeIntervals,2)==2 && all(isfinite(cfg.ExcludeIntervals(:))) ...
    && all(cfg.ExcludeIntervals(:,2)>=cfg.ExcludeIntervals(:,1)), ...
    'ExcludeIntervals must be [start_s,end_s] rows.');
if isempty(cfg.OutputDirectory)
    cfg.OutputDirectory = fullfile(fileparts(mfilename('fullpath')), ...
        ['Thermal_Results_' datestr(now,'yyyymmdd_HHMMSS')]);
end
if ~isfolder(cfg.OutputDirectory), mkdir(cfg.OutputDirectory); end
out = cfg.OutputDirectory;

%% IMPORT / CONVERSIONS: same raw-channel formulas as original script
data = readtable(csvFile);
required = {'time_s','ax_raw','ay_raw','az_raw','gx_raw','gy_raw', ...
    'gz_raw','temperature_raw','flags'};
assert(all(ismember(required,data.Properties.VariableNames)), ...
    'CSV is missing required original raw channels, time_s or flags.');
t = double(data.time_s);
assert(numel(t)>10 && all(isfinite(t)) && all(diff(t)>0), ...
    'time_s must be finite and strictly increasing; timestamps are not silently sorted.');
G0 = 9.80665; ACCEL_RANGE = 4; GYRO_RANGE = 250;
Accel_raw = double([data.ax_raw,data.ay_raw,data.az_raw]);
Gyro_raw = double([data.gx_raw,data.gy_raw,data.gz_raw]);
Accel = Accel_raw * ACCEL_RANGE * G0 / 32768;
Gyro = Gyro_raw * GYRO_RANGE / 32768;
Temperature = double(data.temperature_raw) / 132.48 + 25;
expected_acc = [0,0,G0]; expected_gyro = [0,0,0];
Zraw = [Accel-expected_acc,Gyro-expected_gyro];
fs = 1/median(diff(t)); % Do not overwrite actual rate with assumed 200 Hz.
axisNames = {'AccX','AccY','AccZ','GyroX','GyroY','GyroZ'};
units = {'m/s^2','m/s^2','m/s^2','deg/s','deg/s','deg/s'};
valid = data.flags==0 & all(isfinite([Zraw,Temperature]),2) ...
    & Temperature>-273.15 & all(abs(Accel_raw)<32767,2) ...
    & all(abs(Gyro_raw)<32767,2);
for k=1:size(cfg.ExcludeIntervals,1)
    valid = valid & ~(t>=cfg.ExcludeIntervals(k,1) & t<=cfg.ExcludeIntervals(k,2));
end
csvScaleRatio = NaN;
if ismember('az_mss',data.Properties.VariableNames)
    ix = valid & isfinite(data.az_mss) & abs(data.az_mss)>0.1;
    if any(ix), csvScaleRatio = median(Accel(ix,3)./data.az_mss(ix)); end
    if isfinite(csvScaleRatio) && abs(csvScaleRatio-1)>0.01
        warning('IMU:CSVScale','Raw-derived az / CSV az_mss = %.6g. Using original 4 g raw conversion.',csvScaleRatio);
    end
end
assert(any(valid),'No valid raw samples.');

%% Nonoverlapping time blocks: no overlapping moving-mean leakage in holdout
% Models predict TWO-SECOND MEAN errors, not instantaneous noise samples.
% Evaluate nonlinear functions of block mean temperature consistently.
[tb,Tb,Zb,counts,blockSTD] = blockData(t,Temperature,Zraw,valid,fs,cfg);
assert(numel(tb)>=60,'Fewer than 60 clean complete blocks; use a longer recording or smaller BlockSeconds.');
[rate,lag,segmentAge,history] = thermalHistory(tb,Tb,cfg);
historyWarmup=max([cfg.LagSeconds,cfg.FastLagSeconds,cfg.SlowLagSeconds,cfg.RateWindowSeconds]);
use = segmentAge>=historyWarmup ...
    & tb>=t(1)+cfg.TrimSeconds & tb<=t(end)-cfg.TrimSeconds;
tb=tb(use); Tb=Tb(use); Zb=Zb(use,:); counts=counts(use);
blockSTD=blockSTD(use,:); rate=rate(use); lag=lag(use);
historyFields=fieldnames(history);
for k=1:numel(historyFields), history.(historyFields{k})=history.(historyFields{k})(use); end
n = numel(tb);
assert(n>=50,'Too few blocks after trims and thermal-history warmup.');
cut = tb(1)+cfg.TrainFraction*(tb(end)-tb(1));
train = tb<=cut; test = tb>=cut+cfg.ValidationGapSeconds;
assert(sum(train)>=30 && sum(test)>=10,'Need >=30 training and >=10 holdout blocks.');
% Temperature scaling is obtained ONLY from the training interval.
Tref = mean(Tb(train)); Ts = max(1,(max(Tb(train))-min(Tb(train)))/2);
if max(Tb(train))-min(Tb(train))<1e-8, Tref=Tb(find(train,1)); end
if max(Tb)-min(Tb)<1
    warning('IMU:NarrowTemperature','Temperature span is below 1 C; thermal coefficients are weakly supported.');
end
[Hfit,H,C,termNames] = thermalBasis(Tb,rate,lag,history,Tref,Ts,cfg);
% Hfit = H*C. Fitting uses theta=(T-Tref)/Ts; reporting uses 1,T,T^2,...
% Therefore Xhat = C*Xinternal, and H*Xhat = Hfit*Xinternal.
p = size(H,2);

%% Compare competing thermal models using chronological holdout
modelNames = {'Constant','Linear','Quadratic','Cubic','Quartic', ...
    'PositiveExp','NegativeExp','BothExp','LogKelvin', ...
    'PolynomialRateLag','MultipleLags','HeatingCooling','LogFamily', ...
    'ExponentialFamily','Expanded'};
cols = {1,1:2,1:3,1:4,1:5,[1,6],[1,7],[1,6,7],[1,8], ...
    [1:4,10:15],[1:4,13,43,44],[1:3,36,37,58,59,60], ...
    [1,8,22:25],[1,6,7,18:21],1:p};
comparison = table; candidateFits = cell(numel(cols),1);
for m=1:numel(cols)
    j=cols{m}; f=svdFit(Hfit(train,j),Zb(train,:),cfg.MaxCondition);
    pred=Hfit(test,j)*f.X;
    trainRMSE=sqrt(mean((Hfit(train,j)*f.X-Zb(train,:)).^2,1));
    testRMSE=sqrt(mean((pred-Zb(test,:)).^2,1));
    row=table(string(modelNames{m}),numel(j),f.NumericalRank, ...
        f.RetainedRank,f.ScaledCondition,f.RetainedCondition, ...
        'VariableNames',{'Model','Columns','NumericalRank','RetainedRank', ...
        'ScaledCondition','RetainedCondition'});
    for a=1:6
        row.(['TrainRMSE_' axisNames{a}])=trainRMSE(a);
        row.(['HoldoutRMSE_' axisNames{a}])=testRMSE(a);
    end
    comparison=[comparison;row]; %#ok<AGROW>
    candidateFits{m}=f;
end
writetable(comparison,fullfile(out,'Model_Comparison.csv'));

%% Expanded exploratory model: refit on all accepted blocks for reporting
fit = svdFit(Hfit,Zb,cfg.MaxCondition);
Xinternal=fit.X; Xhat=C*Xinternal;
predicted=Hfit*Xinternal; residual=Zb-predicted;
transformBound=1e-8*max(1,norm(abs(H)*abs(Xhat),'fro'));
assert(norm(H*Xhat-predicted,'fro')<transformBound, ...
    'Raw-temperature coefficient transformation failed.');
% Null/discarded-space loading of each REPORTED coefficient functional.
% Small values mean numerically resolved at the chosen SVD threshold only;
% this is NOT physical identifiability or a statistical significance test.
L=C./fit.ColumnRMS;
resolvedPart=L*fit.RetainedV;
unresolved=sqrt(max(0,sum(L.^2,2)-sum(resolvedPart.^2,2))) ...
    ./max(sqrt(sum(L.^2,2)),realmin);
coeff=array2table(Xhat,'VariableNames',axisNames);
coeff=addvars(coeff,string(termNames(:)),unresolved,unresolved<1e-5, ...
    'Before',1,'NewVariableNames',{'Term','UnresolvedFraction','NumericallyResolved'});
writetable(coeff,fullfile(out,'Effective_Coefficients.csv'));
internalNames=termNames;
internalNames([2:5,16,17])={'theta','theta^2','theta^3','theta^4','theta^5','theta^6'};
internalCoefficients=addvars(array2table(Xinternal,'VariableNames',axisNames), ...
    string(internalNames(:)), ...
    'Before',1,'NewVariableNames','InternalTerm');
writetable(internalCoefficients,fullfile(out,'Normalized_Basis_Coefficients.csv'));

%% Actual term contributions: H(i,j)*Xhat(j,axis), in output-axis units
contributions=zeros(n,p,6); contributionTable=table;
for a=1:6
    v=H.*Xhat(:,a)'; contributions(:,:,a)=v;
    rows=table(string(termNames(:)),repmat(string(axisNames{a}),p,1), ...
        repmat(string(units{a}),p,1),Xhat(:,a),sqrt(mean(H.^2,1))', ...
        mean(v,1)',sqrt(mean(v.^2,1))',std(v,0,1)', ...
        min(v,[],1)',max(v,[],1)',max(abs(v),[],1)', ...
        max(v,[],1)'-min(v,[],1)', ...
        'VariableNames',{'Term','Axis','OutputUnit','Coefficient','InputRMS', ...
        'MeanContribution','RMSContribution','STDContribution', ...
        'MinContribution','MaxContribution','MaxAbsContribution','PeakToPeakContribution'});
    contributionTable=[contributionTable;rows]; %#ok<AGROW>
    sampleTable=addvars(array2table(v,'VariableNames',compose('Term%02d',1:p)), ...
        tb,Tb,'Before',1,'NewVariableNames',{'Time_s','Temperature_C'});
    writetable(sampleTable,fullfile(out,['Contributions_' axisNames{a} '.csv']));
end
assert(norm(reshape(sum(contributions,2),n,6)-predicted,'fro') ...
    <transformBound,'Term contributions do not sum to prediction within floating-point tolerance.');
writetable(contributionTable,fullfile(out,'Term_Contribution_Summary.csv'));
cancellation=sum(reshape(sqrt(mean(contributions.^2,1)),p,6),1) ...
    ./max(sqrt(mean(predicted.^2,1)),realmin);

%% Full physical h: first 11 columns exactly match the requested ordering
% [ax ay az 1 T ax*T ay*T az*T ax^2 ay^2 az^2 ...]
% Remaining columns: gyro, powers, cross-axis and acceleration*gyro terms,
% each multiplied by every thermal basis. Never use measured sensor noise as
% evidence of independent acceleration or rotation excitation.
[Hphysical,physicalNames,baseValues,pairs,biasRows] = physicalDesign(H,termNames,G0);
q=size(Hphysical,2);
Xhat_full_identifiable=NaN(q,6); % All are confounded or unexcited in this pose.
Xhat_full_representative=zeros(q,6);
Xhat_full_representative(biasRows,:)=Xhat;
assert(norm(Hphysical*Xhat_full_representative-predicted,'fro') ...
    <transformBound,'Physical representative reconstruction failed.');
status=repmat("Confounded with other nonzero columns",q,1);
status(baseValues(pairs(:,2))==0)="Unexcited: reference multiplier is zero";
status(biasRows)="Apparent offset: confounded with g, g^2, g^3 terms";
physical=table(string(physicalNames(:)),status, ...
    sqrt(mean(Hphysical.^2,1))','VariableNames',{'Term','PhysicalStatus','InputRMS'});
for a=1:6
    physical.(['Identifiable_' axisNames{a}])=Xhat_full_identifiable(:,a);
    physical.(['Representative_' axisNames{a}])=Xhat_full_representative(:,a);
    physical.(['RepresentativeRMS_' axisNames{a}])= ...
        abs(Xhat_full_representative(:,a)).*physical.InputRMS;
end
writetable(physical,fullfile(out,'Full_Physical_Coefficient_Matrix.csv'));
% Exact stationary identity: Hphysical adds scalar copies/zero columns of H.
% Hence its exact rank equals rank(H), never q. Estimate rank in the scaled,
% centered basis, since numerical rank of raw T^6 depends strongly on units.
physicalRank=fit.NumericalRank;
firstRows=addvars(array2table(Hphysical(:,1:11),'VariableNames', ...
    {'ax','ay','az','one','T','ax_T','ay_T','az_T','ax2','ay2','az2'}), ...
    tb,'Before',1,'NewVariableNames','Time_s');
writetable(firstRows,fullfile(out,'Requested_H_Columns.csv'));

%% Sensitivity to regularization threshold (no confidence intervals implied)
sensitivity=table;
for limit=[1e4,1e6,1e8]
    s=svdFit(Hfit,Zb,limit); xs=C*s.X;
    row=table(limit,s.RetainedRank,norm(xs-Xhat,'fro')/max(norm(Xhat,'fro'),eps), ...
        'VariableNames',{'MaxCondition','RetainedRank','RelativeCoefficientChange'});
    for a=1:6
        row.(['PredictionChangeRMS_' axisNames{a}])=sqrt(mean((Hfit*s.X(:,a)-predicted(:,a)).^2));
    end
    sensitivity=[sensitivity;row]; %#ok<AGROW>
end
writetable(sensitivity,fullfile(out,'SVD_Threshold_Sensitivity.csv'));
singular=table((1:numel(fit.SingularValues))',fit.SingularValues, ...
    fit.SingularValues>fit.Cutoff,'VariableNames',{'Index','ScaledSingularValue','Retained'});
writetable(singular,fullfile(out,'Singular_Values.csv'));
blocks=array2table([tb,Tb,rate,lag,counts,Zb,predicted,residual], ...
    'VariableNames',[{'Time_s','Temperature_C','TemperatureRate_Cps','Lag_C','Samples'}, ...
    strcat('MeasuredError_',axisNames),strcat('PredictedError_',axisNames),strcat('Residual_',axisNames)]);
blocks.Training=train; blocks.Holdout=test;
writetable(blocks,fullfile(out,'Block_Predictions.csv'));

%% Save complete numeric results and readable report
R=struct('Configuration',cfg,'SourceCSV',csvFile,'SampleFrequency_Hz',fs, ...
    'CSVScaleRatio',csvScaleRatio,'ExpectedAcceleration',expected_acc, ...
    'ExpectedGyro',expected_gyro,'Tref_C',Tref,'TemperatureScale_C',Ts, ...
    'Time_s',tb,'Temperature_C',Tb,'TemperatureRate_Cps',rate,'Lag_C',lag, ...
    'ThermalHistory',history,'BlockSTD',blockSTD,'Counts',counts,'TrainingMask',train,'HoldoutMask',test, ...
    'H',H,'Hfit',Hfit,'BasisTransform',C,'Xhat',Xhat,'Xinternal',Xinternal, ...
    'Xhat_Accel',Xhat(:,1:3),'Xhat_Gyro',Xhat(:,4:6), ...
    'CoefficientTable',coeff,'FitDiagnostics',fit,'TermNames',{termNames}, ...
    'Contributions',contributions,'ContributionSummary',contributionTable, ...
    'Z',Zb,'PredictedError',predicted,'Residual',residual, ...
    'Hphysical',Hphysical,'PhysicalTermNames',{physicalNames}, ...
    'Xhat_full_identifiable',Xhat_full_identifiable, ...
    'Xhat_full_representative',Xhat_full_representative, ...
    'PhysicalTable',physical,'PhysicalRank',physicalRank, ...
    'ModelComparison',comparison,'CandidateFits',{candidateFits}, ...
    'Sensitivity',sensitivity,'CancellationRatio',cancellation);
save(fullfile(out,'Expanded_Thermal_Analysis.mat'),'R','-v7.3');
fid=fopen(fullfile(out,'Analysis_Report.txt'),'w');
assert(fid>=0,'Cannot open report file.'); closeReport=onCleanup(@() fclose(fid));
fprintf(fid,'STATIONARY IMU EXPANDED THERMAL ANALYSIS\nSource: %s\n',csvFile);
fprintf(fid,'Raw conversion: +/-4 g, +/-250 deg/s; T=temperature_raw/132.48+25\n');
fprintf(fid,'CSV acceleration conversion ratio (raw-derived / CSV): %.9g\n',csvScaleRatio);
fprintf(fid,'Samples: %d; sample rate: %.6f Hz; duration: %.3f s\n',numel(t),fs,t(end)-t(1));
fprintf(fid,'Raw valid: %d; analysis blocks: %d; train: %d; holdout: %d\n',sum(valid),n,sum(train),sum(test));
fprintf(fid,'Block mean T range: %.6f to %.6f C; training T range: %.6f to %.6f C\n',min(Tb),max(Tb),min(Tb(train)),max(Tb(train)));
fprintf(fid,'Holdout blocks outside training T range: %d of %d\n',sum(test & (Tb<min(Tb(train)) | Tb>max(Tb(train)))),sum(test));
fprintf(fid,'Tref=%.9g C; Ts=%.9g C; theta=(T-Tref)/Ts\n',Tref,Ts);
fprintf(fid,'Time/temperature correlation: %.6f (association is not proof of thermal cause)\n',safeCorrelation(tb,Tb));
fprintf(fid,'SVD: RMS-scaled normalized-temperature H; numerical rank %d/%d; retained %d\n',fit.NumericalRank,p,fit.RetainedRank);
fprintf(fid,'Condition before truncation: %.9g; retained condition: %.9g; cutoff: %.9g\n',fit.ScaledCondition,fit.RetainedCondition,fit.Cutoff);
fprintf(fid,'Raw-T reporting H condition: %.9g\n',cond(H));
fprintf(fid,'Full physical H: %d columns; rank estimate inherited from scaled centered thermal basis: %d (at most %d); condition Inf.\n',q,physicalRank,p);
fprintf(fid,'First 11 entries h=[0,0,g,1,T,0,0,g*T,0,0,g^2].\n');
fprintf(fid,'g=9.80665. a_ref=[0,0,g], w_ref=[0,0,0]. No measured noise is used as true input excitation.\n');
fprintf(fid,'Every physical coefficient is unidentifiable: zeros are unexcited; nonzero columns are confounded.\n');
fprintf(fid,'Full_Physical_Coefficient_Matrix.csv includes ALL physical coefficients as NaN and a labelled representative.\n');
fprintf(fid,'Representative convention: assign all fitted apparent error to bias*thermal columns; fix all other coefficients to zero.\n');
fprintf(fid,'Those imposed zeros are NOT evidence that the corresponding physical errors are absent.\n');
fprintf(fid,'Per thermal basis: apparent offset = b + g*k_az + g^2*k_az2 + g^3*k_az3. Only the combination is observed.\n');
fprintf(fid,'Polynomial coefficients are transformed back to raw T for the requested h ordering.\n');
fprintf(fid,'Raw T terms may strongly cancel: compare total prediction and normalized-basis coefficients.\n');
fprintf(fid,'Term RMS values do NOT add in quadrature unless contributions are uncorrelated. No term significance is inferred.\n');
fprintf(fid,'Expanded coefficients are one truncated-SVD allocation; unresolved directions are suppressed, not measured.\n');
fprintf(fid,'Internal thermal columns with RMS <=1e-12 are suppressed before normalization to avoid amplifying roundoff.\n');
fprintf(fid,'No IID confidence intervals: adjacent time blocks can still be correlated.\n');
fprintf(fid,'Holdout uses earlier blocks for training, a %.3f s gap, then later blocks; no random row split.\n',cfg.ValidationGapSeconds);
fprintf(fid,'Training-only temperature normalization; causal temperature history. Final expanded table refits all accepted blocks.\n');
fprintf(fid,'Model comparison is diagnostic, not independent validation after choosing a model from this table.\n');
fprintf(fid,'Do not extrapolate to other poses, rotations or thermal histories without separate validation.\n');
fprintf(fid,'A single stationary run cannot separate temperature from other time-dependent drift or establish hysteresis.\n');
fprintf(fid,'Rate: causal linear slope over up to %.3f s of block temperatures. Lag: T minus causal first-order lowpass (tau %.3f s).\n',cfg.RateWindowSeconds,cfg.LagSeconds);
fprintf(fid,'Fast/slow lag constants: %.3f / %.3f s. Second derivative: causal slope of smoothed first-derivative estimates.\n',cfg.FastLagSeconds,cfg.SlowLagSeconds);
fprintf(fid,'Heating direction=tanh(rate/%.9g C/s). Exponential/log/reciprocal/Arrhenius-shaped terms are empirical candidates, not identified physical mechanisms.\n',cfg.RateDirectionScaleCps);
fprintf(fid,'History resets after rejected blocks/gaps; first %.3f s of each segment are excluded.\n',historyWarmup);
fprintf(fid,'Lag initial state equals first observed temperature; one-time-constant warmup does not eliminate all initial-state uncertainty.\n');
fprintf(fid,'All outputs model nonoverlapping %.3f s block means. Corrected block mean = measured block mean - predicted error.\n',cfg.BlockSeconds);
fprintf(fid,'Mean raw acceleration: %.9g %.9g %.9g m/s^2\n',mean(Accel(valid,:),1));
fprintf(fid,'Mean raw gyro: %.9g %.9g %.9g deg/s\n',mean(Gyro(valid,:),1));
fprintf(fid,'Final in-sample residual RMS by axis:'); fprintf(fid,' %.9g',sqrt(mean(residual.^2,1))); fprintf(fid,'\n');
fprintf(fid,'Cancellation ratio sum(term RMS)/RMS(sum):'); fprintf(fid,' %.9g',cancellation); fprintf(fid,'\n');
fprintf(fid,'\nCOMPLETE EFFECTIVE COEFFICIENT MATRIX (rows below, columns AccX AccY AccZ GyroX GyroY GyroZ)\n');
for j=1:p, fprintf(fid,'%-25s',termNames{j}); fprintf(fid,' % .12g',Xhat(j,:)); fprintf(fid,'\n'); end
fprintf(fid,'\nMODEL COMPARISON\n%s\n',evalc('disp(comparison)'));
fprintf(fid,'\nCONTRIBUTION SUMMARY\n%s\n',evalc('disp(contributionTable)'));
clear closeReport;
fprintf('\nExpanded stationary analysis: %d blocks; retained rank %d/%d.\n',n,fit.RetainedRank,p);
disp(coeff); disp(comparison);
fprintf('Full physical matrix: %d x 6, physically non-identifiable in this pose.\n',q);
fprintf('Results saved to: %s\n',out);
if cfg.MakePlots, makePlots(R,out,axisNames,units); end
end

function [tb,Tb,Zb,count,sd]=blockData(t,T,Z,valid,fs,cfg)
bin=floor((t-t(1))/cfg.BlockSeconds);
[~,starts]=unique(bin,'stable'); ends=[starts(2:end)-1;numel(t)];
tb=[]; Tb=[]; Zb=zeros(0,6); count=[]; sd=zeros(0,6);
for k=1:numel(starts)
    ix=starts(k):ends(k);
    if ~all(valid(ix)) || numel(ix)<0.8*fs*cfg.BlockSeconds ...
            || t(ix(end))-t(ix(1))<0.8*cfg.BlockSeconds ...
            || any(diff(t(ix))>3/fs), continue; end
    tb(end+1,1)=mean(t(ix)); Tb(end+1,1)=mean(T(ix)); %#ok<AGROW>
    Zb(end+1,:)=mean(Z(ix,:),1); count(end+1,1)=numel(ix); %#ok<AGROW>
    sd(end+1,:)=std(Z(ix,:),0,1); %#ok<AGROW>
end
end

function [rate,lag,age,history]=thermalHistory(t,T,cfg)
n=numel(t); rate=zeros(n,1); lag=zeros(n,1); age=zeros(n,1);
history=struct('FastLag',zeros(n,1),'SlowLag',zeros(n,1),'SecondRate',zeros(n,1));
start=1; low=T(1); fast=T(1); slow=T(1);
for i=2:n
    dt=t(i)-t(i-1);
    if dt>1.5*cfg.BlockSeconds
        start=i; low=T(i); fast=T(i); slow=T(i); continue;
    end
    low=exp(-dt/cfg.LagSeconds)*low+(1-exp(-dt/cfg.LagSeconds))*T(i);
    fast=exp(-dt/cfg.FastLagSeconds)*fast+(1-exp(-dt/cfg.FastLagSeconds))*T(i);
    slow=exp(-dt/cfg.SlowLagSeconds)*slow+(1-exp(-dt/cfg.SlowLagSeconds))*T(i);
    history.FastLag(i)=T(i)-fast; history.SlowLag(i)=T(i)-slow;
    lag(i)=T(i)-low; age(i)=t(i)-t(start);
    j=find(t(start:i)>=t(i)-cfg.RateWindowSeconds,1)+start-1;
    xx=t(j:i)-mean(t(j:i)); yy=T(j:i)-mean(T(j:i));
    if sum(xx.^2)>0, rate(i)=sum(xx.*yy)/sum(xx.^2); end
    if sum(xx.^2)>0
        history.SecondRate(i)=sum(xx.*(rate(j:i)-mean(rate(j:i))))/sum(xx.^2);
    end
end
end

function [F,H,C,names]=thermalBasis(T,rate,lag,history,Tref,Ts,cfg)
theta=(T-Tref)/Ts;
assert(all(abs(theta)<50),'Temperature extrapolation would create excessive exponential values.');
assert(all(T>-273.15) && Tref>-273.15,'Kelvin logarithm requires positive Kelvin.');
F=[ones(size(T)),theta,theta.^2,theta.^3,theta.^4,expm1(theta), ...
    expm1(-theta),log((T+273.15)/(Tref+273.15)),abs(theta), ...
    rate,rate.^2,theta.*rate,lag,theta.*lag,rate.*lag];
tk=T+273.15; rk=Tref+273.15; logk=log(tk/rk);
dd=history.SecondRate; lf=history.FastLag; ls=history.SlowLag;
heat=max(rate,0); cool=max(-rate,0);
F=[F,theta.^5,theta.^6,expm1(0.5*theta),expm1(-0.5*theta), ...
    expm1(2*theta),expm1(-2*theta),logk.^2,log1p(abs(theta)), ...
    sign(theta).*log1p(abs(theta)),log1p(theta.^2),rk./tk-1, ...
    (rk./tk).^2-1,sqrt(tk/rk)-1,expm1(1000*(1/rk-1./tk)), ...
    expm1(3000*(1/rk-1./tk)),tanh(theta),erf(theta),theta.*abs(theta), ...
    abs(rate),rate.^3,heat,cool,theta.^2.*rate,theta.*rate.^2, ...
    dd,theta.*dd,dd.^2,lf,ls,lag.^2,lag.^3,theta.^2.*lag, ...
    rate.*lf,rate.*ls,theta.*lf,theta.*ls,theta.^2.*rate.^2, ...
    rate.*dd,lag.*dd,lf.*ls,logk.*rate,logk.*lag,theta.*heat, ...
    theta.*cool,tanh(rate/cfg.RateDirectionScaleCps)];
assert(all(isfinite(F),'all'),'Nonfinite thermal functions; inspect temperature domain and derivative inputs.');
H=F;
polyRows=[1:5,16,17];
H(:,polyRows)=[ones(size(T)),T,T.^2,T.^3,T.^4,T.^5,T.^6];
C=eye(size(F,2)); C(polyRows,polyRows)=0;
for power=0:6
    for k=0:power
        C(polyRows(k+1),polyRows(power+1))=nchoosek(power,k)*(-Tref)^(power-k)/Ts^power;
    end
end
names={'1','T','T^2','T^3','T^4','exp(theta)-1','exp(-theta)-1', ...
    'log(T_K/Tref_K)','abs(theta)','dT_dt','dT_dt^2','theta*dT_dt', ...
    'T_minus_lowpassT','theta*lag','dT_dt*lag', ...
    'T^5','T^6','exp(0.5*theta)-1','exp(-0.5*theta)-1', ...
    'exp(2*theta)-1','exp(-2*theta)-1','log(T_K/Tref_K)^2', ...
    'log(1+abs(theta))','signed_log(1+abs(theta))','log(1+theta^2)', ...
    'Tref_K/T_K-1','(Tref_K/T_K)^2-1','sqrt(T_K/Tref_K)-1', ...
    'exp(1000*(1/Tref_K-1/T_K))-1','exp(3000*(1/Tref_K-1/T_K))-1', ...
    'tanh(theta)','erf(theta)','theta*abs(theta)','abs(dT_dt)', ...
    'dT_dt^3','heating_rate','cooling_rate','theta^2*dT_dt','theta*dT_dt^2', ...
    'd2T_dt2','theta*d2T_dt2','d2T_dt2^2','fast_lag','slow_lag','lag^2','lag^3', ...
    'theta^2*lag','dT_dt*fast_lag','dT_dt*slow_lag','theta*fast_lag','theta*slow_lag', ...
    'theta^2*dT_dt^2','dT_dt*d2T_dt2','lag*d2T_dt2','fast_lag*slow_lag', ...
    'logK*dT_dt','logK*lag','theta*heating_rate','theta*cooling_rate','smooth_heating_direction'};
assert(size(F,2)==numel(names),'Thermal basis labels do not match design columns.');
end

function f=svdFit(H,Z,maxCondition)
scale=sqrt(mean(H.^2,1)); active=scale>1e-12; scale(~active)=1;
A=H./scale; A(:,~active)=0;
[U,S,V]=svd(A,'econ'); s=diag(S);
numericalTolerance=max(size(A))*eps(s(1));
cutoff=max(numericalTolerance,s(1)/maxCondition); keep=s>cutoff;
Xscaled=V(:,keep)*((U(:,keep)'*Z)./s(keep));
Xscaled(~active,:)=0;
f.X=Xscaled./scale'; f.ColumnRMS=scale;
f.SingularValues=s; f.Cutoff=cutoff;
f.NumericalRank=sum(s>numericalTolerance); f.RetainedRank=sum(keep);
f.ScaledCondition=Inf;
if f.NumericalRank==size(H,2), f.ScaledCondition=s(1)/s(end); end
f.RetainedCondition=s(1)/s(find(keep,1,'last'));
f.RetainedV=V(:,keep); f.ZeroColumns=find(~active);
end

function [Hp,names,b,pairs,biasRows]=physicalDesign(H,thermalNames,g)
% Base monomials in known REFERENCE inputs, never in noisy measurements.
b=[1,0,0,g,0,0,0,0,0,g^2,0,0,0,0,0,g^3,0,0,0,zeros(1,15)];
base={'1','ax','ay','az','wx','wy','wz','ax^2','ay^2','az^2', ...
    'wx^2','wy^2','wz^2','ax^3','ay^3','az^3','wx^3','wy^3','wz^3', ...
    'ax*ay','ax*az','ay*az','wx*wy','wx*wz','wy*wz', ...
    'ax*wx','ax*wy','ax*wz','ay*wx','ay*wy','ay*wz','az*wx','az*wy','az*wz'};
% Each pair is [thermalIndex,baseIndex]. First 11 match user's h exactly.
pairs=[1,2;1,3;1,4;1,1;2,1;2,2;2,3;2,4;1,8;1,9;1,10];
for j=1:size(H,2)
    for k=1:numel(b)
        if ~ismember([j,k],pairs,'rows'), pairs(end+1,:)=[j,k]; end %#ok<AGROW>
    end
end
Hp=H(:,pairs(:,1)).*b(pairs(:,2));
names=cell(size(pairs,1),1); biasRows=zeros(size(H,2),1);
for i=1:size(pairs,1)
    j=pairs(i,1); k=pairs(i,2);
    names{i}=[base{k} ' * (' thermalNames{j} ')'];
    if k==1, biasRows(j)=i; end
end
end

function c=safeCorrelation(x,y)
if std(x)==0 || std(y)==0, c=NaN; else, v=corrcoef(x,y); c=v(1,2); end
end

function makePlots(R,out,axisNames,units)
for sensor=1:2
    f=figure('Name',['Thermal fit ' num2str(sensor)],'Color','w');
    for k=1:3
        a=(sensor-1)*3+k; subplot(3,1,k);
        plot(R.Time_s,R.Z(:,a),'.','Color',[0.6,0.6,0.6]); hold on;
        plot(R.Time_s,R.PredictedError(:,a),'b-','LineWidth',1.2);
        plot(R.Time_s(R.HoldoutMask), ...
            R.Hfit(R.HoldoutMask,:)*R.CandidateFits{end}.X(:,a),'r--');
        ylabel([axisNames{a} ' (' units{a} ')']); grid on;
        legend('Measured block error','Final all-data fit','Training-only holdout prediction','Location','best');
    end
    xlabel('Time (s)');
    exportgraphics(f,fullfile(out,sprintf('Fit_Sensor%d.png',sensor)),'Resolution',150);
    f=figure('Name',['Term contributions ' num2str(sensor)],'Color','w');
    for k=1:3
        a=(sensor-1)*3+k; subplot(3,1,k);
        magnitude=sqrt(mean(R.Contributions(:,:,a).^2,1));
        [~,order]=sort(magnitude,'descend'); order=order(1:min(12,numel(order)));
        bar(magnitude(order));
        xticks(1:numel(order)); xticklabels(R.TermNames(order)); xtickangle(45);
        ylabel(['RMS (' units{a} ')']); title([axisNames{a} ' - 12 largest term RMS values']); grid on;
    end
    exportgraphics(f,fullfile(out,sprintf('Contributions_Sensor%d.png',sensor)),'Resolution',150);
end
f=figure('Name','Temperature and singular values','Color','w');
subplot(2,1,1); plot(R.Time_s,R.Temperature_C); xlabel('Time (s)'); ylabel('Temperature (C)'); grid on;
subplot(2,1,2); semilogy(R.FitDiagnostics.SingularValues,'o-'); hold on;
yline(R.FitDiagnostics.Cutoff,'r--','Retained-direction cutoff');
xlabel('Singular-value index'); ylabel('Singular value'); grid on;
exportgraphics(f,fullfile(out,'Temperature_and_Conditioning.png'),'Resolution',150);
end
