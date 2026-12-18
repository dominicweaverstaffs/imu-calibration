function V = Validate_IMU_Thermal_Correction(modelFile, csvFile, options)
% VALIDATE_IMU_THERMAL_CORRECTION Test a FROZEN model on another recording.
% Run: V = Validate_IMU_Thermal_Correction;
% Select Expanded_Thermal_Analysis.mat from the original analysis, then the
% NEW measurements.csv. The original recording is not refitted or required.
%
% Assumes same IMU, raw ranges, axis convention and stationary +Z-up pose.
% Temperatures OUTSIDE the original range are allowed and explicitly scored.
% No clipping to the old temperature range, refitting, or offset adjustment.
% Uses saved Tref/Ts, coefficient matrix, and derivative/lag definitions.
% Correction: corrected = measured - predicted_error.
% Evaluate the stable centered basis, NOT huge cancelling raw-T polynomials.
% As in the training code, the validated output is the nonoverlapping block
% MEAN, not instantaneous raw measurements. No additional toolboxes required.
%
% Optional second usage:
% V = Validate_IMU_Thermal_Correction(modelFile,csvFile, ...
%     struct('MakePlots',false,'OutputDirectory','C:/path/results'));
% Options: MakePlots, OutputDirectory, ExcludeIntervals (new run only),
% AcceptanceRMSE (optional 1-by-6 limits: m/s^2 for acc, deg/s for gyro).
% No MATLAB execution has been performed by the code author.

if nargin<1 || isempty(modelFile)
    [file,path]=uigetfile('*.mat','Select ORIGINAL Expanded_Thermal_Analysis.mat');
    if isequal(file,0), V=[]; return; end
    modelFile=fullfile(path,file);
end
if nargin<2 || isempty(csvFile)
    [file,path]=uigetfile('*.csv','Select NEW stationary IMU recording');
    if isequal(file,0), V=[]; return; end
    csvFile=fullfile(path,file);
end
if nargin<3, options=struct; end
opt=struct('MakePlots',true,'OutputDirectory','', ...
    'ExcludeIntervals',zeros(0,2),'AcceptanceRMSE',[]);
keys=fieldnames(options);
for k=1:numel(keys)
    assert(isfield(opt,keys{k}),'Unknown option: %s',keys{k});
    opt.(keys{k})=options.(keys{k});
end
assert(size(opt.ExcludeIntervals,2)==2 && all(isfinite(opt.ExcludeIntervals(:))) ...
    && all(opt.ExcludeIntervals(:,2)>=opt.ExcludeIntervals(:,1)), ...
    'ExcludeIntervals must contain [start_s,end_s] rows for the NEW run.');
if ~isempty(opt.AcceptanceRMSE)
    validateattributes(opt.AcceptanceRMSE,{'numeric'}, ...
        {'size',[1,6],'finite','nonnegative'});
end
loaded=load(modelFile,'R');
assert(isfield(loaded,'R'),'Select the MAT file produced by Raw_Data_Analysis_Expanded.');
R=loaded.R;
required={'Configuration','Tref_C','TemperatureScale_C','Xinternal', ...
    'TermNames','Temperature_C','ExpectedAcceleration','ExpectedGyro', ...
    'Hfit','FitDiagnostics','Z','Time_s'};
assert(all(isfield(R,required)),'Saved model is missing required training information.');
assert(isequal(size(R.Xinternal),[60,6]) && all(isfinite(R.Xinternal),'all'), ...
    'This validator requires the 60-function version of the expanded model.');
assert(isfinite(R.Tref_C) && isfinite(R.TemperatureScale_C) ...
    && R.TemperatureScale_C>0,'Invalid saved temperature scaling.');
if isfield(R,'SourceCSV') && strcmpi(strrep(char(csvFile),'\','/'),strrep(char(R.SourceCSV),'\','/'))
    error('IMU:SameRecording','Select a NEW recording, not the original calibration CSV.');
end
cfg=R.Configuration;
requiredCfg={'BlockSeconds','TrimSeconds','LagSeconds','FastLagSeconds', ...
    'SlowLagSeconds','RateWindowSeconds','RateDirectionScaleCps'};
assert(all(isfield(cfg,requiredCfg)),'Model is missing saved preprocessing settings.');
for k=1:numel(requiredCfg)
    validateattributes(cfg.(requiredCfg{k}),{'numeric'},{'scalar','finite','nonnegative'});
end
assert(all([cfg.BlockSeconds,cfg.LagSeconds,cfg.FastLagSeconds, ...
    cfg.SlowLagSeconds,cfg.RateWindowSeconds,cfg.RateDirectionScaleCps]>0), ...
    'Saved time constants, block duration and rate scale must be positive.');
assert(norm(R.ExpectedAcceleration-[0,0,9.80665])<1e-9 ...
    && norm(R.ExpectedGyro)<1e-9,'Model reference differs from the supported +Z-up stationary pose.');

%% Import: use original raw-channel conversions, not CSV converted columns
data=readtable(csvFile);
requiredColumns={'time_s','ax_raw','ay_raw','az_raw','gx_raw','gy_raw', ...
    'gz_raw','temperature_raw','flags'};
assert(all(ismember(requiredColumns,data.Properties.VariableNames)), ...
    'New CSV is missing required raw channels, time_s or flags.');
t=double(data.time_s);
assert(numel(t)>10 && all(isfinite(t)) && all(diff(t)>0), ...
    'time_s must be finite and strictly increasing.');
G0=9.80665; ACCEL_RANGE=4; GYRO_RANGE=250;
ar=double([data.ax_raw,data.ay_raw,data.az_raw]);
gr=double([data.gx_raw,data.gy_raw,data.gz_raw]);
measured=[ar*ACCEL_RANGE*G0/32768,gr*GYRO_RANGE/32768];
T=double(data.temperature_raw)/132.48+25;
reference=[R.ExpectedAcceleration,R.ExpectedGyro];
Zraw=measured-reference;
fs=1/median(diff(t));
valid=data.flags==0 & all(isfinite([Zraw,T]),2) & T>-273.15 ...
    & all(abs(ar)<32767,2) & all(abs(gr)<32767,2);
for k=1:size(opt.ExcludeIntervals,1)
    valid=valid & ~(t>=opt.ExcludeIntervals(k,1) & t<=opt.ExcludeIntervals(k,2));
end
assert(any(valid),'No valid raw samples in new recording.');

%% Same block means and causal thermal history, independently initialized
[tb,Tb,Zb,counts,blockSTD]=blockData(t,T,Zraw,valid,fs,cfg);
assert(~isempty(tb),'No complete clean blocks in new recording.');
[rate,lag,age,history]=thermalHistory(tb,Tb,cfg);
warmup=max([cfg.LagSeconds,cfg.FastLagSeconds,cfg.SlowLagSeconds,cfg.RateWindowSeconds]);
use=age>=warmup & tb>=t(1)+cfg.TrimSeconds & tb<=t(end)-cfg.TrimSeconds;
tb=tb(use); Tb=Tb(use); Zb=Zb(use,:); counts=counts(use);
blockSTD=blockSTD(use,:); rate=rate(use); lag=lag(use);
fields=fieldnames(history);
for k=1:numel(fields), history.(fields{k})=history.(fields{k})(use); end
n=numel(tb);
assert(n>=5,['Too few blocks after %.1f s history warmup and endpoint trims. ' ...
    'Use a longer continuous recording; saved preprocessing is not silently changed.'],warmup);
if isequal(size(Zb),size(R.Z)) && max(abs(Zb-R.Z),[],'all')<1e-12 ...
        && max(abs(Tb-R.Temperature_C),[],'all')<1e-12
    error('IMU:DuplicateRecording','Accepted blocks match original recording. Select genuinely new measurements.');
end

%% Freeze all model parameters. Out-of-range temperatures are NOT clipped.
[F,~,~,termNames]=thermalBasis(Tb,rate,lag,history,R.Tref_C,R.TemperatureScale_C,cfg);
assert(isequal(string(termNames(:)),string(R.TermNames(:))), ...
    'Thermal function order differs from the saved model. Refuse unsafe application.');
assert(size(R.Hfit,2)==size(F,2),'Saved design does not match the thermal basis.');
predicted=F*R.Xinternal;
assert(all(isfinite(predicted),'all'),'Predictions overflowed; no correction was exported.');
before=Zb; after=Zb-predicted;
measuredBlocks=Zb+reference;
correctedBlocks=measuredBlocks-predicted;

%% Separate interpolation and extrapolation metrics; exclude neither
originalRange=[min(R.Temperature_C),max(R.Temperature_C)];
outside=Tb<originalRange(1) | Tb>originalRange(2);
if any(outside)
    warning('IMU:Extrapolation', ...
        '%d/%d blocks outside original %.3f to %.3f C. ALL are included without clipping or refitting.', ...
        sum(outside),n,originalRange(1),originalRange(2));
end
if all(outside), testLabel="Entire scored dataset is temperature extrapolation";
elseif any(outside), testLabel="Mixed interpolation and temperature extrapolation";
else, testLabel="Within original temperature range (new recording)"; end
axes={'AccX','AccY','AccZ','GyroX','GyroY','GyroZ'};
units={'m/s^2','m/s^2','m/s^2','deg/s','deg/s','deg/s'};
summary=[scoreSubset('All',true(n,1),before,after,predicted,axes,units,opt.AcceptanceRMSE); ...
    scoreSubset('WithinOriginalTemperatureRange',~outside,before,after,predicted,axes,units,opt.AcceptanceRMSE); ...
    scoreSubset('OutsideOriginalTemperatureRange',outside,before,after,predicted,axes,units,opt.AcceptanceRMSE)];

%% Thermal-history support: temperature alone is not the whole input domain
oldF=R.Hfit;
featureOutside=F<min(oldF,[],1) | F>max(oldF,[],1);
featureCoverage=table(string(termNames(:)),min(oldF,[],1)',max(oldF,[],1)', ...
    min(F,[],1)',max(F,[],1)',100*mean(featureOutside,1)', ...
    'VariableNames',{'Term','OriginalMin','OriginalMax','NewMin','NewMax','PercentOutsideOriginalFeatureRange'});
scaledNew=F./R.FitDiagnostics.ColumnRMS;
scaledOld=oldF./R.FitDiagnostics.ColumnRMS;
Q=R.FitDiagnostics.RetainedV;
unsupported=sqrt(sum((scaledNew-(scaledNew*Q)*Q').^2,2)) ...
    ./max(sqrt(sum(scaledNew.^2,2)),realmin);
oldUnsupported=sqrt(sum((scaledOld-(scaledOld*Q)*Q').^2,2)) ...
    ./max(sqrt(sum(scaledOld.^2,2)),realmin);
% A diagnostic heuristic, not a confidence bound or probability.
supportThreshold=max(1e-6,10*max(oldUnsupported));
unsupportedFlag=unsupported>supportThreshold;

%% Export actual corrected block measurements and all before/after errors
if isempty(opt.OutputDirectory)
    parent=fullfile(fileparts(mfilename('fullpath')), ...
        ['Validation_Results_' datestr(now,'yyyymmdd_HHMMSS')]);
else, parent=char(opt.OutputDirectory); end
out=parent; suffix=1;
while isfolder(out)
    out=[parent '_' num2str(suffix)]; suffix=suffix+1;
end
mkdir(out);
blocks=array2table([tb,Tb,rate,lag,counts,measuredBlocks,predicted,correctedBlocks,before,after], ...
    'VariableNames',[{'Time_s','Temperature_C','TemperatureRate_Cps','Lag_C','Samples'}, ...
    strcat('Measured_',axes),strcat('PredictedError_',axes), ...
    strcat('Corrected_',axes),strcat('ErrorBefore_',axes),strcat('ErrorAfter_',axes)]);
blocks.OutsideOriginalTemperatureRange=outside;
blocks.UnsupportedDirectionFraction=unsupported;
blocks.UnsupportedDirectionFlag=unsupportedFlag;
writetable(blocks,fullfile(out,'Corrected_Block_Measurements.csv'));
writetable(summary,fullfile(out,'Before_After_Metrics.csv'));
writetable(featureCoverage,fullfile(out,'Thermal_Feature_Coverage.csv'));
V=struct('ModelFile',modelFile,'NewCSV',csvFile,'OutputDirectory',out, ...
    'TestLabel',testLabel,'OriginalTemperatureRange_C',originalRange, ...
    'NewTemperatureRange_C',[min(Tb),max(Tb)],'Time_s',tb,'Temperature_C',Tb, ...
    'Tref_C',R.Tref_C,'TemperatureScale_C',R.TemperatureScale_C, ...
    'Preprocessing',cfg,'Options',opt,'Hfit',F,'FrozenXinternal',R.Xinternal, ...
    'ExpectedMeasurement',reference,'Measured',measuredBlocks,'Corrected',correctedBlocks, ...
    'PredictedError',predicted,'ErrorBefore',before,'ErrorAfter',after, ...
    'Metrics',summary,'OutsideTemperatureRange',outside,'FeatureCoverage',featureCoverage, ...
    'UnsupportedDirectionFraction',unsupported,'UnsupportedDirectionFlag',unsupportedFlag, ...
    'SupportThreshold',supportThreshold,'ThermalHistory',history,'Counts',counts, ...
    'BlockSTD',blockSTD,'SampleFrequency_Hz',fs);
save(fullfile(out,'Independent_Validation.mat'),'V','-v7.3');
fid=fopen(fullfile(out,'Validation_Report.txt'),'w');
assert(fid>=0,'Could not open validation report.'); closeReport=onCleanup(@() fclose(fid));
fprintf(fid,'FROZEN IMU THERMAL MODEL: INDEPENDENT RECORDING TEST\n');
fprintf(fid,'Model file: %s\nNew recording: %s\n',modelFile,csvFile);
fprintf(fid,'%s\n',testLabel);
fprintf(fid,'Original fitted temperature range: %.6f to %.6f C\n',originalRange);
fprintf(fid,'New scored temperature range: %.6f to %.6f C\n',min(Tb),max(Tb));
fprintf(fid,'Extrapolation: %d/%d blocks (%.2f%%). No temperature clipping or refitting.\n',sum(outside),n,100*mean(outside));
fprintf(fid,'Frozen Tref=%.9g C; frozen Ts=%.9g C. Uses saved all-data Xinternal.\n',R.Tref_C,R.TemperatureScale_C);
fprintf(fid,'Original full physical matrix is not uniquely identifiable; use its effective stationary predictions.\n');
fprintf(fid,'Uses the mathematically equivalent normalized basis to avoid huge cancelling raw-T polynomial terms.\n');
fprintf(fid,'Expected acceleration [0,0,9.80665] m/s^2 and gyro [0,0,0] deg/s. SAME stationary pose required.\n');
fprintf(fid,'Raw conversions: +/-4 g and +/-250 deg/s; temperature_raw/132.48+25.\n');
fprintf(fid,'Samples=%d; valid raw=%d; fs=%.6f Hz; scored blocks=%d.\n',numel(t),sum(valid),fs,n);
fprintf(fid,'Block duration=%.3f s; history warmup=%.3f s per segment; endpoint trim=%.3f s.\n',cfg.BlockSeconds,warmup,cfg.TrimSeconds);
fprintf(fid,'History is initialized independently on this recording; initial-state uncertainty remains after warmup.\n');
fprintf(fid,'Before=measured-reference; after=measured-predicted_error-reference.\n');
fprintf(fid,'RMSE includes bias. STD alone can hide a failed bias correction. ImprovementPercent < 0 means WORSE.\n');
fprintf(fid,'Scoring uses identical accepted blocks before/after, equally weighted, without fitting or recentering on new errors.\n');
fprintf(fid,'Only block means are corrected/exported. No instantaneous raw-noise correction claim is made.\n');
fprintf(fid,'Fraction above unresolved-direction diagnostic threshold %.9g: %.2f%%.\n',supportThreshold,100*mean(unsupportedFlag));
fprintf(fid,'Feature-range and unresolved-direction flags describe extrapolation; they are not uncertainty intervals.\n');
fprintf(fid,'All six axes improved in RMSE: %d\n',all(summary.AfterRMSE(1:6)<summary.BeforeRMSE(1:6)));
if isempty(opt.AcceptanceRMSE)
    fprintf(fid,'No absolute accuracy requirement supplied: improved RMSE is not a calibration accuracy pass.\n');
else
    fprintf(fid,'All six user RMSE limits met: %d\n',all(summary.MeetsRMSELimit(1:6)==1));
end
fprintf(fid,'One new recording tests this run and thermal history only, not arbitrary temperatures/poses.\n');
fprintf(fid,'Do not use this recording to tune the model and still call it independent validation.\n');
fprintf(fid,'No statistical significance or confidence claim is inferred from correlated blocks.\n');
fprintf(fid,'\nPER-AXIS METRICS\n%s\n',evalc('disp(summary)'));
clear closeReport;
fprintf('\n%s\n',testLabel);
disp(summary(1:6,{'Axis','BeforeMean','AfterMean','BeforeRMSE','AfterRMSE','ImprovementPercent','RMSEChange'}));
fprintf('Saved correction results to: %s\n',out);
if opt.MakePlots, validationPlots(V,out,axes,units); end
end

function rows=scoreSubset(label,mask,before,after,predicted,axes,units,limits)
rows=table;
for a=1:6
    x=before(mask,a); y=after(mask,a); pr=predicted(mask,a);
    if isempty(x)
        stats=nan(1,9); improved=NaN; change="No blocks";
    else
        stats=[mean(x),mean(y),sqrt(mean(x.^2)),sqrt(mean(y.^2)), ...
            std(x,1),std(y,1),max(abs(x)),max(abs(y)),sqrt(mean(pr.^2))];
        if stats(3)>0, improved=100*(1-stats(4)/stats(3)); else, improved=NaN; end
        if stats(4)<stats(3), change="Improved";
        elseif stats(4)>stats(3), change="Worsened";
        else, change="Unchanged"; end
    end
    limit=NaN; pass=NaN;
    if ~isempty(limits)
        limit=limits(a);
        if ~isempty(x), pass=double(stats(4)<=limit); end
    end
    row=table(string(label),string(axes{a}),string(units{a}),numel(x), ...
        stats(1),stats(2),stats(3),stats(4),stats(5),stats(6),stats(7),stats(8), ...
        stats(9),improved,change,limit,pass, ...
        'VariableNames',{'Subset','Axis','Unit','Blocks','BeforeMean','AfterMean', ...
        'BeforeRMSE','AfterRMSE','BeforeSTD','AfterSTD','BeforeMaxAbs','AfterMaxAbs', ...
        'PredictedCorrectionRMS','ImprovementPercent','RMSEChange','RMSELimit','MeetsRMSELimit'});
    rows=[rows;row]; %#ok<AGROW>
end
end

function validationPlots(V,out,axes,units)
for sensor=1:2
    f=figure('Name',['Independent error comparison ' num2str(sensor)],'Color','w');
    for k=1:3
        a=(sensor-1)*3+k; subplot(3,1,k);
        plot(V.Time_s,V.ErrorBefore(:,a),'Color',[0.5,0.5,0.5]); hold on;
        plot(V.Time_s,V.ErrorAfter(:,a),'b-'); yline(0,'k:'); grid on;
        ylabel([axes{a} ' (' units{a} ')']);
        legend('Before correction','After frozen correction','Zero error','Location','best');
    end
    xlabel('Time (s)');
    exportgraphics(f,fullfile(out,sprintf('Before_After_Sensor%d.png',sensor)),'Resolution',150);
    f=figure('Name',['Measured versus predicted error ' num2str(sensor)],'Color','w');
    for k=1:3
        a=(sensor-1)*3+k; subplot(3,1,k);
        plot(V.Time_s,V.ErrorBefore(:,a),'k-'); hold on;
        plot(V.Time_s,V.PredictedError(:,a),'r--'); grid on;
        ylabel([axes{a} ' (' units{a} ')']);
        legend('Measured error in new run','Frozen-model predicted error','Location','best');
    end
    xlabel('Time (s)');
    exportgraphics(f,fullfile(out,sprintf('Predicted_Error_Sensor%d.png',sensor)),'Resolution',150);
end
f=figure('Name','Independent validation summary','Color','w');
for sensor=1:2
    ix=(sensor-1)*3+(1:3); subplot(3,1,sensor);
    bar([V.Metrics.BeforeRMSE(ix),V.Metrics.AfterRMSE(ix)]);
    xticks(1:3); xticklabels(axes(ix)); ylabel(['RMSE (' units{ix(1)} ')']);
    legend('Before','After','Location','best'); grid on;
end
subplot(3,1,3); plot(V.Time_s,V.Temperature_C,'b-'); hold on;
yline(V.OriginalTemperatureRange_C(1),'k--','Original minimum');
yline(V.OriginalTemperatureRange_C(2),'k--','Original maximum');
xlabel('Time (s)'); ylabel('Temperature (C)'); grid on;
exportgraphics(f,fullfile(out,'Validation_Summary.png'),'Resolution',150);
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
% Extrapolation is allowed; fail only if function evaluation becomes nonfinite.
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
