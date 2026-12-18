function demo_imu
% Quick integration check using two artificial stationary recordings.
previous = rng;
restore = onCleanup(@() rng(previous));
rng(42);
out = tempname;
mkdir(out);
train = fullfile(out,'train.csv');
test = fullfile(out,'test.csv');
recording(train,0);
recording(test,0.4);
Raw_Data_Analysis_Expanded(train,struct('MakePlots',false,'OutputDirectory',fullfile(out,'fit')));
V = Validate_IMU_Thermal_Correction(fullfile(out,'fit','Expanded_Thermal_Analysis.mat'), ...
    test,struct('MakePlots',false,'OutputDirectory',fullfile(out,'test')));
assert(~isempty(V.Corrected) && size(V.Corrected,2)==6 && all(isfinite(V.Corrected),'all'));
assert(max(abs(V.ErrorBefore - V.PredictedError - V.ErrorAfter),[],'all') < 1e-8);
z = zeros(3,100);
assert(isequal(size(Accel_Function(z,0.005)),size(z)));
assert(isequal(size(Gyro_Function(z,0.005)),size(z)));
fprintf('Synthetic pipeline check passed. Files in %s\n',out);
end

function recording(file,phase)
time_s = (0:0.05:900)';
t = time_s;
d = 2*sin(t/115 + phase) + 0.3*sin(t/19);
temperature_raw = round(132.48*d);
raw = round([0 0 8192 0 0 0] + d*[4 -2 1 2 1 -1] + 2*randn(numel(t),6));
A = array2table([t raw temperature_raw zeros(size(t))], ...
    'VariableNames',{'time_s','ax_raw','ay_raw','az_raw','gx_raw','gy_raw','gz_raw','temperature_raw','flags'});
writetable(A,file);
end
