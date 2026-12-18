clear;
clc;
close all;
rng(1);

%% =========================================================
%  SIMULATION PARAMETERS
% ==========================================================

g = 9.80665;

frequencies = [50, 100, 250, 500, 1000];
num_freq = length(frequencies);

detail_frequency = 100;

test_time = 30;
test_times = 0.1:0.1:test_time;
num_tests = length(test_times);

num_trials = 100;

% Position simulation settings
position_frequency = 1000;
position_calibration_time = 10;  % Seconds per face
position_test_time = 60;         % INS operating duration
position_trial = 1;

% Actual accelerometer bias
bias_actual = [1, 1, 1]*0.020*g;

% Actual sensitivity matrix
M_actual = [
    1.005, 0.010, 0.010;
    0.010, 1.005, 0.010;
    0.010, 0.010, 1.005
];

M_deviation = M_actual - eye(3);

diagonal = logical(eye(3));
off_diagonal = ~diagonal;

% Accelerometer noise density
Da = [65, 65, 70]*1e-6*g;

%% =========================================================
%  INITIALISE ARRAYS
% ==========================================================

% RMS error metrics:
% 1  = Absolute bias error
% 2  = Percentage bias error
% 3  = Absolute scale factor error
% 4  = Absolute cross-axis error
% 5  = Combined sensitivity matrix error
% 6  = Percentage scale factor error
% 7  = Percentage cross-axis error
% 8  = Bias impact on final acceleration
% 9  = Scale factor impact on final acceleration
% 10 = Cross-axis impact on final acceleration
% 11 = Combined impact on final acceleration

rms_data = zeros(num_freq, num_tests, 11);

% OLS comparison metrics: [absolute bias error (m/s^2),
% relative bias error (%), bias impact (% of 1g),
% combined acceleration impact (% of 1g)].
ols_rms_data = zeros(num_freq, num_tests, 4);
bias_ols_trials = zeros(num_tests, 3, num_trials, num_freq);

coefficient_rms = zeros(3, 3, num_tests, num_freq);

% Store calibration estimates
M_trials = zeros(3, 3, num_tests, num_trials, num_freq);

bias_trials = zeros(num_tests, 3, num_trials, num_freq);

calibration_matrices = ...
    zeros(3, 4, num_tests, num_trials, num_freq);

%% =========================================================
%  CALIBRATION SIMULATION
% ==========================================================

for f = 1:num_freq

    fs = frequencies(f);
    dt = 1/fs;

    fprintf('\nTesting sampling frequency: %d Hz\n', fs);

    sample_indices = round(test_times*fs) + 1;

    T = (sample_indices(:)-1)*dt;

    N = max(sample_indices);

    squared_errors = zeros(num_tests, 11);
    ols_squared_errors = zeros(num_tests, 4);

    coefficient_squared_errors = ...
        zeros(3, 3, num_tests);

    for trial = 1:num_trials

        bias = zeros(num_tests, 3);
        bias_ols = zeros(num_tests, 3);

        M_results = zeros(3, 3, num_tests);

        %% SIX-POSITION CALIBRATION

        for n = 1:3

            accel_true = zeros(N, 3);
            negative_accel_true = zeros(N, 3);

            accel_true(:, n) = g;
            negative_accel_true(:, n) = -g;

            % Simulate accelerometer measurements
            accel_measured = ...
                Accel_Function(accel_true', dt)';

            negative_accel_measured = ...
                Accel_Function(negative_accel_true', dt)';

            % Integrate acceleration
            velocity_measured = ...
                cumtrapz(accel_measured, 1)*dt;

            negative_velocity_measured = ...
                cumtrapz(negative_accel_measured, 1)*dt;

            % Calculate average acceleration
            a_positive = ...
                velocity_measured(sample_indices, :)./T;

            a_negative = ...
                negative_velocity_measured(sample_indices, :)./T;

            % Estimate bias component
            bias(:, n) = ...
                (a_positive(:, n) + a_negative(:, n))/2;

            % OLS bias: use ALL three output channels from each
            % opposing pair. For this symmetric six-position H,
            % this is exactly the fourth row of H\Z.
            bias_ols = bias_ols + (a_positive + a_negative)/6;

            % Estimate sensitivity matrix column
            M_results(:, n, :) = reshape( ...
                (a_positive - a_negative)'/(2*g), ...
                3, 1, num_tests);

        end

        %% STORE CALIBRATION RESULTS

        M_trials(:, :, :, trial, f) = M_results;

        bias_trials(:, :, trial, f) = bias;
        bias_ols_trials(:, :, trial, f) = bias_ols;

        %% CALCULATE ERRORS

        for i = 1:num_tests

            M = M_results(:, :, i);
            bias_est = bias(i, :)';

            % Residual parameter errors
            E = M_actual - M;
            E_bias = bias_actual' - bias_est;

            % Separate scale factor and cross-axis errors
            E_scale = diag(diag(E));
            E_cross = E - E_scale;

            % Correction matrix
            K = M\eye(3);

            % Complete 3x4 calibration matrix
            calibration_matrices(:, :, i, trial, f) = ...
                [K, -K*bias_est];

            %% ABSOLUTE ERRORS

            eb = norm(E_bias);
            es = norm(E(diagonal));
            ec = norm(E(off_diagonal));
            em = norm(E, 'fro');

            %% RELATIVE ERRORS

            eb_percentage = ...
                100*eb/norm(bias_actual);

            es_percentage = ...
                100*es/norm(M_deviation(diagonal));

            ec_percentage = ...
                100*ec/norm(M_actual(off_diagonal));

            %% IMPACT ON FINAL ACCELERATION

            ib = 100*norm(K*E_bias)/g;

            is = 100*norm(K*E_scale, 'fro')/sqrt(3);

            ic = 100*norm(K*E_cross, 'fro')/sqrt(3);

            it = 100*sqrt( ...
                (norm(K*E_bias)/g)^2 + ...
                norm(K*E, 'fro')^2/3);

            %% OLS COMPARISON (IDENTICAL MEASUREMENTS AND K)

            E_bias_ols = bias_actual' - bias_ols(i,:)';

            eb_ols = norm(E_bias_ols);
            eb_ols_percentage = 100*eb_ols/norm(bias_actual);

            ib_ols = 100*norm(K*E_bias_ols)/g;

            it_ols = 100*sqrt( ...
                (norm(K*E_bias_ols)/g)^2 + ...
                norm(K*E, 'fro')^2/3);

            ols_squared_errors(i,:) = ols_squared_errors(i,:) + ...
                [eb_ols, eb_ols_percentage, ib_ols, it_ols].^2;

            %% ACCUMULATE SQUARED ERRORS

            errors = [
                eb, ...
                eb_percentage, ...
                es, ...
                ec, ...
                em, ...
                es_percentage, ...
                ec_percentage, ...
                ib, ...
                is, ...
                ic, ...
                it
            ];

            squared_errors(i, :) = ...
                squared_errors(i, :) + errors.^2;

            coefficient_errors = ...
                100*abs(E./M_deviation);

            coefficient_squared_errors(:, :, i) = ...
                coefficient_squared_errors(:, :, i) ...
                + coefficient_errors.^2;

        end

    end

    %% MONTE CARLO RMS RESULTS

    rms_data(f, :, :) = reshape( ...
        sqrt(squared_errors/num_trials), ...
        1, num_tests, 11);

    coefficient_rms(:, :, :, f) = ...
        sqrt(coefficient_squared_errors/num_trials);

    ols_rms_data(f,:,:) = reshape( ...
        sqrt(ols_squared_errors/num_trials), 1, num_tests, 4);

end

%% =========================================================
%  THEORETICAL RMS ERRORS
% ==========================================================

bias_theoretical = ...
    norm(Da)./(2*sqrt(test_times));

scale_theoretical = ...
    norm(Da)./(2*g*sqrt(test_times));

cross_theoretical = ...
    sqrt(2)*norm(Da)./(2*g*sqrt(test_times));

matrix_theoretical = ...
    sqrt(3)*norm(Da)./(2*g*sqrt(test_times));

%% RELATIVE PARAMETER ERRORS

bias_theoretical_percentage = ...
    100*bias_theoretical/norm(bias_actual);

scale_theoretical_percentage = ...
    100*scale_theoretical/norm(M_deviation(diagonal));

cross_theoretical_percentage = ...
    100*cross_theoretical/norm(M_actual(off_diagonal));

%% THEORETICAL ACCELERATION IMPACT

bias_impact_theoretical = ...
    100*bias_theoretical/g;

scale_impact_theoretical = ...
    100*scale_theoretical/sqrt(3);

cross_impact_theoretical = ...
    100*cross_theoretical/sqrt(3);

total_impact_theoretical = sqrt( ...
    bias_impact_theoretical.^2 + ...
    scale_impact_theoretical.^2 + ...
    cross_impact_theoretical.^2);

theory = [
    bias_theoretical;
    bias_theoretical_percentage;
    scale_theoretical;
    cross_theoretical;
    matrix_theoretical;
    scale_theoretical_percentage;
    cross_theoretical_percentage;
    bias_impact_theoretical;
    scale_impact_theoretical;
    cross_impact_theoretical;
    total_impact_theoretical
];

% OLS bias estimates use six orientation measurements instead of two.
% White-noise theory; neglects quantisation and endpoint weighting.
ols_bias_theoretical = bias_theoretical/sqrt(3);
ols_bias_theoretical_percentage = bias_theoretical_percentage/sqrt(3);
ols_bias_impact_theoretical = bias_impact_theoretical/sqrt(3);
ols_total_impact_theoretical = sqrt( ...
    ols_bias_impact_theoretical.^2 + ...
    scale_impact_theoretical.^2 + ...
    cross_impact_theoretical.^2);
ols_improvement_theoretical = 100*(1-1/sqrt(3));

%% =========================================================
%  FIGURE 1: COMBINED CALIBRATION SUMMARY
% ==========================================================

f = find(frequencies == detail_frequency, 1);

D = squeeze(rms_data(f, :, :))';

C = coefficient_rms(:, :, :, f);

frequency_title = sprintf(' | %d Hz', detail_frequency);

figure(1);

set(gcf, 'Name', ...
    ['Calibration Summary' frequency_title]);

tiledlayout(4, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% Absolute bias error
nexttile;

plot_pair(test_times, D(1,:), theory(1,:), ...
    'Bias error (m/s^2)', ...
    'Absolute Bias Error');

% Percentage bias error
nexttile;

plot_pair(test_times, D(2,:), theory(2,:), ...
    'Bias error (%)', ...
    'Percentage Bias Error');

% Scale factor error
nexttile;

plot_pair(test_times, D(6,:), theory(6,:), ...
    'Scale factor error (%)', ...
    'Scale Factor Error');

% Cross-axis error
nexttile;

plot_pair(test_times, D(7,:), theory(7,:), ...
    'Cross-axis error (%)', ...
    'Cross-Axis Sensitivity Error');

% Combined matrix error
nexttile;

plot_pair(test_times, D(5,:), theory(5,:), ...
    'Frobenius norm', ...
    'Combined Sensitivity Matrix Error');

% Simulated parameter errors
nexttile;

plot_group(test_times, D([2,6,7],:), ...
    'Relative RMS error (%)', ...
    'Simulated Parameter Errors');

% Theoretical parameter errors
nexttile;

plot_group(test_times, theory([2,6,7],:), ...
    'Relative RMS error (%)', ...
    'Theoretical Parameter Errors');

% Combined acceleration impact
nexttile;

hold on;

plot(test_times, D(11,:), ...
    'b', 'LineWidth', 1.2);

plot(test_times, theory(11,:), ...
    'r--', 'LineWidth', 2);

xlabel('Calibration duration per face (s)');
ylabel('Residual error (% of 1g)');
title('Combined Acceleration Error');

legend('Simulated RMS', 'Theoretical RMS');

grid on;
hold off;

sgtitle(['Accelerometer Calibration Summary' ...
    frequency_title]);

%% =========================================================
%  FIGURE 2: INDIVIDUAL MATRIX COEFFICIENT ERRORS
% ==========================================================

figure(2);

set(gcf, 'Name', ...
    ['Matrix Coefficient Errors' frequency_title]);

tiledlayout(3, 3, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

coefficient_names = {
    'S_x',    'C_{xy}', 'C_{xz}';
    'C_{yx}', 'S_y',    'C_{yz}';
    'C_{zx}', 'C_{zy}', 'S_z'
};

for r = 1:3

    for c = 1:3

        nexttile;

        coefficient_theoretical = ...
            Da(r)./(2*g*sqrt(test_times));

        coefficient_theoretical_percentage = ...
            100*coefficient_theoretical ...
            /abs(M_deviation(r,c));

        plot_pair(test_times, ...
            squeeze(C(r,c,:)), ...
            coefficient_theoretical_percentage, ...
            'RMS error (%)', ...
            coefficient_names{r,c});

    end

end

sgtitle(['Individual Sensitivity Matrix Errors' ...
    frequency_title]);

%% =========================================================
%  FIGURE 3: ACCELERATION ERROR CONTRIBUTIONS
% ==========================================================

figure(3);

set(gcf, 'Name', ...
    ['Acceleration Error Contributions' frequency_title]);

tiledlayout(2, 1, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile;

plot_group(test_times, D([8,9,10,11],:), ...
    'Residual RMS error (% of 1g)', ...
    'Simulated Impact on Final Acceleration');

nexttile;

plot_group(test_times, theory([8,9,10,11],:), ...
    'Theoretical RMS error (% of 1g)', ...
    'Theoretical Impact on Final Acceleration');

sgtitle(['Calibration Error Contributions' frequency_title]);

%% =========================================================
%  SAMPLING FREQUENCY COMPARISON SETTINGS
% ==========================================================

colours = lines(num_freq);

frequency_names = compose('%d Hz', frequencies);

legend_names = [frequency_names, "Theoretical RMS"];

%% =========================================================
%  FIGURE 4: FREQUENCY VS PARAMETER ESTIMATION ERROR
% ==========================================================

figure(4);

set(gcf, 'Name', 'Frequency - Parameter Errors');

tiledlayout(3, 1, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

metrics = [2, 6, 7];

titles = {
    'Bias Estimation Error';
    'Scale Factor Estimation Error';
    'Cross-Axis Sensitivity Estimation Error'
};

for p = 1:3

    nexttile;

    plot_frequency_comparison( ...
        test_times, ...
        rms_data(:,:,metrics(p)), ...
        theory(metrics(p),:), ...
        colours, ...
        legend_names, ...
        'Relative RMS error (%)', ...
        titles{p});

end

sgtitle('Effect of Sampling Frequency on Calibration');

%% =========================================================
%  FIGURE 5: FREQUENCY VS ACCELERATION ERROR CONTRIBUTIONS
% ==========================================================

figure(5);

set(gcf, 'Name', 'Frequency - Acceleration Error');

tiledlayout(2, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

metrics = [8, 9, 10, 11];

titles = {
    'Bias Contribution';
    'Scale Factor Contribution';
    'Cross-Axis Sensitivity Contribution';
    'Combined Residual Acceleration Error'
};

for p = 1:4

    nexttile;

    plot_frequency_comparison( ...
        test_times, ...
        rms_data(:,:,metrics(p)), ...
        theory(metrics(p),:), ...
        colours, ...
        legend_names, ...
        'RMS error (% of 1g)', ...
        titles{p});

end

sgtitle('Effect of Sampling Frequency on Acceleration Error');

%% =========================================================
%  FIGURE 6: COMBINED ERROR ACROSS FREQUENCIES
% ==========================================================

figure(6);

set(gcf, 'Name', 'Frequency - Combined Error');

plot_frequency_comparison( ...
    test_times, ...
    rms_data(:,:,11), ...
    theory(11,:), ...
    colours, ...
    legend_names, ...
    'Residual RMS acceleration error (% of 1g)', ...
    'Combined Calibration Error vs Sampling Frequency');

%% =========================================================
%  FIGURE 7: ERROR VS FREQUENCY AT FIXED DURATIONS
% ==========================================================

figure(7);

set(gcf, 'Name', 'Frequency - Fixed Durations');

hold on;

selected_times = [0.1, 1, 5, 10, 20];

for k = 1:length(selected_times)

    [~, idx] = min(abs(test_times - selected_times(k)));

    semilogx(frequencies, ...
        rms_data(:,idx,11), ...
        '-o', 'LineWidth', 1.5);

end

xlabel('Sampling frequency (Hz)');
ylabel('Residual acceleration RMS error (% of 1g)');
title('Effect of Sampling Frequency at Fixed Calibration Durations');

legend(compose('%g s', selected_times), ...
    'Location', 'northeast');

set(gca, 'XScale', 'log');

xticks(frequencies);

grid on;
hold off;

%% =========================================================
%  UNCALIBRATED ACCELERATION ERRORS
% ==========================================================

E_total = M_actual - eye(3);

E_scale_actual = diag(diag(E_total));

E_cross_actual = E_total - E_scale_actual;

bias_uncalibrated = ...
    100*norm(bias_actual)/g;

scale_uncalibrated = ...
    100*norm(E_scale_actual, 'fro')/sqrt(3);

cross_uncalibrated = ...
    100*norm(E_cross_actual, 'fro')/sqrt(3);

total_uncalibrated = sqrt( ...
    bias_uncalibrated^2 + ...
    scale_uncalibrated^2 + ...
    cross_uncalibrated^2);

fprintf('\nUNCALIBRATED ACCELERATION ERRORS\n');

fprintf('Bias: %.6f %% of 1g\n', ...
    bias_uncalibrated);

fprintf('Scale factor: %.6f %% of 1g\n', ...
    scale_uncalibrated);

fprintf('Cross-axis: %.6f %% of 1g\n', ...
    cross_uncalibrated);

fprintf('Combined: %.6f %% of 1g\n', ...
    total_uncalibrated);

%% =========================================================
%  NUMERICAL FREQUENCY COMPARISON
% ==========================================================

report_time = 10;

[~, report_idx] = min(abs(test_times - report_time));

combined_error = rms_data(:,report_idx,11);

results_table = table( ...
    frequencies(:), ...
    rms_data(:,report_idx,8), ...
    rms_data(:,report_idx,9), ...
    rms_data(:,report_idx,10), ...
    combined_error, ...
    combined_error*10, ...
    total_uncalibrated./combined_error, ...
    'VariableNames', {
        'Frequency_Hz', ...
        'Bias_Error_Percent_g', ...
        'Scale_Error_Percent_g', ...
        'Cross_Error_Percent_g', ...
        'Combined_Error_Percent_g', ...
        'Combined_Error_mg', ...
        'Improvement_Factor'
    });

fprintf('\nCALIBRATION PERFORMANCE AT %.1f S PER FACE\n', ...
    test_times(report_idx));

disp(results_table);

%% =========================================================
%  STATIONARY POSITION ESTIMATION SIMULATION
% ==========================================================

% Select the previously estimated calibration coefficients
f_pos = find(frequencies == position_frequency, 1);

[~, i_pos] = min(abs( ...
    test_times - position_calibration_time));

% Retrieve one actual calibration estimate
bias_est_pos = ...
    bias_trials(i_pos,:,position_trial,f_pos);

M_est_pos = ...
    M_trials(:,:,i_pos,position_trial,f_pos);

K_pos = M_est_pos\eye(3);

calibration_matrix_pos = ...
    calibration_matrices(:,:,i_pos,position_trial,f_pos);

%% POSITION SIMULATION PARAMETERS

fs_pos = position_frequency;

dt_pos = 1/fs_pos;

t_pos = (0:round(position_test_time*fs_pos))'*dt_pos;

N_pos = length(t_pos);

% Gravity compensation vector
% Assume stationary CubeSat, with positive Z pointing upwards
gravity = [0, 0, g];

% True specific force measured by an ideal accelerometer
accel_true_pos = repmat(gravity, N_pos, 1);

% Actual true inertial position and velocity
position_true = zeros(N_pos, 3);
velocity_true = zeros(N_pos, 3);

% Generate fresh sensor measurements
rng(2);

accel_raw = ...
    Accel_Function(accel_true_pos', dt_pos)';

%% CASE 1: UNCALIBRATED ACCELEROMETER

% Remove gravitational specific force only
accel_raw_inertial = accel_raw - gravity;

% Integrate to obtain velocity
velocity_raw = ...
    cumtrapz(accel_raw_inertial, 1)*dt_pos;

% Integrate velocity to obtain position
position_raw = ...
    cumtrapz(velocity_raw, 1)*dt_pos;

%% CASE 2: BIAS CORRECTION ONLY

% Remove estimated bias
accel_bias_corrected = ...
    accel_raw - bias_est_pos;

% Remove gravity
accel_bias_inertial = ...
    accel_bias_corrected - gravity;

% Integrate to obtain velocity and position
velocity_bias = ...
    cumtrapz(accel_bias_inertial, 1)*dt_pos;

position_bias = ...
    cumtrapz(velocity_bias, 1)*dt_pos;

%% CASE 3: FULL ACCELEROMETER CALIBRATION

% Apply bias, scale factor and cross-axis correction
accel_full_corrected = ...
    (K_pos*(accel_raw - bias_est_pos)')';

% Remove gravity AFTER calibration
accel_full_inertial = ...
    accel_full_corrected - gravity;

% Integrate to obtain velocity and position
velocity_full = ...
    cumtrapz(accel_full_inertial, 1)*dt_pos;

position_full = ...
    cumtrapz(velocity_full, 1)*dt_pos;

%% CALCULATE POSITION ERROR MAGNITUDES

position_error_raw = ...
    vecnorm(position_raw - position_true, 2, 2);

position_error_bias = ...
    vecnorm(position_bias - position_true, 2, 2);

position_error_full = ...
    vecnorm(position_full - position_true, 2, 2);

%% CALCULATE VELOCITY ERROR MAGNITUDES

velocity_error_raw = ...
    vecnorm(velocity_raw - velocity_true, 2, 2);

velocity_error_bias = ...
    vecnorm(velocity_bias - velocity_true, 2, 2);

velocity_error_full = ...
    vecnorm(velocity_full - velocity_true, 2, 2);

%% =========================================================
%  FIGURE 8: PREDICTED POSITION OF STATIONARY CUBESAT
% ==========================================================

figure(8);

set(gcf, 'Name', ...
    sprintf('Stationary Position Estimation | %d Hz', fs_pos));

tiledlayout(2, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

%% TOTAL POSITION ERROR

nexttile;

hold on;

plot(t_pos, position_error_raw, ...
    'r', 'LineWidth', 1.5);

plot(t_pos, position_error_bias, ...
    'b', 'LineWidth', 1.5);

plot(t_pos, position_error_full, ...
    'g', 'LineWidth', 1.5);

plot(t_pos, zeros(size(t_pos)), ...
    'k--', 'LineWidth', 1.2);

xlabel('Operating time (s)');
ylabel('Position error magnitude (m)');
title('Stationary Position Estimation Error');

legend('Uncalibrated', ...
       'Bias corrected', ...
       'Fully calibrated', ...
       'True position', ...
       'Location', 'northwest');

grid on;
hold off;

%% FULLY CALIBRATED POSITION ERROR (ZOOMED)

nexttile;

hold on;

plot(t_pos, position_error_full, ...
    'g', 'LineWidth', 1.5);

plot(t_pos, zeros(size(t_pos)), ...
    'k--', 'LineWidth', 1.2);

xlabel('Operating time (s)');
ylabel('Position error magnitude (m)');
title('Fully Calibrated Position Error');

legend('Fully calibrated', 'True position');

grid on;
hold off;

%% VELOCITY ERROR

nexttile;

hold on;

plot(t_pos, velocity_error_raw, ...
    'r', 'LineWidth', 1.5);

plot(t_pos, velocity_error_bias, ...
    'b', 'LineWidth', 1.5);

plot(t_pos, velocity_error_full, ...
    'g', 'LineWidth', 1.5);

xlabel('Operating time (s)');
ylabel('Velocity error magnitude (m/s)');
title('Stationary Velocity Estimation Error');

legend('Uncalibrated', ...
       'Bias corrected', ...
       'Fully calibrated', ...
       'Location', 'northwest');

grid on;
hold off;

%% INDIVIDUAL CALIBRATED POSITION COMPONENTS

nexttile;

plot(t_pos, position_full, 'LineWidth', 1.5);

xlabel('Operating time (s)');
ylabel('Position error (m)');
title('Fully Calibrated XYZ Position');

legend('X', 'Y', 'Z');

grid on;

sgtitle(sprintf( ...
    'Stationary CubeSat INS | %d Hz | %.1f s Calibration per Face', ...
    fs_pos, test_times(i_pos)));

%% =========================================================
%  DISPLAY POSITION SIMULATION RESULTS
% ==========================================================

fprintf('\n============================================\n');
fprintf('STATIONARY POSITION ESTIMATION\n');
fprintf('============================================\n');

fprintf('Sampling frequency: %d Hz\n', fs_pos);

fprintf('Calibration duration: %.2f s per face\n', ...
    test_times(i_pos));

fprintf('Operating duration: %.2f s\n', ...
    position_test_time);

fprintf('\nEstimated bias (m/s^2):\n');
disp(bias_est_pos);

fprintf('Estimated sensitivity matrix:\n');
disp(M_est_pos);

fprintf('Complete calibration matrix:\n');
disp(calibration_matrix_pos);

fprintf('\nFINAL POSITION ERRORS\n');

fprintf('Uncalibrated: %.6f m\n', ...
    position_error_raw(end));

fprintf('Bias corrected: %.6f m\n', ...
    position_error_bias(end));

fprintf('Fully calibrated: %.6f m\n', ...
    position_error_full(end));

fprintf('\nFINAL VELOCITY ERRORS\n');

fprintf('Uncalibrated: %.6f m/s\n', ...
    velocity_error_raw(end));

fprintf('Bias corrected: %.6f m/s\n', ...
    velocity_error_bias(end));

fprintf('Fully calibrated: %.6f m/s\n', ...
    velocity_error_full(end));

fprintf('\nPOSITION ERROR REDUCTION\n');

fprintf('Bias correction improvement: %.2fx\n', ...
    position_error_raw(end)/position_error_bias(end));

fprintf('Full calibration improvement: %.2fx\n', ...
    position_error_raw(end)/position_error_full(end));

%% =========================================================
%  FIGURE 9: ORIGINAL VS OLS BIAS ESTIMATION
% ==========================================================

% Same frequency as the detailed figures (100 Hz by default).
f_ols = find(frequencies == detail_frequency, 1);
selected_trial = 1;  % Change to any integer from 1 to num_trials
assert(selected_trial >= 1 && selected_trial <= num_trials && ...
    selected_trial == round(selected_trial), 'Invalid selected_trial');

% RMS errors across all Monte Carlo trials.
original_bias_rms = rms_data(f_ols,:,2);
ols_bias_rms = ols_rms_data(f_ols,:,2);
original_bias_impact = rms_data(f_ols,:,8);
ols_bias_impact = ols_rms_data(f_ols,:,3);
original_total_impact = rms_data(f_ols,:,11);
ols_total_impact = ols_rms_data(f_ols,:,4);

% RMS improvement, not the mean of individual percentage improvements.
ols_improvement = 100*(1 - ols_bias_rms./original_bias_rms);

%% INDIVIDUAL TRIAL ERRORS

original_trial_errors = zeros(num_tests, num_trials);
ols_trial_errors = zeros(num_tests, num_trials);

for trial = 1:num_trials
    for i = 1:num_tests
        original_bias_est = bias_trials(i,:,trial,f_ols);
        ols_bias_est = bias_ols_trials(i,:,trial,f_ols);

        original_trial_errors(i,trial) = ...
            100*norm(bias_actual-original_bias_est)/norm(bias_actual);
        ols_trial_errors(i,trial) = ...
            100*norm(bias_actual-ols_bias_est)/norm(bias_actual);
    end
end

% Improvement relative to the original error for each paired trial.
% A negative value indicates that OLS performed worse.
% If the original error is zero, relative improvement is undefined.
denominator = original_trial_errors;
denominator(denominator == 0) = NaN;
trial_improvement = 100*(1 - ols_trial_errors./denominator);

% Empirical percentages of trials with a better or worse OLS estimate.
ols_worse_percentage = 100*mean( ...
    ols_trial_errors > original_trial_errors, 2);
ols_better_percentage = 100*mean( ...
    ols_trial_errors < original_trial_errors, 2);
ols_equal_percentage = 100*mean( ...
    ols_trial_errors == original_trial_errors, 2);

%% CREATE FIGURE 9

figure(9);
clf;
set(gcf, 'Name', sprintf( ...
    'Original vs OLS Bias Estimation | %d Hz', detail_frequency));
set(gcf, 'Units', 'pixels', 'Position', [100 60 1250 1000]);
tiledlayout(4,2, 'TileSpacing','compact', 'Padding','compact');

% 1. Relative RMS bias estimation error
nexttile;
plot_ols_comparison(test_times, original_bias_rms, ols_bias_rms, ...
    bias_theoretical_percentage, ols_bias_theoretical_percentage, ...
    'Relative bias RMS error (%)', 'RMS Bias Estimation Accuracy');

% 2. Individual trial: relative bias error for both methods
nexttile;
plot(test_times, original_trial_errors(:,selected_trial), ...
    'b', 'LineWidth',1.2);
hold on;
plot(test_times, ols_trial_errors(:,selected_trial), ...
    'r', 'LineWidth',1.2);
xlabel('Calibration duration per face (s)');
ylabel('Relative bias error (%)');
title(sprintf('Individual Bias Errors - Trial %d', selected_trial));
legend('Original', 'OLS', 'Location','best');
xlim([0,max(test_times)]);
grid on;
hold off;

% 3. Bias contribution to acceleration error
nexttile;
plot_ols_comparison(test_times, original_bias_impact, ols_bias_impact, ...
    bias_impact_theoretical, ols_bias_impact_theoretical, ...
    'Residual RMS error (% of 1g)', 'Bias Impact on Acceleration');

% 4. Combined acceleration error
nexttile;
plot_ols_comparison(test_times, original_total_impact, ols_total_impact, ...
    total_impact_theoretical, ols_total_impact_theoretical, ...
    'Residual RMS error (% of 1g)', 'Combined Acceleration Error');

% 5. Statistical RMS improvement across all trials
nexttile;
plot(test_times, ols_improvement, 'b', 'LineWidth',1.5);
hold on;
yline(ols_improvement_theoretical, 'k--', 'LineWidth',1.5);
yline(0, 'k:', 'HandleVisibility','off');
xlabel('Calibration duration per face (s)');
ylabel('RMS improvement (%)');
title('Statistical Improvement Across All Trials');
legend('Simulated RMS improvement', 'Theoretical RMS improvement', ...
    'Location','best');
xlim([0,max(test_times)]);
grid on;
hold off;

% 6. Percentage improvement for the selected individual trial.
% Do not clip negative values; very small original errors can cause
% large negative percentage improvements.
nexttile;
plot(test_times, trial_improvement(:,selected_trial), ...
    'b', 'LineWidth',1.2);
hold on;
yline(0, 'k-', 'LineWidth',1.2);
yline(ols_improvement_theoretical, 'r--', 'LineWidth',1.5);
xlabel('Calibration duration per face (s)');
ylabel('Individual improvement (%)');
title(sprintf('Individual Improvement - Trial %d', selected_trial));
legend('Individual improvement', 'No improvement', ...
    'Theoretical RMS improvement', 'Location','best');
xlim([0,max(test_times)]);
grid on;
hold off;

% 7. Empirical frequency of OLS performing better or worse
nexttile([1 2]);
plot(test_times, ols_better_percentage, 'g', 'LineWidth',1.5);
hold on;
plot(test_times, ols_worse_percentage, 'r', 'LineWidth',1.5);
plot(test_times, ols_equal_percentage, 'b:', 'LineWidth',1.2);
yline(50, 'k--', 'LineWidth',1.2);
xlabel('Calibration duration per face (s)');
ylabel('Percentage of trials (%)');
title('Frequency of OLS Performing Better or Worse');
legend('OLS better', 'OLS worse', 'Equal error', '50% reference', ...
    'Location','best');
xlim([0,max(test_times)]);
ylim([0 100]);
grid on;
hold off;

sgtitle(sprintf('Original vs OLS Calibration | %d Hz | %d Trials', ...
    detail_frequency, num_trials));

%% DISPLAY INDIVIDUAL TRIAL RESULTS AT REPORT TIME

fprintf('\nINDIVIDUAL BIAS CALIBRATION COMPARISON\n');
fprintf('Frequency: %d Hz\n', detail_frequency);
fprintf('Calibration duration: %.2f s per face\n', test_times(report_idx));
fprintf('Selected trial: %d\n', selected_trial);
fprintf('From: %.6f%% Bias Error\n', ...
    original_trial_errors(report_idx,selected_trial));
fprintf('To: %.6f%% Bias Error\n', ...
    ols_trial_errors(report_idx,selected_trial));
fprintf('Individual improvement: %.4f%%\n', ...
    trial_improvement(report_idx,selected_trial));

fprintf('\nSTATISTICAL PERFORMANCE\n');
fprintf('RMS improvement: %.4f%%\n', ols_improvement(report_idx));
fprintf('OLS performed better in %.2f%% of trials\n', ...
    ols_better_percentage(report_idx));
fprintf('OLS performed worse in %.2f%% of trials\n', ...
    ols_worse_percentage(report_idx));
fprintf('Equal error in %.2f%% of trials\n', ...
    ols_equal_percentage(report_idx));

%% NUMERICAL OLS COMPARISON AT REPORT TIME (ALL FREQUENCIES)

original_report = rms_data(:,report_idx,2);
ols_report = ols_rms_data(:,report_idx,2);

ols_results_table = table(frequencies(:), original_report, ols_report, ...
    100*(1-ols_report./original_report), ...
    rms_data(:,report_idx,11), ols_rms_data(:,report_idx,4), ...
    'VariableNames', {'Frequency_Hz', 'Original_Bias_RMS_Percent', ...
    'OLS_Bias_RMS_Percent', 'Bias_RMS_Reduction_Percent', ...
    'Original_Total_RMS_Percent_g', 'OLS_Total_RMS_Percent_g'});

fprintf('\nOLS COMPARISON AT %.1f S PER FACE (%d TRIALS)\n', ...
    test_times(report_idx), num_trials);
fprintf('Theoretical bias RMS reduction: %.4f%%\n', ...
    ols_improvement_theoretical);
disp(ols_results_table);

%% EXPORT ALL FIGURES TO SINGLE PDF

filename = 'Accelerometer_Calibration_Results.pdf';

% Find all open figures
figs = findall(groot, 'Type', 'figure');

% Sort figures into numerical order
[~, idx] = sort([figs.Number]);
figs = figs(idx);

% Delete previous PDF to prevent duplicate pages
if isfile(filename)
    delete(filename);
end

% Export each figure to the same PDF
for i = 1:length(figs)

    exportgraphics(figs(i), filename, ...
        'Append', i > 1, ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'white');

end

fprintf('All %d figures exported to %s\n', ...
    length(figs), filename);

%% =========================================================
%  LOCAL PLOTTING FUNCTIONS
% ==========================================================

function plot_pair(t, simulated, theoretical, y_label, plot_title)

    plot(t, simulated, 'b', 'LineWidth', 1.2);

    hold on;

    plot(t, theoretical, 'r--', 'LineWidth', 2);

    xlabel('Calibration duration per face (s)');
    ylabel(y_label);
    title(plot_title);

    legend('Simulated RMS', 'Theoretical RMS', ...
        'Location', 'northeast');

    xlim([0, max(t)]);

    grid on;
    hold off;

end

function plot_group(t, data, y_label, plot_title)

    hold on;

    plot(t, data(1,:), 'b', 'LineWidth', 1.2);

    plot(t, data(2,:), 'r', 'LineWidth', 1.2);

    plot(t, data(3,:), 'g', 'LineWidth', 1.2);

    if size(data,1) == 4

        plot(t, data(4,:), 'k--', 'LineWidth', 1.8);

        legend('Bias', ...
            'Scale factor', ...
            'Cross-axis sensitivity', ...
            'Combined error', ...
            'Location', 'northeast');

    else

        legend('Bias', ...
            'Scale factor', ...
            'Cross-axis sensitivity', ...
            'Location', 'northeast');

    end

    xlabel('Calibration duration per face (s)');
    ylabel(y_label);
    title(plot_title);

    xlim([0, max(t)]);

    grid on;
    hold off;

end

function plot_frequency_comparison( ...
    t, data, theoretical, colours, ...
    legend_names, y_label, plot_title)

    hold on;

    for f = 1:size(data,1)

        plot(t, data(f,:), ...
            'Color', colours(f,:), ...
            'LineWidth', 1.2);

    end

    plot(t, theoretical, ...
        'k--', 'LineWidth', 2);

    xlabel('Calibration duration per face (s)');
    ylabel(y_label);
    title(plot_title);

    legend(legend_names, 'Location', 'northeast');

    xlim([0, max(t)]);

    grid on;
    hold off;

end


function plot_ols_comparison(t, original, ols, original_theory, ...
    ols_theory, y_label, plot_title)

    plot(t, original, 'b-', 'LineWidth', 1.3);
    hold on;
    plot(t, ols, 'r-', 'LineWidth', 1.3);
    plot(t, original_theory, 'b--', 'LineWidth', 1.5);
    plot(t, ols_theory, 'r--', 'LineWidth', 1.5);

    xlabel('Calibration duration per face (s)');
    ylabel(y_label);
    title(plot_title);
    legend('Original RMS', 'OLS RMS', ...
        'Original theory', 'OLS theory', 'Location','best');
    xlim([0,max(t)]);
    grid on;
    hold off;

end
