clear;
close all;
rng(1);

%0 Percent AI Generated, Beside plotting the data.

test_times = 30;
test_omegas = 5:5:100; % deg/s
test_frequency = [50,100,250,500,1000]; %100hz

M_ideal = [
    1.005,  0.0125, 0.0125;
    0.0125, 1.005,  0.0125;
    0.0125, 0.0125, 1.005
    ];
bias_ideal = [0.5; 0.5; 0.5];
K_ideal = inv(M_ideal);
ideal_calibration_matrix = [K_ideal, -K_ideal*bias_ideal];

%calculates for every 0.1 seconds of test time
predicted_calibration_matrix = zeros(3, 4, test_times*10, length(test_omegas), length(test_frequency));

for frequency = 1:length(test_frequency)
    dt = 1/test_frequency(frequency);
    for omega = 1:length(test_omegas)
        H = [
            0,0,0,1;
            test_omegas(omega),0,0,1;
            0,test_omegas(omega),0,1;
            0,0,test_omegas(omega),1]; %known test conditions, including static to help get bias readings
        z = zeros(4,3,(test_times*test_frequency(frequency)));
        for i = 1:test_times*test_frequency(frequency)
            z(:,:,i) = [
                Gyro_Function(H(1,1:3).', dt).';
                Gyro_Function(H(2,1:3).', dt).';
                Gyro_Function(H(3,1:3).', dt).';
                Gyro_Function(H(4,1:3).', dt).'
                ];
        end
        %Predicated calibration matrix, at 10hz - or every 0.1 seconds for
        %each frequency / omega
        z_mean = zeros (4,3);
        for i = 1:test_times*10
           for n = 1:test_frequency(frequency)/10 %Essentially this does readings between each calculated calibration matrix recording
               N = (i-1)*test_frequency(frequency)/10+n;
               z_mean = z_mean + (z(:,:,N)-z_mean)/N;
           end
           x_hat = (H\z_mean).';
           M = x_hat(:,1:3);
           bias = x_hat(:,4);
           K = inv(M);
           calibration_matrix = [K, -K*bias];
           predicted_calibration_matrix(:,:,i,omega,frequency) = calibration_matrix;
        end
    end
end

%% =========================================================
% AI-GENERATED DATA ANALYSIS AND PLOTTING
% ==========================================================

times = 0.1:0.1:test_times;

num_times = length(times);
num_omegas = length(test_omegas);
num_freq = length(test_frequency);

% Select frequencies and angular velocities for detailed plots
selected_frequency = 100;
selected_omega = 30;

[~, f_idx] = min(abs(test_frequency-selected_frequency));
[~, w_idx] = min(abs(test_omegas-selected_omega));

%% INITIALISE ERROR ARRAYS

bias_error = zeros(num_times,num_omegas,num_freq);
scale_error = zeros(num_times,num_omegas,num_freq);
cross_error = zeros(num_times,num_omegas,num_freq);

bias_error_percentage = zeros(num_times,num_omegas,num_freq);
scale_error_percentage = zeros(num_times,num_omegas,num_freq);
cross_error_percentage = zeros(num_times,num_omegas,num_freq);

matrix_error = zeros(num_times,num_omegas,num_freq);

bias_impact = zeros(num_times,num_omegas,num_freq);
scale_impact = zeros(num_times,num_omegas,num_freq);
cross_impact = zeros(num_times,num_omegas,num_freq);
total_impact = zeros(num_times,num_omegas,num_freq);

coefficient_error = zeros(3,4,num_times,num_omegas,num_freq);

diagonal = logical(eye(3));
off_diagonal = ~diagonal;

%% CALCULATE CALIBRATION ERRORS

for f = 1:num_freq
    for w = 1:num_omegas
        for t = 1:num_times

            % Estimated correction matrix
            C = predicted_calibration_matrix(:,:,t,w,f);

            K_est = C(:,1:3);

            % Recover estimated measurement error parameters
            M_est = K_est\eye(3);
            bias_est = -(K_est\C(:,4));

            % Parameter estimation errors
            E = M_est-M_ideal;
            E_bias = bias_est-bias_ideal;

            % Absolute errors
            bias_error(t,w,f) = norm(E_bias);

            scale_error(t,w,f) = norm(E(diagonal));

            cross_error(t,w,f) = norm(E(off_diagonal));

            matrix_error(t,w,f) = norm(E,'fro');

            % Relative errors
            bias_error_percentage(t,w,f) = ...
                100*norm(E_bias)/norm(bias_ideal);

            scale_error_percentage(t,w,f) = ...
                100*norm(E(diagonal)) ...
                /norm(M_ideal(diagonal)-1);

            cross_error_percentage(t,w,f) = ...
                100*norm(E(off_diagonal)) ...
                /norm(M_ideal(off_diagonal));

            % Individual correction matrix coefficient errors
            coefficient_error(:,:,t,w,f) = ...
                abs(C-ideal_calibration_matrix);

            %% IMPACT ON CORRECTED ANGULAR VELOCITY

            % Fixed validation rate for fair comparison
            % Independent of calibration angular velocity
            validation_omega = 30;

            E_scale = diag(diag(E));
            E_cross = E-E_scale;

            % Residual angular velocity error (deg/s)
            bias_impact(t,w,f) = norm(K_est*E_bias);

            scale_impact(t,w,f) = ...
                validation_omega*norm(K_est*E_scale,'fro')/sqrt(3);

            cross_impact(t,w,f) = ...
                validation_omega*norm(K_est*E_cross,'fro')/sqrt(3);

            % Combined RMS error across six +/- rotation tests
            total_impact(t,w,f) = sqrt( ...
                norm(K_est*E_bias)^2 + ...
                validation_omega^2*norm(K_est*E,'fro')^2/3);

        end
    end
end

%% =========================================================
% FIGURE 1: CALIBRATION ERROR SUMMARY
% ==========================================================

figure(1);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

nexttile;
plot(times,bias_error(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Bias error (deg/s)');
title('Absolute Bias Error');
grid on;

nexttile;
plot(times,bias_error_percentage(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Error (%)');
title('Relative Bias Error');
grid on;

nexttile;
plot(times,scale_error_percentage(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Error (%)');
title('Scale Factor Estimation Error');
grid on;

nexttile;
plot(times,cross_error_percentage(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Error (%)');
title('Cross-Axis Estimation Error');
grid on;

nexttile;
plot(times,matrix_error(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Frobenius norm');
title('Sensitivity Matrix Error');
grid on;

nexttile;
plot(times,total_impact(:,w_idx,f_idx),'LineWidth',1.2);
xlabel('Calibration time (s)');
ylabel('Angular velocity error (deg/s)');
title('Combined Residual Error');
grid on;

sgtitle(sprintf( ...
    'Gyroscope Calibration Summary | %d Hz | %g deg/s', ...
    test_frequency(f_idx),test_omegas(w_idx)));

%% =========================================================
% FIGURE 2: INDIVIDUAL CORRECTION MATRIX COEFFICIENT ERRORS
% ==========================================================

figure(2);
tiledlayout(3,4,'TileSpacing','compact','Padding','compact');

for r = 1:3
    for c = 1:4

        nexttile;

        plot(times, ...
            squeeze(coefficient_error(r,c,:,w_idx,f_idx)), ...
            'LineWidth',1.2);

        xlabel('Calibration time (s)');

        if c == 4
            ylabel('Error (deg/s)');
        else
            ylabel('Coefficient error');
        end

        title(sprintf('C_{%d%d}',r,c));
        grid on;

    end
end

sgtitle(sprintf( ...
    'Individual Correction Matrix Errors | %d Hz | %g deg/s', ...
    test_frequency(f_idx),test_omegas(w_idx)));

%% =========================================================
% FIGURE 3: EFFECT OF CALIBRATION ANGULAR VELOCITY
% ==========================================================

figure(3);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

plot_data = {
    bias_error_percentage;
    scale_error_percentage;
    cross_error_percentage;
    total_impact
};

plot_titles = {
    'Bias Estimation Error';
    'Scale Factor Estimation Error';
    'Cross-Axis Estimation Error';
    'Combined Angular Velocity Error'
};

% Selected calibration rates for clear comparison
selected_omegas = [5,10,20,30,50,100];

colours = lines(length(selected_omegas));

for p = 1:4

    nexttile;
    hold on;

    for w = 1:length(selected_omegas)

        [~,idx] = min(abs(test_omegas-selected_omegas(w)));

        plot(times,plot_data{p}(:,idx,f_idx), ...
            'Color',colours(w,:), ...
            'LineWidth',1.2);

    end

    xlabel('Calibration time (s)');

    if p == 4
        ylabel('Residual error (deg/s)');
    else
        ylabel('Relative error (%)');
    end

    title(plot_titles{p});

    legend(compose('%g deg/s',selected_omegas));
    grid on;
    hold off;

end

sgtitle(sprintf( ...
    'Effect of Calibration Angular Velocity | %d Hz', ...
    test_frequency(f_idx)));

%% =========================================================
% FIGURE 4: EFFECT OF SAMPLING FREQUENCY
% ==========================================================

figure(4);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

colours = lines(num_freq);

for p = 1:4

    nexttile;
    hold on;

    for f = 1:num_freq

        plot(times,plot_data{p}(:,w_idx,f), ...
            'Color',colours(f,:), ...
            'LineWidth',1.2);

    end

    xlabel('Calibration time (s)');

    if p == 4
        ylabel('Residual error (deg/s)');
    else
        ylabel('Relative error (%)');
    end

    title(plot_titles{p});

    legend(compose('%d Hz',test_frequency));
    grid on;
    hold off;

end

sgtitle(sprintf( ...
    'Effect of Sampling Frequency | %g deg/s Calibration Rate', ...
    test_omegas(w_idx)));

%% =========================================================
% FIGURE 5: 3D CALIBRATION ERROR SURFACES
% ==========================================================

figure(5);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for p = 1:4

    nexttile;

    surf(test_omegas,times,plot_data{p}(:,:,f_idx), ...
        'EdgeColor','none');

    xlabel('Calibration angular velocity (deg/s)');
    ylabel('Calibration time (s)');

    if p == 4
        zlabel('Residual error (deg/s)');
    else
        zlabel('Relative error (%)');
    end

    title(plot_titles{p});

    colorbar;
    grid on;
    view(135,30);

end

sgtitle(sprintf( ...
    'Gyroscope Calibration Error Surfaces | %d Hz', ...
    test_frequency(f_idx)));

%% =========================================================
% FIGURE 6: SIGNIFICANCE OF EACH CALIBRATION ERROR
% ==========================================================

figure(6);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

nexttile;
hold on;

plot(times,bias_error_percentage(:,w_idx,f_idx), ...
    'b','LineWidth',1.2);

plot(times,scale_error_percentage(:,w_idx,f_idx), ...
    'r','LineWidth',1.2);

plot(times,cross_error_percentage(:,w_idx,f_idx), ...
    'g','LineWidth',1.2);

xlabel('Calibration time (s)');
ylabel('Relative estimation error (%)');
title('Relative Calibration Parameter Errors');

legend('Bias','Scale factor','Cross-axis');
grid on;
hold off;

nexttile;
hold on;

plot(times,bias_impact(:,w_idx,f_idx), ...
    'b','LineWidth',1.2);

plot(times,scale_impact(:,w_idx,f_idx), ...
    'r','LineWidth',1.2);

plot(times,cross_impact(:,w_idx,f_idx), ...
    'g','LineWidth',1.2);

plot(times,total_impact(:,w_idx,f_idx), ...
    'k--','LineWidth',2);

xlabel('Calibration time (s)');
ylabel('Residual angular velocity error (deg/s)');
title(sprintf('Significance at %g deg/s Validation Rate', ...
    validation_omega));

legend('Bias','Scale factor','Cross-axis','Combined');
grid on;
hold off;

sgtitle(sprintf( ...
    'Gyroscope Error Contributions | %d Hz | %g deg/s', ...
    test_frequency(f_idx),test_omegas(w_idx)));

%% =========================================================
% FIGURE 7: THEORETICAL VS SIMULATED ESTIMATION ERROR
% ==========================================================

Dg = 0.0028;

% Four-position calibration with one stationary measurement
bias_theoretical = sqrt(3)*Dg./sqrt(2*times);

scale_theoretical = sqrt(3)*Dg./ ...
    (test_omegas(w_idx)*sqrt(times));

cross_theoretical = sqrt(6)*Dg./ ...
    (test_omegas(w_idx)*sqrt(times));

figure(7);
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

simulated = {
    bias_error(:,w_idx,f_idx);
    scale_error(:,w_idx,f_idx);
    cross_error(:,w_idx,f_idx)
};

theoretical = {
    bias_theoretical;
    scale_theoretical;
    cross_theoretical
};

titles = {
    'Bias Estimation';
    'Scale Factor Estimation';
    'Cross-Axis Sensitivity Estimation'
};

for p = 1:3

    nexttile;
    hold on;

    plot(times,simulated{p},'b','LineWidth',1.2);
    plot(times,theoretical{p},'r--','LineWidth',2);

    xlabel('Calibration time (s)');

    if p == 1
        ylabel('Bias error (deg/s)');
    else
        ylabel('Coefficient error magnitude');
    end

    title(titles{p});
    legend('Simulated error','Theoretical RMS error');

    grid on;
    hold off;

end

sgtitle(sprintf( ...
    'Theoretical Calibration Accuracy | %d Hz | %g deg/s', ...
    test_frequency(f_idx),test_omegas(w_idx)));

%% =========================================================
% FIGURE 8: STATIONARY ANGULAR POSITION DRIFT
% ==========================================================

operating_time = 60;
fs_drift = 1000;
dt_drift = 1/fs_drift;

t_drift = (0:dt_drift:operating_time)';
N_drift = length(t_drift);

calibration_time = 10;
calibration_omega = 30;

[~,t_idx] = min(abs(times-calibration_time));
[~,w_drift] = min(abs(test_omegas-calibration_omega));
[~,f_drift] = min(abs(test_frequency-fs_drift));

C_est = predicted_calibration_matrix(:,:,t_idx,w_drift,f_drift);

% Stationary gyro: true angular velocity = 0
omega_true = zeros(3,N_drift);

% Generate independent validation measurements
omega_raw = Gyro_Function(omega_true,dt_drift);

% Apply complete calibration
omega_corrected = C_est*[omega_raw;ones(1,N_drift)];

% Integrate angular velocity components
angle_raw = cumtrapz(omega_raw,2)*dt_drift;
angle_corrected = cumtrapz(omega_corrected,2)*dt_drift;

angle_error_raw = vecnorm(angle_raw,2,1);
angle_error_corrected = vecnorm(angle_corrected,2,1);

figure(8);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(t_drift,angle_raw','LineWidth',1.2);
xlabel('Operating time (s)');
ylabel('Integrated angle error (deg)');
title('Uncalibrated XYZ Angular Drift');
legend('X','Y','Z');
grid on;

nexttile;
plot(t_drift,angle_corrected','LineWidth',1.2);
xlabel('Operating time (s)');
ylabel('Integrated angle error (deg)');
title('Calibrated XYZ Angular Drift');
legend('X','Y','Z');
grid on;

nexttile;
hold on;
plot(t_drift,angle_error_raw,'r','LineWidth',1.5);
plot(t_drift,angle_error_corrected,'b','LineWidth',1.5);
xlabel('Operating time (s)');
ylabel('Angular drift magnitude (deg)');
title('Raw vs Calibrated Angular Drift');
legend('Uncalibrated','Calibrated');
grid on;
hold off;

nexttile;
plot(t_drift,angle_error_corrected,'b','LineWidth',1.5);
xlabel('Operating time (s)');
ylabel('Angular drift magnitude (deg)');
title('Calibrated Angular Drift - Zoomed');
grid on;

sgtitle(sprintf( ...
    'Stationary Gyroscope Drift | %d Hz | %g s Calibration | %g deg/s', ...
    fs_drift,times(t_idx),test_omegas(w_drift)));

%% DISPLAY DRIFT RESULTS

fprintf('\nGYROSCOPE STATIONARY DRIFT RESULTS\n');

fprintf('Uncalibrated final drift: %.8f degrees\n', ...
    angle_error_raw(end));

fprintf('Calibrated final drift: %.8f degrees\n', ...
    angle_error_corrected(end));

fprintf('Improvement factor: %.4fx\n', ...
    angle_error_raw(end)/angle_error_corrected(end));

fprintf('Percentage reduction: %.6f%%\n', ...
    100*(1-angle_error_corrected(end)/angle_error_raw(end)));

%% =========================================================
% FIGURE 9: ERROR VS CALIBRATION ANGULAR VELOCITY
% ==========================================================

figure(9);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

selected_times = [0.1,1,5,10,20,30];

for p = 1:4

    nexttile;
    hold on;

    for t = 1:length(selected_times)

        [~,idx] = min(abs(times-selected_times(t)));

        plot(test_omegas, ...
            squeeze(plot_data{p}(idx,:,f_idx)), ...
            '-o','LineWidth',1.2,'MarkerSize',3);

    end

    xlabel('Calibration angular velocity (deg/s)');

    if p == 4
        ylabel('Residual error (deg/s)');
    else
        ylabel('Relative estimation error (%)');
    end

    title(plot_titles{p});
    legend(compose('%g s',selected_times));
    grid on;
    hold off;

end

sgtitle(sprintf( ...
    'Effect of Calibration Angular Velocity at Fixed Times | %d Hz', ...
    test_frequency(f_idx)));


%% =========================================================
% EXPORT ALL FIGURES TO SINGLE PDF
% ==========================================================

% Uncomment this section to automatically export all figures.

 filename = 'Gyroscope_Calibration_Results.pdf';

 figs = findall(groot,'Type','figure');
 [~,idx] = sort([figs.Number]);
 figs = figs(idx);

 if isfile(filename)
     delete(filename);
 end

 for i = 1:length(figs)
     exportgraphics(figs(i),filename, ...
         'Append',true, ...
         'ContentType','vector', ...
         'BackgroundColor','white');
 end