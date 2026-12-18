%% Estimate Accelerometer Attitude Accuracy for Gyroscope Calibration

clear; clc; close all;

%% TEST PARAMETERS

fs = 200;                   % Sampling frequency (Hz)
dt = 1/fs;                  % Sampling interval (s)
test_time = 30;              % Test duration (s)
g0 = 9.80665;               % Gravitational acceleration (m/s^2)

calibratedIMU = 0.8; %Almost perfectly calibrated.

% Motion parameters
roll_amplitude = 10;        % Degrees
pitch_amplitude = 10;       % Degrees

roll_frequency = 0.2;       % Hz
pitch_frequency = 0.1;      % Hz

%% INITIALISE MATRICES

time = 0:dt:test_time;
N = length(time);

actual_angle = zeros(N,3);  % Roll, pitch, yaw
actual_acceleration = zeros(N,3);
measured_acceleration = zeros(N,3);
estimated_angle = zeros(N,2);

%% SIMULATE ACCELEROMETER MEASUREMENTS

for i = 1:N

    t = time(i);

    % Actual attitude in degrees
    roll = roll_amplitude * sind(360*roll_frequency*t);
    pitch = pitch_amplitude * sind(360*pitch_frequency*t);
    yaw = 0;

    actual_angle(i,:) = [roll,pitch,yaw];

    % Expected accelerometer specific force
    actual_acceleration(i,:) = g0 * [ ...
        -sind(pitch), ...
         sind(roll)*cosd(pitch), ...
         cosd(roll)*cosd(pitch)];

    % Apply accelerometer error model
    measured_acceleration(i,:) = ...
        Accel_Function(actual_acceleration(i,:).', ...
                       dt,calibratedIMU).';

    %% ESTIMATE ATTITUDE FROM ACCELEROMETER

    ax = measured_acceleration(i,1);
    ay = measured_acceleration(i,2);
    az = measured_acceleration(i,3);

    estimated_roll = atan2d(ay,az);

    estimated_pitch = atan2d(-ax,sqrt(ay^2+az^2));

    estimated_angle(i,:) = [estimated_roll,estimated_pitch];

end

%% CALCULATE ATTITUDE ERROR

angle_error = estimated_angle - actual_angle(:,1:2);

mean_error = mean(angle_error,1);

RMS_error = sqrt(mean(angle_error.^2,1));

STD_error = std(angle_error,0,1);

max_error = max(abs(angle_error),[],1);

%% DISPLAY RESULTS

fprintf('\n========================================\n');
fprintf('ACCELEROMETER ATTITUDE ESTIMATION\n');
fprintf('========================================\n');

fprintf('Sampling frequency: %.1f Hz\n',fs);
fprintf('Test duration: %.1f s\n',test_time);
fprintf('Calibrated IMU: %d\n',calibratedIMU);

Results = table( ...
    {'Roll';'Pitch'}, ...
    mean_error', ...
    RMS_error', ...
    STD_error', ...
    max_error', ...
    'VariableNames',{'Axis','Mean_Error_deg', ...
    'RMS_Error_deg','STD_Error_deg','Max_Error_deg'});

disp(Results);

%% ============================================================
% FIGURE 1 - ACTUAL VS ESTIMATED ATTITUDE
% =============================================================

figure('Color','w');

angle_names = {'Roll','Pitch'};
colours = {'r','g'};

for i = 1:2

    subplot(2,1,i);
    hold on;

    plot(time,actual_angle(:,i),'k--', ...
        'LineWidth',1.8);

    plot(time,estimated_angle(:,i), ...
        colours{i},'LineWidth',1);

    xlabel('Time (s)');
    ylabel('Angle (deg)');

    title(sprintf('%s Estimation - RMS Error: %.4f deg', ...
        angle_names{i},RMS_error(i)));

    legend('Actual Angle','Estimated Angle', ...
        'Location','best');

    grid on;
    xlim([0,test_time]);

end

sgtitle('Accelerometer Attitude Estimation');

%% ============================================================
% FIGURE 2 - ATTITUDE ESTIMATION ERROR
% =============================================================

figure('Color','w');

for i = 1:2

    subplot(2,1,i);
    hold on;

    plot(time,angle_error(:,i),colours{i});

    yline(0,'k-');

    yline(mean_error(i),'k--','Mean Error');

    yline(0.05,'b:','+0.05 deg Target');
    yline(-0.05,'b:','-0.05 deg Target');

    xlabel('Time (s)');
    ylabel('Angle Error (deg)');

    title([angle_names{i},' Estimation Error']);

    grid on;
    xlim([0,test_time]);

end

sgtitle('Accelerometer Attitude Estimation Error');

%% ============================================================
% FIGURE 3 - TRUE VS MEASURED ACCELERATION
% =============================================================

figure('Color','w');

axis_names = {'X','Y','Z'};
accel_colours = {'r','g','b'};

for i = 1:3

    subplot(3,1,i);
    hold on;

    plot(time,actual_acceleration(:,i), ...
        'k--','LineWidth',1.8);

    plot(time,measured_acceleration(:,i), ...
        accel_colours{i},'LineWidth',1);

    xlabel('Time (s)');
    ylabel('Acceleration (m/s^2)');

    title([axis_names{i},' Axis Acceleration']);

    legend('True','Measured','Location','best');

    grid on;
    xlim([0,test_time]);

end

sgtitle('True vs Measured Accelerometer Specific Force');

%% ============================================================
% FIGURE 4 - ATTITUDE ERROR DISTRIBUTION
% =============================================================

figure('Color','w');

for i = 1:2

    subplot(2,1,i);
    hold on;

    histogram(angle_error(:,i),80, ...
        'Normalization','pdf', ...
        'FaceColor',colours{i}, ...
        'FaceAlpha',0.5, ...
        'EdgeColor','none');

    mu = mean_error(i);
    sigma = STD_error(i);

    if sigma > 0

        x = linspace(mu-5*sigma,mu+5*sigma,500);

        Gaussian = exp(-0.5*((x-mu)/sigma).^2) ...
                   /(sigma*sqrt(2*pi));

        plot(x,Gaussian,'k','LineWidth',2);

    end

    xlabel('Angle Error (deg)');
    ylabel('Probability Density');

    title([angle_names{i},' Error Distribution']);

    xline(0,'k:');

    grid on;

end

sgtitle('Attitude Estimation Error Distribution');

%% ============================================================
% FIGURE 5 - CUMULATIVE RMS ERROR
% =============================================================

Cumulative_RMS = sqrt( ...
    cumsum(angle_error.^2,1)./(1:N)');

figure('Color','w');
hold on;

plot(time,Cumulative_RMS(:,1),'r','LineWidth',1.5);
plot(time,Cumulative_RMS(:,2),'g','LineWidth',1.5);

yline(0.05,'k--','0.05 deg Accuracy Target');
yline(0.10,'k:','0.10 deg Accuracy Target');

xlabel('Time (s)');
ylabel('Cumulative RMS Error (deg)');

title('Attitude Estimation RMS Error Convergence');

legend('Roll','Pitch','Location','best');

grid on;

%% ============================================================
% FIGURE 6 - ACCELEROMETER VECTOR MAGNITUDE
% =============================================================

actual_magnitude = vecnorm(actual_acceleration,2,2);
measured_magnitude = vecnorm(measured_acceleration,2,2);

figure('Color','w');
hold on;

plot(time,measured_magnitude,'b');
plot(time,actual_magnitude,'k--','LineWidth',2);

xlabel('Time (s)');
ylabel('Specific Force Magnitude (m/s^2)');

title('Accelerometer Vector Magnitude');

legend('Measured Magnitude','Expected Magnitude');

grid on;
