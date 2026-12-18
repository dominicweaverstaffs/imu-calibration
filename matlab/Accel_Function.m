function accel_measured = Accel_Function(accel_true, dt, calibrated)
% accel_true: 3-by-N true specific force [X; Y; Z], in m/s^2
% dt: sampling interval in seconds

arguments
    accel_true (3,:) double {mustBeReal, mustBeFinite}
    dt (1,1) double {mustBePositive, mustBeFinite}
    calibrated (1,1) double {mustBeInRange(calibrated,0,1)} = 0
end

fs = 1/dt;
g0 = 9.80665;             % Converts g units to m/s^2

% ASSUMED ERROR SCENARIO
sa = 0.005;              % +0.5% scale-factor error
ba = 0.020*g0;           % +20 mg bias, converted to m/s^2

c = 0.01;                % Assumed +1% cross-axis coupling

sa = sa * (1-calibrated);
ba = ba * (1-calibrated);
c = c * (1-calibrated);

bias = [ba; ba; ba];

A = [
    1 + sa, c,      c;
    c,      1 + sa, c;
    c,      c,      1 + sa
    ];

% NOISE DENSITY: convert micro-g/sqrt(Hz) to (m/s^2)/sqrt(Hz)
Da = [65; 65; 70]*1e-6*g0;

% Assumed ideal anti-alias filtering
Bn = fs/2;
noiseStd = Da*sqrt(Bn);
noise = noiseStd .* randn(size(accel_true));

% SENSOR MEASUREMENT
accel_measured = A*accel_true + bias + noise;

% IDEAL SIGNED 18-BIT QUANTISATION AT ±16 g
bits = 18;
fullScale = 16*g0;
step = (2*fullScale)/(2^bits);

counts = round(accel_measured/step);
counts = min(max(counts, -2^(bits-1)), 2^(bits-1)-1);

accel_measured = counts*step;

end