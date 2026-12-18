function [omega_measured] = Gyro_Function(omega, dt)

arguments (Input)
    omega (3,:) double {mustBeReal, mustBeFinite}
    dt (1,1) double {mustBePositive, mustBeFinite} %dt inbetween sample rate
end

%Assumed error constants, max worse case scenario.
fs = 1/dt;
sg = 0.005;              % Scale-factor error: +0.5%
bg = 0.5;                % Constant bias: deg/s
bias = [bg;bg;bg];
Dg = 0.0028;             % Noise density: (deg/s)/sqrt(Hz)
c = 0.0125;             %Cross over factor, assuming all worse on each axix
%NOISE MODEL
Bn = fs/2;
noiseStd = Dg*sqrt(Bn);
noise = noiseStd * randn(size(omega));

%WORSE CASE CROSS AXIS
%Combining the scale factor and cross over into one matrix
A = [
    1+sg,    c,   c;
    c,     1+sg,  c;
    c,     c,   1+sg
    ];


omega_measured = A*omega + noise + bias;

% Ideal signed 19-bit output at ±2000 deg/s
bits = 19;
fullScale = 2000;
step = (2*fullScale)/(2^bits);

% Convert to integer digital counts
counts = round(omega_measured/step);

% Saturate to the available signed range
counts = min(max(counts, -2^(bits-1)), 2^(bits-1)-1);

% Convert back to deg/s
omega_measured = counts*step;

end