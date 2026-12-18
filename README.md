# Six-axis IMU calibration and thermal drift

How much can a stationary calibration tell us about an inertial sensor when its temperature changes? This work explores that question for a ground-based CubeSat demonstrator at Swansea University.

The MATLAB scripts simulate accelerometer and gyroscope errors and fit a thermal model to stationary recordings. A separate validation function applies the saved model to a second recording without refitting it. A single stationary pose cannot isolate every scale, alignment and bias term.

## Run the hardware-free example

From the repository root in MATLAB, run

```matlab
cd matlab
demo_imu
```

The demo generates two artificial CSV recordings in a new temporary directory, fits the first and tests the second. It checks the six output channels, the correction arithmetic and the shapes of both simulated sensor outputs. It prints the output directory. Tested in MATLAB R2026b. This checks the processing chain only. The simulated error reductions do not establish physical accuracy.

## Project files

| File in matlab/ | Purpose |
| --- | --- |
| Accel_Function.m and Gyro_Function.m | Simulate sensor bias, scale, cross-axis coupling and noise |
| Calibration_OLS_Updated.m and OLS_Gyro_Model.m | Investigate least-squares calibration in simulation |
| Angle_From_Accel_Test.m | Explore angle estimation from accelerometer readings |
| Raw_Data_Analysis_Expanded.m | Fit a stationary thermal model and export diagnostics |
| Validate_IMU_Thermal_Correction.m | Compare uncorrected and corrected block errors on another run |

The calibration studies can be computationally expensive and can overwrite their own PDF reports. Run each separately from a working folder.

## Using recorded data

The optional Python recorder needs Python 3 and pySerial. Install with `python -m pip install -r recorder/requirements.txt`. Before running `python recorder/IMU_Recorder.py`, check the serial port, packet format and sensor configuration against the device firmware. Firmware and raw recordings are not included. The recorder starts acquisition when run. Stop with Ctrl+C.

**Check the accelerometer range first.** The recorder currently converts counts as ±2 g. Both thermal scripts use raw counts and assume ±4 g, ±250 degrees/s and a temperature conversion of raw/132.48 + 25 °C. Confirm the device settings and reconcile the conversions before interpreting physical values. At rest with +Z up, compare the measured Z acceleration with local gravity.

With two compatible, stationary, +Z-up recordings, run these functions from the matlab directory. Choose the fit CSV first, then the saved Expanded_Thermal_Analysis.mat and a separate test CSV.

```matlab
R = Raw_Data_Analysis_Expanded;
V = Validate_IMU_Thermal_Correction;
disp(V.Metrics)
```

## What the independent run showed

The fitted recording spanned 29.62–34.57 °C. All 354 scored blocks in the second recording were cooler, at 18.81–23.15 °C. The correction increased RMSE on all six axes. This run demonstrates a failure to generalise under those conditions. It cannot establish performance inside the fitted range or isolate the cause of failure.

The next experiment is to confirm sensor scaling and repeat the validation with an independent recording inside the training temperature range. Score extrapolation separately and compare against a constant-bias baseline.

## Scope and attribution

University dissertation work in progress. AI tools assisted with parts of the code, analysis and plotting. The synthetic demo and repository documentation were prepared with AI assistance. Original recordings and full reports remain local.
