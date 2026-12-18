
import serial
import serial.tools.list_ports
import struct
import binascii
import csv
import time
import json

from datetime import datetime
from pathlib import Path

# ============================================================
# EXPERIMENT SETTINGS - MATCH ARDUINO CONFIGURATION
# ============================================================

PORT = "COM5"
BAUD = 115200

SAMPLE_HZ = 200

ACCEL_RANGE = 2.0       # +/- g
GYRO_RANGE = 250.0      # +/- degrees/s

ACCEL_FILTER = 0       # UI filter setting
GYRO_FILTER = 0

# Duration in seconds
# 0 = record until Ctrl+C
RECORD_DURATION = 0

EXPERIMENT_NAME = "Stationary_IMU"

OUTPUT_DIRECTORY = Path("IMU_Recordings")

SAVE_BINARY = True
SAVE_CSV = True

# ============================================================
# CONVERSION FACTORS
# ============================================================

G0 = 9.80665

ACCEL_SCALE = ACCEL_RANGE * G0 / 32768.0
GYRO_SCALE = GYRO_RANGE / 32768.0

TEMP_SCALE = 132.48
TEMP_OFFSET = 25.0

# ============================================================
# PACKET CONFIGURATION
# ============================================================

PACKET_FORMAT = "<HIQ7hHH"
PACKET_SIZE = struct.calcsize(PACKET_FORMAT)

HEADER = b"\x5A\xA5"

FLAG_INVALID   = 0x0001
FLAG_SATURATED = 0x0002
FLAG_LATE      = 0x0004
FLAG_OVERFLOW  = 0x0008

# ============================================================
# SELECT SERIAL PORT
# ============================================================

ports = list(serial.tools.list_ports.comports())

print("\nAvailable serial ports:")

for port in ports:
    print(f"  {port.device}: {port.description}")

if not any(p.device == PORT for p in ports):
    PORT = input("\nEnter STM32 COM port: ").strip()

# ============================================================
# CREATE EXPERIMENT FOLDER
# ============================================================

timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")

folder = OUTPUT_DIRECTORY / (
    f"{timestamp}_{EXPERIMENT_NAME}"
)

folder.mkdir(parents=True, exist_ok=True)

metadata = {
    "experiment": EXPERIMENT_NAME,
    "sensor": "ICM-42688-P",
    "start_datetime": datetime.now().isoformat(),
    "serial_port": PORT,
    "nominal_sample_frequency_hz": SAMPLE_HZ,
    "accel_range_g": ACCEL_RANGE,
    "gyro_range_dps": GYRO_RANGE,
    "accel_filter_code": ACCEL_FILTER,
    "gyro_filter_code": GYRO_FILTER,
    "accel_scale_mss_per_lsb": ACCEL_SCALE,
    "gyro_scale_dps_per_lsb": GYRO_SCALE,
    "packet_size_bytes": PACKET_SIZE,
    "resolution_bits": 16,
    "calibration": "None",
    "software_filtering": "None",
    "settings_verified_from_sensor": False
}

with open(folder / "metadata.json", "w") as file:
    json.dump(metadata, file, indent=4)

# ============================================================
# OPEN OUTPUT FILES
# ============================================================

binary_file = None
csv_file = None
writer = None

if SAVE_BINARY:
    binary_file = open(
        folder / "raw_data.bin",
        "wb"
    )

if SAVE_CSV:
    csv_file = open(
        folder / "measurements.csv",
        "w",
        newline="",
        buffering=1024 * 1024
    )

    writer = csv.writer(csv_file)

    writer.writerow([
        "sequence",
        "timestamp_us",
        "time_s",
        "dt_us",

        "ax_raw",
        "ay_raw",
        "az_raw",

        "gx_raw",
        "gy_raw",
        "gz_raw",

        "temperature_raw",

        "ax_mss",
        "ay_mss",
        "az_mss",

        "gx_dps",
        "gy_dps",
        "gz_dps",

        "temperature_C",

        "flags"
    ])

# ============================================================
# RECORDING STATISTICS
# ============================================================

buffer = bytearray()

valid_packets = 0
crc_errors = 0
missing_packets = 0
discarded_bytes = 0
total_bytes = 0

invalid_samples = 0
saturated_samples = 0
late_samples = 0
overflow_events = 0
sequence_discontinuities = 0

previous_sequence = None
previous_timestamp = None
first_timestamp = None

last_values = None

start_time = None
last_report_time = None
last_report_count = 0

# ============================================================
# BEGIN RECORDING
# ============================================================

print("\n========================================")
print("ICM-42688-P RAW DATA RECORDER")
print("========================================")

print(f"Port:            {PORT}")
print(f"Nominal ODR:     {SAMPLE_HZ} Hz")
print(f"Accel range:     +/-{ACCEL_RANGE} g")
print(f"Gyro range:      +/-{GYRO_RANGE} deg/s")
print(f"Accel filter:    {ACCEL_FILTER}")
print(f"Gyro filter:     {GYRO_FILTER}")
print(f"Packet size:     {PACKET_SIZE} bytes")
print(f"Expected rate:   {SAMPLE_HZ * PACKET_SIZE / 1000} kB/s")
print(f"Output folder:   {folder}")

print("\nPress Ctrl+C to stop.\n")

try:

    with serial.Serial(
        PORT,
        BAUD,
        timeout=0.1
    ) as ser:

        start_time = time.monotonic()
        last_report_time = start_time

        while True:

            # --------------------------------------------
            # READ USB DATA
            # --------------------------------------------

            incoming = ser.read(
                max(1, min(ser.in_waiting, 65536))
            )

            if incoming:

                total_bytes += len(incoming)

                if binary_file:
                    binary_file.write(incoming)

                buffer.extend(incoming)

            # --------------------------------------------
            # PARSE COMPLETE PACKETS
            # --------------------------------------------

            offset = 0

            while len(buffer) - offset >= PACKET_SIZE:

                packet_start = buffer.find(
                    HEADER,
                    offset
                )

                # No packet header found
                if packet_start < 0:

                    new_offset = len(buffer) - 1
                    discarded_bytes += new_offset - offset
                    offset = new_offset

                    break

                discarded_bytes += packet_start - offset

                # Incomplete packet
                if len(buffer) - packet_start < PACKET_SIZE:

                    offset = packet_start

                    break

                packet = buffer[
                    packet_start:
                    packet_start + PACKET_SIZE
                ]

                # ----------------------------------------
                # CRC VALIDATION
                # ----------------------------------------

                received_crc = int.from_bytes(
                    packet[-2:],
                    "little"
                )

                calculated_crc = binascii.crc_hqx(
                    packet[:-2],
                    0xFFFF
                )

                if received_crc != calculated_crc:

                    crc_errors += 1
                    discarded_bytes += 1
                    offset = packet_start + 1

                    continue

                # ----------------------------------------
                # DECODE PACKET
                # ----------------------------------------

                (
                    header,
                    sequence,
                    timestamp_us,

                    ax_raw,
                    ay_raw,
                    az_raw,

                    gx_raw,
                    gy_raw,
                    gz_raw,

                    temperature_raw,

                    flags,
                    crc

                ) = struct.unpack(
                    PACKET_FORMAT,
                    packet
                )

                offset = packet_start + PACKET_SIZE

                # ----------------------------------------
                # CHECK FOR MISSING PACKETS
                # ----------------------------------------

                if previous_sequence is not None:

                    gap = (
                        sequence - previous_sequence
                    ) & 0xFFFFFFFF

                    if 1 < gap < 0x80000000:
                        missing_packets += gap - 1

                    elif gap != 1:
                        sequence_discontinuities += 1

                previous_sequence = sequence

                # ----------------------------------------
                # TIMESTAMP PROCESSING
                # ----------------------------------------

                if first_timestamp is None:
                    first_timestamp = timestamp_us

                time_s = (
                    timestamp_us - first_timestamp
                ) / 1e6

                if previous_timestamp is None:
                    dt_us = 0

                else:
                    dt_us = (
                        timestamp_us - previous_timestamp
                    )

                previous_timestamp = timestamp_us

                # ----------------------------------------
                # CONVERT TO PHYSICAL UNITS
                # ----------------------------------------

                ax = ax_raw * ACCEL_SCALE
                ay = ay_raw * ACCEL_SCALE
                az = az_raw * ACCEL_SCALE

                gx = gx_raw * GYRO_SCALE
                gy = gy_raw * GYRO_SCALE
                gz = gz_raw * GYRO_SCALE

                temperature = (
                    temperature_raw / TEMP_SCALE
                    + TEMP_OFFSET
                )

                # ----------------------------------------
                # SENSOR STATUS FLAGS
                # ----------------------------------------

                if flags & FLAG_INVALID:
                    invalid_samples += 1

                if flags & FLAG_SATURATED:
                    saturated_samples += 1

                if flags & FLAG_LATE:
                    late_samples += 1

                if flags & FLAG_OVERFLOW:
                    overflow_events += 1

                # ----------------------------------------
                # SAVE CSV
                # ----------------------------------------

                if writer:

                    writer.writerow([
                        sequence,
                        timestamp_us,
                        time_s,
                        dt_us,

                        ax_raw,
                        ay_raw,
                        az_raw,

                        gx_raw,
                        gy_raw,
                        gz_raw,

                        temperature_raw,

                        ax,
                        ay,
                        az,

                        gx,
                        gy,
                        gz,

                        temperature,

                        flags
                    ])

                valid_packets += 1

                last_values = (
                    ax, ay, az,
                    gx, gy, gz,
                    temperature
                )

            # Remove processed bytes
            del buffer[:offset]

            # --------------------------------------------
            # LIVE STATISTICS - ONCE PER SECOND
            # --------------------------------------------

            now = time.monotonic()

            if now - last_report_time >= 1.0:

                elapsed = now - start_time

                sample_rate = (
                    valid_packets - last_report_count
                ) / (now - last_report_time)

                total_rate = total_bytes / elapsed / 1000

                print(
                    f"Time: {elapsed:8.1f}s | "
                    f"Rate: {sample_rate:7.1f} Hz | "
                    f"USB: {total_rate:5.1f} kB/s | "
                    f"Samples: {valid_packets} | "
                    f"Missing: {missing_packets} | "
                    f"CRC: {crc_errors} | "
                    f"Late: {late_samples}"
                )

                if last_values:

                    ax, ay, az, gx, gy, gz, temp = last_values

                    print(
                        f"  Accel: "
                        f"{ax:+.5f}, "
                        f"{ay:+.5f}, "
                        f"{az:+.5f} m/s^2"
                    )

                    print(
                        f"  Gyro:  "
                        f"{gx:+.5f}, "
                        f"{gy:+.5f}, "
                        f"{gz:+.5f} deg/s"
                        f" | Temp: {temp:.2f} C"
                    )

                last_report_time = now
                last_report_count = valid_packets

                if csv_file:
                    csv_file.flush()

                if binary_file:
                    binary_file.flush()

            # --------------------------------------------
            # AUTOMATIC STOP
            # --------------------------------------------

            if RECORD_DURATION > 0:

                if now - start_time >= RECORD_DURATION:
                    break

except KeyboardInterrupt:

    print("\nRecording stopped by user.")

except serial.SerialException as error:

    print(f"\nSerial error: {error}")

finally:

    if binary_file:
        binary_file.close()

    if csv_file:
        csv_file.close()

    # ====================================================
    # FINAL EXPERIMENT STATISTICS
    # ====================================================

    sensor_duration = 0

    if first_timestamp is not None:

        sensor_duration = (
            previous_timestamp - first_timestamp
        ) / 1e6

    average_sample_rate = 0

    if sensor_duration > 0:

        average_sample_rate = (
            valid_packets - 1
        ) / sensor_duration

    statistics = {
        "valid_packets": valid_packets,
        "missing_acquired_packets": missing_packets,
        "crc_errors": crc_errors,
        "discarded_bytes": discarded_bytes,
        "invalid_samples": invalid_samples,
        "saturated_samples": saturated_samples,
        "late_samples": late_samples,
        "overflow_events": overflow_events,
        "sequence_discontinuities": sequence_discontinuities,
        "sensor_duration_s": sensor_duration,
        "average_recorded_sample_rate_hz": average_sample_rate,
        "total_received_bytes": total_bytes,
        "trailing_bytes": len(buffer)
    }

    with open(folder / "statistics.json", "w") as file:
        json.dump(statistics, file, indent=4)

    print("\n========================================")
    print("EXPERIMENT RESULTS")
    print("========================================")

    for key, value in statistics.items():
        print(f"{key}: {value}")

    print(f"\nFiles saved to:\n{folder.resolve()}")
