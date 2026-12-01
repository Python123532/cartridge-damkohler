# Save the Arduino stream to a csv. needs: pip install pyserial
# run: python analysis/probe_logger.py --port COM3 --out data/probe_A_rep1.csv --seconds 240
import argparse, time

ap = argparse.ArgumentParser()
ap.add_argument("--port", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--seconds", type=float, default=240)
a = ap.parse_args()

import serial
with serial.Serial(a.port, 115200, timeout=1) as s, open(a.out, "w") as f:
    time.sleep(2)            # board resets when the port opens
    s.reset_input_buffer()
    f.write("t_s,reading\n")
    end = time.time() + a.seconds
    while time.time() < end:
        line = s.readline().decode(errors="ignore").strip()
        if line and line[0].isdigit():
            f.write(line + "\n")
print("saved", a.out)
