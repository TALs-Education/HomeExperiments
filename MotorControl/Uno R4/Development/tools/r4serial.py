"""Serial helper for UNO R4 Minima tests.

usage:
  python r4serial.py COM3 [--reset | --touch] [--seconds N] [--send TEXT]

--reset   restart the sketch: 1200-baud touch (board enters DFU bootloader)
          followed by a DFU detach (bootloader runs the sketch), then read.
--touch   1200-baud touch only; the R4 Minima stays in the bootloader until
          an upload or a DFU detach.
--send    text written to the board after opening (e.g. a command letter).
"""
import argparse
import os
import subprocess
import time

import serial
from serial.tools import list_ports


def port_present(name):
    return any(p.device == name for p in list_ports.comports())


DFU_UTIL = os.path.expandvars(
    r"%LOCALAPPDATA%\Arduino15\packages\arduino\tools\dfu-util\0.11.0-arduino5\dfu-util.exe")
R4_DFU_ID = "2341:0369"   # UNO R4 Minima in bootloader (DFU) mode


def touch_1200(port):
    """1200-baud touch: the R4 Minima jumps to its DFU bootloader and STAYS there."""
    try:
        s = serial.Serial()
        s.port, s.baudrate = port, 1200
        s.open()
        s.dtr = False
        s.close()
    except serial.SerialException:
        pass  # board left for the bootloader while we were still configuring the port
    t0 = time.time()
    while port_present(port) and time.time() - t0 < 5:
        time.sleep(0.1)
    print(f"[touch] serial port gone: {not port_present(port)}")


def dfu_detach():
    """Tell the bootloader to leave DFU and run the sketch."""
    for _ in range(30):   # wait for the DFU device to enumerate
        r = subprocess.run([DFU_UTIL, "-d", R4_DFU_ID, "-a", "0", "-e"],
                           capture_output=True, text=True)
        if "Opening DFU capable USB device" in r.stdout and "Cannot open" not in r.stdout + r.stderr:
            print("[reset] DFU detach sent")
            return True
        time.sleep(0.2)
    print("[reset] DFU device not found")
    return False


def reset(port):
    """Full restart of the running sketch: 1200 touch + DFU detach (~2-3 s)."""
    touch_1200(port)
    dfu_detach()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("port")
    ap.add_argument("--touch", action="store_true", help="1200 touch only (board stays in bootloader)")
    ap.add_argument("--reset", action="store_true", help="1200 touch + DFU detach = restart sketch")
    ap.add_argument("--seconds", type=float, default=5)
    ap.add_argument("--send", default=None)
    a = ap.parse_args()

    if a.reset:
        reset(a.port)
    elif a.touch:
        touch_1200(a.port)
        return

    t0 = time.time()
    while not port_present(a.port) and time.time() - t0 < 10:
        time.sleep(0.05)
    for _ in range(20):   # port may exist before Windows lets us open it
        try:
            s = serial.Serial(a.port, 115200, timeout=0.2)
            break
        except serial.SerialException:
            time.sleep(0.1)
    s.dtr = True
    if a.send:
        time.sleep(0.3)
        s.write(a.send.encode())
    t0 = time.time()
    while time.time() - t0 < a.seconds:
        line = s.readline()
        if line:
            print(f"{time.time() - t0:6.2f}  {line.decode(errors='replace').rstrip()}")
    s.close()


if __name__ == "__main__":
    main()
