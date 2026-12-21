"""Host side of the FastLoop sketch: set parameters, run a profile, save the log.

Usage examples
    python fastloop.py COM3 calibrate
    python fastloop.py COM3 run out.mat mode=0 prof=0 fs=5000 est=3
    python fastloop.py COM3 stop

Saved .mat: rec (N x 11: isr_cycles tick r V thRaw thObs wM wT12 wT1 wObs wSel),
edges (M x 2: time [s from run start], boundary index relative to the run start),
dev (12 edge offsets [counts], index = (boundary + c0mod) mod 12), c0mod, info, params.
As a library: run(port, params) -> dict with the same fields.
"""
import struct
import sys
import time

import numpy as np
import serial

REC1 = struct.Struct('<HIfffffffff')   # after the 2-byte header
REC2 = struct.Struct('<HIi')
FCPU = 48e6


def _readline(s, timeout=5.0):
    t0 = time.time()
    buf = b''
    while time.time() - t0 < timeout:
        c = s.read(1)
        if not c:
            continue
        if c == b'\n':
            return buf.decode(errors='replace').strip()
        buf += c
    raise TimeoutError('no reply')


def _cmd(s, text, expect='OK'):
    s.write((text + '\n').encode())
    reply = _readline(s)
    if expect and not reply.startswith(expect):
        raise RuntimeError(f'{text!r} -> {reply!r}')
    return reply


def open_port(port):
    s = serial.Serial(port, 115200, timeout=0.2)
    s.dtr = True
    time.sleep(0.3)
    s.reset_input_buffer()
    return s


def stop(s):
    s.write(b'X\n')
    return _readline(s)


def calibrate(s, gear=None):
    if gear is not None:
        _cmd(s, f'S gear {gear}')
    s.write(b'C\n')
    lines = [_readline(s, 10), _readline(s, 10)]
    return lines


def run(s, params, timeout=20.0):
    for k, v in params.items():
        _cmd(s, f'S {k} {v}')
    s.reset_input_buffer()
    s.write(b'D\n')
    dev = [float(x) for x in _readline(s).split()[1:]]
    s.write(b'G\n')
    begin = _readline(s)
    if not begin.startswith('BEGIN'):
        raise RuntimeError(begin)
    data = bytearray()
    t0 = time.time()
    end_at = -1
    while time.time() - t0 < timeout:
        chunk = s.read(65536)
        if chunk:
            data += chunk
            idx = data.find(b'\xa5\x09\x00\x00')
            # the end marker may also occur inside float data: confirm by the END line after it
            while idx >= 0:
                tail = data[idx + 4:]
                if b'END' in tail[:4]:
                    end_at = idx
                    break
                idx = data.find(b'\xa5\x09\x00\x00', idx + 1)
            if end_at >= 0 and b'\n' in data[end_at + 6:]:
                break
    if end_at < 0:
        stop(s)
        raise TimeoutError('run did not finish')
    info = data[end_at + 4:].decode(errors='replace').strip()
    rec, edges = [], []
    i, body = 0, data[:end_at]
    while i < len(body) - 1:
        if body[i] != 0xA5:
            i += 1
            continue
        ty = body[i + 1]
        if ty == 1 and i + 2 + REC1.size <= len(body):
            rec.append(REC1.unpack_from(body, i + 2))
            i += 2 + REC1.size
        elif ty == 2 and i + 2 + REC2.size <= len(body):
            _, t, b = REC2.unpack_from(body, i + 2)
            edges.append((t / FCPU, b))
            i += 2 + REC2.size
        else:
            i += 1
    return {'rec': np.array(rec, dtype=float), 'edges': np.array(edges, dtype=float).reshape(-1, 2),
            'info': info, 'begin': begin, 'dev': np.array(dev),
            'c0mod': int(begin.split('c0mod')[1]) if 'c0mod' in begin else 0, 'params': ' '.join(f'{k}={v}' for k, v in params.items())}


def main(argv):
    port, action = argv[1], argv[2]
    s = open_port(port)
    try:
        if action == 'calibrate':
            for line in calibrate(s):
                print(line)
        elif action == 'stop':
            print(stop(s))
        elif action == 'run':
            out = argv[3]
            params = dict(a.split('=') for a in argv[4:])
            d = run(s, params)
            from scipy.io import savemat
            savemat(out, d)
            print(d['begin'])
            print(d['info'])
            print(f"{len(d['rec'])} records, {len(d['edges'])} edges -> {out}")
    finally:
        try:
            s.write(b'X\n')
        except Exception:
            pass
        s.close()


if __name__ == '__main__':
    main(sys.argv)
