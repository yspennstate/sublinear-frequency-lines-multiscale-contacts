"""Data and images for the figures.  Python standard library only.

Run:  python make_figures.py

Writes the four panels of the transport figure as grayscale PNG files and
prints the values plotted for the lattice points (1,k).
"""
import math
import struct
import zlib

AMPLITUDE = 0.5      # displacement amplitude of each shear
SIZE = 320           # pixels per side
SUPER = 3            # samples per pixel in each direction


def pulled_back(x1, x2, steps):
    """Value at (x1, x2) of the transported stripe after `steps` shears.

    Shear number 1, 3, 5, ... is (A sin 2 pi x2, 0); number 2, 4, 6, ...
    is (0, A sin 2 pi x1).  Each acts for unit time.
    """
    for n in range(steps, 0, -1):
        if n % 2:
            x1 -= AMPLITUDE * math.sin(2 * math.pi * x2)
        else:
            x2 -= AMPLITUDE * math.sin(2 * math.pi * x1)
    y = (x2 + 0.5) % 1.0 - 0.5
    return 1 if -0.5 < y < 0 else 0


def write_png(path, rows):
    def chunk(tag, data):
        return (struct.pack(">I", len(data)) + tag + data
                + struct.pack(">I", zlib.crc32(tag + data) & 0xffffffff))

    raw = b"".join(b"\x00" + bytes(row) for row in rows)
    header = struct.pack(">IIBBBBB", len(rows[0]), len(rows), 8, 0, 0, 0, 0)
    with open(path, "wb") as handle:
        handle.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", header)
                     + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def transport_panels():
    fine = SIZE * SUPER
    for steps in (0, 2, 4, 6):
        rows = []
        for i in range(SIZE):
            row = []
            for j in range(SIZE):
                total = 0
                for a in range(SUPER):
                    for b in range(SUPER):
                        x1 = -0.5 + (j * SUPER + b + 0.5) / fine
                        x2 = 0.5 - (i * SUPER + a + 0.5) / fine
                        total += pulled_back(x1, x2, steps)
                row.append(255 - round(150 * total / SUPER ** 2))
            rows.append(row)
        write_png("shear_panel_%d.png" % steps, rows)
        print("panel %d: variation summed over the shears = %g"
              % (steps, 4 * AMPLITUDE * steps))


def squared_norm(m):
    """||R||^2 for coefficient one at the points (1,k), 1 <= k <= m."""
    counts = {}
    for k in range(1, m + 1):
        for l in range(1, m + 1):
            if k != l:
                counts[k + l] = counts.get(k + l, 0) + 1
    return sum(v * v for v in counts.values())


def lattice_ratios():
    print("m   ||R||/sum|c|^2")
    for m in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        value = squared_norm(m)
        # closed form for even m
        if 3 * value != 2 * m ** 3 - 3 * m ** 2 + 4 * m:
            raise SystemExit("closed form fails at m = %d" % m)
        print("(%d,%.4f)" % (m, math.sqrt(value) / m))


if __name__ == "__main__":
    transport_panels()
    lattice_ratios()
