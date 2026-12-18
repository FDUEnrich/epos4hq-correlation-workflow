"""Five-section .hq2 format. The record order defines candidates, not generator ancestry."""
import math

from .model import BINS, check
from .pairs import WIDTH, sectors


def line(stream, skip_blank=False):
    while True:
        row = stream.readline()
        check(row, "unexpected EOF in .hq2")
        if not skip_blank or row.strip():
            return row.rstrip("\r\n")


def numbers(stream, n):
    values = tuple(float(v.replace("D", "E")) for v in line(stream).split()[:n])
    check(len(values) == n and all(map(math.isfinite, values)), "invalid event header")
    return values


def pairs(quarks, hadrons, axis):
    """Advance the initial list from its tail, even for non-D and non-charm pairs."""
    cursor = len(quarks)
    for a, b in zip(hadrons[::2], hadrons[1::2]):
        if 4 in (a[1], b[1]):
            continue  # no counter advance
        cursor -= 2
        if cursor < 0:
            break
        q, r = quarks[cursor:cursor+2]
        if abs(q) != 4 or q != -r or abs(a[0]) != 140 or a[0] != -b[0]:
            continue
        if any(p[2] <= 1e-6 or abs(p[3]) >= 4 for p in (a, b)):
            continue
        i, j = sectors(a[4], axis), sectors(b[4], axis)
        delta = abs(math.remainder(a[4] - b[4], math.tau))
        yield min(BINS-1, int(delta/WIDTH)), i[0] and j[0], i[1] and j[1]


def events(path):
    with path.open(encoding="ascii") as stream:
        count = 0
        while True:
            head = line(stream, True).strip()
            if head == "-1":
                generated, retained = numbers(stream, 2)
                check(generated >= retained == count and line(stream, True).strip() == "end"
                      and not any(l.strip() for l in stream), "incomplete .hq2 footer")
                return
            marker, _, fields = map(int, head.split()[:3])
            check(marker == 0 and fields >= 8, "unsupported .hq2 record")
            key = numbers(stream, 7)
            numbers(stream, 8)
            quarks, hadrons = [], []
            for stage in range(5):
                n = int(line(stream, True))
                check(0 <= n <= 20_000_000, "bad section length")
                for i in range(1, n + 1):
                    row = line(stream)
                    if stage not in (0, 2):
                        continue
                    check(len(row) >= 80 and int(row[1:8]) == i, "bad .hq2 sequence")
                    code = int(row[8:15])
                    if stage == 0:
                        quarks.append(code)
                        continue
                    # Fixed-width fields: adjacent floating-point values may have no space.
                    x, y, z = [float(row[k:k+13].replace("D", "E")) for k in (15, 28, 41)]
                    check(all(map(math.isfinite, (x, y, z))), "bad .hq2 momentum")
                    pt = math.hypot(x, y)
                    eta = math.asinh(z/pt) if pt else math.inf
                    hadrons.append((code, int(row[80:]), pt, eta, math.atan2(y, x)))
            count += 1
            yield key, list(pairs(quarks, hadrons, key[1]+key[2]))
