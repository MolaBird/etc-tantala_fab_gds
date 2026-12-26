"""Compare two GDS files record-by-record, ignoring the timestamps in BGNLIB/BGNSTR."""
import sys, hashlib
def digest(fp):
    h = hashlib.sha256(); n = 0
    with open(fp, 'rb') as f:
        data = f.read()
    i = 0
    while i < len(data):
        L = int.from_bytes(data[i:i+2], 'big')
        if L == 0: break
        rtype = data[i+2:i+4]
        if rtype in (b'\x01\x02', b'\x05\x02'):   # BGNLIB / BGNSTR carry timestamps
            h.update(rtype)
        else:
            h.update(data[i:i+L])
        n += 1; i += L
    return h.hexdigest(), n
a, b = digest(sys.argv[1]), digest(sys.argv[2])
print(sys.argv[1], a); print(sys.argv[2], b)
print('IDENTICAL' if a == b else 'DIFFERENT')
