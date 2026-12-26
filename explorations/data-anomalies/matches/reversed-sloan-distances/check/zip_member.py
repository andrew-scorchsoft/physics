"""Fetch single members of a remote zip by byte range.  usage: python3 zip_member.py URL OUT_DIR MEMBER..."""
import struct, subprocess, sys, zlib

url, out, want = sys.argv[1], sys.argv[2], sys.argv[3:]
get = lambda r: subprocess.run(["curl", "-sSfL", "-r", r, "-m", "200", url], capture_output=True, check=True).stdout
b, i = get("-3000000"), 0
while (i := b.find(b"PK\x01\x02", i)) >= 0:
    comp, size, n = struct.unpack("<IIH", b[i + 20 : i + 30])
    off = struct.unpack("<I", b[i + 42 : i + 46])[0]
    name = b[i + 46 : i + 46 + n].decode(errors="replace")
    i += 4
    if name in want:
        r = get(f"{off}-{off + 30 + n + 500 + comp}")
        a, m = struct.unpack("<HH", r[26:30])
        body = r[30 + a + m : 30 + a + m + comp]
        if struct.unpack("<H", r[8:10])[0] == 8:
            body = zlib.decompress(body, -15)
        assert len(body) == size
        open(f"{out}/{name.replace('/', '__')}", "wb").write(body)
        print(name, size)
