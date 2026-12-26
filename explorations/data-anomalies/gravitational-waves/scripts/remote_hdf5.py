"""Read small pieces of large HDF5 files on Zenodo with HTTP range requests."""
import io, time, urllib.request, urllib.error


class RangeFile(io.RawIOBase):
    def __init__(self, url, size, block=1 << 18):
        self.url, self.size, self.block = url, size, block
        self.pos, self.cache, self.nreq, self.nbytes = 0, {}, 0, 0
        self.lazy, self.missing = False, None

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off)
        return self.pos

    def _get(self, a, b):
        """Bytes a..b-1."""
        for attempt in range(8):
            try:
                r = urllib.request.Request(self.url, headers={
                    'Range': f'bytes={a}-{b-1}', 'User-Agent': 'research-client/1.0'})
                with urllib.request.urlopen(r, timeout=90) as h:
                    if h.status != 206:
                        raise IOError('no range support')
                    left = int(h.headers.get('x-ratelimit-remaining', 99))
                    d = h.read()
                self.nreq += 1
                self.nbytes += len(d)
                if len(d) != b - a:
                    raise IOError('short read')
                if left < 5:
                    time.sleep(10)
                return d
            except (urllib.error.URLError, IOError) as e:
                time.sleep(15 if getattr(e, 'code', 0) == 429 else 2 + 3 * attempt)
        raise IOError('gave up on ' + self.url)

    def fill(self, i, j):
        d = self._get(i * self.block, min((j + 1) * self.block, self.size))
        for k in range(i, j + 1):
            self.cache[k] = d[(k - i) * self.block:(k - i + 1) * self.block]

    def readinto(self, buf):
        n = min(len(buf), self.size - self.pos)
        if n <= 0:
            return 0
        a, b = self.pos, self.pos + n
        i0, i1 = a // self.block, (b - 1) // self.block
        i = i0
        while i <= i1:                       # fetch runs of missing blocks in one go
            if i in self.cache:
                i += 1
                continue
            j = i
            while j + 1 <= i1 and (j + 1) not in self.cache:
                j += 1
            if self.lazy:                    # report what is needed instead of waiting here
                self.missing = (i, j)
                raise IOError('block not here yet')
            self.fill(i, j)
            i = j + 1
        out = b''.join(self.cache[k] for k in range(i0, i1 + 1))
        off = a - i0 * self.block
        buf[:n] = out[off:off + n]
        self.pos += n
        return n
