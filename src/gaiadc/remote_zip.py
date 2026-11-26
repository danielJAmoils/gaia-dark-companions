"""Read individual members of a large remote zip via HTTP Range requests.

Used to pull the ~300 kB of tables out of the 3.2 GB El-Badry et al. 2026 data
release without downloading the spectra. A zip keeps its file index at the
end, so zipfile only needs to seek there and then to each member's bytes.
"""
import io, sys, zipfile, urllib.request
UA = "gaia-dark-companions-research/0.1 (python urllib)"

class HttpFile(io.RawIOBase):
    def __init__(self, url):
        self.url = url  # stable URL; it redirects to a short-lived signed URL each time
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            self.size = int(r.headers["Content-Range"].split("/")[1])
        self.pos = 0
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = {0: off, 1: self.pos + off, 2: self.size + off}[whence]; return self.pos
    def read(self, n=-1):
        if n < 0: n = self.size - self.pos
        if n == 0 or self.pos >= self.size: return b""
        end = min(self.pos + n, self.size) - 1
        req = urllib.request.Request(self.url, headers={"User-Agent": UA, "Range": f"bytes={self.pos}-{end}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        self.pos += len(data); return data
    def readinto(self, b):
        d = self.read(len(b)); b[:len(d)] = d; return len(d)

def extract(url: str, outdir, members) -> None:
    z = zipfile.ZipFile(io.BufferedReader(HttpFile(url), buffer_size=1 << 16))
    for name in members:
        z.extract(name, outdir)
