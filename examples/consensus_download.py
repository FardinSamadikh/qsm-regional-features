"""Fetch only the eight verified members of the versioned Zenodo consensus ZIP."""
import hashlib
from http.client import HTTPException
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.error import URLError
from urllib.request import Request, urlopen
import zlib


BASE = "https://zenodo.org/records/7795492/files/QSM_Consensus_Paper_Example_Data_Result_Code_v0.2.1.zip"
SIZE = 6055252857
MANIFEST = json.loads(Path(__file__).with_name("consensus-files.json").read_text())
FS_COMMIT = "621781f8fcc9e2d4a3cd07efbebc67358d2576e3"
LUT_URL = f"https://raw.githubusercontent.com/freesurfer/freesurfer/{FS_COMMIT}/distribution/FreeSurferColorLUT.txt"
LUT_HASH = "d65dd6e4550106d9eb3bc116ef95dd9e2248e0299dad5fd8668209394bd68750"


def checksum(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            result.update(chunk)
    return result.hexdigest()


def good(path, expected):
    return path.is_file() and checksum(path) == expected


def fetch(url, limit, span=None):
    headers = {"User-Agent": "qsm-regional-features-example/1.0", "Accept-Encoding": "identity"}
    if span:
        start, stop = span
        headers["Range"] = f"bytes={start}-{stop - 1}"
        url += f"?download=1&slice={start}-{stop}"
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers=headers), timeout=90) as response:
                if span and (response.status != 206 or response.headers.get("Content-Range") !=
                             f"bytes {start}-{stop - 1}/{SIZE}"):
                    raise OSError("Zenodo did not return the requested ZIP byte range")
                data = response.read(limit + 1)
                if len(data) > limit or (span and len(data) != limit):
                    raise OSError(f"Incomplete or oversized response from {url}")
                return data
        except (HTTPException, URLError, OSError) as error:
            if attempt == 3:
                raise RuntimeError(f"Download failed: {url}. Retry this command to resume.") from error
            time.sleep(2 ** attempt)


def verified_file(path, expected, get_bytes):
    if good(path, expected):
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {path.name}", flush=True)
    data = get_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch in download of {path.name}")
    with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
    os.replace(tmp.name, path)
    return path


def member_bytes(info):
    start, size = info["start"], info["bytes"]
    stop = start + size
    chunk = 4 << 20
    spans = [(i, min(i + chunk, stop)) for i in range(start, stop, chunk)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        data = b"".join(pool.map(lambda s: fetch(BASE, s[1] - s[0], s), spans))
    if info["method"] == 8:
        data = zlib.decompress(data, -15)
    if len(data) != info["uncompressed"]:
        raise ValueError(f"Malformed ZIP member {info['name']}")
    return data


def acquisition(cache):
    return {k: verified_file(cache / i["name"], i["sha256"], lambda: member_bytes(i))
            for k, i in MANIFEST.items()}


def lookup_table(cache):
    return verified_file(cache / "FreeSurferColorLUT.txt", LUT_HASH, lambda: fetch(LUT_URL, 512 << 10))
