"""Fetch or use the pinned public TDC archive, verify it, and extract safely."""
from pathlib import Path
import argparse
import hashlib
import tarfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
URL = 'https://zenodo.org/api/records/20180944/files/tdc_admet_group_2026-03-24.tar.gz/content'
SHA256 = '8ac217bd8c316d04d15ab2ef5173ef6e9a084e156dfcd16c0ac21e2ed6e4590b'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='Use an already downloaded archive')
    args = parser.parse_args()
    archive = args.archive or ROOT / 'tdc_archive.tar.gz'
    if not archive.exists():
        if args.archive:
            raise FileNotFoundError(archive)
        with urllib.request.urlopen(URL, timeout=60) as response:
            payload = response.read()
        if hashlib.sha256(payload).hexdigest() != SHA256:
            raise ValueError('Downloaded archive checksum mismatch')
        archive.write_bytes(payload)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError('Archive checksum mismatch')
    destination = ROOT / 'datasets'
    destination.mkdir(exist_ok=True)
    with tarfile.open(archive, 'r:gz') as data:
        data.extractall(destination, filter='data')
    print('Verified and extracted', archive)

if __name__ == '__main__':
    main()
