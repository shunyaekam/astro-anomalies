"""Fetch the pinned public inputs for a spectral analysis and verify their hashes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile
from urllib.request import urlopen


def digest(path):
    with path.open('rb') as stream:
        hashed = sha256()
        for chunk in iter(lambda: stream.read(1048576), b''):
            hashed.update(chunk)
    return hashed.hexdigest()


def fetch(manifest, directory):
    records = json.loads(manifest.read_text())
    directory.mkdir(parents=True, exist_ok=True)
    for record in records:
        name = record['file']
        if Path(name).name != name or not record['url'].startswith('https://'):
            raise ValueError(f'Invalid archive entry {name}')
        target = directory / name
        if target.exists():
            if digest(target) != record['sha256']:
                raise ValueError(f'Existing input differs from manifest: {target}')
            continue
        with NamedTemporaryFile(dir=directory, delete=False) as tmp:
            temporary = Path(tmp.name)
        try:
            with urlopen(record['url'], timeout=120) as remote, temporary.open('wb') as local:
                shutil.copyfileobj(remote, local)
            if digest(temporary) != record['sha256']:
                raise ValueError(f'Archive input differs from manifest: {name}')
            temporary.replace(target)
        finally:
            temporary.unlink(missing_ok=True)
    print(f'Verified {len(records)} files')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    fetch(args.manifest, args.directory)
