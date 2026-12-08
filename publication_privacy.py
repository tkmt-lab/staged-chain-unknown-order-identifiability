"""Inspect the manifested distribution, including inventoried gzip tar archives."""
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys
import tarfile
import zlib

ROOT = Path(__file__).resolve().parent
# The scanner itself is part of the manifest.
MARKERS = ['/' + s + '/' for s in ('workspace', 'home', 'Users', 'Volumes', 'tmp')]
MARKERS += ['mailbox' + '.sqlite', 'INTERNAL' + '_GOAL', 'CANDIDATES' + '.md', 'goal' + '-tree']
WINDOWS = re.compile(r'[A-Za-z]:\\(?:Users|workspace)\\')
ENVELOPE = {'limits', 'writes', 'external_contact'}


def safe_name(name):
    path = PurePosixPath(name)
    return bool(path.parts) and not path.is_absolute() and '..' not in path.parts


def fingerprint(data):
    return {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}


def issue(kind, **location):
    return dict(kind=kind, **location)


def has_marker(text):
    return any(marker in text for marker in MARKERS) or WINDOWS.search(text)


def inspect_text(name, data, location, issues, *, gzip_json=False, allow_pdf=False):
    try:
        text = data.decode('utf-8')
    except UnicodeDecodeError:
        if not (allow_pdf and name.endswith('.pdf')):
            issues.append(issue('unreviewed-binary', **location))
        return False
    if has_marker(text):
        for number, line in enumerate(text.splitlines(), 1):
            if has_marker(line):
                issues.append(issue('private-path-or-marker', line=number, **location))
    if gzip_json or name.endswith('.json'):
        try:
            obj = json.loads(text)
        except json.JSONDecodeError as exc:
            issues.append(issue('invalid-json', line=exc.lineno, **location))
            return False
        if PurePosixPath(name).name == 'INPUT.json' and isinstance(obj, dict) and ENVELOPE.intersection(obj):
            issues.append(issue('operational-envelope', **location))
    return True


def compare(actual, row, location, issues):
    for key in ('bytes', 'sha256'):
        if actual[key] != row.get(key):
            issues.append(issue('inventory-' + key, **location))


def inspect_archive(root, name, manifest_names, issues):
    file = root / name
    inv = str(PurePosixPath(name).with_name('INVENTORY.json'))
    location = {'archive': name, 'inventory': inv}
    result = dict(location, members=[])
    with file.open('rb') as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
        result['actual'] = {'bytes': file.stat().st_size,
                            'sha256': digest.hexdigest()}
    rows = defaultdict(list)
    ordered_names = []
    if inv not in manifest_names:
        issues.append(issue('inventory-unregistered', **location))
    else:
        try:
            inventory = json.loads((root / inv).read_bytes())
            header, entries = inventory['archive'], inventory['members']
            if not isinstance(header, dict) or not isinstance(entries, list):
                raise ValueError
            result['expected'] = {k: header.get(k) for k in ('name', 'bytes', 'sha256')}
            if header.get('name') != file.name:
                issues.append(issue('inventory-archive-name', **location))
            compare(result['actual'], header, location, issues)
            for index, row in enumerate(entries, 1):
                if not isinstance(row, dict) or not isinstance(row.get('member'), str):
                    issues.append(issue('inventory-row-format', row=index, **location))
                    continue
                ordered_names.append(row['member'])
                rows[row['member']].append({k: row.get(k) for k in ('bytes', 'sha256')})
        except (ValueError, OSError, KeyError, TypeError):
            issues.append(issue('inventory-format-or-read', **location))

    seen = Counter()
    for member, records in rows.items():
        if len(records) > 1:
            issues.append(issue('duplicate-inventory-member', member=member, **location))
    # Read by TarInfo (including repeated names), never extract to a filesystem path.
    result['complete'] = False
    try:
        with gzip.open(file, 'rb') as compressed:
            with tarfile.open(fileobj=compressed, mode='r|') as tar:
                for order, member in enumerate(tar, 1):
                    loc = dict(archive=name, member=member.name, order=order)
                    seen[member.name] += 1
                    expected = rows.get(member.name, [])
                    entry = dict(order=order, member=member.name, header_bytes=member.size,
                                 expected=expected, scanned=False)
                    result['members'].append(entry)
                    if seen[member.name] > 1:
                        issues.append(issue('duplicate-tar-member', **loc))
                    if order <= len(ordered_names) and ordered_names[order - 1] != member.name:
                        issues.append(issue('inventory-order', expected=ordered_names[order - 1], **loc))
                    if not expected:
                        issues.append(issue('tar-only', **loc))
                    if not safe_name(member.name) or not member.isfile():
                        issues.append(issue('unsupported-member', **loc))
                        continue
                    with tar.extractfile(member) as stream:
                        data = stream.read()
                    actual = entry['actual'] = fingerprint(data)
                    if actual['bytes'] != member.size:
                        issues.append(issue('tar-header-size', **loc))
                    for row in expected:
                        compare(actual, row, loc, issues)
                    entry['scanned'] = inspect_text(member.name, data, loc, issues)
            # Consume the gzip trailer as well, including CRC and length validation.
            while compressed.read(65536):
                pass
        result['complete'] = True
    except (tarfile.TarError, OSError, EOFError, zlib.error):
        issues.append(issue('archive-format', archive=name))
    for member in sorted(rows.keys() - seen.keys()):
        issues.append(issue('inventory-only', member=member, **location))
    result['unscanned_seen'] = sum(not row['scanned'] for row in result['members'])
    return result


def check(root):
    names = [line.split('  ', 1)[1] for line in (root/'MANIFEST.sha256').read_text().splitlines()]
    manifest_names = set(names)
    issues, archives, decoded = [], [], []
    for name in names:
        if not safe_name(name):
            issues.append(issue('unsafe-manifest-path', path=name))
            continue
        path = root / name
        try:
            if name.endswith('.tar.gz'):
                archives.append(inspect_archive(root, name, manifest_names, issues))
            elif name.endswith('.gz'):
                compressed = path.read_bytes()
                data = gzip.decompress(compressed)
                if inspect_text(name, data, {'path': name}, issues, gzip_json=True):
                    decoded.append(dict(path=name, compressed=fingerprint(compressed), decoded=fingerprint(data)))
            else:
                inspect_text(name, path.read_bytes(), {'path': name}, issues, allow_pdf=True)
        except (OSError, EOFError, zlib.error):
            issues.append(issue('file-read-or-gzip-format', path=name))
    return dict(status='FAIL' if issues else 'PASS', manifest_entries=len(names),
                gzip_json_decoded=len(decoded), gzip_json=decoded, archives=archives, issues=issues,
                scope='Manifested text, gzip JSON and inventoried tar members. PDF and history need separate review.')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run with assertions enabled.')
    report = check(ROOT)
    print(json.dumps(report, ensure_ascii=True))
    sys.exit(int(report['status'] != 'PASS'))
