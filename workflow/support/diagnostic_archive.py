#!/usr/bin/env python3
"""Bundle diagnostic files and record checksums of separately published results."""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import re
import shutil
import tempfile
import zipfile
from itertools import chain
from pathlib import Path, PurePosixPath

try:
    from atomic_zip_publish import publish_zip
    from input_generation_array_state import FreshDigestBatch
    from safe_zip_extract import validated_members
except ImportError:
    from .atomic_zip_publish import publish_zip
    from .input_generation_array_state import FreshDigestBatch
    from .safe_zip_extract import validated_members

REFERENCES = 'external_members.json'


def relative_name(value):
    path = PurePosixPath(value)
    # ZIP truncates names at NUL and cannot encode lone Unicode surrogates.
    if (not path.parts or path.is_absolute() or '..' in path.parts
            or str(path) != value or '\\' in value or re.search(r'[\x00\ud800-\udfff]', value)):
        raise ValueError('Unsafe archive path: ' + value)
    return path


def _discover_members(root):
    # rglob can silently omit unreadable directories from the archive.
    pending = [Path()]
    while pending:
        parent = pending.pop()
        with os.scandir(root / parent) as entries:
            for entry in entries:
                if entry.is_file(follow_symlinks=False) or entry.is_symlink():
                    # Keep links in the inventory so selected_paths rejects them.
                    yield (parent / entry.name).as_posix()
                elif entry.is_dir(follow_symlinks=False):
                    pending.append(parent / entry.name)


def selected_paths(root, names):
    for name in names:
        path = root / relative_name(name)
        if path.is_symlink() or not path.is_file() or path.resolve() != path:
            raise ValueError('Expected a regular diagnostic file: ' + str(path))
        yield path


def pack(root, destination, *, members=None, external=(), inputs=()):
    root, destination = Path(root).resolve(strict=True), Path(destination).absolute()
    if not root.is_dir() or destination.resolve().is_relative_to(root):
        raise ValueError('Diagnostic archive must be outside its source directory')
    names = sorted(members if members is not None else _discover_members(root))
    selected = set(names)
    refs = dict(external)
    additional = {str(relative_name(name)): Path(path).resolve(strict=True) for name, path in inputs}
    if (len(selected) != len(names) or len(refs) != len(external) or not selected.issuperset(refs)
            or len(additional) != len(inputs) or not selected.isdisjoint(additional)
            or REFERENCES in selected or REFERENCES in additional):
        raise ValueError('Invalid diagnostic archive member inventory')
    paths = list(selected_paths(root, names))
    batch = FreshDigestBatch()
    hashes = batch.read([*(root / name for name in refs), *additional.values()])
    excluded = [{'member': root.name + '/' + name, 'logical_path': location,
                 'sha256': hashes[str(root / name)]} for name, location in sorted(refs.items())]
    with tempfile.TemporaryDirectory(prefix='gg-audit-') as work:
        path = Path(work) / 'audit.zip'
        with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
            for index, name in enumerate(names):
                if name not in refs:
                    archive.write(paths[index], root.name + '/' + name)
            for name, source in sorted(additional.items()):
                archive.write(source, root.name + '/' + name)
            if excluded:
                manifest = {'schema': 1, 'members': excluded}
                archive.writestr(root.name + '/' + REFERENCES, json.dumps(manifest) + '\n')
                # Check references against the writer's entries. publish_zip validates
                # the complete inventory and CRCs on the final copy before replacement.
                _validated_references(manifest, root.name, archive.infolist())
        batch.check()
        return publish_zip(path, destination, expected_prefix=root.name)


def _parent_names(name):
    # For an explicit directory, the trailing slash includes the directory itself.
    while name := name.rpartition('/')[0]:
        yield name


def _validated_references(manifest, prefix, files, directories=()):
    if (not isinstance(manifest, dict) or type(manifest.get('schema')) is not int
            or manifest['schema'] != 1 or not isinstance(manifest.get('members'), list)):
        raise ValueError('Invalid external diagnostic references')

    file_paths, dir_paths = set(), set()

    for info in chain(files, directories):
        if not info.is_dir():
            file_paths.add(info.filename)
        for parent in _parent_names(info.filename):
            if parent in dir_paths:
                break  # Its ancestors are already recorded.
            dir_paths.add(parent)

    references = []
    for row in manifest['members']:
        if not isinstance(row, dict) or not all(
                isinstance(row.get(key), str) for key in ('member', 'logical_path', 'sha256')):
            raise ValueError('Invalid external diagnostic reference row')
        name = row['member']
        member = relative_name(name)
        if len(member.parts) < 2 or member.parts[0] != prefix or name in file_paths or name in dir_paths:
            raise ValueError('Unexpected external diagnostic member: ' + name)
        # Until publication a file may also be an implied directory.
        for parent in _parent_names(name):
            if parent in file_paths:
                raise ValueError('Unexpected external diagnostic member: ' + name)
            dir_paths.add(parent)
        logical = relative_name(row['logical_path'])
        if len(logical.parts) != 2 or any(part.startswith('.') for part in logical.parts):
            raise ValueError('Invalid external diagnostic logical path: ' + row['logical_path'])
        if not re.fullmatch(r'[0-9a-f]{64}', row['sha256']):
            raise ValueError('Invalid external diagnostic SHA-256')
        file_paths.add(name)
        references.append((name, logical, row['sha256']))
    return references


def materialize(source, logical_root, destination):
    """Create a self-contained ZIP on demand, using a raw or archived family store."""
    if __package__:
        from .gene_family_output_store import GeneFamilyOutputStore
        from .workflow_observation import strict_json_loads
    else:
        from gene_family_output_store import GeneFamilyOutputStore
        from workflow_observation import strict_json_loads
    source, destination = Path(source).resolve(strict=True), Path(destination).absolute()
    if destination.exists():
        raise FileExistsError(destination)
    with tempfile.TemporaryDirectory(prefix='gg-complete-audit-') as work:
        path = Path(work) / 'audit.zip'
        with zipfile.ZipFile(source) as archive, zipfile.ZipFile(
                path, 'w', zipfile.ZIP_DEFLATED) as complete:
            names = archive.namelist()
            roots = {relative_name(name.rstrip('/')).parts[0] for name in names}
            if len(roots) != 1:
                raise ValueError('Expected one diagnostic archive root')
            prefix, = roots
            ref_name = prefix + '/' + REFERENCES
            if names.count(ref_name) > 1:
                raise ValueError('Duplicate external diagnostic manifest')
            files, directories = validated_members(archive, source, prefix)
            refs = []
            if ref_name in names:
                manifest = strict_json_loads(archive.read(ref_name))
                refs = _validated_references(manifest, prefix, files, directories)
            for info in files:
                if info.filename != ref_name:
                    with archive.open(info) as reader, complete.open(info.filename, 'w', force_zip64=True) as writer:
                        shutil.copyfileobj(reader, writer)
            store = GeneFamilyOutputStore(Path(logical_root)) if refs else None
            with store.read_snapshot() if store is not None else contextlib.nullcontext():
                for member, logical, expected in refs:
                    checksum = hashlib.sha256()
                    with store.open_binary(*logical.parts) as reader, complete.open(
                            member, 'w', force_zip64=True) as writer:
                        for chunk in iter(lambda: reader.read(1024 * 1024), b''):
                            checksum.update(chunk)
                            writer.write(chunk)
                    if checksum.hexdigest() != expected:
                        raise ValueError('Published output differs from audit: ' + str(logical))
        return publish_zip(path, destination, expected_prefix=prefix, replace_existing=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    create = commands.add_parser('pack')
    create.add_argument('--root', type=Path, required=True)
    create.add_argument('--destination', type=Path, required=True)
    create.add_argument('--member', action='append')
    create.add_argument('--external', nargs=2, action='append', default=[])
    create.add_argument('--input', nargs=2, action='append', default=[], metavar=('MEMBER', 'PATH'))
    extract = commands.add_parser('materialize')
    extract.add_argument('--source', type=Path, required=True)
    extract.add_argument('--logical-root', type=Path, required=True)
    extract.add_argument('--destination', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'pack':
        pack(args.root, args.destination, members=args.member, external=args.external, inputs=args.input)
    else:
        materialize(args.source, args.logical_root, args.destination)


if __name__ == '__main__':
    main()
