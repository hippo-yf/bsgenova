"""Streaming DEFLATE with a standard gzip wrapper; BGZF stays in HTSlib."""

import gzip
from contextlib import contextmanager, ExitStack

try:
    from isal import igzip
except ImportError:
    igzip = None


def open_gzip(filename, mode='rt', backend='auto'):
    """Use ISA-L level 2 when available, otherwise stdlib gzip level 9.

    Both backends read/write standard gzip streams, including concatenated
    members. Never decompress whole genome files into a single memory buffer.
    ISA-L's compression levels are not equivalent to zlib's levels.
    """
    if backend not in ('auto', 'isal', 'stdlib'):
        raise ValueError('Unknown gzip backend: ' + str(backend))
    if backend == 'isal' and igzip is None:
        raise ImportError('ISA-L is unavailable; install the fastgzip extra with uv sync --extra fastgzip')
    if backend != 'stdlib' and igzip is not None:
        return igzip.open(filename, mode, compresslevel=2)
    return gzip.open(filename, mode, compresslevel=9)


# Output publication is rollback-safe for ordinary Python/OS errors. A process
# crash or power loss during multiple renames is not a multi-file transaction.
def validate_output_paths(inputs, outputs):
    import os
    def identity(path):
        return os.path.normcase(os.path.realpath(os.fspath(path)))
    sources = {identity(path) for path in inputs if path and path != '-'}
    seen = set()
    for path in outputs:
        if not path or path == '-':
            continue
        key = identity(path)
        if key in sources or key in seen:
            raise ValueError('Output paths must be distinct and must not overwrite inputs: ' + str(path))
        # Also reject hard links to an input or earlier output.
        if os.path.exists(path):
            for other in list(inputs) + list(seen):
                if other and other != '-' and os.path.exists(other) and os.path.samefile(path, other):
                    raise ValueError('Output aliases another input/output: ' + str(path))
        seen.add(key)


def publish_outputs(pairs, obsolete=()):
    import os
    import shutil
    import tempfile
    backups, published, directories = [], [], []
    try:
        for destination in [dest for _, dest in pairs] + list(obsolete):
            if os.path.lexists(destination):
                if os.path.isdir(destination):
                    raise ValueError('Output path is a directory: ' + destination)
                directory = tempfile.mkdtemp(prefix='.bs-backup-', dir=os.path.dirname(os.path.abspath(destination)))
                directories.append(directory)
                backup = os.path.join(directory, 'original')
                os.replace(destination, backup)
                backups.append((backup, destination))
        for staged, destination in pairs:
            os.replace(staged, destination)
            published.append(destination)
    except BaseException:
        try:
            for destination in reversed(published):
                os.unlink(destination)
            for backup, destination in reversed(backups):
                os.replace(backup, destination)
        except OSError as error:
            # Preserve any unrecovered original files for manual recovery.
            raise RuntimeError('Output rollback failed; originals retained in: ' + ', '.join(directories)) from error
        for directory in directories:
            shutil.rmtree(directory)
        raise
    else:
        for directory in directories:
            shutil.rmtree(directory)


@contextmanager
def staged_text_outputs(paths, backend='auto'):
    import os
    import sys
    import tempfile
    staged = []
    try:
        with ExitStack() as stack:
            handles = []
            for path in paths:
                if not path:
                    handles.append(None)
                elif path == '-':
                    handles.append(sys.stdout)
                else:
                    fd, name = tempfile.mkstemp(prefix='.bsextractor-', suffix='.gz' if path.endswith('.gz') else '.txt',
                                                dir=os.path.dirname(os.path.abspath(path)))
                    os.close(fd)
                    staged.append((name, path))
                    handles.append(stack.enter_context(open_gzip(name, 'wt', backend) if path.endswith('.gz') else open(name, 'w')))
            yield handles
            if '-' in paths:
                sys.stdout.flush()
        publish_outputs(staged)
    finally:
        for name, _ in staged:
            if os.path.exists(name):
                os.unlink(name)
