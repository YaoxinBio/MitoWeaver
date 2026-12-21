"""Where MitoWeaver finds its own programs and data: installed (conda puts mw-build and mw-oatk on PATH and the OatkDB
profiles in $PREFIX/share/mitoweaver/oatkdb) or, in a source checkout, their builds under native/ and third_party/."""
import gzip
import os
import tempfile
from contextlib import contextmanager
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OATK_REVISION = 'fb4ba411d5fdb9b8541e582e088f089f4b7d20dc.w4'           # the pinned Oatk fork (third_party/oatk/REVISION); its --version is 1.0-ufg+<this>


def is_gzip(path):
    with open(path, 'rb') as f:
        return f.read(2) == b'\x1f\x8b'


def open_text(path):
    """Detect compression by file content, independent of the filename."""
    return gzip.open(path, 'rt') if is_gzip(path) else open(path)


@contextmanager
def builder_input(path, work):
    """The native builder expects plain FASTA. Preserve the original file for provenance."""
    if not is_gzip(path):
        yield path
        return
    with tempfile.TemporaryDirectory(dir=work) as temp:
        plain = os.path.join(temp, 'reads.fa')
        with gzip.open(path, 'rb') as source, open(plain, 'wb') as target:
            shutil.copyfileobj(source, target)
        yield plain


def program(name, dev):
    """name on PATH, else the checkout's build, else name (the caller reports it missing)"""
    local = os.path.join(ROOT, dev)
    return shutil.which(name) or (local if os.path.exists(local) else name)


def oatk_db():
    """$MW_OATK_DB, else the installed profiles, else the checkout's pressed profiles"""
    for d in (os.environ.get('MW_OATK_DB'), os.path.join(sys.prefix, 'share', 'mitoweaver', 'oatkdb'),
              os.path.join(ROOT, 'third_party', 'oatkdb', 'build')):
        if d and os.path.isdir(d):
            return d
    return None


BUILD = program('mw-build', os.path.join('native', 'mw-build'))
OATK = program('mw-oatk', os.path.join('third_party', 'oatk', 'build', 'oatk'))
