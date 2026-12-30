"""Settings for the tests of the web app, made before it is imported: saved results go to a fresh temporary folder
(so no test finds a result saved by an earlier run) and pages wait for their computations instead of showing
"still computing".

The process that makes the folder removes it at its end. The workers of pytest-xdist find it in LEGENDRIAN_WEB_STORE,
share it and leave it there."""
import atexit
import os
import shutil
import tempfile


def remove_store(folder: str, maker: int) -> None:
    """Remove the folder if this process, and not a fork of it, is the one with the number maker. What cannot be
    removed stays."""
    if os.getpid() == maker:
        shutil.rmtree(folder, ignore_errors=True)


if 'LEGENDRIAN_WEB_STORE' not in os.environ:
    os.environ['LEGENDRIAN_WEB_STORE'] = tempfile.mkdtemp(prefix='legendrian-web-test-')
    atexit.register(remove_store, os.environ['LEGENDRIAN_WEB_STORE'], os.getpid())
os.environ.setdefault('LEGENDRIAN_WEB_WAIT', '600')
