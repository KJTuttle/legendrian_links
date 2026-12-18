"""Settings for the tests of the web app, made before it is imported: saved results go to a fresh temporary folder
(so no test finds a result saved by an earlier run) and pages wait for their computations instead of showing
"still computing"."""
import os
import tempfile

os.environ.setdefault('LEGENDRIAN_WEB_STORE', tempfile.mkdtemp(prefix='legendrian-web-test-'))
os.environ.setdefault('LEGENDRIAN_WEB_WAIT', '600')
