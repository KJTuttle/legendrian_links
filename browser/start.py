# Run once in Pyodide by worker.js, after the bundle is unpacked in /app: loads the web app and defines handle.
import logging
import os
import sys

sys.path.insert(0, '/app')
# Results are kept until the page is closed
os.environ['LEGENDRIAN_WEB_STORE'] = '/tmp/results.sqlite3'
# The most memory a browser gives Pyodide; the app names it when a computation runs out
os.environ['LEGENDRIAN_WEB_MEMORY_MB'] = '4096'

from app_bridge import handle  # noqa: F401

logging.disable(logging.CRITICAL)
