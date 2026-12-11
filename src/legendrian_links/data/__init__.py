"""Example links. LINKS maps a name to the PlatDiagram arguments of that link, read from links.json."""
import json
import os


with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'links.json')) as f:
    LINKS = json.load(f)
