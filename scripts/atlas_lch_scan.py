"""Kept so that old commands still work: this is the legendrian-atlas-scan command (legendrian_links/cli.py).

    python scripts/atlas_lch_scan.py L6a1_1 L6a1_2 --shifts -4 4
"""
from legendrian_links.cli import atlas_scan

if __name__ == '__main__':
    atlas_scan()
