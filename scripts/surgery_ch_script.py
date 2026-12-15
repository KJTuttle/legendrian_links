"""Kept so that old commands still work: this is the legendrian-surgery command (legendrian_links/cli.py).

    python scripts/surgery_ch_script.py --link m3_1 --degrees 0-4 --max-weight 10 --window 2
"""
from legendrian_links.cli import surgery

if __name__ == '__main__':
    surgery()
