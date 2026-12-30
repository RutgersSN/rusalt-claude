# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Open Superfit's web page, served from this computer only.

  superfit-gui [--port 8050]
"""
import argparse
import os
import sys
import threading
import webbrowser

p = argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--port", type=int, default=8050)
p.add_argument("--no-browser", action="store_true")
a = p.parse_args()

# Uploads and results go under the home folder; the page deletes them after a day.
share = os.path.join(sys.prefix, "share", "superfit")
home = os.path.join(os.path.expanduser("~"), ".superfit")
os.environ.setdefault("NGSF_DIR", os.path.join(share, "NGSF"))
os.environ.setdefault("NGSF_UPLOAD_DIR", home)
os.environ.setdefault("NGSF_RESULTS_DIR", os.path.join(home, "results"))
os.environ["MPLBACKEND"] = "Agg"
sys.path.insert(0, os.path.join(share, "GUISuperfit", "mergedapp"))
from app import app

url = f"http://127.0.0.1:{a.port}/sfgui"
print(f"Superfit is at {url} (Ctrl-C to stop)")
if not a.no_browser:
    threading.Timer(1.5, webbrowser.open, [url]).start()
app.run(host="127.0.0.1", port=a.port, debug=False)
